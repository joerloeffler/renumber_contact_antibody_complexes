#!/usr/bin/env python3
from Bio import PDB
import os
import subprocess
import re
import argparse
import pandas as pd
import csv

# --------------------
# Args
# --------------------
parser = argparse.ArgumentParser(description="Process PDB files and identify antibody chains.")
parser.add_argument('--pdb', required=True, help="Path to the PDB file.")
parser.add_argument('--scheme', '-s', default="kabat", help="Numbering scheme for ANARCI (e.g., kabat, chothia, imgt).")
args = parser.parse_args()

# --------------------
# Paths
# --------------------
base_dir = os.getcwd()
pdb_file = args.pdb
AB_scheme = args.scheme
chains_dir = os.path.join(base_dir, 'chains')
renumbered_dir = os.path.join(base_dir, 'renumbered_chains')
csv_dir = os.path.join(base_dir, 'csv_files')
output_log = os.path.join(base_dir, 'antibody_check.log')

os.makedirs(chains_dir, exist_ok=True)
os.makedirs(renumbered_dir, exist_ok=True)
os.makedirs(csv_dir, exist_ok=True)

# --------------------
# Amino acid mapping
# --------------------
amino_acids = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    # Common alternates:
    'HIE': 'H', 'HID': 'H', 'HIP': 'H', 'CYX': 'C'
}

# --------------------
# Helpers for resseq / insertion
# --------------------
_resnum_re = re.compile(r'^(\d+)([A-Za-z]?)$')

def split_resnum_ic(res_label: str):
    """
    Split a label like '52A' -> ('52', 'A') or '52' -> ('52', ' ').
    Accepts already-trimmed string.
    """
    m = _resnum_re.match(str(res_label).strip())
    if not m:
        # Fallback: keep digits as much as possible, everything else ignored
        digits = ''.join(ch for ch in str(res_label) if ch.isdigit())
        icode = next((ch for ch in str(res_label) if ch.isalpha()), ' ')
        return digits if digits else str(res_label).strip(), (icode if icode else ' ')
    num, icode = m.group(1), m.group(2)
    return num, (icode if icode else ' ')

def join_resnum_ic(num: str, icode: str):
    icode = (icode or ' ').strip()
    return f"{str(num).strip()}{'' if icode == '' or icode == ' ' else icode}"

# --------------------
# Split PDB into chains + make FASTAs + run ANARCI
# --------------------
parser_biopdb = PDB.PDBParser(QUIET=True)
structure = parser_biopdb.get_structure('input', pdb_file)
io = PDB.PDBIO()

with open(output_log, 'w') as log:
    log.write("Antibody Chain Identification Log\n")
    log.write("================================\n\n")

    for model in structure:
        for chain in model:
            chain_id = chain.get_id()
            chain_filename = f"chain_{chain_id}.pdb"
            chain_path = os.path.join(chains_dir, chain_filename)
            fasta_filename = f"chain_{chain_id}.fasta"
            fasta_path = os.path.join(chains_dir, fasta_filename)

            io.set_structure(chain)
            io.save(chain_path)

            # Build FASTA from CA trace
            seq = []
            with open(chain_path, 'r') as pdbfh, open(fasta_path, 'w') as fastafh:
                for line in pdbfh:
                    if line.startswith("ATOM") and line[13:15].strip() == "CA":
                        res_name = line[17:20].strip()
                        seq.append(amino_acids.get(res_name, 'X'))
                fastafh.write(f">{chain_filename}\n")
                fastafh.write("".join(seq) + "\n")

            # Run ANARCI
            anarci_out_prefix = os.path.join(chains_dir, f'ANARCI_{chain_id}')
            anarci_cmd = f"ANARCI -i {fasta_path} -o {anarci_out_prefix} --scheme {AB_scheme}"
            subprocess.run(anarci_cmd, shell=True)

            anarci_output = anarci_out_prefix
            if os.path.exists(anarci_output):
                with open(anarci_output, 'r') as anarci_file:
                    txt = anarci_file.read()
                    # Be case-insensitive; just check the scheme line exists at all
                    if re.search(r"\bScheme\s*=\s*"+re.escape(AB_scheme)+r"\b", txt, re.IGNORECASE):
                        log.write(f"Chain {chain_id} is an antibody. {AB_scheme} renumbering applied.\n")
                    else:
                        # Still treat as antibody if there is a domain/equivalent numbering present
                        if re.search(r"\bScheme\s*=", txt, re.IGNORECASE):
                            log.write(f"Chain {chain_id} is an antibody. {AB_scheme} renumbering applied.\n")
                        else:
                            log.write(f"Chain {chain_id} is not an antibody.\n")
            else:
                log.write(f"Chain {chain_id} is not an antibody.\n")

# --------------------
# Parsing functions
# --------------------
def parse_pdb_for_ca(pdb_path):
    """
    Collect CA residues as they appear, including the insertion code.
    Keys are like '52A' or '52' (no space appended).
    """
    ca_data = []
    with open(pdb_path, 'r') as fh:
        for line in fh:
            if line.startswith('ATOM') and line[13:15].strip() == 'CA':
                resname = line[17:20].strip()
                rescode = amino_acids.get(resname, None)
                resnum = line[22:26].strip()
                icode = line[26:27]  # single char, may be ' ' or letter
                key = join_resnum_ic(resnum, icode)
                ca_data.append({'PDB Number': key, 'pdb_res': rescode})
    return ca_data

def parse_anarci_file(anarci_file):
    """
    Parse ANARCI plain text. We expect lines like:
    H 52 A Q
    H 53   V
    L 30   S
    Ignore deletions ('-').
    """
    anarci_data = []
    with open(anarci_file, 'r') as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            # lines of interest start with 'H' or 'L'
            if line[0] in ('H', 'L'):
                parts = line.split()
                # Accept both 3-field and 4-field forms
                # e.g. H 52 A Q  or  H 53 V
                if len(parts) == 4:
                    _, num, ins, aa = parts
                    if aa == "-":
                        continue
                    anarci_label = join_resnum_ic(num, ins)
                    anarci_data.append({'ANARCI Number': anarci_label, 'ANARCI_res': aa})
                elif len(parts) == 3:
                    _, num, aa = parts
                    if aa == "-":
                        continue
                    anarci_label = join_resnum_ic(num, ' ')
                    anarci_data.append({'ANARCI Number': anarci_label, 'ANARCI_res': aa})
                # else: ignore anything unexpected
    return anarci_data

# --------------------
# Renumbering (write correct fixed-width fields)
# --------------------
def replace_pdb_with_anarci(in_pdb, out_pdb, pdb_to_anarci):
    """
    For each ATOM/HETATM line, read PDB resseq + insertion (columns 23-27),
    map to ANARCI label (like '52A'), then write:
      - resseq digits right-aligned into columns 23–26
      - insertion code into column 27
    """
    with open(in_pdb, 'r') as fh:
        lines = fh.readlines()

    out_lines = []
    for line in lines:
        if line.startswith('ATOM') or line.startswith('HETATM'):
            # original key
            orig_num = line[22:26].strip()
            orig_ic = line[26:27]  # might be ' ' or a letter
            key = join_resnum_ic(orig_num, orig_ic)

            if key in pdb_to_anarci and pdb_to_anarci[key] and str(pdb_to_anarci[key]).strip():
                anarci_label = str(pdb_to_anarci[key]).strip()
                new_num, new_ic = split_resnum_ic(anarci_label)

                # Build new line with proper fixed-width fields
                num_field = f"{new_num:>4}"  # columns 23–26
                ic_field = (new_ic if new_ic and new_ic != '' else ' ')  # column 27

                line = line[:22] + num_field + ic_field + line[27:]
        out_lines.append(line)

    with open(out_pdb, 'w') as fh:
        fh.writelines(out_lines)

# --------------------
# Main chain processing (mapping + renumbering)
# --------------------
def process_chains():
    with open(output_log, 'r') as log:
        for entry in log:
            if "is an antibody" in entry:
                chain_id = entry.split()[1]
                pdb_chain = os.path.join(chains_dir, f"chain_{chain_id}.pdb")
                anarci_file = os.path.join(chains_dir, f"ANARCI_{chain_id}")
                renum_pdb = os.path.join(renumbered_dir, f"renumbered_chain_{chain_id}.pdb")
                mapping_csv = os.path.join(renumbered_dir, f"mapping_chain_{chain_id}.csv")

                print(f"Processing chain {chain_id}")
                if not os.path.exists(anarci_file):
                    print(f"ANARCI output not found for chain {chain_id}: {anarci_file}")
                    continue

                ca_data = parse_pdb_for_ca(pdb_chain)
                anarci_data = parse_anarci_file(anarci_file)

                df_ca = pd.DataFrame(ca_data)
                df_an = pd.DataFrame(anarci_data)

                print(len(df_ca))
                print(len(df_an))

                # Align by order; ANARCI may omit non-IG tails -> allow unequal lengths
                n = min(len(df_ca), len(df_an))
                df_merged = pd.concat([df_ca.iloc[:n].reset_index(drop=True),
                                       df_an.iloc[:n].reset_index(drop=True)], axis=1)

                # Sequence sanity check where both are present
                mask = df_merged['pdb_res'].notna() & df_merged['ANARCI_res'].notna()
                if (df_merged.loc[mask, 'pdb_res'] == df_merged.loc[mask, 'ANARCI_res']).all():
                    print("Residues checked (sequences match on overlapping positions).")
                else:
                    print("WARNING: Residues are not identical on some positions! Writing debug CSVs.")
                    df_merged.to_csv(f"check_me_{chain_id}.csv", index=False)
                    df_an.to_csv(f"check_me_ANARCI_{chain_id}.csv", index=False)
                    df_ca.to_csv(f"check_me_PDB_{chain_id}.csv", index=False)

                # Build mapping dict PDB('52A')->ANARCI('100B'), drop rows with missing labels
                df_map = df_merged.dropna(subset=['PDB Number', 'ANARCI Number']).copy()
                pdb_to_anarci = dict(zip(df_map['PDB Number'].astype(str), df_map['ANARCI Number'].astype(str)))

                # Save mapping CSV
                df_save = df_map[['PDB Number', 'ANARCI Number']].rename(
                    columns={'PDB Number': 'Original PDB Residue', 'ANARCI Number': 'Renumbered ANARCI Residue'}
                )
                df_save.to_csv(mapping_csv, index=False)
                print(f"Mapping saved to {mapping_csv}")

                # Write renumbered PDB
                replace_pdb_with_anarci(pdb_chain, renum_pdb, pdb_to_anarci)

process_chains()

# --------------------
# CSV of high-B residues (on renumbered PDBs)
# --------------------
def get_chain_identifier(anarci_file):
    with open(anarci_file, 'r') as fh:
        for line in fh:
            if not line.startswith('#') and line.strip():
                return line.split()[0].strip()
    return None

def extract_high_bfactor_residues(pdb_path, csv_path, chain_id):
    """
    Read renumbered PDB and collect residues with B>0, keeping the max B per residue.
    Uses renumbered labels already present in the file (so insertion handling is preserved).
    """
    residues_data = {}
    with open(pdb_path, 'r') as fh:
        for line in fh:
            if line.startswith('ATOM') or line.startswith('HETATM'):
                resnum = line[22:26].strip()
                icode = line[26:27]
                res_id = join_resnum_ic(resnum, icode)
                bfactor = float(line[60:66].strip())
                if bfactor > 0:
                    res_name = line[17:20].strip()
                    if res_id not in residues_data or residues_data[res_id][1] < bfactor:
                        residues_data[res_id] = [res_name, bfactor]

    if not residues_data:
        return False

    rows = [[chain_id, res_name, res_id, bval] for res_id, (res_name, bval) in residues_data.items()]
    rows.sort(key=lambda x: x[3], reverse=True)

    with open(csv_path, 'w', newline='') as csvfh:
        w = csv.writer(csvfh)
        w.writerow(['Chain', 'Residue', 'AB Numbering', 'B-factor'])
        w.writerows(rows)
    return True

for file_name in os.listdir(renumbered_dir):
    if file_name.endswith(".pdb"):
        chain_id = file_name.split('_')[-1].replace('.pdb', '')
        pdb_path = os.path.join(renumbered_dir, file_name)
        csv_path = os.path.join(csv_dir, f"{chain_id}_high_bfactor.csv")

        anarci_file = os.path.join(chains_dir, f"ANARCI_{chain_id}")
        chain_identifier = get_chain_identifier(anarci_file)

        if chain_identifier:
            if extract_high_bfactor_residues(pdb_path, csv_path, chain_identifier):
                print(f"CSV file created for chain {chain_id}: {csv_path}")
            else:
                print(f"No residues with B-factor > 0 for chain {chain_id}. No CSV file created.")
        else:
            print(f"Chain identifier not found for ANARCI file: {anarci_file}")
def combine_chains_to_single_pdb(chains_dir, renumbered_dir, out_path):
    """
    Combine renumbered chains (if available) and otherwise original chains into a single PDB.
    - Renumbers atom serials sequentially
    - Inserts TER records between chains
    - Preserves chain IDs and residue numbers (including insertion codes)
    - Copies ANISOU lines and keeps them aligned to the preceding ATOM/HETATM serial
    """
    # Collect chain IDs from the original split chain files
    chain_files = [fn for fn in os.listdir(chains_dir) if fn.startswith("chain_") and fn.endswith(".pdb")]
    if not chain_files:
        print("No chain_* PDBs found to combine.")
        return

    # Sort for stable, predictable order
    chain_files.sort()

    serial = 0
    with open(out_path, 'w') as outfh:
        outfh.write("REMARK Combined PDB generated from renumbered & original chain files\n")
        for cf in chain_files:
            chain_id = cf[len("chain_"):-len(".pdb")]  # extract what's between 'chain_' and '.pdb'
            renum_path = os.path.join(renumbered_dir, f"renumbered_chain_{chain_id}.pdb")
            orig_path = os.path.join(chains_dir, cf)

            src_path = renum_path if os.path.exists(renum_path) else orig_path

            last_resname = "   "
            last_chain = (chain_id if chain_id else " ")
            last_resseq = "    "
            last_icode = " "
            current_atom_serial = None

            with open(src_path, 'r') as srcfh:
                for line in srcfh:
                    rec = line[0:6]
                    if rec.startswith("ATOM") or rec.startswith("HETATM"):
                        # track residue info for proper TER line
                        last_resname = line[17:20]
                        last_chain = line[21:22]  # chain ID (col 22 in PDB, 0-based slice [21:22])
                        last_resseq = line[22:26]
                        last_icode  = line[26:27]

                        serial += 1
                        current_atom_serial = serial
                        # rewrite serial (columns 7–11)
                        line = line[:6] + f"{serial:>5}" + line[11:]
                        outfh.write(line)
                    elif rec.startswith("ANISOU"):
                        # ANISOU shares the atom serial with the preceding ATOM/HETATM
                        if current_atom_serial is not None:
                            line = line[:6] + f"{current_atom_serial:>5}" + line[11:]
                        outfh.write(line)
                    else:
                        # Skip headers/footers from parts (CRYST1, MODEL, END, etc.) to avoid duplicates
                        continue

            # Insert a TER record between chains (with proper formatting)
            serial += 1
            ter_line = (
                "TER   "                                          # record name + space
                f"{serial:>5}"                                    # serial in cols 7–11
                + "      "                                        # spaces to atom name field
                + f"{last_resname:>3} "                           # residue name
                + f"{last_chain}"                                 # chain ID
                + f"{last_resseq:>4}"                             # resseq
                + f"{last_icode}"                                 # insertion code
                + "\n"
            )
            outfh.write(ter_line)

        outfh.write("END\n")
    print(f"Combined PDB written to: {out_path}")

# Create combined.pdb at the project root
combined_path = os.path.join(base_dir, "combined.pdb")
combine_chains_to_single_pdb(chains_dir, renumbered_dir, combined_path)
