import pandas as pd
import os
import argparse

parser = argparse.ArgumentParser(description="Renumber frequency files according to AB numbering schemes")
parser.add_argument("--file", "-f", default="combined_hb_sb_freq.dat", help="frequency file from getcontacts")
args = parser.parse_args()

# Function to substitute the residue with the renumbered one
def substitute_residue(residue, mappings):
    # Split the residue string (e.g., 'X:ARG:381') into chain, residue name, and old number
    chain, res_name, old_num = residue.split(':')
    
    # Check each mapping to see if the old number exists
    for chain_id, df in mappings.items():
        if old_num in df['PDB Number'].astype(str).values:  # Check for the PDB number (old number)
            # Substitute with the renumbered residue number and the chain ID
            new_num = df[df['PDB Number'].astype(str) == old_num]['Renumbered Number'].values[0]
            return f"{chain_id}:{res_name}:{new_num}"  # Return with new chain ID
    
    # If no substitution is found, return the original residue
    return residue

# Load the mapping files from the 'renumbered_chains' directory with assigned column names
mappings = {}
mapping_dir = 'renumbered_chains'
for filename in os.listdir(mapping_dir):
    if filename.endswith('.csv'):
        chain_id = filename.split('_')[2][0]  # Extract chain ID from the filename (e.g., F from 'mapping_chain_F.csv')
        filepath = os.path.join(mapping_dir, filename)
        
        # Assign custom column names: 'PDB Number' for old number, 'Renumbered Number' for new number
        df = pd.read_csv(filepath, header=None, names=['PDB Number', 'Renumbered Number'])
        mappings[chain_id] = df

# Read the contacts file
with open(args.file, 'r') as file:
    lines = file.readlines()

# Process the contact file and perform substitutions
output_lines = []
for line in lines:
    if line.startswith("#") or line.strip() == "":  # Skip header or empty lines
        output_lines.append(line)
        continue
    
    # Split the line into residue columns and contact frequency
    parts = line.strip().split()
    
    # Substitute each residue in the line
    residue_1 = substitute_residue(parts[0], mappings)
    residue_2 = substitute_residue(parts[1], mappings)
    
    # Ensure X: residues are in the first column
    if residue_1.startswith("X:"):
        new_line = f"{residue_1}\t{residue_2}\t{parts[2]}\n"
    elif residue_2.startswith("X:"):
        new_line = f"{residue_2}\t{residue_1}\t{parts[2]}\n"
    else:
        new_line = f"{residue_1}\t{residue_2}\t{parts[2]}\n"
    
    output_lines.append(new_line)

# Sort output lines by contact frequency (third column)
output_lines.sort(key=lambda x: float(x.split('\t')[2]) if not x.startswith("#") else float('-inf'))

# Write the renumbered contacts to a new file
with open(args.file[:-4] + '_renum.csv', 'w') as file:
    file.writelines(output_lines)

print("Renumbering completed and saved to renumbered contacts!")
