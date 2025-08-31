# assembly_theory_rcsb.py
# Beginner-friendly script to:
# 1. Download a PDB file from RCSB PDB
# 2. Extract the protein sequence
# 3. Break sequence into fragments (smallest to largest)
# 4. Calculate Assembly Index
# 5. Save results to a file

from Bio.PDB import PDBParser, PPBuilder
import os
import urllib.request

def download_pdb(pdb_id, save_dir="pdb_files"):
    """Download a PDB file from RCSB."""
    pdb_id = pdb_id.lower()
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    os.makedirs(save_dir, exist_ok=True)
    file_path = os.path.join(save_dir, f"{pdb_id}.pdb")
    urllib.request.urlretrieve(url, file_path)
    print(f" Downloaded: {file_path}")
    return file_path

def get_sequence_from_pdb(pdb_path):
    """Extract amino acid sequence from PDB file."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    ppb = PPBuilder()
    sequence = ""
    for pp in ppb.build_peptides(structure):
        sequence += str(pp.get_sequence())
    return sequence

def find_assembly_steps_smallest_first(seq):
    """
    Find fragments from smallest to largest.
    Assembly Index = number of fragments needed to rebuild sequence.
    """
    fragments = set()  # store unique pieces
    steps = []         # store the order of discovery

    # Start from length 1 (smallest) to full sequence length
    for length in range(1, len(seq) + 1):
        for i in range(len(seq) - length + 1):
            fragment = seq[i:i+length]
            if fragment not in fragments:
                fragments.add(fragment)
                steps.append(fragment)

    assembly_index = len(steps)
    return assembly_index, steps

def save_results(pdb_id, sequence, ai_value, steps):
    """Save Assembly Index results to a text file."""
    filename = f"{pdb_id.lower()}_assembly_index.txt"
    with open(filename, "w") as f:
        f.write(f"PDB ID: {pdb_id}\n")
        f.write(f"Sequence: {sequence}\n")
        f.write(f"Length: {len(sequence)}\n")
        f.write(f"Assembly Index: {ai_value}\n\n")
        f.write("--- Fragments (smallest to largest) ---\n")
        for i, step in enumerate(steps, start=1):
            f.write(f"[{i}] {step}\n")
    print(f" Results saved to: {filename}")

def main():
    pdb_id = input("🔹 Enter PDB ID (e.g., 102l): ").strip()
    pdb_path = download_pdb(pdb_id)

    sequence = get_sequence_from_pdb(pdb_path)
    print(f"\n Sequence: {sequence}")
    print(f" Length: {len(sequence)}\n")

    ai_value, steps = find_assembly_steps_smallest_first(sequence)
    print(f" Assembly Index: {ai_value}")
    print("\n--- Fragments (smallest to largest) ---")
    for i, step in enumerate(steps, start=1):
        print(f"[{i}] {step}")

    # Save results to file
    save_results(pdb_id, sequence, ai_value, steps)

if __name__ == "__main__":
    main()
