# assembly_theory_rcsb.py
# Beginner-friendly Assembly Theory script for downloading PDB files from RCSB

from Bio.PDB import PDBParser, PPBuilder
import os
import urllib.request

def download_pdb(pdb_id, save_dir="pdb_files"):
    """Download a PDB file from RCSB PDB."""
    pdb_id = pdb_id.lower()
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    os.makedirs(save_dir, exist_ok=True)
    file_path = os.path.join(save_dir, f"{pdb_id}.pdb")
    urllib.request.urlretrieve(url, file_path)
    print(f"✅ Downloaded PDB file: {file_path}")
    return file_path

def get_sequence_from_pdb(pdb_path):
    """Extract protein sequence from a PDB file."""
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    ppb = PPBuilder()
    sequence = ""
    for pp in ppb.build_peptides(structure):
        sequence += str(pp.get_sequence())
    return sequence

def find_minimal_assembly_steps(seq):
    """Simple Assembly Index calculation."""
    fragments = {seq}
    assembly_steps = []
    while True:
        found_new = False
        for length in range(len(seq)//2, 0, -1):
            for i in range(len(seq)-length+1):
                fragment = seq[i:i+length]
                if fragment in seq and fragment not in fragments:
                    fragments.add(fragment)
                    assembly_steps.append(fragment)
                    found_new = True
        if not found_new:
            break
    return len(assembly_steps), assembly_steps

def main():
    pdb_id = input("🔹 Enter PDB ID (e.g., 102l): ").strip()
    pdb_path = download_pdb(pdb_id)

    sequence = get_sequence_from_pdb(pdb_path)
    print(f"✅ Sequence from PDB: {sequence}")
    print(f"📏 Sequence length: {len(sequence)}")

    ai_value, steps = find_minimal_assembly_steps(sequence)
    print(f"🧩 Assembly Index: {ai_value}")
    print("\n--- Assembly Steps ---")
    for i, step in enumerate(steps, start=1):
        print(f"[{i}] {step}")

if __name__ == "__main__":
    main()
