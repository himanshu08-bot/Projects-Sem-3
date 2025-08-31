from Bio.PDB import PDBParser, PPBuilder
import os

# === SETTINGS ===
# Change this path to where your 102l.pdb file is saved
PDB_FILE = r"C:\Users\himan\Downloads\102l.pdb"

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
    """
    Simple recursive Assembly Index calculation:
    Finds shortest set of building blocks to recreate sequence.
    """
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
    if not os.path.exists(PDB_FILE):
        print(f"❌ PDB file not found at: {PDB_FILE}")
        return

    sequence = get_sequence_from_pdb(PDB_FILE)
    print(f"✅ Sequence from PDB: {sequence}")
    print(f"📏 Sequence length: {len(sequence)}")

    ai_value, steps = find_minimal_assembly_steps(sequence)
    print(f"🧩 Assembly Index: {ai_value}")
    print("\n--- Assembly Steps ---")
    for i, step in enumerate(steps, start=1):
        print(f"[{i}] {step}")

if __name__ == "__main__":
    main()
