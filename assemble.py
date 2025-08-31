import sys
import os
from Bio import SeqIO
from Bio.PDB import PDBParser

# --- Recursive Assembly Index ---
def assembly_index(seq):
    fragments = {}
    steps = []

    def add_fragment(frag):
        if frag in fragments:
            return
        fragments[frag] = True
        steps.append(frag)
        if len(frag) > 1:
            mid = len(frag) // 2
            add_fragment(frag[:mid])
            add_fragment(frag[mid:])

    add_fragment(seq)
    return len(fragments), steps

# --- Sequence Extraction ---
def get_sequence_from_pdb(pdb_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_path)
    seq = ""
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.has_id("CA"):  # Ensure it's an amino acid
                    seq += residue.get_resname()[0]  # crude 1-letter approx
    return seq

def get_sequence_from_fasta(fasta_path):
    record = SeqIO.read(fasta_path, "fasta")
    return str(record.seq)

# --- Main ---
if __name__ == "__main__":
    if len(sys.argv) > 1:
        input_data = sys.argv[1]
    else:
        input_data = r"C:\Users\himan\Downloads\102l.pdb"  # default path

    if os.path.isfile(input_data):
        ext = os.path.splitext(input_data)[1].lower()
        if ext == ".pdb":
            seq = get_sequence_from_pdb(input_data)
        elif ext in [".fasta", ".fa"]:
            seq = get_sequence_from_fasta(input_data)
        else:
            print(f"Unsupported file format: {ext}")
            sys.exit(1)
    else:
        seq = input_data  # Assume raw sequence

    print(f"Sequence length: {len(seq)}")
    ai_value, steps = assembly_index(seq)
    print(f"Assembly Index: {ai_value}")
    print("\n--- First 10 Assembly Steps ---")
    for i, step in enumerate(steps[:10], 1):
        print(f"[{i}] {step}")
