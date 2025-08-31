from Bio.PDB import PDBParser
import os

def pdb_to_sequence(pdb_file):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("protein", pdb_file)
    model = structure[0]
    seq = ""
    for chain in model:
        for residue in chain:
            if residue.id[0] == " ":
                resname = residue.get_resname()
                seq += resname[0]  # crude: first letter of residue name
    return seq

def assembly_index_simple(seq):
    """
    Naive assembly index proxy:
    counts how many unique subsequences of length 2 exist,
    as a simple measure of complexity.
    """
    if len(seq) < 2:
        return 0
    subseqs = set(seq[i:i+2] for i in range(len(seq)-1))
    return len(subseqs)

if __name__ == "__main__":
    pdb_path = "102l.pdb"  # change to your pdb file path
    if not os.path.exists(pdb_path):
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    seq = pdb_to_sequence(pdb_path)
    ai = assembly_index_simple(seq)

    print("Sequence from PDB:", seq)
    print("Sequence length:", len(seq))
    print("Assembly index (proxy):", ai)
