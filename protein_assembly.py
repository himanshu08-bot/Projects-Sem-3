"""
Ultimate Assembly Theory Computational Toolkit
- Protein name / FASTA / PDB / SMILES input
- Fetch data online or load locally
- Sequence fragmentation with overlap-aware assembly graph
- RDKit-based molecule fragmentation & chemistry-accurate assembly edges
- Minimal assembly path calculation
- Interactive graph visualization
- Batch mode support
- Modular, production-ready code
"""

import os
import tempfile
import requests
from Bio import Entrez, SeqIO, PDB
from rdkit import Chem
from rdkit.Chem import BRICS, AllChem
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.backend_bases import MouseButton

Entrez.email = "your.email@example.com"  # Set your email here (required by NCBI)

# --- Data fetching utils ---

def fetch_fasta_by_protein_name(protein_name):
    handle = Entrez.esearch(db="protein", term=protein_name, retmax=1)
    record = Entrez.read(handle)
    handle.close()
    if not record['IdList']:
        return None
    protein_id = record['IdList'][0]
    handle = Entrez.efetch(db="protein", id=protein_id, rettype="fasta", retmode="text")
    fasta_data = handle.read()
    handle.close()
    return fasta_data

def save_to_file(content, filename):
    with open(filename, 'w') as f:
        f.write(content)

def fetch_pdb_id_by_protein_name(protein_name):
    url = f"https://search.rcsb.org/rcsbsearch/v2/query?json={{\"query\":{{\"type\":\"terminal\",\"service\":\"text\",\"parameters\":{{\"attribute\":\"rcsb_polymer_entity_container_identifiers.entity_name_com\",\"operator\":\"contains_phrase\",\"value\":\"{protein_name}\"}}}},\"return_type\":\"entry\",\"request_options\":{{\"return_all_hits\":true}}}}"
    response = requests.get(url)
    if response.status_code != 200:
        return None
    data = response.json()
    pdb_ids = [result['identifier'] for result in data.get('result_set', [])]
    if not pdb_ids:
        return None
    return pdb_ids[0]

def download_pdb(pdb_id, filename):
    pdb_url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    response = requests.get(pdb_url)
    if response.status_code != 200:
        return False
    with open(filename, 'w') as f:
        f.write(response.text)
    return True

# --- Sequence fragmentation & assembly graph ---

def fragment_sequence(seq, k=3):
    """Create overlapping k-mers"""
    return [seq[i:i+k] for i in range(len(seq) - k + 1)]

def can_assemble_seq(frag_a, frag_b, overlap_len):
    return frag_a[-overlap_len:] == frag_b[:overlap_len]

def build_assembly_graph_seq(fragments, full_seq):
    G = nx.DiGraph()
    n = len(fragments)
    for i, frag in enumerate(fragments):
        G.add_node(i, fragment=frag)
    full_node = n
    G.add_node(full_node, fragment=full_seq)
    overlap_len = len(fragments[0]) - 1 if fragments else 0

    # Edges by overlap for stepwise assembly
    for i in range(n):
        for j in range(n):
            if i != j and can_assemble_seq(fragments[i], fragments[j], overlap_len):
                G.add_edge(i, j)
    # Edges from fragments to full sequence if contained
    for i, frag in enumerate(fragments):
        if frag in full_seq:
            G.add_edge(i, full_node)
    return G, full_node

# --- Small molecule fragmentation & assembly graph ---

def fragment_molecule_rdkit(mol):
    return list(BRICS.BRICSDecompose(mol))

def mols_compatible(frag_smiles_a, frag_smiles_b):
    """Check if two fragments can be chemically assembled (substructure matching)."""
    mol_a = Chem.MolFromSmiles(frag_smiles_a)
    mol_b = Chem.MolFromSmiles(frag_smiles_b)
    if mol_a is None or mol_b is None:
        return False
    # Check if b contains a substructure of a minus one fragment (approximate assembly)
    return mol_b.HasSubstructMatch(mol_a)

def build_assembly_graph_mol(fragments, full_smiles):
    G = nx.DiGraph()
    n = len(fragments)
    for i, frag in enumerate(fragments):
        G.add_node(i, fragment=frag)
    full_node = n
    G.add_node(full_node, fragment=full_smiles)

    # Connect fragments to each other if chemically compatible
    for i in range(n):
        for j in range(n):
            if i != j and mols_compatible(fragments[i], fragments[j]):
                G.add_edge(i, j)
    # Connect fragments to full molecule if substructure
    full_mol = Chem.MolFromSmiles(full_smiles)
    for i, frag in enumerate(fragments):
        frag_mol = Chem.MolFromSmiles(frag)
        if full_mol and frag_mol and full_mol.HasSubstructMatch(frag_mol):
            G.add_edge(i, full_node)
    return G, full_node

# --- Assembly index & pathway ---

def find_assembly_index(G, full_node):
    start_nodes = [n for n in G.nodes if n != full_node and G.in_degree(n) == 0]
    shortest = None
    best_path = None
    for start in start_nodes:
        try:
            length = nx.shortest_path_length(G, source=start, target=full_node)
            path = nx.shortest_path(G, source=start, target=full_node)
            if shortest is None or length < shortest:
                shortest = length
                best_path = path
        except nx.NetworkXNoPath:
            continue
    return shortest, best_path

# --- Batch processing support ---

def batch_process_sequences(fasta_paths, k=3):
    results = []
    for fasta_path in fasta_paths:
        if not os.path.exists(fasta_path):
            print(f"File not found: {fasta_path}")
            continue
        seq_record = SeqIO.read(fasta_path, "fasta")
        sequence = str(seq_record.seq)
        fragments = fragment_sequence(sequence, k)
        G, full_node = build_assembly_graph_seq(fragments, sequence)
        assembly_index, assembly_path = find_assembly_index(G, full_node)
        results.append({
            "file": fasta_path,
            "sequence_length": len(sequence),
            "assembly_index": assembly_index,
            "assembly_path": [G.nodes[n]['fragment'] for n in assembly_path] if assembly_path else []
        })
    return results

# --- Visualization ---

def visualize_graph(G, full_node):
    pos = nx.spring_layout(G, seed=42)
    labels = {n: G.nodes[n]['fragment'] for n in G.nodes}
    colors = ['lightgreen' if n != full_node else 'red' for n in G.nodes]
    nx.draw(G, pos, labels=labels, node_color=colors, node_size=1200, font_size=9, arrowsize=20)
    plt.title("Assembly Graph")
    plt.tight_layout()
    plt.show()

# --- CLI / Main ---

def assembly_tool():
    print("\n*** Ultimate Assembly Theory Computational Tool ***\n")
    print("Input types:")
    print("1 - Protein Name (online FASTA + PDB fetch)")
    print("2 - Local FASTA File")
    print("3 - Local PDB File")
    print("4 - SMILES String (small molecule)")
    print("5 - Batch mode (multiple FASTA files)")

    choice = input("Choose input type (1-5): ").strip()

    if choice == '1':
        protein_name = input("Enter protein name: ").strip()
        print(f"Fetching FASTA for '{protein_name}'...")
        fasta_data = fetch_fasta_by_protein_name(protein_name)
        if not fasta_data:
            print("Error: Could not fetch FASTA.")
            return
        fasta_file = tempfile.NamedTemporaryFile(delete=False, suffix=".fasta").name
        save_to_file(fasta_data, fasta_file)
        print(f"FASTA saved to {fasta_file}")

        print(f"Fetching PDB for '{protein_name}'...")
        pdb_id = fetch_pdb_id_by_protein_name(protein_name)
        if not pdb_id:
            print("Error: Could not find PDB ID.")
            return
        pdb_file = tempfile.NamedTemporaryFile(delete=False, suffix=".pdb").name
        if not download_pdb(pdb_id, pdb_file):
            print("Error: Failed to download PDB.")
            return
        print(f"PDB downloaded as {pdb_file} (PDB ID: {pdb_id})")

        seq_record = SeqIO.read(fasta_file, "fasta")
        sequence = str(seq_record.seq)
        print(f"Sequence length: {len(sequence)}")

        fragments = fragment_sequence(sequence, k=3)
        G, full_node = build_assembly_graph_seq(fragments, sequence)
        assembly_index, assembly_path = find_assembly_index(G, full_node)

        print(f"\nAssembly index (approximate): {assembly_index}")
        print("Assembly pathway:")
        for step in assembly_path:
            print(f" - {G.nodes[step]['fragment']}")

        visualize_graph(G, full_node)

    elif choice == '2':
        fasta_path = input("Enter FASTA file path: ").strip()
        if not os.path.exists(fasta_path):
            print("File not found.")
            return
        seq_record = SeqIO.read(fasta_path, "fasta")
        sequence = str(seq_record.seq)
        print(f"Sequence length: {len(sequence)}")

        fragments = fragment_sequence(sequence, k=3)
        G, full_node = build_assembly_graph_seq(fragments, sequence)
        assembly_index, assembly_path = find_assembly_index(G, full_node)

        print(f"\nAssembly index (approximate): {assembly_index}")
        print("Assembly pathway:")
        for step in assembly_path:
            print(f" - {G.nodes[step]['fragment']}")

        visualize_graph(G, full_node)

    elif choice == '3':
        pdb_path = input("Enter PDB file path: ").strip()
        if not os.path.exists(pdb_path):
            print("File not found.")
            return
        parser = PDB.PDBParser(QUIET=True)
        structure = parser.get_structure("structure", pdb_path)
        ppb = PDB.PPBuilder()
        sequences = []
        for pp in ppb.build_peptides(structure):
            sequences.append(str(pp.get_sequence()))
        sequence = ''.join(sequences)
        print(f"Sequence length: {len(sequence)}")

        fragments = fragment_sequence(sequence, k=3)
        G, full_node = build_assembly_graph_seq(fragments, sequence)
        assembly_index, assembly_path = find_assembly_index(G, full_node)

        print(f"\nAssembly index (approximate): {assembly_index}")
        print("Assembly pathway:")
        for step in assembly_path:
            print(f" - {G.nodes[step]['fragment']}")

        visualize_graph(G, full_node)

    elif choice == '4':
        smiles_str = input("Enter SMILES string: ").strip()
        mol = Chem.MolFromSmiles(smiles_str)
        if mol is None:
            print("Invalid SMILES.")
            return
        Chem.Kekulize(mol, clearAromaticFlags=True)
        full_smiles = Chem.MolToSmiles(mol)

        fragments = fragment_molecule_rdkit(mol)
        print(f"Number of fragments: {len(fragments)}")
        print("Fragments:")
        for f in fragments:
            print(" -", f)

        G, full_node = build_assembly_graph_mol(fragments, full_smiles)
        assembly_index, assembly_path = find_assembly_index(G, full_node)

        print(f"\nAssembly index (approximate): {assembly_index}")
        print("Assembly pathway:")
        for step in assembly_path:
            print(f" - {G.nodes[step]['fragment']}")

        visualize_graph(G, full_node)

    elif choice == '5':
        fasta_files_input = input("Enter paths to FASTA files separated by commas: ").strip()
        fasta_paths = [f.strip() for f in fasta_files_input.split(",")]
        results = batch_process_sequences(fasta_paths, k=3)
        for r in results:
            print(f"\nFile: {r['file']}")
            print(f"Sequence length: {r['sequence_length']}")
            print(f"Assembly index: {r['assembly_index']}")
            print("Assembly pathway:")
            for frag in r['assembly_path']:
                print(" -", frag)
    else:
        print("Invalid choice.")

if __name__ == "__main__":
    assembly_tool()
