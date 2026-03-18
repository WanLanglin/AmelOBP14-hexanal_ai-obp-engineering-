"""
Phase 1 Step 2: Run ProteinMPNN to redesign AmelOBP14 binding pocket.
Only redesigns the 15 core pocket residues, keeps everything else fixed.
Generates 500 sequences with different sampling temperatures.
"""
import os, sys, json, subprocess

MPNN_DIR = "/home/felix/biology_research/tools/ProteinMPNN"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
POCKET_FILE = "/home/felix/biology_research/phase1_design/pocket_analysis/pocket_residues.json"
OUT_DIR = "/home/felix/biology_research/phase1_design/mpnn_output"

def create_fixed_positions_jsonl(pdb_path, chain, designable_residues, out_path):
    """Create JSONL specifying which positions to design (rest are fixed)."""
    # Parse all residue numbers from PDB
    all_residues = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain:
                resseq = int(line[22:26])
                all_residues.add(resseq)

    # Fixed = all residues NOT in designable set
    fixed_residues = sorted(all_residues - set(designable_residues))
    fixed_str = " ".join(str(r) for r in fixed_residues)

    # ProteinMPNN format: {"pdb_name": {"chain": "residue_list"}}
    pdb_name = os.path.splitext(os.path.basename(pdb_path))[0]

    entry = {pdb_name: {chain: fixed_str}}

    with open(out_path, 'w') as f:
        f.write(json.dumps(entry) + "\n")

    print(f"  Fixed positions: {len(fixed_residues)} residues")
    print(f"  Designable positions: {len(designable_residues)} residues")
    return out_path


def run_mpnn(pdb_dir, chain, fixed_jsonl, out_dir, num_seqs=50, temperature=0.1, seed=42):
    """Run ProteinMPNN."""
    cmd = [
        sys.executable, os.path.join(MPNN_DIR, "protein_mpnn_run.py"),
        "--pdb_path", pdb_dir,
        "--pdb_path_chains", chain,
        "--out_folder", out_dir,
        "--num_seq_per_target", str(num_seqs),
        "--sampling_temp", str(temperature),
        "--seed", str(seed),
        "--batch_size", "1",
        "--fixed_positions_jsonl", fixed_jsonl,
    ]

    print(f"  Running ProteinMPNN (T={temperature}, n={num_seqs})...")
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=600)

    if result.returncode != 0:
        print(f"  [ERROR] {result.stderr[:500]}")
        return False

    print(f"  Done!")
    return True


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # Load pocket info
    with open(POCKET_FILE) as f:
        pocket = json.load(f)

    core_residues = pocket["core_pocket_residues"]
    print("=" * 60)
    print("Phase 1: ProteinMPNN Pocket Redesign")
    print(f"Protein: AmelOBP14 (3S0D chain A)")
    print(f"Designable residues: {core_residues}")
    print("=" * 60)

    # Prepare receptor PDB (protein only, chain A)
    rec_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")
    if not os.path.exists(rec_pdb):
        pdb_path = os.path.join(STRUCT_DIR, "3S0D.pdb")
        with open(pdb_path) as f, open(rec_pdb, 'w') as out:
            for line in f:
                if line.startswith("ATOM") and line[21] == "A":
                    out.write(line)
            out.write("END\n")

    # ProteinMPNN needs a directory with PDB files
    mpnn_pdb_dir = os.path.join(OUT_DIR, "input_pdbs")
    os.makedirs(mpnn_pdb_dir, exist_ok=True)

    # Copy receptor PDB
    import shutil
    shutil.copy(rec_pdb, os.path.join(mpnn_pdb_dir, "3S0D_receptor.pdb"))

    # Create fixed positions file
    fixed_jsonl = os.path.join(OUT_DIR, "fixed_positions.jsonl")
    create_fixed_positions_jsonl(rec_pdb, "A", core_residues, fixed_jsonl)

    # Run at multiple temperatures for diversity
    # T=0.1: conservative (close to wildtype)
    # T=0.2: moderate diversity
    # T=0.3: more exploration
    temperatures = [
        (0.1, 200, 42),   # 200 conservative designs
        (0.2, 200, 123),  # 200 moderate designs
        (0.3, 100, 456),  # 100 exploratory designs
    ]

    for temp, n_seqs, seed in temperatures:
        temp_dir = os.path.join(OUT_DIR, f"temp_{temp}")
        os.makedirs(temp_dir, exist_ok=True)
        run_mpnn(mpnn_pdb_dir, "A", fixed_jsonl, temp_dir, n_seqs, temp, seed)

    # Collect all designed sequences
    print(f"\n{'='*60}")
    print("Collecting designed sequences...")

    all_sequences = []
    for temp, _, _ in temperatures:
        temp_dir = os.path.join(OUT_DIR, f"temp_{temp}")
        fasta_dir = os.path.join(temp_dir, "seqs")
        if not os.path.exists(fasta_dir):
            print(f"  [WARN] No output for T={temp}")
            continue

        for fasta_file in os.listdir(fasta_dir):
            if fasta_file.endswith(".fa"):
                fasta_path = os.path.join(fasta_dir, fasta_file)
                with open(fasta_path) as f:
                    lines = f.readlines()

                # First sequence is wildtype
                wt_seq = None
                for i in range(0, len(lines), 2):
                    header = lines[i].strip()
                    seq = lines[i+1].strip() if i+1 < len(lines) else ""
                    if not seq:
                        continue

                    if "sample=1" not in header and wt_seq is None:
                        wt_seq = seq
                        all_sequences.append({
                            "id": "wildtype",
                            "sequence": seq,
                            "temperature": 0.0,
                            "score": 0.0,
                            "header": header,
                        })
                    elif "sample=" in header:
                        # Parse score and sample number
                        parts = header.split(",")
                        score = 0.0
                        sample = 0
                        for p in parts:
                            p = p.strip()
                            if "score=" in p:
                                try:
                                    score = float(p.split("=")[1])
                                except:
                                    pass
                            if "sample=" in p:
                                try:
                                    sample = int(p.split("=")[1])
                                except:
                                    pass

                        all_sequences.append({
                            "id": f"T{temp}_s{sample}",
                            "sequence": seq,
                            "temperature": temp,
                            "score": score,
                            "header": header,
                        })

    # Deduplicate by sequence
    seen = set()
    unique_sequences = []
    for s in all_sequences:
        if s["sequence"] not in seen:
            seen.add(s["sequence"])
            unique_sequences.append(s)

    print(f"  Total sequences: {len(all_sequences)}")
    print(f"  Unique sequences: {len(unique_sequences)}")

    # Count mutations from wildtype
    wt = next((s["sequence"] for s in unique_sequences if s["id"] == "wildtype"), None)
    if wt:
        for s in unique_sequences:
            if s["id"] != "wildtype":
                mutations = sum(1 for a, b in zip(wt, s["sequence"]) if a != b)
                s["n_mutations"] = mutations
            else:
                s["n_mutations"] = 0

        # Stats
        muts = [s["n_mutations"] for s in unique_sequences if s["id"] != "wildtype"]
        if muts:
            print(f"  Mutations per design: min={min(muts)}, max={max(muts)}, avg={np.mean(muts):.1f}")

    # Save
    out_path = os.path.join(OUT_DIR, "all_designed_sequences.json")
    with open(out_path, 'w') as f:
        json.dump(unique_sequences, f, indent=2)
    print(f"  Saved: {out_path}")

    # Also save as FASTA for ESMFold
    fasta_path = os.path.join(OUT_DIR, "all_designs.fasta")
    with open(fasta_path, 'w') as f:
        for s in unique_sequences:
            f.write(f">{s['id']}\n{s['sequence']}\n")
    print(f"  FASTA: {fasta_path}")

    print(f"\n{'='*60}")
    print(f"ProteinMPNN design complete. {len(unique_sequences)} unique sequences ready for screening.")
    print(f"{'='*60}")


if __name__ == "__main__":
    import numpy as np
    main()
