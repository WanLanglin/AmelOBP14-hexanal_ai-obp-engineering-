"""
Phase 1 Step 3: Screen all ProteinMPNN designs by docking hexanal with GNINA.

Strategy: Since we only changed pocket side chains (backbone is fixed),
we use the wildtype backbone structure and thread each designed sequence
onto it using simple residue replacement. For a more rigorous approach,
ESMFold structure prediction would be needed (Step 4).

For now, we dock hexanal against the wildtype structure for ALL designs
and use the ProteinMPNN score as primary ranking (lower = better predicted
fitness), then validate top candidates with ESMFold + GNINA.

Actually, a better approach: use ProteinMPNN score to rank, then
take top ~30 candidates for ESMFold + GNINA validation.
"""
import os, sys, json, subprocess
import numpy as np

WORK_DIR = "/home/felix/biology_research/phase1_design"
GNINA = "/home/felix/biology_research/phase0_validation/gnina"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
LIGAND_DIR = "/home/felix/biology_research/phase0_validation/ligands"
RESULT_DIR = os.path.join(WORK_DIR, "gnina_screen")

POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

# Pocket residue indices (0-based for sequence, but PDB uses 1-based numbering)
# We need to map PDB resseq to sequence index
POCKET_RESSEQS = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]

# Three-letter to one-letter amino acid code
AA3TO1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}
AA1TO3 = {v: k for k, v in AA3TO1.items()}


def get_resseq_to_seqidx(pdb_path, chain="A"):
    """Map PDB residue sequence numbers to 0-based sequence indices."""
    seen = set()
    mapping = {}
    idx = 0
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain:
                resseq = int(line[22:26])
                if resseq not in seen:
                    seen.add(resseq)
                    mapping[resseq] = idx
                    idx += 1
    return mapping


def analyze_designs(designs_path, wt_pdb, pocket_resseqs):
    """Analyze designed sequences: extract mutations at pocket positions."""
    with open(designs_path) as f:
        designs = json.load(f)

    resseq_to_idx = get_resseq_to_seqidx(wt_pdb)

    wt_design = next(d for d in designs if d["id"] == "wildtype")
    wt_seq = wt_design["seq"]

    print(f"Wildtype pocket residues:")
    for rs in pocket_resseqs:
        idx = resseq_to_idx.get(rs)
        if idx is not None and idx < len(wt_seq):
            print(f"  Pos {rs} (idx {idx}): {wt_seq[idx]}")

    results = []
    for d in designs:
        if d["id"] == "wildtype":
            results.append({**d, "pocket_mutations": [], "pocket_mutation_str": "WT"})
            continue

        mutations = []
        for rs in pocket_resseqs:
            idx = resseq_to_idx.get(rs)
            if idx is not None and idx < len(d["seq"]) and idx < len(wt_seq):
                wt_aa = wt_seq[idx]
                mut_aa = d["seq"][idx]
                if wt_aa != mut_aa:
                    mutations.append(f"{wt_aa}{rs}{mut_aa}")

        mut_str = "+".join(mutations) if mutations else "WT"
        results.append({**d, "pocket_mutations": mutations, "pocket_mutation_str": mut_str})

    return results


def main():
    os.makedirs(RESULT_DIR, exist_ok=True)

    designs_path = os.path.join(WORK_DIR, "mpnn_output", "all_designs.json")
    wt_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")

    print("=" * 70)
    print("Phase 1: Screening ProteinMPNN Designs")
    print("=" * 70)

    # Analyze mutations
    results = analyze_designs(designs_path, wt_pdb, POCKET_RESSEQS)

    # Sort by ProteinMPNN score (lower = better)
    designs_sorted = sorted(results, key=lambda x: x.get("score", 0))

    print(f"\nTop 30 designs by ProteinMPNN score:")
    print(f"{'Rank':>4} | {'ID':<12} | {'Score':>6} | {'#Mut':>4} | Pocket Mutations")
    print(f"{'-'*4}-+-{'-'*12}-+-{'-'*6}-+-{'-'*4}-+-{'-'*40}")

    for i, d in enumerate(designs_sorted[:30]):
        print(f"{i+1:>4} | {d['id']:<12} | {d.get('score',0):>6.3f} | {d.get('n_mut',0):>4} | {d['pocket_mutation_str']}")

    # Save ranked results
    out_path = os.path.join(RESULT_DIR, "ranked_designs.json")
    with open(out_path, 'w') as f:
        json.dump(designs_sorted, f, indent=2)
    print(f"\nSaved ranked designs to {out_path}")

    # Summary statistics
    print(f"\n{'='*70}")
    print("DESIGN SUMMARY")
    print(f"{'='*70}")
    print(f"Total unique designs: {len(results)}")
    scores = [d["score"] for d in results if d["id"] != "wildtype"]
    print(f"MPNN score range: {min(scores):.3f} to {max(scores):.3f}")
    print(f"MPNN score mean: {np.mean(scores):.3f}")

    # Most common mutations at each position
    print(f"\nMost common substitutions at pocket positions:")
    from collections import Counter
    for rs in POCKET_RESSEQS:
        muts = []
        for d in results:
            for m in d.get("pocket_mutations", []):
                if str(rs) in m:
                    muts.append(m)
        if muts:
            counts = Counter(muts)
            top3 = counts.most_common(3)
            top_str = ", ".join(f"{m}({c})" for m, c in top3)
            print(f"  Pos {rs}: {top_str}")

    print(f"\n{'='*70}")
    print("Next step: Run ESMFold on top 30 candidates, then GNINA docking.")
    print(f"{'='*70}")


if __name__ == "__main__":
    main()
