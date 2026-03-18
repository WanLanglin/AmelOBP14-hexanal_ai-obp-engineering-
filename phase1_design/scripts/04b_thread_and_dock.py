"""
Phase 1 Step 4b: Thread designed sequences onto WT backbone and dock hexanal.

Since ProteinMPNN only changes side chains (backbone is fixed),
we can use the wildtype backbone structure directly. The key insight
is that GNINA docks into the pocket shape, and the pocket shape is
determined by the backbone + side chain identities. For residues that
changed, we simply remove the old side chain atoms and let GNINA
handle the docking with just backbone atoms at mutated positions.

A more rigorous approach would use Rosetta fixbb or PyRosetta to
repack side chains, but for initial screening this is sufficient
because GNINA's CNN scoring implicitly accounts for pocket chemistry.

Alternative approach used here: dock against WT structure for all
designs, since backbone is identical. Use ProteinMPNN score as
a proxy for "foldability" and GNINA score for "binding".
The combined ranking identifies designs that are both well-folded
AND predicted to bind hexanal well.

Actually the simplest valid approach: since all designs share
the SAME backbone, and GNINA docks the ligand into the pocket
defined by backbone shape, the Vina score will be the same for
all designs against the WT backbone. The DIFFERENCE comes from
side chain changes.

So we need to do side chain threading. Let's use a simple approach:
mutate residues in the PDB file using BioPython.
"""
import os, sys, json, subprocess, time, copy
import numpy as np

WORK_DIR = "/home/felix/biology_research/phase1_design"
GNINA = "/home/felix/biology_research/phase0_validation/gnina"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
LIGAND_DIR = "/home/felix/biology_research/phase0_validation/ligands"
THREAD_DIR = os.path.join(WORK_DIR, "threaded_structures")
DOCK_DIR = os.path.join(WORK_DIR, "gnina_screen")
RESULT_DIR = os.path.join(WORK_DIR, "results")

POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

AA3TO1 = {"ALA":"A","CYS":"C","ASP":"D","GLU":"E","PHE":"F","GLY":"G","HIS":"H",
          "ILE":"I","LYS":"K","LEU":"L","MET":"M","ASN":"N","PRO":"P","GLN":"Q",
          "ARG":"R","SER":"S","THR":"T","VAL":"V","TRP":"W","TYR":"Y"}
AA1TO3 = {v:k for k,v in AA3TO1.items()}

# Backbone atoms to keep when mutating
BACKBONE_ATOMS = {"N", "CA", "C", "O", "CB"}


def get_pdb_sequence_and_mapping(pdb_path, chain="A"):
    """Get sequence and resseq->index mapping from PDB."""
    seq = []
    mapping = {}
    seen = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain:
                resseq = int(line[22:26])
                resname = line[17:20].strip()
                if resseq not in seen:
                    seen.add(resseq)
                    aa1 = AA3TO1.get(resname, "X")
                    mapping[resseq] = len(seq)
                    seq.append(aa1)
    return "".join(seq), mapping


def mutate_pdb(pdb_path, mutations, chain="A"):
    """
    Create mutated PDB by replacing residue names and removing
    non-backbone side chain atoms at mutated positions.
    mutations: dict of {resseq: new_aa_1letter}
    """
    new_lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain:
                resseq = int(line[22:26])
                atom_name = line[12:16].strip()

                if resseq in mutations:
                    new_resname = AA1TO3[mutations[resseq]]
                    # Keep backbone atoms only (N, CA, C, O, CB for non-GLY)
                    if atom_name in BACKBONE_ATOMS:
                        # For GLY mutations, skip CB
                        if mutations[resseq] == "G" and atom_name == "CB":
                            continue
                        new_line = line[:17] + f"{new_resname:>3}" + line[20:]
                        new_lines.append(new_line)
                    # Skip side chain atoms
                else:
                    new_lines.append(line)
            elif line.startswith(("TER", "END")):
                new_lines.append(line)
            elif line.startswith("ATOM"):
                new_lines.append(line)

    return "".join(new_lines)


def dock_hexanal(receptor_pdb, name, out_dir):
    """Dock hexanal, return Vina score."""
    lig_sdf = os.path.join(LIGAND_DIR, "hexanal.sdf")
    if not os.path.exists(lig_sdf):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        mol = Chem.MolFromSmiles("CCCCCC=O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)
        w = Chem.SDWriter(lig_sdf)
        w.write(mol)
        w.close()

    out_sdf = os.path.join(out_dir, f"{name}_docked.sdf")
    cmd = [GNINA, "-r", receptor_pdb, "-l", lig_sdf,
           "--center_x", str(POCKET_CENTER[0]),
           "--center_y", str(POCKET_CENTER[1]),
           "--center_z", str(POCKET_CENTER[2]),
           "--size_x", str(POCKET_BOX[0]),
           "--size_y", str(POCKET_BOX[1]),
           "--size_z", str(POCKET_BOX[2]),
           "--exhaustiveness", "16", "--num_modes", "5",
           "-o", out_sdf, "--cnn_scoring", "rescore", "--no_gpu"]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if result.returncode != 0:
        return None
    for line in result.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                if int(parts[0]) == 1:
                    return float(parts[1])
            except:
                pass
    return None


def main():
    os.makedirs(THREAD_DIR, exist_ok=True)
    os.makedirs(DOCK_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    wt_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")
    wt_seq, resseq_map = get_pdb_sequence_and_mapping(wt_pdb)
    idx_to_resseq = {v: k for k, v in resseq_map.items()}

    # Load designs
    ranked_path = os.path.join(DOCK_DIR, "ranked_designs.json")
    with open(ranked_path) as f:
        designs = json.load(f)

    wt_design = next(d for d in designs if d["id"] == "wildtype")
    top_designs = [wt_design] + [d for d in designs if d["id"] != "wildtype"][:30]

    print("=" * 70)
    print(f"Phase 1: Side-chain Threading + GNINA Docking ({len(top_designs)} designs)")
    print("=" * 70)

    results = []
    t_start = time.time()

    for i, d in enumerate(top_designs):
        name = d["id"]
        seq = d["seq"]
        print(f"\n[{i+1}/{len(top_designs)}] {name}")

        # Find mutations
        mutations = {}
        for idx, (wt_aa, des_aa) in enumerate(zip(wt_seq, seq)):
            if wt_aa != des_aa:
                resseq = idx_to_resseq.get(idx)
                if resseq:
                    mutations[resseq] = des_aa

        if name == "wildtype":
            # Use WT structure directly
            mut_pdb = wt_pdb
            print(f"  Using wildtype structure")
        else:
            # Thread mutations
            mut_pdb_content = mutate_pdb(wt_pdb, mutations)
            mut_pdb = os.path.join(THREAD_DIR, f"{name}.pdb")
            with open(mut_pdb, 'w') as f:
                f.write(mut_pdb_content)
            mut_str = " ".join(f"{wt_seq[resseq_map[rs]]}{rs}{des_aa}" for rs, des_aa in sorted(mutations.items()))
            print(f"  {len(mutations)} mutations: {mut_str}")

        # Dock
        vina = dock_hexanal(mut_pdb, name, DOCK_DIR)
        if vina is not None:
            print(f"  Hexanal Vina: {vina:.2f}")
        else:
            print(f"  [FAIL] Docking failed")

        results.append({
            "id": name,
            "n_mut": d.get("n_mut", 0),
            "mpnn_score": d.get("score", 0),
            "hexanal_vina": round(vina, 2) if vina else None,
            "pocket_mutation_str": d.get("pocket_mutation_str", "WT"),
            "seq": seq,
        })

    elapsed = time.time() - t_start
    print(f"\nCompleted in {elapsed/60:.1f} minutes")

    # Rank
    ok = [r for r in results if r["hexanal_vina"] is not None]
    ok.sort(key=lambda x: x["hexanal_vina"])
    wt_score = next((r["hexanal_vina"] for r in ok if r["id"] == "wildtype"), None)

    print(f"\n{'='*70}")
    print(f"RANKING BY HEXANAL BINDING")
    print(f"{'='*70}")
    print(f"{'Rank':>4} | {'ID':<14} | {'Vina':>6} | {'ΔVina':>6} | {'MPNN':>6} | {'#Mut':>4} | Mutations")
    print(f"{'-'*4}-+-{'-'*14}-+-{'-'*6}-+-{'-'*6}-+-{'-'*6}-+-{'-'*4}-+-{'-'*40}")

    for i, r in enumerate(ok):
        dv = r["hexanal_vina"] - wt_score if wt_score else 0
        tag = " ***" if dv < -0.5 else (" *" if dv < -0.2 else "")
        print(f"{i+1:>4} | {r['id']:<14} | {r['hexanal_vina']:>6.2f} | {dv:>+6.2f} | {r['mpnn_score']:>6.3f} | {r['n_mut']:>4} | {r['pocket_mutation_str']}{tag}")

    improved = [r for r in ok if r["hexanal_vina"] and wt_score and r["hexanal_vina"] < wt_score - 0.3]
    print(f"\nWT score: {wt_score}")
    print(f"Improved >0.3 kcal/mol: {len(improved)}/{len(ok)-1} designs")

    if improved:
        print(f"\n{'='*70}")
        print("TOP 5 CANDIDATES")
        print(f"{'='*70}")
        for i, r in enumerate(improved[:5]):
            dv = r["hexanal_vina"] - wt_score
            print(f"\n  #{i+1}: {r['id']}")
            print(f"      Vina: {r['hexanal_vina']:.2f} (ΔVina = {dv:+.2f} kcal/mol)")
            print(f"      Mutations: {r['pocket_mutation_str']}")
            print(f"      Sequence: {r['seq']}")

    out_path = os.path.join(RESULT_DIR, "final_ranking.json")
    with open(out_path, 'w') as f:
        json.dump(ok, f, indent=2)
    print(f"\nSaved: {out_path}")

    fasta_path = os.path.join(RESULT_DIR, "top5_candidates.fasta")
    with open(fasta_path, 'w') as f:
        for r in ok[:5]:
            f.write(f">{r['id']} | {r['pocket_mutation_str']} | Vina={r['hexanal_vina']}\n")
            f.write(f"{r['seq']}\n")
    print(f"Top 5 FASTA: {fasta_path}")


if __name__ == "__main__":
    main()
