"""
Phase 1 Step 4: ESMFold structure prediction for top 30 designs,
then GNINA docking of hexanal against each predicted structure.
"""
import os, sys, json, subprocess, time
import numpy as np
import torch

WORK_DIR = "/home/felix/biology_research/phase1_design"
GNINA = "/home/felix/biology_research/phase0_validation/gnina"
LIGAND_DIR = "/home/felix/biology_research/phase0_validation/ligands"
ESM_DIR = os.path.join(WORK_DIR, "esm_output")
DOCK_DIR = os.path.join(WORK_DIR, "gnina_screen")
RESULT_DIR = os.path.join(WORK_DIR, "results")

POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

N_TOP = 30  # Number of top designs to evaluate


def predict_structure_esm(sequence, name, out_dir):
    """Predict structure using ESMFold."""
    out_pdb = os.path.join(out_dir, f"{name}.pdb")
    if os.path.exists(out_pdb):
        print(f"    [skip] {name} already predicted")
        return out_pdb

    import esm

    # Load model (cached after first load)
    if not hasattr(predict_structure_esm, '_model'):
        print("    Loading ESMFold model (first time, may take a minute)...")
        predict_structure_esm._model = esm.pretrained.esmfold_v1()
        predict_structure_esm._model = predict_structure_esm._model.eval()
        if torch.cuda.is_available():
            predict_structure_esm._model = predict_structure_esm._model.cuda()
            print(f"    ESMFold on GPU: {torch.cuda.get_device_name(0)}")

    model = predict_structure_esm._model

    with torch.no_grad():
        output = model.infer_pdb(sequence)

    with open(out_pdb, 'w') as f:
        f.write(output)

    # Extract pLDDT (mean confidence)
    plddt_values = []
    for line in output.split('\n'):
        if line.startswith("ATOM"):
            try:
                plddt = float(line[60:66])
                plddt_values.append(plddt)
            except ValueError:
                pass

    mean_plddt = np.mean(plddt_values) if plddt_values else 0
    return out_pdb, mean_plddt


def dock_hexanal(receptor_pdb, name, out_dir):
    """Dock hexanal against a receptor structure using GNINA."""
    # Use pre-generated hexanal SDF
    lig_sdf = os.path.join(LIGAND_DIR, "hexanal.sdf")
    if not os.path.exists(lig_sdf):
        # Generate hexanal SDF
        from rdkit import Chem
        from rdkit.Chem import AllChem
        mol = Chem.MolFromSmiles("CCCCCC=O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)
        w = Chem.SDWriter(lig_sdf)
        w.write(mol)
        w.close()

    out_sdf = os.path.join(out_dir, f"{name}_hexanal_docked.sdf")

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

    # Parse best score
    for line in result.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                if int(parts[0]) == 1:
                    return float(parts[1])  # Vina score
            except (ValueError, IndexError):
                pass
    return None


def main():
    os.makedirs(ESM_DIR, exist_ok=True)
    os.makedirs(DOCK_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    # Load ranked designs
    ranked_path = os.path.join(DOCK_DIR, "ranked_designs.json")
    with open(ranked_path) as f:
        designs = json.load(f)

    # Take wildtype + top N designs
    wt = next(d for d in designs if d["id"] == "wildtype")
    top_designs = [wt] + [d for d in designs if d["id"] != "wildtype"][:N_TOP]

    print("=" * 70)
    print(f"Phase 1: ESMFold + GNINA Pipeline ({len(top_designs)} designs)")
    print("=" * 70)

    results = []
    t_start = time.time()

    for i, d in enumerate(top_designs):
        name = d["id"]
        seq = d["seq"]
        print(f"\n[{i+1}/{len(top_designs)}] {name} ({d.get('n_mut', 0)} mutations)")

        # ESMFold
        print(f"  ESMFold predicting...")
        try:
            out = predict_structure_esm(seq, name, ESM_DIR)
            if isinstance(out, tuple):
                pdb_path, plddt = out
            else:
                pdb_path = out
                plddt = 0
            print(f"  pLDDT: {plddt:.1f}")
        except Exception as e:
            print(f"  [ERROR] ESMFold: {e}")
            results.append({**d, "plddt": 0, "hexanal_vina": None, "status": "ESM_FAIL"})
            continue

        # Skip if pLDDT too low (badly folded)
        if plddt < 50:
            print(f"  [SKIP] pLDDT too low ({plddt:.1f}), likely misfolded")
            results.append({**d, "plddt": round(plddt, 1), "hexanal_vina": None, "status": "LOW_PLDDT"})
            continue

        # GNINA docking
        print(f"  GNINA docking hexanal...")
        vina_score = dock_hexanal(pdb_path, name, DOCK_DIR)
        if vina_score is not None:
            print(f"  Hexanal Vina score: {vina_score:.2f}")
        else:
            print(f"  [ERROR] Docking failed")

        results.append({
            **d,
            "plddt": round(plddt, 1),
            "hexanal_vina": round(vina_score, 2) if vina_score else None,
            "status": "OK" if vina_score else "DOCK_FAIL",
        })

    elapsed = time.time() - t_start
    print(f"\n{'='*70}")
    print(f"Pipeline completed in {elapsed/60:.1f} minutes")

    # Sort by hexanal Vina score (more negative = better)
    ok_results = [r for r in results if r["status"] == "OK" and r["hexanal_vina"] is not None]
    ok_results.sort(key=lambda x: x["hexanal_vina"])

    # Find wildtype score
    wt_score = next((r["hexanal_vina"] for r in ok_results if r["id"] == "wildtype"), None)

    print(f"\n{'='*70}")
    print(f"FINAL RANKING: Hexanal Binding (GNINA Vina Score)")
    print(f"{'='*70}")
    print(f"{'Rank':>4} | {'ID':<14} | {'Vina':>6} | {'pLDDT':>5} | {'#Mut':>4} | {'vs WT':>6} | Pocket Mutations")
    print(f"{'-'*4}-+-{'-'*14}-+-{'-'*6}-+-{'-'*5}-+-{'-'*4}-+-{'-'*6}-+-{'-'*40}")

    for i, r in enumerate(ok_results):
        delta = (r["hexanal_vina"] - wt_score) if wt_score else 0
        delta_str = f"{delta:+.2f}" if wt_score else "N/A"
        is_better = " *" if delta < -0.5 else ""
        print(f"{i+1:>4} | {r['id']:<14} | {r['hexanal_vina']:>6.2f} | {r['plddt']:>5.1f} | {r.get('n_mut',0):>4} | {delta_str:>6} | {r.get('pocket_mutation_str','')}{is_better}")

    # Summary
    print(f"\n{'='*70}")
    print("SUMMARY")
    print(f"{'='*70}")
    print(f"Wildtype hexanal score: {wt_score}")

    improved = [r for r in ok_results if r["hexanal_vina"] and wt_score and r["hexanal_vina"] < wt_score - 0.3]
    print(f"Designs better than WT by >0.3 kcal/mol: {len(improved)}/{len(ok_results)}")

    if improved:
        best = improved[0]
        print(f"\nBest design: {best['id']}")
        print(f"  Vina score: {best['hexanal_vina']:.2f} (WT: {wt_score:.2f}, improvement: {wt_score - best['hexanal_vina']:.2f} kcal/mol)")
        print(f"  pLDDT: {best['plddt']:.1f}")
        print(f"  Mutations: {best.get('pocket_mutation_str', '')}")
        print(f"  # mutations: {best.get('n_mut', 0)}")

    # Top 5 recommendations
    print(f"\n{'='*70}")
    print("TOP 5 CANDIDATES FOR EXPERIMENTAL VALIDATION")
    print(f"{'='*70}")
    for i, r in enumerate(ok_results[:5]):
        delta = (r["hexanal_vina"] - wt_score) if wt_score else 0
        print(f"\n  #{i+1}: {r['id']}")
        print(f"      Vina: {r['hexanal_vina']:.2f} ({delta:+.2f} vs WT)")
        print(f"      pLDDT: {r['plddt']:.1f}")
        print(f"      Mutations: {r.get('pocket_mutation_str', '')}")
        print(f"      Sequence: {r['seq']}")

    # Save
    out_path = os.path.join(RESULT_DIR, "final_ranking.json")
    with open(out_path, 'w') as f:
        json.dump(ok_results, f, indent=2)
    print(f"\nSaved: {out_path}")

    # Save top 5 as FASTA
    fasta_path = os.path.join(RESULT_DIR, "top5_candidates.fasta")
    with open(fasta_path, 'w') as f:
        for r in ok_results[:5]:
            f.write(f">{r['id']} | {r.get('pocket_mutation_str','')} | Vina={r['hexanal_vina']}\n")
            f.write(f"{r['seq']}\n")
    print(f"Top 5 FASTA: {fasta_path}")


if __name__ == "__main__":
    main()
