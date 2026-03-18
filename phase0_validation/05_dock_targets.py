"""
Phase 0.5: Dock cadaverine & putrescine into AmelOBP14.
Uses apo structure (3S0D with ligand removed) + GNINA.
Also docks known binders (eugenol, citralva) as positive controls
and a non-binder as negative control.
"""
import os, json, subprocess
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")
GNINA = os.path.join(WORK_DIR, "gnina")

# AmelOBP14 binding pocket center (from 3S0D citralva position)
POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

# Target and control molecules as SMILES
MOLECULES = {
    # Targets
    "cadaverine":    {"smiles": "NCCCCCN",         "desc": "食品腐败标志物 (5C diamine)"},
    "putrescine":    {"smiles": "NCCCCN",          "desc": "食品腐败标志物 (4C diamine)"},
    # Positive controls (known AmelOBP14 binders)
    "eugenol":       {"smiles": "COc1cc(CC=C)ccc1O", "desc": "已知结合物 (丁香酚)"},
    "citralva":      {"smiles": "CC(=CCCC(=CC#N)C)C", "desc": "已知结合物 (柑橘香)"},
    "1-NPN":         {"smiles": "c1ccc2c(c1)ccc1ccccc1N2",  "desc": "荧光探针 (已知结合物)"},
    # Negative control (should not bind well)
    "glucose":       {"smiles": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "desc": "负对照 (亲水大分子)"},
}


def smiles_to_sdf(smiles, name, out_path):
    """Convert SMILES to 3D SDF using RDKit."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        print(f"  [ERROR] Invalid SMILES: {smiles}")
        return False

    mol = Chem.AddHs(mol)
    status = AllChem.EmbedMolecule(mol, randomSeed=42)
    if status != 0:
        # Try with different params
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        status = AllChem.EmbedMolecule(mol, params)
    if status != 0:
        print(f"  [ERROR] Cannot generate 3D coords for {name}")
        return False

    AllChem.MMFFOptimizeMolecule(mol)
    mol.SetProp("_Name", name)

    writer = Chem.SDWriter(out_path)
    writer.write(mol)
    writer.close()
    return True


def run_gnina_dock(receptor_pdb, ligand_sdf, center, box, out_sdf):
    """Run GNINA docking."""
    cmd = [
        GNINA,
        "-r", receptor_pdb,
        "-l", ligand_sdf,
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(box[0]),
        "--size_y", str(box[1]),
        "--size_z", str(box[2]),
        "--exhaustiveness", "16",
        "--num_modes", "9",
        "-o", out_sdf,
        "--cnn_scoring", "rescore",
        "--no_gpu",
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)

    if result.returncode != 0:
        print(f"  [ERROR] GNINA: {result.stderr[:200]}")
        return None

    # Parse all poses
    poses = []
    for line in result.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                mode = int(parts[0])
                vina = float(parts[1])
                cnn = float(parts[2])
                aff = float(parts[3])
                poses.append({"mode": mode, "vina": vina, "cnn_score": cnn, "cnn_affinity": aff})
            except (ValueError, IndexError):
                pass

    return poses


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    # Use 3S0D receptor (AmelOBP14, ligand already removed by extract)
    rec_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")
    if not os.path.exists(rec_pdb):
        # Extract protein from 3S0D
        pdb_path = os.path.join(STRUCT_DIR, "3S0D.pdb")
        with open(pdb_path) as f, open(rec_pdb, 'w') as out:
            for line in f:
                if line.startswith("ATOM") and line[21] == "A":
                    out.write(line)
            out.write("END\n")

    print("=" * 70)
    print("Phase 0.5: Docking Targets into AmelOBP14")
    print(f"Receptor: 3S0D chain A (AmelOBP14)")
    print(f"Pocket: center={POCKET_CENTER}, box={POCKET_BOX}")
    print("=" * 70)

    results = []

    for name, info in MOLECULES.items():
        print(f"\n{'─'*70}")
        print(f" {name} | {info['desc']}")
        print(f" SMILES: {info['smiles']}")
        print(f"{'─'*70}")

        # Generate 3D
        lig_sdf = os.path.join(LIGAND_DIR, f"{name}.sdf")
        print("  Generating 3D structure...")
        if not smiles_to_sdf(info["smiles"], name, lig_sdf):
            results.append({"name": name, "status": "GEN_FAIL"})
            continue

        # Dock
        out_sdf = os.path.join(RESULT_DIR, f"{name}_docked.sdf")
        print("  Docking with GNINA...")
        poses = run_gnina_dock(rec_pdb, lig_sdf, POCKET_CENTER, POCKET_BOX, out_sdf)

        if not poses:
            print("  [FAIL] No poses returned")
            results.append({"name": name, "desc": info["desc"], "status": "DOCK_FAIL"})
            continue

        best = poses[0]
        print(f"  Best pose: Vina={best['vina']:.2f} | CNN={best['cnn_score']:.3f} | Affinity={best['cnn_affinity']:.2f}")

        # Show top 3 poses
        for p in poses[:3]:
            print(f"    Mode {p['mode']}: Vina={p['vina']:.2f} CNN={p['cnn_score']:.3f} Aff={p['cnn_affinity']:.2f}")

        results.append({
            "name": name,
            "desc": info["desc"],
            "smiles": info["smiles"],
            "best_vina": best["vina"],
            "best_cnn_score": best["cnn_score"],
            "best_cnn_affinity": best["cnn_affinity"],
            "n_poses": len(poses),
            "all_poses": poses,
            "status": "OK",
        })

    # ═══════ Summary ═══════
    print(f"\n{'='*70}")
    print("DOCKING SUMMARY: Molecules → AmelOBP14")
    print(f"{'='*70}")
    print(f"{'Molecule':<15} | {'Vina':>6} | {'CNN':>6} | {'Aff':>5} | {'Type':<10} | Description")
    print(f"{'-'*15}-+-{'-'*6}-+-{'-'*6}-+-{'-'*5}-+-{'-'*10}-+-{'-'*25}")

    ok_results = [r for r in results if r["status"] == "OK"]

    # Separate by type
    targets = []
    pos_controls = []
    neg_controls = []

    for r in ok_results:
        line = (f"{r['name']:<15} | {r['best_vina']:>6.2f} | "
                f"{r['best_cnn_score']:>6.3f} | {r['best_cnn_affinity']:>5.2f}")

        if r["name"] in ("cadaverine", "putrescine"):
            targets.append(r)
            print(f"{line} | {'TARGET':<10} | {r['desc']}")
        elif r["name"] in ("glucose",):
            neg_controls.append(r)
            print(f"{line} | {'NEG CTRL':<10} | {r['desc']}")
        else:
            pos_controls.append(r)
            print(f"{line} | {'POS CTRL':<10} | {r['desc']}")

    # Analysis
    print(f"\n{'='*70}")
    print("ANALYSIS")
    print(f"{'='*70}")

    if targets and pos_controls and neg_controls:
        avg_target_vina = np.mean([t["best_vina"] for t in targets])
        avg_pos_vina = np.mean([t["best_vina"] for t in pos_controls])
        avg_neg_vina = np.mean([t["best_vina"] for t in neg_controls])

        avg_target_cnn = np.mean([t["best_cnn_score"] for t in targets])
        avg_pos_cnn = np.mean([t["best_cnn_score"] for t in pos_controls])
        avg_neg_cnn = np.mean([t["best_cnn_score"] for t in neg_controls])

        print(f"Avg Vina score:  targets={avg_target_vina:.2f}  pos_ctrl={avg_pos_vina:.2f}  neg_ctrl={avg_neg_vina:.2f}")
        print(f"Avg CNN score:   targets={avg_target_cnn:.3f}  pos_ctrl={avg_pos_cnn:.3f}  neg_ctrl={avg_neg_cnn:.3f}")

        print(f"\nInterpretation:")
        if avg_target_vina < avg_neg_vina:
            print(f"  Vina: targets bind better than negative control ✓")
        else:
            print(f"  Vina: targets not distinguishable from negative control ✗")

        if avg_target_vina > avg_pos_vina + 2:
            print(f"  Vina: targets bind much weaker than known binders (gap={avg_target_vina-avg_pos_vina:.1f} kcal/mol)")
        elif avg_target_vina > avg_pos_vina:
            print(f"  Vina: targets bind weaker than known binders, but comparable")
        else:
            print(f"  Vina: targets bind similarly or better than known binders ✓")

    print(f"\n{'='*70}")

    with open(os.path.join(RESULT_DIR, "target_docking_results.json"), 'w') as f:
        json.dump(results, f, indent=2, default=str)
    print(f"Saved: results/target_docking_results.json")


if __name__ == "__main__":
    main()
