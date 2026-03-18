"""
Phase 0.5b: Dock aldehyde targets (hexanal, nonanal, heptanal) into AmelOBP14.
Compare with known binders and negative controls.
"""
import os, json, subprocess
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")
GNINA = os.path.join(WORK_DIR, "gnina")

POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

MOLECULES = {
    # Primary targets (aldehydes - lipid oxidation / cancer breath markers)
    "hexanal":       {"smiles": "CCCCCC=O",           "desc": "主靶点 - 肺癌/肉类氧化标志物 (C6)"},
    "nonanal":       {"smiles": "CCCCCCCCC=O",        "desc": "副靶点 - 肺癌标志物 (C9)"},
    "heptanal":      {"smiles": "CCCCCCC=O",          "desc": "副靶点 - 肺癌标志物 (C7)"},
    "octanal":       {"smiles": "CCCCCCCC=O",         "desc": "参考 - 脂质氧化 (C8)"},
    "pentanal":      {"smiles": "CCCCC=O",            "desc": "参考 - 短链醛 (C5)"},
    # Positive controls (known AmelOBP14 binders with Kd data)
    "eugenol":       {"smiles": "COc1cc(CC=C)ccc1O",  "desc": "已知结合物 Kd~5uM"},
    "citralva":      {"smiles": "CC(=CCCC(=CC#N)C)C", "desc": "已知结合物 (共晶结构)"},
    "geraniol":      {"smiles": "CC(=CCCC(=CC)C)O",   "desc": "已知结合物 (萜烯醇)"},
    # Negative controls
    "glucose":       {"smiles": "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "desc": "负对照 - 亲水"},
    "acetic_acid":   {"smiles": "CC(=O)O",            "desc": "负对照 - 太小/亲水"},
}


def smiles_to_sdf(smiles, name, out_path):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return False
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) != 0:
        AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.MMFFOptimizeMolecule(mol)
    mol.SetProp("_Name", name)
    w = Chem.SDWriter(out_path)
    w.write(mol)
    w.close()
    return True


def run_gnina(rec, lig, center, box, out):
    cmd = [GNINA, "-r", rec, "-l", lig,
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", str(box[0]), "--size_y", str(box[1]), "--size_z", str(box[2]),
           "--exhaustiveness", "16", "--num_modes", "9", "-o", out,
           "--cnn_scoring", "rescore", "--no_gpu"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        return None
    poses = []
    for line in r.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                poses.append({"mode": int(parts[0]), "vina": float(parts[1]),
                              "cnn_score": float(parts[2]), "cnn_affinity": float(parts[3])})
            except (ValueError, IndexError):
                pass
    return poses


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    rec_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")
    if not os.path.exists(rec_pdb):
        pdb_path = os.path.join(STRUCT_DIR, "3S0D.pdb")
        with open(pdb_path) as f, open(rec_pdb, 'w') as out:
            for line in f:
                if line.startswith("ATOM") and line[21] == "A":
                    out.write(line)
            out.write("END\n")

    print("=" * 70)
    print("Aldehyde Targets → AmelOBP14 (GNINA Docking)")
    print("=" * 70)

    results = []
    for name, info in MOLECULES.items():
        print(f"\n  {name:<15} {info['desc']}")
        lig_sdf = os.path.join(LIGAND_DIR, f"{name}.sdf")
        if not smiles_to_sdf(info["smiles"], name, lig_sdf):
            print(f"    [FAIL] 3D generation")
            continue

        out_sdf = os.path.join(RESULT_DIR, f"{name}_ald_docked.sdf")
        poses = run_gnina(rec_pdb, lig_sdf, POCKET_CENTER, POCKET_BOX, out_sdf)
        if not poses:
            print(f"    [FAIL] docking")
            continue

        b = poses[0]
        print(f"    Vina={b['vina']:.2f}  CNN={b['cnn_score']:.3f}  Aff={b['cnn_affinity']:.2f}")
        results.append({"name": name, "desc": info["desc"], "smiles": info["smiles"],
                        "vina": b["vina"], "cnn_score": b["cnn_score"],
                        "cnn_affinity": b["cnn_affinity"], "all_poses": poses})

    # Summary
    print(f"\n{'='*70}")
    print(f"{'Molecule':<15} | {'Vina':>6} | {'CNN':>6} | {'Aff':>5} | Type")
    print(f"{'-'*15}-+-{'-'*6}-+-{'-'*6}-+-{'-'*5}-+-{'-'*15}")

    targets = ["hexanal", "nonanal", "heptanal", "octanal", "pentanal"]
    pos = ["eugenol", "citralva", "geraniol"]
    neg = ["glucose", "acetic_acid"]

    for r in sorted(results, key=lambda x: x["vina"]):
        n = r["name"]
        t = "TARGET" if n in targets else ("POS CTRL" if n in pos else "NEG CTRL")
        print(f"{n:<15} | {r['vina']:>6.2f} | {r['cnn_score']:>6.3f} | {r['cnn_affinity']:>5.2f} | {t}")

    # Stats
    t_vina = [r["vina"] for r in results if r["name"] in targets]
    p_vina = [r["vina"] for r in results if r["name"] in pos]
    n_vina = [r["vina"] for r in results if r["name"] in neg]

    if t_vina and p_vina and n_vina:
        print(f"\nAvg Vina: targets={np.mean(t_vina):.2f}  pos_ctrl={np.mean(p_vina):.2f}  neg_ctrl={np.mean(n_vina):.2f}")
        if np.mean(t_vina) <= np.mean(p_vina) + 1.0:
            print("→ 靶点醛类与已知结合物得分接近 ✓ 项目可行")
        elif np.mean(t_vina) < np.mean(n_vina):
            print("→ 靶点弱于已知结合物但强于负对照 ~ 有优化空间")
        else:
            print("→ 靶点与负对照无区别 ✗ 需要重新考虑")

    print(f"{'='*70}")
    with open(os.path.join(RESULT_DIR, "aldehyde_docking_results.json"), 'w') as f:
        json.dump(results, f, indent=2, default=str)


if __name__ == "__main__":
    main()
