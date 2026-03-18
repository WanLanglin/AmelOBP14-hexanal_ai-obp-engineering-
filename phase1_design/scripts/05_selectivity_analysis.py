"""
Phase 1.5: Selectivity analysis of top 5 designs.
Dock multiple VOCs against each design to assess cross-reactivity.
Compare selectivity profile of designs vs wildtype.
"""
import os, json, subprocess, time
import numpy as np

WORK_DIR = "/home/felix/biology_research/phase1_design"
GNINA = "/home/felix/biology_research/phase0_validation/gnina"
LIGAND_DIR = "/home/felix/biology_research/phase0_validation/ligands"
ESM_DIR = os.path.join(WORK_DIR, "esm_output")
RESULT_DIR = os.path.join(WORK_DIR, "results")
SEL_DIR = os.path.join(RESULT_DIR, "selectivity")

POCKET_RESSEQS = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]
POCKET_BOX = [18.0, 18.0, 18.0]

# VOCs to test selectivity against
VOCS = {
    # Target
    "hexanal":      {"smiles": "CCCCCC=O",              "type": "target",    "desc": "主靶点 C6醛"},
    # Related aldehydes (should also bind well if design is aldehyde-specific)
    "nonanal":      {"smiles": "CCCCCCCCC=O",            "type": "related",   "desc": "C9醛 (肺癌标志物)"},
    "heptanal":     {"smiles": "CCCCCCC=O",              "type": "related",   "desc": "C7醛 (肺癌标志物)"},
    "pentanal":     {"smiles": "CCCCC=O",                "type": "related",   "desc": "C5醛"},
    # Known AmelOBP14 binders (positive controls)
    "eugenol":      {"smiles": "COc1cc(CC=C)ccc1O",      "type": "pos_ctrl",  "desc": "已知结合物"},
    "geraniol":     {"smiles": "CC(=CCCC(=CC)C)O",       "type": "pos_ctrl",  "desc": "已知结合物"},
    # Interferents (should NOT bind well)
    "ethanol":      {"smiles": "CCO",                     "type": "neg_ctrl",  "desc": "干扰物 (呼气常见)"},
    "acetone":      {"smiles": "CC(=O)C",                 "type": "neg_ctrl",  "desc": "干扰物 (呼气常见)"},
    "acetic_acid":  {"smiles": "CC(=O)O",                 "type": "neg_ctrl",  "desc": "干扰物"},
    "isoprene":     {"smiles": "C=CC(=C)C",               "type": "neg_ctrl",  "desc": "干扰物 (呼气最多)"},
}

# Top 5 designs + wildtype
DESIGNS = ["wildtype", "T0.2_s177", "T0.3_s56", "T0.3_s16", "T0.2_s136", "T0.3_s45"]


def smiles_to_sdf(smiles, name, out_dir):
    out_path = os.path.join(out_dir, f"{name}.sdf")
    if os.path.exists(out_path):
        return out_path
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    if AllChem.EmbedMolecule(mol, params) != 0:
        AllChem.EmbedMolecule(mol, randomSeed=42)
    AllChem.MMFFOptimizeMolecule(mol)
    w = Chem.SDWriter(out_path)
    w.write(mol)
    w.close()
    return out_path


def get_pocket_center(pdb_path):
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == "A":
                resseq = int(line[22:26])
                if resseq in POCKET_RESSEQS:
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.mean(coords, axis=0).tolist() if coords else [0, 0, 0]


def dock(receptor_pdb, ligand_sdf, center, out_sdf):
    cmd = [GNINA, "-r", receptor_pdb, "-l", ligand_sdf,
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", "18", "--size_y", "18", "--size_z", "18",
           "--exhaustiveness", "16", "--num_modes", "5",
           "-o", out_sdf, "--cnn_scoring", "rescore", "--no_gpu"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        return None
    for line in r.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                if int(parts[0]) == 1:
                    return float(parts[1])
            except:
                pass
    return None


def main():
    os.makedirs(SEL_DIR, exist_ok=True)

    print("=" * 75)
    print("Selectivity Analysis: Top 5 Designs vs 10 VOCs")
    print("=" * 75)

    # Prepare all ligand SDFs
    print("\nPreparing ligands...")
    lig_sdfs = {}
    for voc_name, voc_info in VOCS.items():
        sdf = smiles_to_sdf(voc_info["smiles"], voc_name, SEL_DIR)
        if sdf:
            lig_sdfs[voc_name] = sdf
        else:
            print(f"  [FAIL] {voc_name}")

    # Dock all combinations
    all_results = {}  # {design: {voc: score}}
    total = len(DESIGNS) * len(lig_sdfs)
    done = 0

    for design in DESIGNS:
        pdb_path = os.path.join(ESM_DIR, f"{design}.pdb")
        if not os.path.exists(pdb_path):
            print(f"\n[SKIP] {design}: no structure")
            continue

        center = get_pocket_center(pdb_path)
        all_results[design] = {}

        for voc_name, sdf_path in lig_sdfs.items():
            done += 1
            out_sdf = os.path.join(SEL_DIR, f"{design}_{voc_name}.sdf")
            score = dock(pdb_path, sdf_path, center, out_sdf)
            all_results[design][voc_name] = score
            status = f"{score:.2f}" if score else "FAIL"
            print(f"  [{done}/{total}] {design} + {voc_name}: {status}")

    # ═══════ Results Table ═══════
    voc_names = list(VOCS.keys())

    print(f"\n{'='*75}")
    print("SELECTIVITY MATRIX (Vina Score, kcal/mol)")
    print(f"{'='*75}")

    # Header
    header = f"{'Design':<14} |"
    for v in voc_names:
        header += f" {v[:7]:>7} |"
    print(header)
    print("-" * len(header))

    for design in DESIGNS:
        if design not in all_results:
            continue
        row = f"{design:<14} |"
        for v in voc_names:
            score = all_results[design].get(v)
            if score is not None:
                row += f" {score:>7.2f} |"
            else:
                row += f" {'N/A':>7} |"
        print(row)

    # ═══════ Selectivity Analysis ═══════
    print(f"\n{'='*75}")
    print("SELECTIVITY ANALYSIS")
    print(f"{'='*75}")

    wt_scores = all_results.get("wildtype", {})

    for design in DESIGNS:
        if design == "wildtype" or design not in all_results:
            continue

        scores = all_results[design]
        hexanal_score = scores.get("hexanal")
        wt_hexanal = wt_scores.get("hexanal")

        if hexanal_score is None:
            continue

        print(f"\n{design}:")
        print(f"  Hexanal: {hexanal_score:.2f} (WT: {wt_hexanal:.2f}, Δ={hexanal_score-wt_hexanal:+.2f})")

        # Compare with interferents
        interferents = ["ethanol", "acetone", "acetic_acid", "isoprene"]
        int_scores = [scores.get(v) for v in interferents if scores.get(v) is not None]
        if int_scores:
            avg_int = np.mean(int_scores)
            selectivity = hexanal_score - avg_int  # More negative = more selective for hexanal
            wt_int_scores = [wt_scores.get(v) for v in interferents if wt_scores.get(v) is not None]
            wt_selectivity = wt_hexanal - np.mean(wt_int_scores) if wt_int_scores else 0
            print(f"  Avg interferent: {avg_int:.2f}")
            print(f"  Selectivity (hexanal - interferent): {selectivity:.2f} (WT: {wt_selectivity:.2f})")
            if selectivity < wt_selectivity:
                print(f"  → MORE selective than WT by {wt_selectivity-selectivity:.2f} kcal/mol ✓")
            else:
                print(f"  → LESS selective than WT ✗")

    # ═══════ Improvement Summary ═══════
    print(f"\n{'='*75}")
    print("IMPROVEMENT OVER WILDTYPE (ΔVina per VOC)")
    print(f"{'='*75}")

    header2 = f"{'Design':<14} |"
    for v in voc_names:
        header2 += f" {v[:7]:>7} |"
    print(header2)
    print("-" * len(header2))

    for design in DESIGNS:
        if design == "wildtype" or design not in all_results:
            continue
        row = f"{design:<14} |"
        for v in voc_names:
            ds = all_results[design].get(v)
            ws = wt_scores.get(v)
            if ds is not None and ws is not None:
                delta = ds - ws
                marker = "*" if delta < -0.3 else ""
                row += f" {delta:>+6.2f}{marker}|"
            else:
                row += f" {'N/A':>7} |"
        print(row)

    # Save
    out_path = os.path.join(RESULT_DIR, "selectivity_matrix.json")
    with open(out_path, 'w') as f:
        json.dump(all_results, f, indent=2)
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
