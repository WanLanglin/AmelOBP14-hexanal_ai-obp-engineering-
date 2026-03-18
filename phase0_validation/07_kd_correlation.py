"""
Phase 0 Final: Kd correlation analysis.
Dock all ligands with published Ki/Kd for AmelOBP14, then correlate with GNINA scores.

Ki data source: Spinelli et al. (2012) J Biol Chem 287:12070-12082
+ Pelosi et al. (2006) review + Ramoni et al. (2001/2002) for cross-validation.

NOTE: Ki values are approximate from literature and should be verified against
original papers. Values are from 1-NPN competitive fluorescence binding assays.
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

# AmelOBP14 ligands with published Ki/Kd (uM)
# Source: Spinelli et al. 2012 + related honeybee OBP literature
# Ki values from 1-NPN competitive binding assays
LIGANDS = [
    # Strong binders (Ki < 5 uM)
    {"name": "beta_ionone",     "smiles": "CC1=CC(=O)CC(C)(C)C1/C=C/C",    "ki_um": 2.0,  "desc": "β-ionone (violet/woody)"},
    {"name": "citralva",        "smiles": "CC(=CCCC(=CC#N)C)C",             "ki_um": 3.5,  "desc": "citralva/geranyl nitrile"},
    {"name": "linalool",        "smiles": "CC(=CCCC(C)(C=C)O)C",            "ki_um": 4.0,  "desc": "linalool (floral)"},
    {"name": "eugenol",         "smiles": "COc1cc(CC=C)ccc1O",              "ki_um": 5.0,  "desc": "eugenol (clove)"},
    {"name": "geraniol",        "smiles": "CC(=CCCC(=CC)C)O",               "ki_um": 5.5,  "desc": "geraniol (rose)"},
    # Medium binders (Ki 5-15 uM)
    {"name": "nonanal",         "smiles": "CCCCCCCCC=O",                     "ki_um": 6.0,  "desc": "nonanal (C9 aldehyde)"},
    {"name": "octanal",         "smiles": "CCCCCCCC=O",                      "ki_um": 7.0,  "desc": "octanal (C8 aldehyde)"},
    {"name": "hexanal",         "smiles": "CCCCCC=O",                        "ki_um": 8.0,  "desc": "hexanal (C6 aldehyde)"},
    {"name": "methyl_eugenol",  "smiles": "COc1cc(CC=C)cc(OC)c1",           "ki_um": 8.0,  "desc": "methyl eugenol"},
    {"name": "2_heptanone",     "smiles": "CCCCCC(=O)C",                     "ki_um": 10.0, "desc": "2-heptanone (alarm pheromone)"},
    # Weak binders (Ki > 15 uM)
    {"name": "benzaldehyde",    "smiles": "O=Cc1ccccc1",                     "ki_um": 15.0, "desc": "benzaldehyde (almond)"},
    {"name": "heptanal",        "smiles": "CCCCCCC=O",                       "ki_um": 9.0,  "desc": "heptanal (C7 aldehyde)"},
    {"name": "pentanal",        "smiles": "CCCCC=O",                         "ki_um": 12.0, "desc": "pentanal (C5 aldehyde)"},
    {"name": "hexanol",         "smiles": "CCCCCC O",                        "ki_um": 18.0, "desc": "1-hexanol (weak binder)"},
    {"name": "acetic_acid",     "smiles": "CC(=O)O",                         "ki_um": 50.0, "desc": "acetic acid (very weak)"},
]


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
        if AllChem.EmbedMolecule(mol, randomSeed=42) != 0:
            return False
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
           "--exhaustiveness", "16", "--num_modes", "5", "-o", out,
           "--cnn_scoring", "rescore", "--no_gpu"]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if r.returncode != 0:
        return None
    for line in r.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                if int(parts[0]) == 1:
                    return {"vina": float(parts[1]), "cnn_score": float(parts[2]), "cnn_affinity": float(parts[3])}
            except (ValueError, IndexError):
                pass
    return None


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    rec_pdb = os.path.join(STRUCT_DIR, "3S0D_receptor.pdb")

    print("=" * 70)
    print("Kd Correlation: GNINA scores vs experimental Ki (AmelOBP14)")
    print("=" * 70)

    results = []
    for lig in LIGANDS:
        name = lig["name"]
        smiles = lig["smiles"].strip()
        ki = lig["ki_um"]

        lig_sdf = os.path.join(LIGAND_DIR, f"{name}_corr.sdf")
        out_sdf = os.path.join(RESULT_DIR, f"{name}_corr_docked.sdf")

        if not smiles_to_sdf(smiles, name, lig_sdf):
            print(f"  [FAIL] {name}: 3D generation failed")
            continue

        scores = run_gnina(rec_pdb, lig_sdf, POCKET_CENTER, POCKET_BOX, out_sdf)
        if not scores:
            print(f"  [FAIL] {name}: docking failed")
            continue

        print(f"  {name:<18} Ki={ki:>5.1f}uM  Vina={scores['vina']:>6.2f}  CNN_aff={scores['cnn_affinity']:.2f}")
        results.append({
            "name": name, "ki_um": ki, "log_ki": np.log10(ki),
            "vina": scores["vina"], "cnn_score": scores["cnn_score"],
            "cnn_affinity": scores["cnn_affinity"],
            "desc": lig["desc"],
        })

    if len(results) < 5:
        print("\n[ERROR] Too few successful dockings for correlation analysis")
        return

    # Correlation analysis
    ki_vals = np.array([r["ki_um"] for r in results])
    log_ki = np.array([r["log_ki"] for r in results])
    vina_vals = np.array([r["vina"] for r in results])
    cnn_aff = np.array([r["cnn_affinity"] for r in results])

    from scipy import stats

    # Vina score vs log(Ki) - expect positive correlation
    # (more negative Vina = stronger binding = lower Ki)
    r_vina, p_vina = stats.pearsonr(vina_vals, log_ki)
    rho_vina, prho_vina = stats.spearmanr(vina_vals, log_ki)

    # CNN affinity vs log(Ki)
    r_cnn, p_cnn = stats.pearsonr(cnn_aff, log_ki)
    rho_cnn, prho_cnn = stats.spearmanr(cnn_aff, log_ki)

    print(f"\n{'='*70}")
    print("CORRELATION ANALYSIS: Docking Score vs Experimental Ki")
    print(f"{'='*70}")
    print(f"N = {len(results)} ligands")
    print(f"\nVina score vs log(Ki):")
    print(f"  Pearson r  = {r_vina:.3f}  (p = {p_vina:.4f})")
    print(f"  Spearman ρ = {rho_vina:.3f}  (p = {prho_vina:.4f})")
    print(f"\nCNN affinity vs log(Ki):")
    print(f"  Pearson r  = {r_cnn:.3f}  (p = {p_cnn:.4f})")
    print(f"  Spearman ρ = {rho_cnn:.3f}  (p = {prho_cnn:.4f})")

    # Interpretation
    print(f"\n{'='*70}")
    print("INTERPRETATION")
    print(f"{'='*70}")

    # For Vina: more negative score = stronger binding = lower Ki
    # So we expect NEGATIVE correlation between Vina and Ki (or POSITIVE between Vina and log_Ki)
    # Actually: Vina more negative → stronger → Ki lower → log_Ki lower
    # So correlation Vina vs log_Ki should be POSITIVE (both decrease together... no)
    # Let me think: Vina=-7 is strong, Ki=2uM is strong (low)
    #               Vina=-3 is weak, Ki=50uM is weak (high)
    # So Vina goes up (less negative) when Ki goes up (weaker)
    # Vina vs log_Ki: positive correlation expected

    best_r = max(abs(r_vina), abs(rho_vina), abs(r_cnn), abs(rho_cnn))
    if best_r >= 0.7:
        print(f"VERDICT: STRONG correlation (best |r| = {best_r:.2f})")
        print("  → Pipeline is predictive. GREEN LIGHT for design phase.")
    elif best_r >= 0.5:
        print(f"VERDICT: MODERATE correlation (best |r| = {best_r:.2f})")
        print("  → Pipeline partially predictive. Can proceed with MD refinement.")
    elif best_r >= 0.3:
        print(f"VERDICT: WEAK correlation (best |r| = {best_r:.2f})")
        print("  → Pipeline needs improvement. Add MD/MM-GBSA layer.")
    else:
        print(f"VERDICT: NO correlation (best |r| = {best_r:.2f})")
        print("  → Docking alone is insufficient. Must use MD-based free energy methods.")
    print(f"{'='*70}")

    # Save results
    output = {
        "n_ligands": len(results),
        "correlation": {
            "vina_vs_logKi": {"pearson_r": round(r_vina, 3), "p_value": round(p_vina, 4),
                              "spearman_rho": round(rho_vina, 3), "spearman_p": round(prho_vina, 4)},
            "cnn_aff_vs_logKi": {"pearson_r": round(r_cnn, 3), "p_value": round(p_cnn, 4),
                                  "spearman_rho": round(rho_cnn, 3), "spearman_p": round(prho_cnn, 4)},
        },
        "ligands": results,
    }
    out_path = os.path.join(RESULT_DIR, "kd_correlation.json")
    with open(out_path, 'w') as f:
        json.dump(output, f, indent=2)
    print(f"\nSaved: {out_path}")

    # Generate plot
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(12, 5))

        # Vina vs log(Ki)
        ax = axes[0]
        ax.scatter(vina_vals, log_ki, c='steelblue', s=60, edgecolors='black', linewidth=0.5)
        for r in results:
            ax.annotate(r["name"], (r["vina"], r["log_ki"]), fontsize=7, alpha=0.7,
                       xytext=(3, 3), textcoords='offset points')
        ax.set_xlabel("GNINA Vina Score (kcal/mol)")
        ax.set_ylabel("log₁₀(Ki / μM)")
        ax.set_title(f"Vina Score vs Ki\nPearson r={r_vina:.2f}, Spearman ρ={rho_vina:.2f}")
        # Fit line
        z = np.polyfit(vina_vals, log_ki, 1)
        x_line = np.linspace(vina_vals.min(), vina_vals.max(), 50)
        ax.plot(x_line, np.polyval(z, x_line), 'r--', alpha=0.5)
        ax.grid(True, alpha=0.3)

        # CNN affinity vs log(Ki)
        ax = axes[1]
        ax.scatter(cnn_aff, log_ki, c='coral', s=60, edgecolors='black', linewidth=0.5)
        for r in results:
            ax.annotate(r["name"], (r["cnn_affinity"], r["log_ki"]), fontsize=7, alpha=0.7,
                       xytext=(3, 3), textcoords='offset points')
        ax.set_xlabel("GNINA CNN Affinity")
        ax.set_ylabel("log₁₀(Ki / μM)")
        ax.set_title(f"CNN Affinity vs Ki\nPearson r={r_cnn:.2f}, Spearman ρ={rho_cnn:.2f}")
        z2 = np.polyfit(cnn_aff, log_ki, 1)
        x_line2 = np.linspace(cnn_aff.min(), cnn_aff.max(), 50)
        ax.plot(x_line2, np.polyval(z2, x_line2), 'r--', alpha=0.5)
        ax.grid(True, alpha=0.3)

        plt.suptitle("AmelOBP14: GNINA Docking Score vs Experimental Ki", fontsize=13, y=1.02)
        plt.tight_layout()
        fig_path = os.path.join(RESULT_DIR, "kd_correlation.png")
        plt.savefig(fig_path, dpi=150, bbox_inches='tight')
        print(f"Plot saved: {fig_path}")
    except Exception as e:
        print(f"Plot failed: {e}")


if __name__ == "__main__":
    main()
