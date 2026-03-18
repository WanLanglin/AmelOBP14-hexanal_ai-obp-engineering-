"""
Generate publication-quality figures for the paper.
Figure 1: GNINA Vina score vs experimental Ki correlation (already exists, regenerate higher quality)
Figure 2: Selectivity heatmap (designs x VOCs)
Figure 3: Design ranking bar chart (ΔVina vs WT)
Figure 4: Mutation frequency analysis
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

RESULT_DIR = "/home/felix/biology_research/phase1_design/results"
P0_RESULT_DIR = "/home/felix/biology_research/phase0_validation/results"
FIG_DIR = "/home/felix/biology_research/figures"
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    'font.size': 11,
    'font.family': 'sans-serif',
    'axes.linewidth': 1.2,
    'xtick.major.width': 1.0,
    'ytick.major.width': 1.0,
})


def fig1_kd_correlation():
    """Figure 1: Docking score vs experimental Ki."""
    with open(os.path.join(P0_RESULT_DIR, "kd_correlation.json")) as f:
        data = json.load(f)

    ligands = data["ligands"]
    vina = [l["vina"] for l in ligands]
    log_ki = [l["log_ki"] for l in ligands]
    names = [l["name"] for l in ligands]

    fig, ax = plt.subplots(figsize=(7, 5.5))

    # Color by type
    colors = []
    for n in names:
        if n in ("hexanal", "nonanal", "heptanal", "octanal", "pentanal"):
            colors.append("#E74C3C")  # red for aldehydes
        elif n in ("eugenol", "citralva", "linalool", "geraniol", "beta_ionone", "methyl_eugenol"):
            colors.append("#3498DB")  # blue for known binders
        else:
            colors.append("#95A5A6")  # grey for others

    ax.scatter(vina, log_ki, c=colors, s=80, edgecolors='black', linewidth=0.8, zorder=5)

    for i, name in enumerate(names):
        display_name = name.replace("_", " ")
        offset = (4, 4)
        if name == "acetic_acid":
            offset = (-60, -15)
        elif name == "hexanal":
            offset = (5, -12)
        ax.annotate(display_name, (vina[i], log_ki[i]), fontsize=8,
                   xytext=offset, textcoords='offset points', alpha=0.8)

    # Fit line
    z = np.polyfit(vina, log_ki, 1)
    x_line = np.linspace(min(vina)-0.5, max(vina)+0.5, 100)
    ax.plot(x_line, np.polyval(z, x_line), 'k--', alpha=0.4, linewidth=1.5)

    r = data["correlation"]["vina_vs_logKi"]["pearson_r"]
    rho = data["correlation"]["vina_vs_logKi"]["spearman_rho"]
    ax.text(0.05, 0.95, f"Pearson r = {r:.2f}\nSpearman ρ = {rho:.2f}\nn = {len(ligands)}",
            transform=ax.transAxes, fontsize=11, va='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#E74C3C', markersize=10, label='Aldehyde targets'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#3498DB', markersize=10, label='Known binders'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='#95A5A6', markersize=10, label='Other'),
    ]
    ax.legend(handles=legend_elements, loc='lower right', fontsize=9)

    ax.set_xlabel("GNINA Vina Score (kcal/mol)", fontsize=12)
    ax.set_ylabel("log₁₀(Ki / μM)", fontsize=12)
    ax.set_title("Validation: GNINA Docking Score vs Experimental Ki\n(AmelOBP14, n=15 ligands)", fontsize=13)
    ax.grid(True, alpha=0.2)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig1_kd_correlation.png")
    plt.savefig(path, dpi=300, bbox_inches='tight')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"  Fig 1: {path}")
    plt.close()


def fig2_selectivity_heatmap():
    """Figure 2: Selectivity heatmap."""
    with open(os.path.join(RESULT_DIR, "selectivity_matrix.json")) as f:
        data = json.load(f)

    designs = ["wildtype", "T0.2_s177", "T0.3_s56", "T0.3_s16", "T0.2_s136", "T0.3_s45"]
    vocs = ["hexanal", "heptanal", "pentanal", "nonanal", "eugenol", "geraniol",
            "ethanol", "acetone", "acetic_acid", "isoprene"]
    voc_labels = ["Hexanal\n(target)", "Heptanal", "Pentanal", "Nonanal",
                  "Eugenol", "Geraniol", "Ethanol", "Acetone", "Acetic acid", "Isoprene"]
    design_labels = ["Wildtype", "Design #1\n(T0.2_s177)", "Design #2\n(T0.3_s56)",
                     "Design #3\n(T0.3_s16)", "Design #4\n(T0.2_s136)", "Design #5\n(T0.3_s45)"]

    # Build ΔVina matrix (vs wildtype)
    wt_scores = data.get("wildtype", {})
    matrix = []
    for d in designs:
        row = []
        for v in vocs:
            ds = data.get(d, {}).get(v)
            ws = wt_scores.get(v)
            if ds is not None and ws is not None:
                row.append(ds - ws)
            else:
                row.append(0)
        matrix.append(row)

    matrix = np.array(matrix)

    fig, ax = plt.subplots(figsize=(12, 5))

    # Diverging colormap: blue=improved, red=worsened
    vmax = max(abs(matrix.min()), abs(matrix.max()), 3)
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    im = ax.imshow(matrix, cmap='RdBu_r', norm=norm, aspect='auto')

    ax.set_xticks(range(len(vocs)))
    ax.set_xticklabels(voc_labels, fontsize=9, rotation=30, ha='right')
    ax.set_yticks(range(len(designs)))
    ax.set_yticklabels(design_labels, fontsize=10)

    # Add values
    for i in range(len(designs)):
        for j in range(len(vocs)):
            val = matrix[i, j]
            color = 'white' if abs(val) > vmax*0.6 else 'black'
            if i == 0:  # WT row
                ax.text(j, i, "ref", ha='center', va='center', fontsize=8, color='grey')
            else:
                ax.text(j, i, f"{val:+.1f}", ha='center', va='center', fontsize=8, color=color)

    cbar = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label("ΔVina vs Wildtype (kcal/mol)\n← Improved  |  Worsened →", fontsize=10)

    ax.set_title("Selectivity Profile: Designs vs Wildtype\n(Negative = stronger binding)", fontsize=13)

    # Add vertical line separating targets from interferents
    ax.axvline(x=5.5, color='black', linewidth=2, linestyle='-')
    ax.text(2.5, -0.8, "Target / Related VOCs", ha='center', fontsize=9, style='italic')
    ax.text(7.5, -0.8, "Interferents", ha='center', fontsize=9, style='italic')

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig2_selectivity_heatmap.png")
    plt.savefig(path, dpi=300, bbox_inches='tight')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"  Fig 2: {path}")
    plt.close()


def fig3_design_ranking():
    """Figure 3: Bar chart of all designs ranked by hexanal ΔVina."""
    with open(os.path.join(RESULT_DIR, "final_ranking_esmfold.json")) as f:
        data = json.load(f)

    wt_score = next(d["hexanal_vina"] for d in data if d["id"] == "wildtype")
    designs = [d for d in data if d["id"] != "wildtype" and d["hexanal_vina"] is not None]
    designs.sort(key=lambda x: x["hexanal_vina"])

    names = [d["id"].replace("T0.", "T.") for d in designs]
    deltas = [d["hexanal_vina"] - wt_score for d in designs]
    plddts = [d["plddt"] for d in designs]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 7), height_ratios=[3, 1],
                                     gridspec_kw={'hspace': 0.05})

    colors = ['#27AE60' if d < -0.3 else ('#F39C12' if d < 0 else '#E74C3C') for d in deltas]
    bars = ax1.bar(range(len(names)), deltas, color=colors, edgecolor='black', linewidth=0.5)

    ax1.axhline(y=0, color='black', linewidth=1)
    ax1.axhline(y=-0.3, color='green', linewidth=0.8, linestyle='--', alpha=0.5)
    ax1.set_ylabel("ΔVina vs Wildtype (kcal/mol)", fontsize=12)
    ax1.set_title(f"Design Ranking by Hexanal Binding Improvement\n(Wildtype Vina = {wt_score:.2f} kcal/mol)", fontsize=13)
    ax1.set_xticks([])
    ax1.text(len(names)-1, -0.35, "threshold", fontsize=8, color='green', alpha=0.7)

    improved = sum(1 for d in deltas if d < -0.3)
    ax1.text(0.02, 0.95, f"{improved}/{len(deltas)} designs improved\n(ΔVina < -0.3 kcal/mol)",
             transform=ax1.transAxes, fontsize=10, va='top',
             bbox=dict(boxstyle='round', facecolor='lightgreen', alpha=0.8))

    # pLDDT subplot
    ax2.bar(range(len(names)), plddts, color='#5DADE2', edgecolor='black', linewidth=0.3)
    ax2.axhline(y=80, color='red', linewidth=0.8, linestyle='--', alpha=0.5)
    ax2.set_ylabel("pLDDT", fontsize=11)
    ax2.set_xticks(range(len(names)))
    ax2.set_xticklabels(names, rotation=60, ha='right', fontsize=7)
    ax2.set_ylim(75, 95)
    ax2.set_xlabel("Design", fontsize=12)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig3_design_ranking.png")
    plt.savefig(path, dpi=300, bbox_inches='tight')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"  Fig 3: {path}")
    plt.close()


def fig4_mutation_frequency():
    """Figure 4: Mutation frequency at pocket positions in top designs."""
    with open(os.path.join(RESULT_DIR, "final_ranking_esmfold.json")) as f:
        data = json.load(f)

    # Top 19 improved designs
    wt_score = next(d["hexanal_vina"] for d in data if d["id"] == "wildtype")
    improved = [d for d in data if d["id"] != "wildtype"
                and d["hexanal_vina"] is not None
                and d["hexanal_vina"] < wt_score]

    # Parse mutations
    positions = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]
    pos_labels = [f"L{p}" if p == 10 else f"I{p}" if p in (50,56) else
                  f"L{p}" if p in (51,75) else f"F{p}" if p == 54 else
                  f"V{p}" if p in (71,104,107,116) else f"M{p}" if p in (72,113) else
                  f"S{p}" if p == 108 else f"K{p}" if p == 111 else f"T{p}"
                  for p in positions]

    from collections import Counter
    mutation_counts = {p: Counter() for p in positions}

    for d in improved:
        mut_str = d.get("pocket_mutation_str", "")
        if mut_str == "WT":
            continue
        for mut in mut_str.split("+"):
            mut = mut.strip()
            if len(mut) > 2:
                wt_aa = mut[0]
                try:
                    pos = int(mut[1:-1])
                    new_aa = mut[-1]
                    if pos in mutation_counts:
                        mutation_counts[pos][new_aa] += 1
                except ValueError:
                    pass

    fig, ax = plt.subplots(figsize=(12, 5))

    x = np.arange(len(positions))
    total_improved = len(improved)

    # Stack bars by mutation type
    bottom = np.zeros(len(positions))
    aa_colors = {
        'I': '#E74C3C', 'L': '#3498DB', 'V': '#2ECC71', 'M': '#9B59B6',
        'F': '#F39C12', 'W': '#E67E22', 'R': '#1ABC9C', 'S': '#34495E',
        'A': '#95A5A6',
    }

    all_aas = set()
    for p in positions:
        all_aas.update(mutation_counts[p].keys())

    for aa in sorted(all_aas):
        heights = []
        for p in positions:
            count = mutation_counts[p].get(aa, 0)
            heights.append(count / total_improved * 100)
        color = aa_colors.get(aa, '#BDC3C7')
        ax.bar(x, heights, bottom=bottom, label=f'→{aa}', color=color,
               edgecolor='black', linewidth=0.3, width=0.7)
        bottom += heights

    ax.set_xticks(x)
    ax.set_xticklabels(pos_labels, fontsize=10, rotation=45, ha='right')
    ax.set_ylabel("Mutation Frequency (%)", fontsize=12)
    ax.set_xlabel("Pocket Residue Position", fontsize=12)
    ax.set_title(f"Mutation Frequency at Pocket Positions\n(in {total_improved} improved designs)", fontsize=13)
    ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=9, title="Substitution")
    ax.set_ylim(0, 105)
    ax.axhline(y=80, color='red', linewidth=0.5, linestyle=':', alpha=0.5)
    ax.grid(axis='y', alpha=0.2)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig4_mutation_frequency.png")
    plt.savefig(path, dpi=300, bbox_inches='tight')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight')
    print(f"  Fig 4: {path}")
    plt.close()


def main():
    print("Generating publication figures...")
    fig1_kd_correlation()
    fig2_selectivity_heatmap()
    fig3_design_ranking()
    fig4_mutation_frequency()
    print(f"\nAll figures saved to {FIG_DIR}/")
    print("  fig1_kd_correlation.png/pdf  - Docking validation")
    print("  fig2_selectivity_heatmap.png/pdf - Selectivity profile")
    print("  fig3_design_ranking.png/pdf - Design ranking")
    print("  fig4_mutation_frequency.png/pdf - Mutation analysis")


if __name__ == "__main__":
    main()
