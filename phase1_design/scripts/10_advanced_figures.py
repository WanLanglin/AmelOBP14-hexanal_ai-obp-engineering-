"""
Advanced publication figures:
Fig 7: Hexanal docking pose in WT vs lead design pocket (PyMOL)
Fig 8: Radar chart - selectivity fingerprint across VOCs
Fig 9: Per-residue pLDDT comparison (WT vs top 5)
Fig 10: Sequence alignment with mutations highlighted
Fig 11: ΔVina vs number of mutations (structure-activity relationship)
"""
import os, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import matplotlib.gridspec as gridspec

FIG_DIR = "/home/felix/biology_research/figures"
RESULT_DIR = "/home/felix/biology_research/phase1_design/results"
ESM_DIR = "/home/felix/biology_research/phase1_design/esm_output"

POCKET_RESIDUES = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]
WT_POCKET_AA = "L10 I50 L51 F54 I56 V71 M72 L75 V104 V107 S108 K111 T112 M113 V116".split()


def fig8_radar_selectivity():
    """Radar/spider chart comparing selectivity profiles."""
    with open(os.path.join(RESULT_DIR, "selectivity_matrix.json")) as f:
        data = json.load(f)

    vocs = ["hexanal", "heptanal", "pentanal", "nonanal", "eugenol", "geraniol",
            "ethanol", "acetone", "acetic_acid", "isoprene"]
    voc_labels = ["Hexanal\n(target)", "Heptanal", "Pentanal", "Nonanal",
                  "Eugenol", "Geraniol", "Ethanol", "Acetone", "Acetic\nacid", "Isoprene"]

    designs = ["wildtype", "T0.2_s177", "T0.3_s56", "T0.3_s16"]
    design_labels = ["Wildtype", "Design #1", "Design #2", "Design #3 (Lead)"]
    design_colors = ["#888888", "#3498DB", "#E74C3C", "#2ECC71"]

    # Normalize scores: more negative = stronger binding = larger radius
    # Use -Vina so bigger = better binding
    fig, ax = plt.subplots(figsize=(8, 8), subplot_kw=dict(polar=True))

    angles = np.linspace(0, 2 * np.pi, len(vocs), endpoint=False).tolist()
    angles += angles[:1]  # close the plot

    for design, label, color in zip(designs, design_labels, design_colors):
        scores = data.get(design, {})
        values = []
        for v in vocs:
            s = scores.get(v, 0)
            # Clamp to reasonable range and invert (more negative = bigger)
            values.append(max(-s, -2))  # -(-5) = 5, -(-1) = 1, -(+3) = -3→clamped to -2
        values += values[:1]

        lw = 3 if design == "T0.3_s16" else 1.5
        alpha = 1.0 if design == "T0.3_s16" else 0.7
        ax.plot(angles, values, 'o-', linewidth=lw, label=label, color=color, alpha=alpha)
        ax.fill(angles, values, alpha=0.08, color=color)

    ax.set_xticks(angles[:-1])
    ax.set_xticklabels(voc_labels, fontsize=9)
    ax.set_title("VOC Binding Fingerprint\n(Larger area = stronger binding)", fontsize=13, fontweight='bold', pad=20)
    ax.legend(loc='upper right', bbox_to_anchor=(1.3, 1.15), fontsize=10)
    ax.set_ylim(-2, 6)
    ax.set_yticks([0, 2, 4, 6])
    ax.set_yticklabels(["0", "2", "4", "6 kcal/mol"], fontsize=8)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig8_radar_selectivity.png")
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Fig 8 (Radar): {path}")
    plt.close()


def fig9_plddt_comparison():
    """Per-residue pLDDT comparison for WT and top designs."""
    designs = [
        ("wildtype", "Wildtype", "#888888"),
        ("T0.2_s177", "Design #1", "#3498DB"),
        ("T0.3_s16", "Design #3 (Lead)", "#2ECC71"),
    ]

    fig, ax = plt.subplots(figsize=(14, 4))

    for design_id, label, color in designs:
        pdb_path = os.path.join(ESM_DIR, f"{design_id}.pdb")
        if not os.path.exists(pdb_path):
            continue

        # Extract per-residue pLDDT (one per CA atom)
        plddts = []
        resids = []
        with open(pdb_path) as f:
            for line in f:
                if line.startswith("ATOM") and line[12:16].strip() == "CA":
                    try:
                        plddt = float(line[60:66])
                        if plddt < 1.0:
                            plddt *= 100
                        plddts.append(plddt)
                        resids.append(int(line[22:26]))
                    except ValueError:
                        pass

        lw = 2.5 if "Lead" in label else 1.2
        ax.plot(resids, plddts, '-', color=color, label=label, linewidth=lw, alpha=0.85)

    # Highlight pocket residues
    for r in POCKET_RESIDUES:
        ax.axvline(x=r, color='orange', alpha=0.15, linewidth=8)

    ax.axhline(y=70, color='red', linestyle='--', alpha=0.4, linewidth=1)
    ax.text(2, 71, "Confidence threshold (70)", fontsize=8, color='red', alpha=0.6)

    # Add pocket label
    ax.text(np.mean(POCKET_RESIDUES), 62, "Pocket residues", ha='center',
            fontsize=9, color='orange', alpha=0.7, fontweight='bold')

    ax.set_xlabel("Residue Number", fontsize=12)
    ax.set_ylabel("pLDDT Score", fontsize=12)
    ax.set_title("Per-Residue Structural Confidence (ESMFold pLDDT)", fontsize=13, fontweight='bold')
    ax.set_ylim(55, 100)
    ax.legend(fontsize=10, loc='lower right')
    ax.grid(True, alpha=0.15)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig9_plddt_perresidue.png")
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Fig 9 (pLDDT): {path}")
    plt.close()


def fig10_sequence_alignment():
    """Sequence alignment showing mutations across top designs."""
    with open(os.path.join(RESULT_DIR, "final_ranking_esmfold.json")) as f:
        data = json.load(f)

    wt = next(d for d in data if d["id"] == "wildtype")
    wt_seq = wt["seq"]

    designs = [
        ("wildtype", "Wildtype"),
        ("T0.2_s177", "Design #1 (ΔV=-1.02)"),
        ("T0.3_s56", "Design #2 (ΔV=-1.01)"),
        ("T0.3_s16", "Design #3 Lead (ΔV=-0.99)"),
        ("T0.2_s136", "Design #4 (ΔV=-0.98)"),
        ("T0.3_s45", "Design #5 (ΔV=-0.87)"),
    ]

    seqs = {}
    for d in data:
        seqs[d["id"]] = d["seq"]

    # Get pocket residue indices (0-based)
    # Map PDB resseq to sequence index
    pocket_indices = set()
    from collections import OrderedDict
    pdb_path = "/home/felix/biology_research/phase0_validation/structures/3S0D_receptor.pdb"
    seen = set()
    idx = 0
    resseq_to_idx = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == "A":
                resseq = int(line[22:26])
                if resseq not in seen:
                    seen.add(resseq)
                    resseq_to_idx[resseq] = idx
                    idx += 1

    for r in POCKET_RESIDUES:
        if r in resseq_to_idx:
            pocket_indices.add(resseq_to_idx[r])

    # Create figure
    fig, ax = plt.subplots(figsize=(18, 4))
    ax.axis('off')

    n_designs = len(designs)
    seq_len = len(wt_seq)

    # Only show pocket region ± 2 residues for clarity
    pocket_list = sorted(pocket_indices)
    show_ranges = []
    for pi in pocket_list:
        show_ranges.extend(range(max(0, pi-1), min(seq_len, pi+2)))
    show_indices = sorted(set(show_ranges))

    # Group into continuous segments
    segments = []
    current_seg = [show_indices[0]]
    for i in range(1, len(show_indices)):
        if show_indices[i] == show_indices[i-1] + 1:
            current_seg.append(show_indices[i])
        else:
            segments.append(current_seg)
            current_seg = [show_indices[i]]
    segments.append(current_seg)

    # Draw alignment
    x_offset = 0.08
    y_start = 0.92
    y_step = 0.13
    char_w = 0.012

    # Color scheme
    mut_colors = {
        'charge_removal': '#22AA22',  # green
        'volume_increase': '#3366CC',  # blue
        'shape_change': '#FF8800',    # orange
    }

    for row, (did, dlabel) in enumerate(designs):
        y = y_start - row * y_step
        seq = seqs.get(did, "")
        if not seq:
            continue

        # Label
        ax.text(x_offset - 0.01, y, dlabel, ha='right', va='center',
                fontsize=9, fontfamily='monospace', fontweight='bold' if 'Lead' in dlabel else 'normal')

        # Draw sequence segments
        x = x_offset
        for seg_idx, seg in enumerate(segments):
            if seg_idx > 0:
                ax.text(x, y, " ··· ", ha='left', va='center', fontsize=7, color='grey')
                x += char_w * 4

            for idx in seg:
                if idx >= len(seq):
                    continue
                aa = seq[idx]
                wt_aa_at = wt_seq[idx] if idx < len(wt_seq) else ""

                if idx in pocket_indices and did != "wildtype" and aa != wt_aa_at:
                    # Mutation!
                    resseq = next((rs for rs, si in resseq_to_idx.items() if si == idx), None)
                    if resseq == 111:
                        bg_color = '#22AA22'
                    elif resseq in (104, 107, 71):
                        bg_color = '#3366CC'
                    elif resseq in (113, 72):
                        bg_color = '#FF8800'
                    else:
                        bg_color = '#AAAAAA'

                    box = FancyBboxPatch((x-char_w*0.4, y-0.04), char_w*0.85, 0.08,
                                         boxstyle="round,pad=0.01", facecolor=bg_color, alpha=0.3)
                    ax.add_patch(box)
                    ax.text(x, y, aa, ha='left', va='center', fontsize=10,
                            fontfamily='monospace', fontweight='bold', color=bg_color)
                elif idx in pocket_indices:
                    ax.text(x, y, aa, ha='left', va='center', fontsize=10,
                            fontfamily='monospace', color='#555555')
                else:
                    ax.text(x, y, aa, ha='left', va='center', fontsize=8,
                            fontfamily='monospace', color='#BBBBBB')
                x += char_w

    # Position labels on top
    x = x_offset
    y_top = y_start + y_step * 0.7
    for seg_idx, seg in enumerate(segments):
        if seg_idx > 0:
            x += char_w * 4
        for idx in seg:
            resseq = next((rs for rs, si in resseq_to_idx.items() if si == idx), None)
            if idx in pocket_indices and resseq:
                ax.text(x, y_top, str(resseq), ha='left', va='center', fontsize=7,
                        fontfamily='monospace', rotation=60, color='orange', fontweight='bold')
            x += char_w

    # Legend
    ax.text(0.85, 0.95, "Mutation types:", transform=ax.transAxes, fontsize=9, fontweight='bold')
    ax.text(0.85, 0.85, "■ Charge removal (K→V/I)", transform=ax.transAxes, fontsize=8, color='#22AA22')
    ax.text(0.85, 0.75, "■ Volume increase (V→I/M)", transform=ax.transAxes, fontsize=8, color='#3366CC')
    ax.text(0.85, 0.65, "■ Shape change (M→L)", transform=ax.transAxes, fontsize=8, color='#FF8800')

    ax.set_title("Pocket Sequence Alignment: Wildtype vs Designed Variants", fontsize=13, fontweight='bold')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1.1)

    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig10_sequence_alignment.png")
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Fig 10 (Alignment): {path}")
    plt.close()


def fig11_sar():
    """Structure-Activity Relationship: ΔVina vs number of mutations."""
    with open(os.path.join(RESULT_DIR, "final_ranking_esmfold.json")) as f:
        data = json.load(f)

    wt_score = next(d["hexanal_vina"] for d in data if d["id"] == "wildtype")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    # Panel A: ΔVina vs n_mutations
    ax = axes[0]
    designs = [d for d in data if d["id"] != "wildtype" and d["hexanal_vina"] is not None]

    n_muts = [d["n_mut"] for d in designs]
    deltas = [d["hexanal_vina"] - wt_score for d in designs]
    plddts = [d["plddt"] for d in designs]

    scatter = ax.scatter(n_muts, deltas, c=plddts, cmap='RdYlGn', s=80,
                          edgecolors='black', linewidth=0.5, vmin=80, vmax=92)
    ax.axhline(y=0, color='black', linewidth=1)
    ax.axhline(y=-0.3, color='green', linewidth=0.8, linestyle='--', alpha=0.4)

    # Annotate top 3
    top3 = sorted(designs, key=lambda x: x["hexanal_vina"])[:3]
    for d in top3:
        dv = d["hexanal_vina"] - wt_score
        ax.annotate(d["id"].replace("T0.", "T."), (d["n_mut"], dv),
                    xytext=(5, -15), textcoords='offset points', fontsize=8,
                    arrowprops=dict(arrowstyle='->', color='grey', lw=0.5))

    cbar = plt.colorbar(scatter, ax=ax, shrink=0.8)
    cbar.set_label("pLDDT", fontsize=10)

    ax.set_xlabel("Number of Mutations", fontsize=12)
    ax.set_ylabel("ΔVina Score (kcal/mol)", fontsize=12)
    ax.set_title("A) Binding Improvement vs Mutation Count", fontsize=12, fontweight='bold')
    ax.grid(True, alpha=0.15)

    # Panel B: ΔVina vs MPNN score
    ax = axes[1]
    mpnn_scores = [d["mpnn_score"] for d in designs]

    scatter2 = ax.scatter(mpnn_scores, deltas, c=plddts, cmap='RdYlGn', s=80,
                           edgecolors='black', linewidth=0.5, vmin=80, vmax=92)
    ax.axhline(y=0, color='black', linewidth=1)

    # Correlation
    from scipy import stats
    r, p = stats.pearsonr(mpnn_scores, deltas)
    ax.text(0.05, 0.95, f"Pearson r = {r:.2f}\np = {p:.3f}",
            transform=ax.transAxes, fontsize=10, va='top',
            bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    cbar2 = plt.colorbar(scatter2, ax=ax, shrink=0.8)
    cbar2.set_label("pLDDT", fontsize=10)

    ax.set_xlabel("ProteinMPNN Score", fontsize=12)
    ax.set_ylabel("ΔVina Score (kcal/mol)", fontsize=12)
    ax.set_title("B) Binding vs ProteinMPNN Fitness", fontsize=12, fontweight='bold')
    ax.grid(True, alpha=0.15)

    plt.suptitle("Structure-Activity Relationships", fontsize=14, fontweight='bold')
    plt.tight_layout()
    path = os.path.join(FIG_DIR, "fig11_SAR.png")
    plt.savefig(path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(path.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Fig 11 (SAR): {path}")
    plt.close()


def main():
    print("=" * 60)
    print("Generating advanced figures")
    print("=" * 60)
    fig8_radar_selectivity()
    fig9_plddt_comparison()
    fig10_sequence_alignment()
    fig11_sar()
    print("\nDone!")


if __name__ == "__main__":
    main()
