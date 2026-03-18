"""
Generate a pipeline/workflow overview figure showing the entire computational approach.
This is the "graphical abstract" style figure for the paper.
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np
import os

FIG_DIR = "/home/felix/biology_research/figures"


def draw_pipeline():
    fig, ax = plt.subplots(figsize=(16, 9))
    ax.set_xlim(0, 16)
    ax.set_ylim(0, 9)
    ax.axis('off')

    # Title
    ax.text(8, 8.6, "Computational Pipeline for AI-Guided OBP Engineering",
            ha='center', va='center', fontsize=18, fontweight='bold')

    # Color scheme
    c_phase0 = '#3498DB'
    c_phase1 = '#E74C3C'
    c_select = '#2ECC71'
    c_output = '#9B59B6'
    c_data = '#F39C12'

    def draw_box(x, y, w, h, text, color, fontsize=10, subtext=None):
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.15",
                             facecolor=color, edgecolor='black', linewidth=1.5, alpha=0.85)
        ax.add_patch(box)
        if subtext:
            ax.text(x+w/2, y+h*0.62, text, ha='center', va='center',
                    fontsize=fontsize, fontweight='bold', color='white')
            ax.text(x+w/2, y+h*0.3, subtext, ha='center', va='center',
                    fontsize=fontsize-2, color='white', style='italic')
        else:
            ax.text(x+w/2, y+h/2, text, ha='center', va='center',
                    fontsize=fontsize, fontweight='bold', color='white')

    def draw_arrow(x1, y1, x2, y2, text=None):
        ax.annotate('', xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle='->', color='black', lw=2))
        if text:
            mx, my = (x1+x2)/2, (y1+y2)/2
            ax.text(mx, my+0.15, text, ha='center', va='bottom', fontsize=8,
                    color='grey', style='italic')

    def draw_result(x, y, text, color='black'):
        ax.text(x, y, text, ha='center', va='center', fontsize=9,
                color=color, bbox=dict(boxstyle='round,pad=0.3', facecolor='lightyellow',
                                        edgecolor='grey', alpha=0.9))

    # ═══════ Phase 0: Validation ═══════
    ax.text(0.3, 7.5, "Phase 0: Validation", fontsize=13, fontweight='bold',
            color=c_phase0)

    draw_box(0.3, 6.5, 2.5, 0.8, "PDB Structures", c_phase0,
             subtext="8 OBP co-crystals")
    draw_box(3.5, 6.5, 2.5, 0.8, "GNINA\nRedocking", c_phase0)
    draw_box(6.7, 6.5, 2.8, 0.8, "Ki Correlation\nAnalysis", c_phase0)

    draw_arrow(2.8, 6.9, 3.5, 6.9)
    draw_arrow(6.0, 6.9, 6.7, 6.9)

    draw_result(8.1, 5.9, "r = 0.91 ✓", c_phase0)
    draw_result(4.75, 5.9, "4/8 RMSD<3Å", c_phase0)

    # Target selection
    draw_box(10.5, 6.5, 2.5, 0.8, "Target Selection", c_data,
             subtext="Hexanal (C6 aldehyde)")
    draw_arrow(9.5, 6.9, 10.5, 6.9)

    draw_result(11.75, 5.9, "Vina = -3.33", c_data)

    # ═══════ Phase 1: Design ═══════
    ax.text(0.3, 5.0, "Phase 1: Design", fontsize=13, fontweight='bold',
            color=c_phase1)

    draw_box(0.3, 4.0, 2.5, 0.8, "Pocket Analysis", c_phase1,
             subtext="15 residues identified")
    draw_box(3.5, 4.0, 2.5, 0.8, "ProteinMPNN", c_phase1,
             subtext="500 → 139 unique seqs")
    draw_box(6.7, 4.0, 2.5, 0.8, "ESMFold", c_phase1,
             subtext="Structure prediction")
    draw_box(10.0, 4.0, 2.5, 0.8, "GNINA\nScreening", c_phase1,
             subtext="Hexanal docking")

    draw_arrow(2.8, 4.4, 3.5, 4.4)
    draw_arrow(6.0, 4.4, 6.7, 4.4)
    draw_arrow(9.2, 4.4, 10.0, 4.4)

    draw_result(4.75, 3.4, "avg 8.3 mutations", c_phase1)
    draw_result(7.95, 3.4, "pLDDT > 82 ✓", c_phase1)
    draw_result(11.25, 3.4, "19/30 improved ✓", c_phase1)

    # ═══════ Phase 1.5: Selectivity ═══════
    ax.text(0.3, 2.5, "Selectivity Analysis", fontsize=13, fontweight='bold',
            color=c_select)

    draw_box(0.3, 1.5, 3.0, 0.8, "Multi-VOC Docking", c_select,
             subtext="6 designs × 10 VOCs")
    draw_box(4.0, 1.5, 3.5, 0.8, "Selectivity Profiling", c_select,
             subtext="Target vs interferents")

    draw_arrow(3.3, 1.9, 4.0, 1.9)

    draw_result(5.75, 0.9, "5/5 more selective than WT ✓", c_select)

    # ═══════ Output ═══════
    draw_box(9.5, 1.5, 3.5, 0.8, "Top 5 Candidates", c_output,
             subtext="Ready for synthesis")

    draw_arrow(7.5, 1.9, 9.5, 1.9)
    draw_arrow(12.5, 4.4, 13.3, 4.4)

    # Best candidate highlight
    draw_box(13.2, 0.3, 2.5, 2.8, "", '#F8F9FA')
    ax.text(14.45, 2.75, "Lead Candidate", ha='center', fontsize=11,
            fontweight='bold', color=c_output)
    ax.text(14.45, 2.35, "T0.3_s16", ha='center', fontsize=10, color='black')
    ax.text(14.45, 1.95, "8 mutations", ha='center', fontsize=9, color='grey')
    ax.text(14.45, 1.55, "ΔVina = -0.89", ha='center', fontsize=10,
            fontweight='bold', color=c_phase1)
    ax.text(14.45, 1.15, "pLDDT = 89.3", ha='center', fontsize=9, color='grey')
    ax.text(14.45, 0.75, "Selectivity ↑1.28", ha='center', fontsize=9,
            color=c_select, fontweight='bold')

    # Connecting arrow from screening to output
    draw_arrow(11.25, 3.0, 11.25, 2.3)
    ax.annotate('', xy=(13.2, 1.9), xytext=(13.0, 1.9),
                arrowprops=dict(arrowstyle='->', color='black', lw=2))

    # Key mutations annotation
    ax.text(14.45, 0.4, "K111V + V104M\n+ V107I + M113L",
            ha='center', fontsize=8, color='grey', style='italic')

    plt.tight_layout()
    out_path = os.path.join(FIG_DIR, "fig0_pipeline_overview.png")
    plt.savefig(out_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.savefig(out_path.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Pipeline: {out_path}")
    plt.close()


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    print("Generating pipeline figure...")
    draw_pipeline()
    print("Done!")


if __name__ == "__main__":
    main()
