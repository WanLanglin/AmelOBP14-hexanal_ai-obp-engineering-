"""
Generate publication-quality structure figures for all top candidates.
Panel A: WT with pocket surface + K111 highlighted
Panel B-F: Top 5 designs with mutations colored by type
Panel G: WT vs best design overlay (zoomed on pocket)
"""
import os
import pymol
from pymol import cmd

FIG_DIR = "/home/felix/biology_research/figures/structures"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
ESM_DIR = "/home/felix/biology_research/phase1_design/esm_output"

POCKET_RESIDUES = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]

TOP5 = [
    {"id": "T0.2_s177", "mutations": {"50":"L","56":"V","71":"I","104":"M","107":"I","111":"V","113":"L"},
     "label": "Design #1", "dvina": "-1.02"},
    {"id": "T0.3_s56", "mutations": {"10":"I","71":"I","104":"M","107":"I","111":"V","113":"L","116":"I"},
     "label": "Design #2", "dvina": "-1.01"},
    {"id": "T0.3_s16", "mutations": {"10":"I","50":"V","71":"I","104":"M","107":"I","111":"V","113":"L","116":"I"},
     "label": "Design #3 (Lead)", "dvina": "-0.99"},
    {"id": "T0.2_s136", "mutations": {"10":"I","50":"L","56":"V","71":"F","104":"M","107":"I","111":"V","112":"S","113":"L","116":"I"},
     "label": "Design #4", "dvina": "-0.98"},
    {"id": "T0.3_s45", "mutations": {"10":"I","71":"I","104":"M","107":"I","111":"I","112":"S","113":"L","116":"I"},
     "label": "Design #5", "dvina": "-0.87"},
]

# Mutation type colors
MUT_COLORS = {
    "charge_removal": [0.2, 0.8, 0.2],     # green - K111V/I (key mutation)
    "volume_increase": [0.3, 0.5, 0.9],     # blue - V→I, V→M
    "shape_change": [0.9, 0.6, 0.1],        # orange - M→L, F→W
    "conservative": [0.7, 0.7, 0.7],        # grey - minor changes
}


def classify_mutation(pos, wt_aa, mut_aa):
    """Classify mutation by functional impact."""
    pos = int(pos)
    if pos == 111:  # K→V or K→I
        return "charge_removal"
    if wt_aa in "V" and mut_aa in "IM":
        return "volume_increase"
    if pos == 104:  # V→M
        return "volume_increase"
    if wt_aa in "M" and mut_aa in "LI":
        return "shape_change"
    return "conservative"


WT_POCKET_AA = {
    "10": "L", "50": "I", "51": "L", "54": "F", "56": "I",
    "71": "V", "72": "M", "75": "L", "104": "V", "107": "V",
    "108": "S", "111": "K", "112": "T", "113": "M", "116": "V"
}


def setup():
    pymol.finish_launching(['pymol', '-cq'])
    cmd.set('ray_opaque_background', 0)
    cmd.set('ray_shadow', 0)
    cmd.set('antialias', 2)
    cmd.set('orthoscopic', 1)
    cmd.set('depth_cue', 0)
    cmd.set('ray_trace_fog', 0)
    cmd.set('ray_trace_mode', 1)
    cmd.set('label_font_id', 7)
    cmd.set('label_size', 20)
    cmd.set('label_outline_color', 'white')
    cmd.set('label_color', 'black')
    cmd.set('stick_radius', 0.15)
    cmd.set('cartoon_oval_width', 0.25)
    cmd.set('cartoon_oval_length', 1.2)


def render_wt():
    """Render wildtype structure with pocket surface."""
    cmd.reinitialize()
    cmd.bg_color('white')

    pdb = os.path.join(STRUCT_DIR, "3S0D.pdb")
    cmd.load(pdb, "wt")
    cmd.remove("resn HOH or resn CTV or not chain A")

    # Cartoon
    cmd.show("cartoon", "wt")
    cmd.color("0x8FAABC", "wt")  # steel blue
    cmd.set("cartoon_transparency", 0.4)

    # Pocket sticks
    psel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("pocket", f"wt and ({psel})")
    cmd.show("sticks", "pocket")
    cmd.color("0xD4A574", "pocket")  # warm tan

    # K111 special - RED
    cmd.select("k111", "wt and resi 111")
    cmd.color("red", "k111")
    cmd.set("stick_radius", 0.2, "k111")
    cmd.label("k111 and name CA", '"K111 (+)"')
    cmd.set("label_color", "red", "k111")

    # Pocket surface
    cmd.select("psurf", f"wt and ({psel}) and not (name H*)")
    cmd.show("surface", "psurf")
    cmd.set("surface_color", "0xEEDDCC", "psurf")
    cmd.set("transparency", 0.55, "psurf")

    # Title
    cmd.set("label_size", 24)

    cmd.orient("pocket")
    cmd.zoom("pocket", 6)
    cmd.turn("y", 15)
    cmd.turn("x", -5)

    cmd.ray(2000, 1800)
    out = os.path.join(FIG_DIR, "panel_A_wildtype.png")
    cmd.png(out, dpi=300)
    print(f"  Panel A (WT): {out}")


def render_design(design, panel_letter):
    """Render a designed structure with mutations colored by type."""
    cmd.reinitialize()
    cmd.bg_color('white')

    pdb = os.path.join(ESM_DIR, f"{design['id']}.pdb")
    if not os.path.exists(pdb):
        print(f"  [SKIP] {design['id']}: no structure")
        return

    name = design['id'].replace('.', '')
    cmd.load(pdb, name)

    # Cartoon
    cmd.show("cartoon", name)
    cmd.color("0xB8C9B8", name)  # sage green
    cmd.set("cartoon_transparency", 0.4)

    # All pocket sticks
    psel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("pocket", f"{name} and ({psel})")
    cmd.show("sticks", "pocket")
    cmd.color("0xAAAAAA", "pocket")  # grey default

    # Color mutated residues by type
    for pos, mut_aa in design['mutations'].items():
        wt_aa = WT_POCKET_AA.get(pos, "?")
        mut_type = classify_mutation(pos, wt_aa, mut_aa)
        color = MUT_COLORS[mut_type]

        cmd.select(f"mut{pos}", f"{name} and resi {pos}")
        cmd.set_color(f"mc{pos}", color)
        cmd.color(f"mc{pos}", f"mut{pos}")
        cmd.set("stick_radius", 0.18, f"mut{pos}")

        # Label key mutations
        if pos in ("111", "104", "107"):
            cmd.label(f"mut{pos} and name CA", f'"{wt_aa}{pos}{mut_aa}"')

    # Pocket surface
    cmd.show("surface", "pocket")
    cmd.set("surface_color", "0xDDEEDD", "pocket")
    cmd.set("transparency", 0.55, "pocket")

    cmd.orient("pocket")
    cmd.zoom("pocket", 6)
    cmd.turn("y", 15)
    cmd.turn("x", -5)

    cmd.ray(2000, 1800)
    out = os.path.join(FIG_DIR, f"panel_{panel_letter}_{design['id']}.png")
    cmd.png(out, dpi=300)
    print(f"  Panel {panel_letter} ({design['label']}): {out}")


def render_overlay():
    """Overlay WT and lead design, zoomed on pocket."""
    cmd.reinitialize()
    cmd.bg_color('white')

    wt_pdb = os.path.join(STRUCT_DIR, "3S0D.pdb")
    mut_pdb = os.path.join(ESM_DIR, "T0.3_s16.pdb")

    cmd.load(wt_pdb, "wt")
    cmd.load(mut_pdb, "mut")

    cmd.remove("wt and (resn HOH or resn CTV or not chain A)")
    cmd.align("mut", "wt")

    # WT cartoon grey
    cmd.show("cartoon", "wt")
    cmd.color("0xBBBBBB", "wt")
    cmd.set("cartoon_transparency", 0.6, "wt")

    # Mutant cartoon green
    cmd.show("cartoon", "mut")
    cmd.color("0x88BB88", "mut")
    cmd.set("cartoon_transparency", 0.6, "mut")

    # WT pocket - salmon sticks
    psel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("wt_pocket", f"wt and ({psel})")
    cmd.show("sticks", "wt_pocket")
    cmd.color("salmon", "wt_pocket")
    cmd.set("stick_transparency", 0.3, "wt_pocket")

    # Mut pocket - blue sticks
    cmd.select("mut_pocket", f"mut and ({psel})")
    cmd.show("sticks", "mut_pocket")
    cmd.color("marine", "mut_pocket")

    # Highlight K111 in WT (red) and V111 in mutant (green)
    cmd.select("wt_111", "wt and resi 111")
    cmd.color("red", "wt_111")
    cmd.set("stick_radius", 0.2, "wt_111")
    cmd.set("stick_transparency", 0.0, "wt_111")

    cmd.select("mut_111", "mut and resi 111")
    cmd.color("0x22AA22", "mut_111")
    cmd.set("stick_radius", 0.2, "mut_111")

    cmd.label("wt_111 and name CA", '"K111 (WT)"')
    cmd.label("mut_111 and name CA", '"V111 (Design)"')
    cmd.set("label_color", "red", "wt_111")
    cmd.set("label_color", "0x22AA22", "mut_111")

    cmd.orient("wt_pocket")
    cmd.zoom("wt_pocket", 5)
    cmd.turn("y", 20)

    cmd.ray(2400, 2000)
    out = os.path.join(FIG_DIR, "panel_G_overlay.png")
    cmd.png(out, dpi=300)
    print(f"  Panel G (Overlay): {out}")


def make_composite():
    """Create a composite figure using matplotlib."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import matplotlib.image as mpimg

    panels = {
        'A': ('panel_A_wildtype.png', 'A) Wildtype AmelOBP14'),
        'B': (f'panel_B_{TOP5[0]["id"]}.png', f'B) {TOP5[0]["label"]} (ΔVina={TOP5[0]["dvina"]})'),
        'C': (f'panel_C_{TOP5[1]["id"]}.png', f'C) {TOP5[1]["label"]} (ΔVina={TOP5[1]["dvina"]})'),
        'D': (f'panel_D_{TOP5[2]["id"]}.png', f'D) {TOP5[2]["label"]} (ΔVina={TOP5[2]["dvina"]})'),
        'E': (f'panel_E_{TOP5[3]["id"]}.png', f'E) {TOP5[3]["label"]} (ΔVina={TOP5[3]["dvina"]})'),
        'F': (f'panel_F_{TOP5[4]["id"]}.png', f'F) {TOP5[4]["label"]} (ΔVina={TOP5[4]["dvina"]})'),
        'G': ('panel_G_overlay.png', 'G) WT vs Lead (K111→V111 overlay)'),
    }

    # Check which panels exist
    existing = {}
    for k, (fname, title) in panels.items():
        path = os.path.join(FIG_DIR, fname)
        if os.path.exists(path):
            existing[k] = (path, title)

    if len(existing) < 3:
        print("  Not enough panels for composite")
        return

    # Layout: 2 rows. Top: A,B,C,D. Bottom: E,F,G + legend
    fig = plt.figure(figsize=(20, 12))

    # Top row
    top_keys = [k for k in ['A', 'B', 'C', 'D'] if k in existing]
    bot_keys = [k for k in ['E', 'F', 'G'] if k in existing]

    n_top = len(top_keys)
    n_bot = len(bot_keys)

    for i, k in enumerate(top_keys):
        ax = fig.add_subplot(2, max(n_top, n_bot+1), i+1)
        img = mpimg.imread(existing[k][0])
        ax.imshow(img)
        ax.set_title(existing[k][1], fontsize=10, fontweight='bold')
        ax.axis('off')

    for i, k in enumerate(bot_keys):
        ax = fig.add_subplot(2, max(n_top, n_bot+1), max(n_top, n_bot+1) + i + 1)
        img = mpimg.imread(existing[k][0])
        ax.imshow(img)
        ax.set_title(existing[k][1], fontsize=10, fontweight='bold')
        ax.axis('off')

    # Legend panel
    ax_leg = fig.add_subplot(2, max(n_top, n_bot+1), max(n_top, n_bot+1) * 2)
    ax_leg.axis('off')
    legend_text = (
        "Mutation Color Code:\n\n"
        "■ Green: Charge removal\n"
        "   (K111→V/I, key mutation)\n\n"
        "■ Blue: Volume increase\n"
        "   (V→I, V→M)\n\n"
        "■ Orange: Shape change\n"
        "   (M→L, F→W)\n\n"
        "■ Grey: Unchanged pocket\n"
        "   residues\n\n"
        "─── Salmon: WT residues\n"
        "─── Marine: Design residues"
    )
    ax_leg.text(0.1, 0.95, legend_text, transform=ax_leg.transAxes,
                fontsize=10, va='top', fontfamily='monospace',
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    plt.suptitle("Structural Comparison: Wildtype vs Designed AmelOBP14 Variants",
                 fontsize=14, fontweight='bold', y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.96])

    out = os.path.join(FIG_DIR, "..", "fig6_structures_composite.png")
    plt.savefig(out, dpi=200, bbox_inches='tight', facecolor='white')
    plt.savefig(out.replace('.png', '.pdf'), bbox_inches='tight', facecolor='white')
    print(f"  Composite: {out}")
    plt.close()


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    print("=" * 60)
    print("Generating structure panels for all candidates")
    print("=" * 60)

    setup()

    # Panel A: Wildtype
    print("\nRendering wildtype...")
    render_wt()

    # Panels B-F: Top 5 designs
    letters = ['B', 'C', 'D', 'E', 'F']
    for i, design in enumerate(TOP5):
        print(f"\nRendering {design['label']}...")
        render_design(design, letters[i])

    # Panel G: Overlay
    print("\nRendering overlay...")
    render_overlay()

    cmd.quit()

    # Composite figure
    print("\nCreating composite figure...")
    make_composite()

    print("\nDone! All structure panels in figures/structures/")


if __name__ == "__main__":
    main()
