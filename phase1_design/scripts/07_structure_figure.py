"""
Generate publication-quality protein structure figures using PyMOL.
Figure A: Wildtype AmelOBP14 with pocket highlighted
Figure B: Designed mutant with mutations colored
Figure C: Overlay showing pocket changes
"""
import os
import pymol
from pymol import cmd

FIG_DIR = "/home/felix/biology_research/figures"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
ESM_DIR = "/home/felix/biology_research/phase1_design/esm_output"

POCKET_RESIDUES = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]
CORE_MUTATIONS = {104: "M", 111: "V", 107: "I", 113: "L", 71: "I"}  # Most frequent


def setup_pymol():
    """Initialize PyMOL for offscreen rendering."""
    pymol.finish_launching(['pymol', '-cq'])  # quiet, no GUI
    cmd.set('ray_opaque_background', 0)
    cmd.set('ray_shadow', 0)
    cmd.set('antialias', 2)
    cmd.set('orthoscopic', 1)
    cmd.set('depth_cue', 0)
    cmd.set('ray_trace_fog', 0)
    cmd.bg_color('white')


def fig_structure_wildtype():
    """Figure: Wildtype AmelOBP14 with pocket residues highlighted."""
    cmd.reinitialize()
    cmd.bg_color('white')

    pdb_path = os.path.join(STRUCT_DIR, "3S0D.pdb")
    cmd.load(pdb_path, "wt")
    cmd.remove("resn HOH or resn CTV")
    cmd.remove("not chain A")

    # Overall protein - cartoon
    cmd.show("cartoon", "wt")
    cmd.color("palecyan", "wt")
    cmd.set("cartoon_transparency", 0.3, "wt")

    # Pocket residues - sticks
    pocket_sel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("pocket", f"wt and ({pocket_sel})")
    cmd.show("sticks", "pocket")
    cmd.color("orange", "pocket")

    # K111 - highlight the charged residue in red
    cmd.select("k111", "wt and resi 111")
    cmd.color("red", "k111")

    # Label K111
    cmd.set("label_color", "red", "k111")
    cmd.set("label_size", 18)
    cmd.label("k111 and name CA", '"K111"')

    # Surface around pocket
    cmd.select("pocket_surface", f"wt and ({pocket_sel}) and not name H*")
    cmd.show("surface", "pocket_surface")
    cmd.set("surface_color", "wheat", "pocket_surface")
    cmd.set("transparency", 0.6, "pocket_surface")

    # Orient
    cmd.orient("pocket")
    cmd.zoom("pocket", 8)
    cmd.turn("y", 20)
    cmd.turn("x", -10)

    # Ray trace
    cmd.set("ray_trace_mode", 1)
    out_path = os.path.join(FIG_DIR, "fig5a_wt_structure.png")
    cmd.ray(2400, 2000)
    cmd.png(out_path, dpi=300)
    print(f"  Fig 5A: {out_path}")


def fig_structure_mutant():
    """Figure: Designed mutant T0.3_s16 structure from ESMFold."""
    cmd.reinitialize()
    cmd.bg_color('white')

    pdb_path = os.path.join(ESM_DIR, "T0.3_s16.pdb")
    cmd.load(pdb_path, "mut")

    # Overall protein
    cmd.show("cartoon", "mut")
    cmd.color("palegreen", "mut")
    cmd.set("cartoon_transparency", 0.3, "mut")

    # Pocket residues - sticks
    pocket_sel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("pocket", f"mut and ({pocket_sel})")
    cmd.show("sticks", "pocket")
    cmd.color("marine", "pocket")

    # Mutated positions - highlight in different colors
    mutation_colors = {
        10: "yellow",    # L10I
        50: "yellow",    # I50V
        71: "cyan",      # V71I
        104: "magenta",  # V104M
        107: "cyan",     # V107I
        111: "green",    # K111V (key mutation!)
        113: "cyan",     # M113L
        116: "yellow",   # V116I
    }

    for resi, color in mutation_colors.items():
        cmd.select(f"mut_{resi}", f"mut and resi {resi}")
        cmd.color(color, f"mut_{resi}")

    # Label key mutations
    cmd.set("label_color", "black")
    cmd.set("label_size", 16)
    cmd.set("label_font_id", 7)
    cmd.label("mut and resi 104 and name CA", '"V104M"')
    cmd.label("mut and resi 111 and name CA", '"K111V"')
    cmd.label("mut and resi 107 and name CA", '"V107I"')
    cmd.label("mut and resi 71 and name CA", '"V71I"')

    # Surface
    cmd.show("surface", "pocket")
    cmd.set("transparency", 0.5, "pocket")

    cmd.orient("pocket")
    cmd.zoom("pocket", 8)
    cmd.turn("y", 20)
    cmd.turn("x", -10)

    cmd.set("ray_trace_mode", 1)
    out_path = os.path.join(FIG_DIR, "fig5b_mutant_structure.png")
    cmd.ray(2400, 2000)
    cmd.png(out_path, dpi=300)
    print(f"  Fig 5B: {out_path}")


def fig_overlay():
    """Figure: Overlay of WT and mutant structures."""
    cmd.reinitialize()
    cmd.bg_color('white')

    wt_path = os.path.join(STRUCT_DIR, "3S0D.pdb")
    mut_path = os.path.join(ESM_DIR, "T0.3_s16.pdb")

    cmd.load(wt_path, "wt")
    cmd.load(mut_path, "mut")

    cmd.remove("wt and (resn HOH or resn CTV)")
    cmd.remove("wt and not chain A")

    # Align
    cmd.align("mut", "wt")

    # WT = grey cartoon
    cmd.show("cartoon", "wt")
    cmd.color("grey70", "wt")
    cmd.set("cartoon_transparency", 0.5, "wt")

    # Mutant = green cartoon
    cmd.show("cartoon", "mut")
    cmd.color("palegreen", "mut")
    cmd.set("cartoon_transparency", 0.5, "mut")

    # Show pocket sticks for both
    pocket_sel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)

    cmd.select("wt_pocket", f"wt and ({pocket_sel})")
    cmd.show("sticks", "wt_pocket")
    cmd.color("salmon", "wt_pocket")

    cmd.select("mut_pocket", f"mut and ({pocket_sel})")
    cmd.show("sticks", "mut_pocket")
    cmd.color("marine", "mut_pocket")

    cmd.orient("wt_pocket")
    cmd.zoom("wt_pocket", 8)
    cmd.turn("y", 20)

    cmd.set("ray_trace_mode", 1)
    out_path = os.path.join(FIG_DIR, "fig5c_overlay.png")
    cmd.ray(2400, 2000)
    cmd.png(out_path, dpi=300)
    print(f"  Fig 5C: {out_path}")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    print("Generating structure figures with PyMOL...")
    setup_pymol()
    fig_structure_wildtype()
    fig_structure_mutant()
    fig_overlay()
    cmd.quit()
    print("Done!")


if __name__ == "__main__":
    main()
