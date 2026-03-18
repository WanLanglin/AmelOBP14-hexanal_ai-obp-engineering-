"""
PyMOL figure: Hexanal docking pose inside WT and lead design pocket.
Shows the ligand (hexanal) sitting in the binding pocket.
"""
import os
import pymol
from pymol import cmd

FIG_DIR = "/home/felix/biology_research/figures/structures"
ESM_DIR = "/home/felix/biology_research/phase1_design/esm_output"
DOCK_DIR = "/home/felix/biology_research/phase1_design/gnina_screen"
STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"

POCKET_RESIDUES = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]


def setup():
    pymol.finish_launching(['pymol', '-cq'])
    cmd.set('ray_opaque_background', 0)
    cmd.set('ray_shadow', 0)
    cmd.set('antialias', 2)
    cmd.set('orthoscopic', 1)
    cmd.set('depth_cue', 0)
    cmd.set('ray_trace_fog', 0)
    cmd.set('ray_trace_mode', 1)
    cmd.set('stick_radius', 0.15)
    cmd.set('label_font_id', 7)
    cmd.set('label_size', 18)


def render_docking_pose(receptor_pdb, docked_sdf, name, title, out_path):
    """Render protein with docked hexanal."""
    cmd.reinitialize()
    cmd.bg_color('white')

    cmd.load(receptor_pdb, "protein")

    # Try to load docked ligand
    if os.path.exists(docked_sdf):
        cmd.load(docked_sdf, "hexanal", state=1)  # load only first state

    # Protein cartoon
    cmd.show("cartoon", "protein")
    cmd.color("0x9AB5C7", "protein")  # muted blue
    cmd.set("cartoon_transparency", 0.5)

    # Pocket residues
    psel = " or ".join(f"resi {r}" for r in POCKET_RESIDUES)
    cmd.select("pocket", f"protein and ({psel})")
    cmd.show("sticks", "pocket")
    cmd.color("0xBBAA88", "pocket")  # tan
    cmd.show("surface", "pocket")
    cmd.set("surface_color", "0xDDCCBB", "pocket")
    cmd.set("transparency", 0.6, "pocket")

    # Hexanal - bright color
    if cmd.count_atoms("hexanal") > 0:
        cmd.show("sticks", "hexanal")
        cmd.color("yellow", "hexanal")
        cmd.set("stick_radius", 0.25, "hexanal")
        cmd.show("spheres", "hexanal and name O*")
        cmd.color("red", "hexanal and name O*")
        cmd.set("sphere_scale", 0.3, "hexanal and name O*")

    # K111 or V111
    cmd.select("pos111", "protein and resi 111")
    if "K" in title or "WT" in title:
        cmd.color("red", "pos111")
    else:
        cmd.color("0x22AA22", "pos111")

    cmd.orient("pocket")
    cmd.zoom("pocket", 5)
    cmd.turn("y", 15)
    cmd.turn("x", -10)

    cmd.ray(2000, 1800)
    cmd.png(out_path, dpi=300)
    print(f"  {title}: {out_path}")


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    setup()

    # WT + hexanal docked
    render_docking_pose(
        os.path.join(ESM_DIR, "wildtype.pdb"),
        os.path.join(DOCK_DIR, "wildtype_hexanal.sdf"),
        "wt", "WT + Hexanal",
        os.path.join(FIG_DIR, "docking_WT_hexanal.png")
    )

    # Lead design + hexanal docked
    render_docking_pose(
        os.path.join(ESM_DIR, "T0.3_s16.pdb"),
        os.path.join(DOCK_DIR, "T0.3_s16_hexanal.sdf"),
        "lead", "Lead Design + Hexanal",
        os.path.join(FIG_DIR, "docking_lead_hexanal.png")
    )

    # Design #1 + hexanal
    render_docking_pose(
        os.path.join(ESM_DIR, "T0.2_s177.pdb"),
        os.path.join(DOCK_DIR, "T0.2_s177_hexanal.sdf"),
        "d1", "Design #1 + Hexanal",
        os.path.join(FIG_DIR, "docking_design1_hexanal.png")
    )

    cmd.quit()
    print("Done!")


if __name__ == "__main__":
    main()
