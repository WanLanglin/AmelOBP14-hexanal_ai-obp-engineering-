"""
Step 1: Identify AmelOBP14 binding pocket residues from crystal structure.
Uses 3S0D (with citralva) to find residues within 5Å of the ligand.
"""
import os
import numpy as np

STRUCT_DIR = "/home/felix/biology_research/phase0_validation/structures"
OUT_DIR = "/home/felix/biology_research/phase1_design/pocket_analysis"


def parse_pdb(path, record_types=("ATOM", "HETATM")):
    """Parse PDB file, return list of dicts."""
    atoms = []
    with open(path) as f:
        for line in f:
            if any(line.startswith(rt) for rt in record_types):
                atoms.append({
                    "record": line[:6].strip(),
                    "serial": int(line[6:11]),
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21],
                    "resseq": int(line[22:26]),
                    "x": float(line[30:38]),
                    "y": float(line[38:46]),
                    "z": float(line[46:54]),
                    "element": line[76:78].strip() if len(line) > 76 else "",
                    "line": line,
                })
    return atoms


def find_pocket_residues(pdb_path, het_code, chain="A", cutoff=5.0):
    """Find protein residues within cutoff of ligand atoms."""
    atoms = parse_pdb(pdb_path)

    # Get ligand atoms
    lig_atoms = [a for a in atoms if a["record"] == "HETATM" and a["resname"] == het_code and a["chain"] == chain]
    if not lig_atoms:
        # Try any chain
        lig_atoms = [a for a in atoms if a["record"] == "HETATM" and a["resname"] == het_code]

    if not lig_atoms:
        print(f"  [ERROR] No ligand {het_code} found")
        return []

    lig_coords = np.array([[a["x"], a["y"], a["z"]] for a in lig_atoms])
    print(f"  Ligand {het_code}: {len(lig_atoms)} atoms")

    # Get protein atoms
    prot_atoms = [a for a in atoms if a["record"] == "ATOM" and a["chain"] == chain]
    print(f"  Protein chain {chain}: {len(prot_atoms)} atoms")

    # Find residues within cutoff
    pocket_residues = set()
    pocket_details = {}

    for pa in prot_atoms:
        pa_coord = np.array([pa["x"], pa["y"], pa["z"]])
        min_dist = np.min(np.linalg.norm(lig_coords - pa_coord, axis=1))

        if min_dist <= cutoff:
            reskey = (pa["chain"], pa["resseq"], pa["resname"])
            pocket_residues.add(reskey)
            if reskey not in pocket_details or min_dist < pocket_details[reskey]["min_dist"]:
                pocket_details[reskey] = {
                    "chain": pa["chain"],
                    "resseq": pa["resseq"],
                    "resname": pa["resname"],
                    "min_dist": round(min_dist, 2),
                    "closest_atom": pa["name"],
                }

    return sorted(pocket_details.values(), key=lambda x: x["min_dist"])


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    pdb_path = os.path.join(STRUCT_DIR, "3S0D.pdb")

    print("=" * 60)
    print("AmelOBP14 Binding Pocket Analysis (PDB: 3S0D)")
    print("=" * 60)

    # Find pocket residues at 5Å cutoff
    pocket = find_pocket_residues(pdb_path, "CTV", chain="A", cutoff=5.0)

    print(f"\n  Pocket residues within 5.0Å of citralva ({len(pocket)} residues):")
    print(f"  {'Res':>6} {'Name':<5} {'Dist':>5} {'Closest Atom':<12}")
    print(f"  {'-'*6} {'-'*5} {'-'*5} {'-'*12}")

    pocket_resseqs = []
    for r in pocket:
        print(f"  {r['resseq']:>6} {r['resname']:<5} {r['min_dist']:>5.2f} {r['closest_atom']:<12}")
        pocket_resseqs.append(r["resseq"])

    # Also check 3S0E (eugenol) for comparison
    print(f"\n{'='*60}")
    print("Cross-validation with 3S0E (eugenol)")
    print(f"{'='*60}")

    pdb_path_e = os.path.join(STRUCT_DIR, "3S0E.pdb")
    pocket_e = find_pocket_residues(pdb_path_e, "EOL", chain="A", cutoff=5.0)
    pocket_e_resseqs = [r["resseq"] for r in pocket_e]

    overlap = set(pocket_resseqs) & set(pocket_e_resseqs)
    only_ctv = set(pocket_resseqs) - set(pocket_e_resseqs)
    only_eol = set(pocket_e_resseqs) - set(pocket_resseqs)

    print(f"\n  Shared pocket residues: {sorted(overlap)}")
    print(f"  Only in citralva pocket: {sorted(only_ctv)}")
    print(f"  Only in eugenol pocket: {sorted(only_eol)}")

    # Core pocket = shared residues (most important for design)
    core_pocket = sorted(overlap)
    all_pocket = sorted(set(pocket_resseqs) | set(pocket_e_resseqs))

    print(f"\n{'='*60}")
    print(f"POCKET SUMMARY")
    print(f"{'='*60}")
    print(f"  Core pocket (shared): {core_pocket}")
    print(f"  Extended pocket (union): {all_pocket}")
    print(f"  Core pocket size: {len(core_pocket)} residues")
    print(f"  Extended pocket size: {len(all_pocket)} residues")

    # Classify residues by property
    hydrophobic = {"ALA", "VAL", "LEU", "ILE", "PHE", "TRP", "MET", "PRO"}
    polar = {"SER", "THR", "ASN", "GLN", "TYR", "CYS"}
    charged = {"ASP", "GLU", "LYS", "ARG", "HIS"}

    print(f"\n  Pocket composition:")
    pocket_res_details = {r["resseq"]: r["resname"] for r in pocket}
    pocket_res_details.update({r["resseq"]: r["resname"] for r in pocket_e})

    h_count = sum(1 for rs in all_pocket if pocket_res_details.get(rs, "") in hydrophobic)
    p_count = sum(1 for rs in all_pocket if pocket_res_details.get(rs, "") in polar)
    c_count = sum(1 for rs in all_pocket if pocket_res_details.get(rs, "") in charged)

    print(f"    Hydrophobic: {h_count}/{len(all_pocket)}")
    print(f"    Polar: {p_count}/{len(all_pocket)}")
    print(f"    Charged: {c_count}/{len(all_pocket)}")

    # Save pocket info for ProteinMPNN
    import json
    pocket_info = {
        "protein": "AmelOBP14",
        "pdb": "3S0D",
        "chain": "A",
        "core_pocket_residues": core_pocket,
        "extended_pocket_residues": all_pocket,
        "residue_details": {str(r["resseq"]): {"resname": r["resname"], "min_dist": r["min_dist"]}
                           for r in pocket + pocket_e},
        "design_strategy": "Redesign core pocket residues to enhance hexanal binding",
    }

    out_path = os.path.join(OUT_DIR, "pocket_residues.json")
    with open(out_path, 'w') as f:
        json.dump(pocket_info, f, indent=2)
    print(f"\n  Saved: {out_path}")

    # Generate ProteinMPNN design positions string
    design_pos = " ".join(str(r) for r in core_pocket)
    print(f"\n  ProteinMPNN design positions (core): {design_pos}")
    print(f"  ProteinMPNN design positions (extended): {' '.join(str(r) for r in all_pocket)}")


if __name__ == "__main__":
    main()
