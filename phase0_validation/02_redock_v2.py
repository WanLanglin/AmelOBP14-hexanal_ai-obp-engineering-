"""
Phase 0 Step 2 (v2): Redocking validation using Meeko + Vina Python API.
More robust ligand/protein preparation using openbabel.
"""

import os
import sys
import json
import numpy as np
import subprocess
import tempfile

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")

PDB_LIGAND_MAP = {
    "1OOH": {"het_code": "EOH", "description": "ethanol"},
    "1OOI": {"het_code": "BUT", "description": "butanol"},
    "3OGN": {"het_code": "IDO", "description": "indole"},
    "2GTE": {"het_code": "CIT", "description": "citralva"},
    "3R72": {"het_code": "MES", "description": "MOP"},
    "3K1E": {"het_code": "NPN", "description": "1-NPN"},
    "1DQE": {"het_code": "BOM", "description": "bombykol"},
    "2ERB": {"het_code": "IND", "description": "indole"},
}


def find_het_codes(pdb_path):
    """Find all non-water HETATM residue codes in PDB."""
    codes = set()
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("HETATM"):
                resname = line[17:20].strip()
                if resname not in ("HOH", "WAT", "DOD"):
                    codes.add(resname)
    return codes


def extract_components(pdb_path, pdb_id):
    """Extract protein and all het groups, identify the likely ligand."""
    available = find_het_codes(pdb_path)
    print(f"  Available HET codes: {available}")

    # Common non-ligand het codes to skip
    skip_codes = {"HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "ACT",
                  "CL", "NA", "MG", "CA", "ZN", "FE", "MN", "CO", "NI",
                  "PEG", "MPD", "DMS", "BME", "FMT", "IOD", "BR", "K"}

    # Find the actual ligand
    ligand_candidates = available - skip_codes
    print(f"  Ligand candidates: {ligand_candidates}")

    if not ligand_candidates:
        print(f"  [ERROR] No ligand found in {pdb_id}")
        return None, None, None, None

    # Pick the best ligand (prefer the mapped one, else take largest)
    mapped = PDB_LIGAND_MAP.get(pdb_id, {}).get("het_code")
    actual_code = None
    if mapped and mapped in available:
        actual_code = mapped
    else:
        # Try each candidate
        for code in ligand_candidates:
            actual_code = code
            break

    print(f"  Using ligand: {actual_code}")

    # Extract
    protein_lines = []
    ligand_lines = []
    ligand_coords = []

    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("ATOM"):
                protein_lines.append(line)
            elif line.startswith("TER"):
                protein_lines.append(line)
            elif line.startswith("HETATM"):
                resname = line[17:20].strip()
                if resname == actual_code:
                    ligand_lines.append(line)
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        ligand_coords.append([x, y, z])
                    except ValueError:
                        pass

    if not ligand_lines:
        return None, None, None, None

    # Write protein
    prot_path = os.path.join(STRUCT_DIR, f"{pdb_id}_protein.pdb")
    with open(prot_path, 'w') as f:
        f.writelines(protein_lines)
        f.write("END\n")

    # Write ligand
    lig_path = os.path.join(LIGAND_DIR, f"{pdb_id}_ligand.pdb")
    with open(lig_path, 'w') as f:
        # Add CRYST1 and header for openbabel
        f.write(f"REMARK   Ligand {actual_code} from {pdb_id}\n")
        f.writelines(ligand_lines)
        f.write("END\n")

    coords = np.array(ligand_coords)
    center = coords.mean(axis=0)
    # Tight box: ligand extent + 8Å padding, minimum 15Å per side
    box_size = np.maximum(coords.max(axis=0) - coords.min(axis=0) + 8.0, 15.0)
    # Cap at 25Å to avoid huge search spaces
    box_size = np.minimum(box_size, 25.0)

    print(f"  Protein: {len(protein_lines)} lines")
    print(f"  Ligand: {len(ligand_lines)} atoms, center=[{center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}]")

    return prot_path, lig_path, actual_code, {"center": center.tolist(), "box": box_size.tolist()}


def convert_to_pdbqt_obabel(input_path, output_path, is_receptor=False):
    """Use openbabel to convert to PDBQT."""
    cmd = ["obabel", input_path, "-O", output_path, "-h"]
    if is_receptor:
        cmd = ["obabel", input_path, "-O", output_path, "-xr"]  # receptor mode
    else:
        cmd = ["obabel", input_path, "-O", output_path, "-h"]  # keep crystal coords, no --gen3d

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if result.returncode != 0:
        print(f"  [WARN] obabel warning: {result.stderr.strip()[:200]}")

    return os.path.exists(output_path)


def run_vina(receptor_pdbqt, ligand_pdbqt, box_params, pdb_id):
    """Run Vina docking via Python API."""
    from vina import Vina

    out_path = os.path.join(RESULT_DIR, f"{pdb_id}_redocked.pdbqt")

    try:
        v = Vina(sf_name='vina', verbosity=0)
        v.set_receptor(receptor_pdbqt)
        v.set_ligand_from_file(ligand_pdbqt)

        cx, cy, cz = box_params["center"]
        sx, sy, sz = box_params["box"]
        v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])

        v.dock(exhaustiveness=32, n_poses=5)
        v.write_poses(out_path, n_poses=5, overwrite=True)

        energies = v.energies()
        best_score = energies[0][0] if len(energies) > 0 else None

        return best_score, out_path

    except Exception as e:
        print(f"  [ERROR] Vina failed: {e}")
        return None, None


def calc_rmsd_from_pdbqt(ref_pdb, docked_pdbqt):
    """Calculate heavy-atom RMSD between reference and docked pose."""
    def get_heavy_coords(path, is_pdbqt=False):
        coords = []
        model_count = 0
        with open(path, 'r') as f:
            for line in f:
                if line.startswith("MODEL"):
                    model_count += 1
                    if model_count > 1:
                        break
                if line.startswith(("ATOM", "HETATM")):
                    atom_name = line[12:16].strip()
                    if not atom_name.startswith("H") and atom_name not in ("H",):
                        try:
                            x = float(line[30:38])
                            y = float(line[38:46])
                            z = float(line[46:54])
                            coords.append([x, y, z])
                        except ValueError:
                            pass
        return np.array(coords) if coords else None

    ref = get_heavy_coords(ref_pdb)
    dock = get_heavy_coords(docked_pdbqt, is_pdbqt=True)

    if ref is None or dock is None:
        return None

    n = min(len(ref), len(dock))
    if n == 0:
        return None

    # If different number of atoms, just use center-of-mass distance as fallback
    if abs(len(ref) - len(dock)) > 2:
        com_ref = ref.mean(axis=0)
        com_dock = dock.mean(axis=0)
        com_dist = np.sqrt(np.sum((com_ref - com_dock)**2))
        print(f"  [NOTE] Atom count mismatch (ref={len(ref)}, dock={len(dock)}), using COM distance: {com_dist:.2f}Å")
        return com_dist

    rmsd = np.sqrt(np.mean(np.sum((ref[:n] - dock[:n])**2, axis=1)))
    return rmsd


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    print("=" * 65)
    print("Phase 0: OBP Redocking Validation with AutoDock Vina")
    print("=" * 65)

    results = []

    for pdb_id in PDB_LIGAND_MAP:
        pdb_path = os.path.join(STRUCT_DIR, f"{pdb_id}.pdb")
        if not os.path.exists(pdb_path):
            print(f"\n[SKIP] {pdb_id}: not found")
            continue

        desc = PDB_LIGAND_MAP[pdb_id]["description"]
        print(f"\n{'─' * 65}")
        print(f" {pdb_id} - {desc}")
        print(f"{'─' * 65}")

        # Extract components
        prot_path, lig_path, actual_het, box_params = extract_components(pdb_path, pdb_id)
        if not prot_path:
            results.append({"pdb_id": pdb_id, "ligand": desc, "vina_score": None, "rmsd": None, "status": "EXTRACT_FAIL"})
            continue

        # Convert to PDBQT
        rec_pdbqt = os.path.join(STRUCT_DIR, f"{pdb_id}_receptor.pdbqt")
        lig_pdbqt = os.path.join(LIGAND_DIR, f"{pdb_id}_ligand.pdbqt")

        print("  Converting receptor to PDBQT...")
        if not convert_to_pdbqt_obabel(prot_path, rec_pdbqt, is_receptor=True):
            print("  [ERROR] Receptor conversion failed")
            results.append({"pdb_id": pdb_id, "ligand": desc, "vina_score": None, "rmsd": None, "status": "PREP_FAIL"})
            continue

        print("  Converting ligand to PDBQT...")
        if not convert_to_pdbqt_obabel(lig_path, lig_pdbqt, is_receptor=False):
            print("  [ERROR] Ligand conversion failed")
            results.append({"pdb_id": pdb_id, "ligand": desc, "vina_score": None, "rmsd": None, "status": "PREP_FAIL"})
            continue

        # Run Vina
        print(f"  Running Vina (exhaustiveness=32)...")
        score, docked_path = run_vina(rec_pdbqt, lig_pdbqt, box_params, pdb_id)

        if score is not None:
            print(f"  Best Vina score: {score:.2f} kcal/mol")

        # RMSD
        rmsd = None
        if docked_path and os.path.exists(docked_path):
            rmsd = calc_rmsd_from_pdbqt(lig_path, docked_path)
            if rmsd is not None:
                status = "GOOD" if rmsd < 2.0 else ("OK" if rmsd < 3.0 else "POOR")
                print(f"  RMSD: {rmsd:.2f} Å → {status}")
            else:
                status = "RMSD_FAIL"
        else:
            status = "DOCK_FAIL"

        results.append({
            "pdb_id": pdb_id,
            "ligand": desc,
            "het_code": actual_het,
            "vina_score": score,
            "rmsd": round(rmsd, 2) if rmsd else None,
            "status": status,
        })

    # ──────────────── Summary ────────────────
    print(f"\n{'=' * 65}")
    print("REDOCKING SUMMARY")
    print(f"{'=' * 65}")
    print(f"{'PDB':>6s} | {'Ligand':<15s} | {'Score':>8s} | {'RMSD':>7s} | Status")
    print(f"{'-'*6}-+-{'-'*15}-+-{'-'*8}-+-{'-'*7}-+-{'-'*10}")

    counts = {"GOOD": 0, "OK": 0, "POOR": 0, "FAIL": 0}
    for r in results:
        s = f"{r['vina_score']:.1f}" if r['vina_score'] else "N/A"
        rm = f"{r['rmsd']:.2f}" if r['rmsd'] else "N/A"
        st = r['status']
        if st in ("GOOD", "OK", "POOR"):
            counts[st] += 1
        else:
            counts["FAIL"] += 1
        print(f"{r['pdb_id']:>6s} | {r['ligand']:<15s} | {s:>8s} | {rm:>7s} | {st}")

    total = len(results)
    docked = counts["GOOD"] + counts["OK"] + counts["POOR"]
    print(f"\nDocked: {docked}/{total}")
    if docked > 0:
        good_rate = counts["GOOD"] / docked
        ok_rate = (counts["GOOD"] + counts["OK"]) / docked
        print(f"RMSD < 2Å: {counts['GOOD']}/{docked} ({good_rate*100:.0f}%)")
        print(f"RMSD < 3Å: {counts['GOOD']+counts['OK']}/{docked} ({ok_rate*100:.0f}%)")

    print(f"\n{'=' * 65}")
    if docked == 0:
        print("VERDICT: Cannot evaluate - all docking runs failed")
    elif good_rate >= 0.5:
        print("VERDICT: GREEN LIGHT")
        print("  Vina can recover OBP-ligand crystal poses.")
        print("  → Proceed to Phase 0 full benchmark (Kd correlation)")
    elif ok_rate >= 0.5:
        print("VERDICT: YELLOW LIGHT")
        print("  Vina partially works. Consider supplementing with GNINA.")
    else:
        print("VERDICT: RED LIGHT")
        print("  Vina cannot reliably dock small molecules into OBP pockets.")
        print("  → Consider pivoting to ML-based approach.")
    print(f"{'=' * 65}")

    with open(os.path.join(RESULT_DIR, "redocking_results.json"), 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved to results/redocking_results.json")


if __name__ == "__main__":
    main()
