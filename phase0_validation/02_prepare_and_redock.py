"""
Phase 0 Step 2: Prepare structures and run Vina redocking.

For each OBP-ligand complex:
1. Separate protein and ligand from the PDB
2. Prepare receptor (PDBQT)
3. Prepare ligand (PDBQT)
4. Run Vina redocking
5. Calculate RMSD between predicted and crystal pose
"""

import os
import sys
import json
import subprocess
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")

# Mapping PDB ID to ligand residue name in the PDB file
# These are the HET codes used in each crystal structure
PDB_LIGAND_MAP = {
    "3K1E": {"het_code": "NPN", "description": "1-NPN fluorescent probe"},
    "1OOH": {"het_code": "EOH", "description": "ethanol"},
    "1OOI": {"het_code": "BU1", "description": "1-butanol"},
    "1DQE": {"het_code": "BOM", "description": "bombykol"},
    "3R72": {"het_code": "MES", "description": "MOP"},  # may need to check actual code
    "3OGN": {"het_code": "IND", "description": "indole"},
    "2ERB": {"het_code": "IND", "description": "indole"},
    "2GTE": {"het_code": "GEN", "description": "citralva/geranyl nitrile"},
}


def extract_ligand_and_protein(pdb_path, pdb_id, het_code):
    """Extract ligand and protein from PDB file."""
    protein_lines = []
    ligand_lines = []
    ligand_coords = []

    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith(("ATOM", "TER")):
                protein_lines.append(line)
            elif line.startswith("HETATM"):
                resname = line[17:20].strip()
                if resname == het_code:
                    ligand_lines.append(line)
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        ligand_coords.append([x, y, z])
                    except ValueError:
                        pass
                elif resname not in ("HOH", "WAT", "SO4", "PO4", "GOL", "EDO", "ACT", "CL", "NA", "MG", "CA", "ZN"):
                    # Keep other non-water heteroatoms as part of protein
                    pass

    if not ligand_lines:
        print(f"  [WARN] No ligand with HET code '{het_code}' found in {pdb_id}")
        # Try to find what HET codes are present
        het_codes = set()
        with open(pdb_path, 'r') as f:
            for line in f:
                if line.startswith("HETATM"):
                    resname = line[17:20].strip()
                    if resname not in ("HOH", "WAT"):
                        het_codes.add(resname)
        print(f"  Available HET codes: {het_codes}")
        return None, None, None

    # Save protein
    prot_path = os.path.join(STRUCT_DIR, f"{pdb_id}_protein.pdb")
    with open(prot_path, 'w') as f:
        f.writelines(protein_lines)
        f.write("END\n")

    # Save ligand
    lig_path = os.path.join(LIGAND_DIR, f"{pdb_id}_ligand.pdb")
    with open(lig_path, 'w') as f:
        f.writelines(ligand_lines)
        f.write("END\n")

    # Calculate ligand center and box size
    coords = np.array(ligand_coords)
    center = coords.mean(axis=0)
    box_size = coords.max(axis=0) - coords.min(axis=0) + 10.0  # 10Å padding

    print(f"  Protein: {len(protein_lines)} atoms → {prot_path}")
    print(f"  Ligand: {len(ligand_lines)} atoms → {lig_path}")
    print(f"  Center: [{center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}]")
    print(f"  Box: [{box_size[0]:.1f}, {box_size[1]:.1f}, {box_size[2]:.1f}]")

    return prot_path, lig_path, {"center": center.tolist(), "box": box_size.tolist()}


def pdb_to_pdbqt_protein(pdb_path):
    """Convert protein PDB to PDBQT using prepare_receptor (or simple conversion)."""
    pdbqt_path = pdb_path.replace(".pdb", ".pdbqt")

    # Simple conversion: add charges and atom types
    # For a proper pipeline, use ADFR Suite's prepare_receptor
    # Here we use a simplified approach that works with Vina
    lines = []
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith("ATOM"):
                atom_name = line[12:16].strip()
                # Determine atom type for AutoDock
                element = atom_name[0] if atom_name[0] in "CNOSH" else atom_name[:2]
                if element == "C":
                    ad_type = "C"
                elif element == "N":
                    ad_type = "NA" if "N" in atom_name and any(h in atom_name for h in ["ND", "NE"]) else "N"
                elif element == "O":
                    ad_type = "OA"
                elif element == "S":
                    ad_type = "SA"
                elif element == "H":
                    ad_type = "HD"
                else:
                    ad_type = element[:2].ljust(2)

                # Format PDBQT line (add charge=0.0 and atom type)
                new_line = line[:54] + "  0.00  0.00" + f"    {ad_type:>2s}  \n"
                lines.append(new_line)
            elif line.startswith("TER") or line.startswith("END"):
                lines.append(line)

    with open(pdbqt_path, 'w') as f:
        f.writelines(lines)

    return pdbqt_path


def run_vina_redocking(receptor_pdbqt, ligand_pdb, box_params, pdb_id):
    """Run AutoDock Vina redocking via Python API."""
    try:
        from vina import Vina
    except ImportError:
        print("  [ERROR] vina package not available")
        return None, None

    out_path = os.path.join(RESULT_DIR, f"{pdb_id}_redocked.pdbqt")

    try:
        v = Vina(sf_name='vina')
        v.set_receptor(receptor_pdbqt)

        # Prepare ligand using meeko
        from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy
        from rdkit import Chem
        from rdkit.Chem import AllChem

        # Read ligand, add hydrogens, generate 3D
        mol = Chem.MolFromPDBFile(ligand_pdb, removeHs=False)
        if mol is None:
            print(f"  [WARN] RDKit could not read ligand PDB, trying without sanitization...")
            mol = Chem.MolFromPDBFile(ligand_pdb, removeHs=False, sanitize=False)
        if mol is None:
            print(f"  [ERROR] Cannot read ligand for {pdb_id}")
            return None, None

        # Add hydrogens if needed
        mol = Chem.AddHs(mol, addCoords=True)

        # Prepare with meeko
        preparator = MoleculePreparation()
        mol_setups = preparator.prepare(mol)
        for setup in mol_setups:
            pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
            if is_ok:
                # Write ligand pdbqt
                lig_pdbqt = os.path.join(LIGAND_DIR, f"{pdb_id}_ligand.pdbqt")
                with open(lig_pdbqt, 'w') as f:
                    f.write(pdbqt_string)
                v.set_ligand_from_file(lig_pdbqt)
                break
        else:
            print(f"  [ERROR] Meeko preparation failed for {pdb_id}")
            return None, None

        # Set search box
        cx, cy, cz = box_params["center"]
        sx, sy, sz = box_params["box"]
        # Ensure minimum box size
        sx, sy, sz = max(sx, 15), max(sy, 15), max(sz, 15)
        v.compute_vina_maps(center=[cx, cy, cz], box_size=[sx, sy, sz])

        # Run docking
        v.dock(exhaustiveness=32, n_poses=5)
        v.write_poses(out_path, n_poses=5, overwrite=True)

        # Get best score
        energies = v.energies()
        best_score = energies[0][0] if len(energies) > 0 else None

        print(f"  Vina best score: {best_score:.2f} kcal/mol")
        return best_score, out_path

    except Exception as e:
        print(f"  [ERROR] Vina docking failed for {pdb_id}: {e}")
        import traceback
        traceback.print_exc()
        return None, None


def calculate_rmsd(ref_pdb, docked_pdbqt):
    """Calculate RMSD between reference crystal pose and best docked pose."""
    # Extract heavy atom coords from reference
    ref_coords = []
    with open(ref_pdb, 'r') as f:
        for line in f:
            if line.startswith("HETATM"):
                element = line[76:78].strip() if len(line) > 76 else line[12:16].strip()[0]
                if element != "H":
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        ref_coords.append([x, y, z])
                    except ValueError:
                        pass

    # Extract heavy atom coords from docked pose (first MODEL)
    dock_coords = []
    in_first_model = True
    with open(docked_pdbqt, 'r') as f:
        for line in f:
            if line.startswith("MODEL") and "2" in line[5:10]:
                break
            if line.startswith(("ATOM", "HETATM")) and in_first_model:
                atom_name = line[12:16].strip()
                if not atom_name.startswith("H"):
                    try:
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        dock_coords.append([x, y, z])
                    except ValueError:
                        pass

    if not ref_coords or not dock_coords:
        print(f"  [WARN] Could not extract coords for RMSD (ref={len(ref_coords)}, dock={len(dock_coords)})")
        return None

    # Use minimum of the two lengths
    n = min(len(ref_coords), len(dock_coords))
    ref = np.array(ref_coords[:n])
    dock = np.array(dock_coords[:n])

    rmsd = np.sqrt(np.mean(np.sum((ref - dock) ** 2, axis=1)))
    return rmsd


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    print("=" * 60)
    print("Phase 0: OBP Redocking Validation with AutoDock Vina")
    print("=" * 60)

    results = []

    for pdb_id, lig_info in PDB_LIGAND_MAP.items():
        pdb_path = os.path.join(STRUCT_DIR, f"{pdb_id}.pdb")
        if not os.path.exists(pdb_path):
            print(f"\n[SKIP] {pdb_id}: PDB file not found")
            continue

        het_code = lig_info["het_code"]
        desc = lig_info["description"]
        print(f"\n{'─' * 60}")
        print(f"Processing {pdb_id} - {desc} (HET: {het_code})")
        print(f"{'─' * 60}")

        # Step 1: Extract protein and ligand
        prot_path, lig_path, box_params = extract_ligand_and_protein(pdb_path, pdb_id, het_code)
        if not prot_path:
            continue

        # Step 2: Prepare receptor PDBQT
        print("  Preparing receptor...")
        receptor_pdbqt = pdb_to_pdbqt_protein(prot_path)

        # Step 3: Run Vina redocking
        print("  Running Vina redocking (exhaustiveness=32)...")
        score, docked_path = run_vina_redocking(receptor_pdbqt, lig_path, box_params, pdb_id)

        # Step 4: Calculate RMSD
        rmsd = None
        if docked_path and os.path.exists(docked_path):
            rmsd = calculate_rmsd(lig_path, docked_path)
            if rmsd is not None:
                print(f"  RMSD: {rmsd:.2f} Å")
                status = "✓ GOOD" if rmsd < 2.0 else ("~ OK" if rmsd < 3.0 else "✗ POOR")
                print(f"  Status: {status}")

        results.append({
            "pdb_id": pdb_id,
            "ligand": desc,
            "het_code": het_code,
            "vina_score": score,
            "rmsd": rmsd,
        })

    # Summary
    print(f"\n{'=' * 60}")
    print("REDOCKING VALIDATION SUMMARY")
    print(f"{'=' * 60}")
    print(f"{'PDB':>6s} | {'Ligand':<20s} | {'Score':>8s} | {'RMSD':>6s} | Status")
    print(f"{'-'*6}-+-{'-'*20}-+-{'-'*8}-+-{'-'*6}-+-------")

    good, ok, poor, fail = 0, 0, 0, 0
    for r in results:
        score_str = f"{r['vina_score']:.1f}" if r['vina_score'] else "N/A"
        rmsd_str = f"{r['rmsd']:.2f}" if r['rmsd'] else "N/A"
        if r['rmsd'] is None:
            status = "FAIL"
            fail += 1
        elif r['rmsd'] < 2.0:
            status = "✓ GOOD"
            good += 1
        elif r['rmsd'] < 3.0:
            status = "~ OK"
            ok += 1
        else:
            status = "✗ POOR"
            poor += 1
        print(f"{r['pdb_id']:>6s} | {r['ligand']:<20s} | {score_str:>8s} | {rmsd_str:>6s} | {status}")

    total = len(results)
    print(f"\nResults: {good} good + {ok} ok / {total} total ({fail} failed)")
    print(f"Success rate (RMSD < 2Å): {good}/{total - fail} = {good/(total-fail)*100:.0f}%" if total > fail else "N/A")

    # Verdict
    print(f"\n{'=' * 60}")
    success_rate = good / (total - fail) if (total - fail) > 0 else 0
    if success_rate >= 0.6:
        print("VERDICT: ✓ GREEN LIGHT - Vina can recover crystal poses for OBP-VOC")
        print("  → Proceed to full Phase 0 benchmark with Kd correlation")
    elif success_rate >= 0.3:
        print("VERDICT: ~ YELLOW LIGHT - Mixed results, consider GNINA or SMINA")
        print("  → Try alternative docking tools before proceeding")
    else:
        print("VERDICT: ✗ RED LIGHT - Vina cannot reliably dock VOCs into OBPs")
        print("  → Consider pivoting to ML prediction approach (Route A)")
    print(f"{'=' * 60}")

    # Save results
    results_path = os.path.join(RESULT_DIR, "redocking_results.json")
    with open(results_path, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nResults saved to {results_path}")


if __name__ == "__main__":
    main()
