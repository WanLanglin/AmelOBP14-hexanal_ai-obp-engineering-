"""
Phase 0: OBP Redocking Validation with AutoDock Vina
Uses Meeko for ligand prep, simple PDBQT conversion for receptor.
"""
import os, json, sys
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")

# Will auto-detect HET codes from PDB files
PDBS = ["1OOH", "1OOI", "3OGN", "2GTE", "3R72", "3K1E", "1DQE", "2ERB"]

SKIP_HET = {"HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "ACT",
            "CL", "NA", "MG", "CA", "ZN", "FE", "MN", "CO", "NI",
            "PEG", "MPD", "DMS", "BME", "FMT", "IOD", "BR", "K",
            "MSE"}  # selenomethionine


def find_ligands_in_pdb(pdb_path):
    """Find non-water/non-ion HETATM groups with their atom counts and coords."""
    groups = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM"):
                resname = line[17:20].strip()
                if resname in SKIP_HET:
                    continue
                if resname not in groups:
                    groups[resname] = {"atoms": [], "coords": []}
                groups[resname]["atoms"].append(line)
                try:
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    groups[resname]["coords"].append([x, y, z])
                except ValueError:
                    pass
    return groups


def extract_protein(pdb_path, out_path):
    """Extract ATOM records only."""
    with open(pdb_path) as f, open(out_path, 'w') as out:
        for line in f:
            if line.startswith(("ATOM", "TER")):
                out.write(line)
        out.write("END\n")


def protein_to_pdbqt(pdb_path, pdbqt_path):
    """Minimal ATOM-based PDBQT for receptor (Vina only needs coords + AD types)."""
    ad_type_map = {"C": "C ", "N": "N ", "O": "OA", "S": "SA", "H": "HD",
                   "F": "F ", "P": "P ", "I": "I ", "B": "Br"}
    with open(pdb_path) as f, open(pdbqt_path, 'w') as out:
        for line in f:
            if line.startswith("ATOM"):
                # Get element from columns 76-78, fallback to first char of atom name
                if len(line) >= 78:
                    elem = line[76:78].strip()
                else:
                    elem = line[12:16].strip()[0]
                ad = ad_type_map.get(elem, elem[:2].ljust(2))
                # PDBQT format: cols 1-54 from PDB, then occupancy(6), bfactor(6), then charge(8), type(4)
                pdbqt_line = f"{line[:54]}  1.00  0.00    +0.000 {ad}\n"
                out.write(pdbqt_line)
            elif line.startswith(("TER", "END")):
                out.write(line)


def prepare_ligand_meeko(lig_pdb_path, lig_pdbqt_path):
    """Use RDKit + Meeko to prepare ligand PDBQT from PDB."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    # Try reading with and without sanitization
    mol = Chem.MolFromPDBFile(lig_pdb_path, removeHs=False, sanitize=True)
    if mol is None:
        mol = Chem.MolFromPDBFile(lig_pdb_path, removeHs=False, sanitize=False)
    if mol is None:
        # Try as mol2 via obabel conversion
        import subprocess
        mol2_path = lig_pdb_path.replace(".pdb", ".mol2")
        subprocess.run(["obabel", lig_pdb_path, "-O", mol2_path, "-h"],
                       capture_output=True, timeout=30)
        mol = Chem.MolFromMol2File(mol2_path, removeHs=False, sanitize=False)

    if mol is None:
        return False

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        pass

    mol = Chem.AddHs(mol, addCoords=True)

    try:
        preparator = MoleculePreparation()
        mol_setups = preparator.prepare(mol)
        for setup in mol_setups:
            pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
            if is_ok:
                with open(lig_pdbqt_path, 'w') as f:
                    f.write(pdbqt_string)
                return True
    except Exception as e:
        print(f"    Meeko error: {e}")

    return False


def run_vina(rec_pdbqt, lig_pdbqt, center, box_size, out_path):
    """Run Vina and return best score."""
    from vina import Vina

    v = Vina(sf_name='vina', verbosity=0)
    v.set_receptor(rec_pdbqt)
    v.set_ligand_from_file(lig_pdbqt)
    v.compute_vina_maps(center=center, box_size=box_size)
    v.dock(exhaustiveness=32, n_poses=5)
    v.write_poses(out_path, n_poses=5, overwrite=True)
    energies = v.energies()
    return energies[0][0] if len(energies) > 0 else None


def calc_rmsd(ref_pdb, docked_pdbqt):
    """Heavy-atom RMSD between crystal and docked pose 1."""
    def heavy_coords(path, max_model=1):
        coords = []
        model_n = 0
        with open(path) as f:
            for line in f:
                if line.startswith("MODEL"):
                    model_n += 1
                    if model_n > max_model:
                        break
                if line.startswith(("ATOM", "HETATM")):
                    aname = line[12:16].strip()
                    if aname[0] != "H" and aname != "H":
                        try:
                            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                        except ValueError:
                            pass
        return np.array(coords) if coords else None

    ref = heavy_coords(ref_pdb)
    dock = heavy_coords(docked_pdbqt, max_model=1)
    if ref is None or dock is None:
        return None

    # If atom counts differ significantly, use COM distance
    if abs(len(ref) - len(dock)) > max(2, len(ref) * 0.3):
        d = np.linalg.norm(ref.mean(0) - dock.mean(0))
        print(f"    [atom mismatch ref={len(ref)} dock={len(dock)}] COM dist={d:.2f}Å")
        return d

    n = min(len(ref), len(dock))
    return float(np.sqrt(np.mean(np.sum((ref[:n] - dock[:n])**2, axis=1))))


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    print("=" * 65)
    print("Phase 0: OBP Redocking Validation")
    print("=" * 65)

    results = []

    for pdb_id in PDBS:
        pdb_path = os.path.join(STRUCT_DIR, f"{pdb_id}.pdb")
        if not os.path.exists(pdb_path):
            print(f"\n[SKIP] {pdb_id}: not found")
            continue

        print(f"\n{'─'*65}")
        print(f" {pdb_id}")
        print(f"{'─'*65}")

        # Find ligands
        lig_groups = find_ligands_in_pdb(pdb_path)
        if not lig_groups:
            print("  No ligand found")
            results.append({"pdb_id": pdb_id, "status": "NO_LIGAND"})
            continue

        # Pick the largest ligand (by atom count)
        best_het = max(lig_groups, key=lambda k: len(lig_groups[k]["atoms"]))
        grp = lig_groups[best_het]
        print(f"  Ligand: {best_het} ({len(grp['atoms'])} atoms)")

        # Save ligand PDB
        lig_pdb = os.path.join(LIGAND_DIR, f"{pdb_id}_{best_het}.pdb")
        with open(lig_pdb, 'w') as f:
            f.writelines(grp["atoms"])
            f.write("END\n")

        # Calculate box
        coords = np.array(grp["coords"])
        center = coords.mean(axis=0).tolist()
        extent = coords.max(0) - coords.min(0)
        box = np.clip(extent + 8.0, 15.0, 25.0).tolist()
        print(f"  Center: [{center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}]")
        print(f"  Box: [{box[0]:.1f}, {box[1]:.1f}, {box[2]:.1f}]")

        # Prepare receptor
        prot_pdb = os.path.join(STRUCT_DIR, f"{pdb_id}_protein.pdb")
        rec_pdbqt = os.path.join(STRUCT_DIR, f"{pdb_id}_receptor.pdbqt")
        extract_protein(pdb_path, prot_pdb)
        protein_to_pdbqt(prot_pdb, rec_pdbqt)
        print(f"  Receptor PDBQT ready")

        # Prepare ligand with Meeko
        lig_pdbqt = os.path.join(LIGAND_DIR, f"{pdb_id}_{best_het}.pdbqt")
        print(f"  Preparing ligand with Meeko...")
        if not prepare_ligand_meeko(lig_pdb, lig_pdbqt):
            print(f"  [FAIL] Could not prepare ligand")
            results.append({"pdb_id": pdb_id, "ligand": best_het, "status": "PREP_FAIL"})
            continue

        # Dock
        out_pdbqt = os.path.join(RESULT_DIR, f"{pdb_id}_redocked.pdbqt")
        print(f"  Docking (exhaustiveness=32)...")
        try:
            score = run_vina(rec_pdbqt, lig_pdbqt, center, box, out_pdbqt)
            print(f"  Score: {score:.2f} kcal/mol")
        except Exception as e:
            print(f"  [FAIL] {e}")
            results.append({"pdb_id": pdb_id, "ligand": best_het, "status": "DOCK_FAIL"})
            continue

        # RMSD
        rmsd = calc_rmsd(lig_pdb, out_pdbqt)
        if rmsd is not None:
            tag = "GOOD" if rmsd < 2.0 else ("OK" if rmsd < 3.0 else "POOR")
            print(f"  RMSD: {rmsd:.2f}Å → {tag}")
        else:
            tag = "RMSD_FAIL"
            print(f"  RMSD: could not compute")

        results.append({
            "pdb_id": pdb_id,
            "ligand": best_het,
            "vina_score": round(score, 2) if score else None,
            "rmsd": round(rmsd, 2) if rmsd else None,
            "status": tag,
        })

    # Summary
    print(f"\n{'='*65}")
    print("SUMMARY")
    print(f"{'='*65}")
    print(f"{'PDB':>6} | {'Ligand':<8} | {'Score':>8} | {'RMSD':>7} | Status")
    print(f"{'-'*6}-+-{'-'*8}-+-{'-'*8}-+-{'-'*7}-+-{'-'*10}")

    good = ok = poor = fail = 0
    for r in results:
        s = f"{r.get('vina_score', 'N/A')}" if r.get('vina_score') else "N/A"
        rm = f"{r.get('rmsd'):.2f}" if r.get('rmsd') else "N/A"
        st = r.get('status', 'FAIL')
        print(f"{r['pdb_id']:>6} | {r.get('ligand','?'):<8} | {s:>8} | {rm:>7} | {st}")
        if st == "GOOD": good += 1
        elif st == "OK": ok += 1
        elif st == "POOR": poor += 1
        else: fail += 1

    docked = good + ok + poor
    print(f"\nDocked: {docked}/{len(results)}, Failed: {fail}")
    if docked > 0:
        print(f"RMSD<2Å: {good}/{docked} ({good/docked*100:.0f}%)")
        print(f"RMSD<3Å: {good+ok}/{docked} ({(good+ok)/docked*100:.0f}%)")
        rate = good / docked
        print(f"\n{'='*65}")
        if rate >= 0.5:
            print("VERDICT: GREEN LIGHT — proceed to Kd correlation benchmark")
        elif (good + ok) / docked >= 0.5:
            print("VERDICT: YELLOW — partial success, consider GNINA supplement")
        else:
            print("VERDICT: RED — Vina unreliable for OBP-VOC, consider pivot")
        print(f"{'='*65}")

    with open(os.path.join(RESULT_DIR, "redocking_results.json"), 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved: results/redocking_results.json")


if __name__ == "__main__":
    main()
