"""
Phase 0: OBP Redocking Validation (Final Version)
Extracts single-chain ligands to avoid multi-fragment issues.
"""
import os, json
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")

# Manually curated: PDB ID → correct ligand HET code
TARGETS = [
    {"pdb": "1OOH", "het": "1BO", "name": "1-butanol (LUSH, Drosophila)"},
    {"pdb": "3OGN", "het": "3OG", "name": "MOP analog (CquiOBP1, Culex)"},
    {"pdb": "2GTE", "het": "VA",  "name": "citralva (AmelASP1, honeybee)"},
    {"pdb": "3R72", "het": "NBB", "name": "NBB ligand (CquiOBP1, Culex)"},
    {"pdb": "1DQE", "het": "BOM", "name": "bombykol (BmorPBP, silkworm)"},
    # 3K1E has PEU (polyethylene glycol) not a real ligand - skip
    # 2ERB has PEU only - skip
    # 1OOI has no HETATM ligand - skip
]


def extract_single_chain_ligand(pdb_path, het_code):
    """Extract ligand from first chain only to avoid multi-fragment issue."""
    lig_lines = []
    first_chain_res = None

    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM") and line[17:20].strip() == het_code:
                chain = line[21]
                resseq = line[22:26].strip()
                key = f"{chain}:{resseq}"
                if first_chain_res is None:
                    first_chain_res = key
                if key == first_chain_res:
                    lig_lines.append(line)

    return lig_lines


def extract_protein_chain(pdb_path, chain_id):
    """Extract protein ATOM records for a specific chain."""
    lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain_id:
                lines.append(line)
    return lines


def get_coords(lines):
    """Extract xyz coordinates from PDB lines."""
    coords = []
    for line in lines:
        try:
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            pass
    return np.array(coords)


def get_heavy_coords(lines):
    """Extract non-hydrogen atom coords."""
    coords = []
    for line in lines:
        aname = line[12:16].strip()
        if aname[0] == "H" or aname in ("H",):
            continue
        try:
            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        except ValueError:
            pass
    return np.array(coords)


def protein_to_pdbqt(prot_lines, out_path):
    """Convert protein lines to PDBQT format."""
    ad_map = {"C": "C ", "N": "N ", "O": "OA", "S": "SA", "H": "HD",
              "F": "F ", "P": "P ", "SE": "SE"}
    with open(out_path, 'w') as f:
        for line in prot_lines:
            if not line.startswith("ATOM"):
                continue
            elem = line[76:78].strip() if len(line) >= 78 else line[12:16].strip()[0]
            ad = ad_map.get(elem, elem[:2].ljust(2))
            f.write(f"{line[:54]}  1.00  0.00    +0.000 {ad}\n")
        f.write("END\n")


def prepare_ligand_meeko(lig_pdb_path, lig_pdbqt_path):
    """Prepare ligand PDBQT using RDKit + Meeko."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol = Chem.MolFromPDBFile(lig_pdb_path, removeHs=False, sanitize=False)
    if mol is None:
        return False

    try:
        Chem.SanitizeMol(mol)
    except Exception:
        # Try partial sanitization
        try:
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^
                             Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:
            pass

    # Check fragments
    frags = Chem.GetMolFrags(mol)
    if len(frags) > 1:
        print(f"    WARNING: {len(frags)} fragments, taking largest")
        frag_mols = Chem.GetMolFrags(mol, asMols=True)
        mol = max(frag_mols, key=lambda m: m.GetNumAtoms())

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
            else:
                print(f"    Meeko write error: {error_msg}")
    except Exception as e:
        print(f"    Meeko error: {e}")

    return False


def run_vina_dock(rec_pdbqt, lig_pdbqt, center, box_size, out_path):
    """Dock with Vina, return best score."""
    from vina import Vina

    v = Vina(sf_name='vina', verbosity=0)
    v.set_receptor(rec_pdbqt)
    v.set_ligand_from_file(lig_pdbqt)
    v.compute_vina_maps(center=center, box_size=box_size)
    v.dock(exhaustiveness=32, n_poses=5)
    v.write_poses(out_path, n_poses=5, overwrite=True)

    energies = v.energies()
    return energies[0][0] if len(energies) > 0 else None


def rmsd_from_pdbqt(ref_pdb, docked_pdbqt):
    """Heavy-atom RMSD between reference PDB and first docked pose."""
    def read_heavy(path, stop_at_model2=False):
        coords = []
        model_n = 0
        with open(path) as f:
            for line in f:
                if line.startswith("MODEL"):
                    model_n += 1
                    if stop_at_model2 and model_n > 1:
                        break
                if line.startswith(("ATOM", "HETATM")):
                    aname = line[12:16].strip()
                    if aname[0] != "H" and aname != "H":
                        try:
                            coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                        except ValueError:
                            pass
        return np.array(coords) if coords else None

    ref = read_heavy(ref_pdb)
    dock = read_heavy(docked_pdbqt, stop_at_model2=True)

    if ref is None or dock is None:
        return None

    # If very different atom counts, use COM distance
    if abs(len(ref) - len(dock)) > max(2, 0.3 * min(len(ref), len(dock))):
        com_d = float(np.linalg.norm(ref.mean(0) - dock.mean(0)))
        print(f"    [atom mismatch: ref={len(ref)}, dock={len(dock)}] COM dist={com_d:.2f}Å")
        return com_d

    n = min(len(ref), len(dock))
    return float(np.sqrt(np.mean(np.sum((ref[:n] - dock[:n])**2, axis=1))))


def main():
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    print("=" * 65)
    print("Phase 0: OBP Redocking Validation (Final)")
    print("=" * 65)

    results = []

    for t in TARGETS:
        pdb_id = t["pdb"]
        het_code = t["het"]
        name = t["name"]
        pdb_path = os.path.join(STRUCT_DIR, f"{pdb_id}.pdb")

        if not os.path.exists(pdb_path):
            print(f"\n[SKIP] {pdb_id} not found")
            continue

        print(f"\n{'─'*65}")
        print(f" {pdb_id} | {het_code} | {name}")
        print(f"{'─'*65}")

        # 1. Extract single-chain ligand
        lig_lines = extract_single_chain_ligand(pdb_path, het_code)
        if not lig_lines:
            print("  No ligand atoms found")
            results.append({"pdb_id": pdb_id, "het": het_code, "name": name, "status": "NO_LIG"})
            continue

        lig_coords = get_coords(lig_lines)
        center = lig_coords.mean(axis=0).tolist()
        box = np.clip(lig_coords.max(0) - lig_coords.min(0) + 8.0, 15.0, 25.0).tolist()
        print(f"  Ligand: {len(lig_lines)} atoms")
        print(f"  Center: [{center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}]")
        print(f"  Box: [{box[0]:.1f}, {box[1]:.1f}, {box[2]:.1f}]")

        # Save ligand PDB
        lig_pdb = os.path.join(LIGAND_DIR, f"{pdb_id}_{het_code}.pdb")
        with open(lig_pdb, 'w') as f:
            f.writelines(lig_lines)
            f.write("END\n")

        # 2. Extract protein (same chain as ligand)
        lig_chain = lig_lines[0][21]
        prot_lines = extract_protein_chain(pdb_path, lig_chain)
        print(f"  Protein chain {lig_chain}: {len(prot_lines)} atoms")

        rec_pdbqt = os.path.join(STRUCT_DIR, f"{pdb_id}_rec.pdbqt")
        protein_to_pdbqt(prot_lines, rec_pdbqt)

        # 3. Prepare ligand with Meeko
        lig_pdbqt = os.path.join(LIGAND_DIR, f"{pdb_id}_{het_code}.pdbqt")
        print("  Preparing ligand (Meeko)...")
        if not prepare_ligand_meeko(lig_pdb, lig_pdbqt):
            print("  [FAIL] Ligand preparation failed")
            results.append({"pdb_id": pdb_id, "het": het_code, "name": name, "status": "PREP_FAIL"})
            continue

        # 4. Dock
        out_pdbqt = os.path.join(RESULT_DIR, f"{pdb_id}_redocked.pdbqt")
        print("  Docking...")
        try:
            score = run_vina_dock(rec_pdbqt, lig_pdbqt, center, box, out_pdbqt)
            if score is not None:
                print(f"  Vina score: {score:.2f} kcal/mol")
        except Exception as e:
            print(f"  [FAIL] Docking error: {e}")
            results.append({"pdb_id": pdb_id, "het": het_code, "name": name, "status": "DOCK_FAIL"})
            continue

        # 5. RMSD
        rmsd = rmsd_from_pdbqt(lig_pdb, out_pdbqt)
        if rmsd is not None:
            tag = "GOOD" if rmsd < 2.0 else ("OK" if rmsd < 3.0 else "POOR")
            print(f"  RMSD: {rmsd:.2f}Å → {tag}")
        else:
            tag = "RMSD_FAIL"
            print("  RMSD: could not compute")

        results.append({
            "pdb_id": pdb_id, "het": het_code, "name": name,
            "vina_score": round(score, 2) if score else None,
            "rmsd": round(rmsd, 2) if rmsd else None,
            "status": tag,
        })

    # ═══════ Summary ═══════
    print(f"\n{'='*65}")
    print("REDOCKING RESULTS")
    print(f"{'='*65}")
    print(f"{'PDB':>6} | {'HET':<5} | {'Score':>7} | {'RMSD':>6} | {'Status':<10} | Description")
    print(f"{'-'*6}-+-{'-'*5}-+-{'-'*7}-+-{'-'*6}-+-{'-'*10}-+-{'-'*25}")

    g = o = p = f = 0
    for r in results:
        sv = f"{r.get('vina_score'):.1f}" if r.get('vina_score') else "N/A"
        rv = f"{r.get('rmsd'):.2f}" if r.get('rmsd') else "N/A"
        st = r['status']
        print(f"{r['pdb_id']:>6} | {r['het']:<5} | {sv:>7} | {rv:>6} | {st:<10} | {r['name']}")
        if st == "GOOD": g += 1
        elif st == "OK": o += 1
        elif st == "POOR": p += 1
        else: f += 1

    docked = g + o + p
    total = len(results)
    print(f"\nTotal: {total} | Docked: {docked} | Failed: {f}")
    if docked > 0:
        print(f"RMSD < 2Å (GOOD): {g}/{docked} = {g/docked*100:.0f}%")
        print(f"RMSD < 3Å (GOOD+OK): {g+o}/{docked} = {(g+o)/docked*100:.0f}%")

    print(f"\n{'='*65}")
    if docked == 0:
        print("VERDICT: Cannot evaluate — all runs failed. Debug needed.")
    elif g / docked >= 0.5:
        print("VERDICT: GREEN LIGHT")
        print("  Vina recovers crystal poses well for OBP-VOC systems.")
        print("  → Proceed to full benchmark (Kd correlation).")
    elif (g + o) / docked >= 0.5:
        print("VERDICT: YELLOW LIGHT")
        print("  Partial success. Consider adding GNINA or DiffDock.")
    else:
        print("VERDICT: RED LIGHT")
        print("  Vina cannot reliably dock into OBP pockets.")
        print("  → Consider ML approach or specialized docking tools.")
    print(f"{'='*65}")

    with open(os.path.join(RESULT_DIR, "redocking_results.json"), 'w') as f_out:
        json.dump(results, f_out, indent=2)
    print(f"\nResults saved to results/redocking_results.json")


if __name__ == "__main__":
    main()
