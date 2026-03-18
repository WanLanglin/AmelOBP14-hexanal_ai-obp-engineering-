"""
Phase 0: OBP Redocking with GNINA (CNN-based scoring).
Uses correct PDB IDs with verified ligand HET codes.
Single-chain extraction to avoid multi-fragment issues.
"""
import os, json, subprocess, sys
import numpy as np

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")
LIGAND_DIR = os.path.join(WORK_DIR, "ligands")
RESULT_DIR = os.path.join(WORK_DIR, "results")
GNINA = os.path.join(WORK_DIR, "gnina")

# Curated targets with correct PDB IDs and HET codes
# Source: Spinelli 2012, Kruse 2003, Zhou 2009, Mao 2010
TARGETS = [
    # AmelOBP14 (honeybee) - Spinelli et al. 2012
    {"pdb": "3S0D", "het": "CTV", "name": "citralva → AmelOBP14 (honeybee)", "url": "https://files.rcsb.org/download/3S0D.pdb"},
    {"pdb": "3S0E", "het": "EOL", "name": "eugenol → AmelOBP14 (honeybee)", "url": "https://files.rcsb.org/download/3S0E.pdb"},
    # LUSH (Drosophila) - Kruse et al. 2003
    {"pdb": "1OOH", "het": "1BO", "name": "1-butanol → LUSH (Drosophila)", "url": "https://files.rcsb.org/download/1OOH.pdb"},
    {"pdb": "1OOF", "het": "EOH", "name": "ethanol → LUSH (Drosophila)", "url": "https://files.rcsb.org/download/1OOF.pdb"},
    # BmorGOBP2 (silkworm) - Zhou et al. 2009
    {"pdb": "2WCH", "het": "B7M", "name": "bombykal → BmorGOBP2 (silkworm)", "url": "https://files.rcsb.org/download/2WCH.pdb"},
    {"pdb": "2WCJ", "het": "M21", "name": "tetradecadienol → BmorGOBP2 (silkworm)", "url": "https://files.rcsb.org/download/2WCJ.pdb"},
    # CquiOBP1 (Culex mosquito) - Mao et al. 2010
    {"pdb": "3OGN", "het": "3OG", "name": "MOP → CquiOBP1 (Culex)", "url": "https://files.rcsb.org/download/3OGN.pdb"},
    # AgamOBP1 (Anopheles) with DEET
    {"pdb": "3N7H", "het": "DE3", "name": "DEET → AgamOBP1 (mosquito)", "url": "https://files.rcsb.org/download/3N7H.pdb"},
]


def fetch_pdb(url, out_path):
    import urllib.request
    if os.path.exists(out_path):
        return True
    try:
        urllib.request.urlretrieve(url, out_path)
        return True
    except Exception as e:
        print(f"  [ERROR] Download failed: {e}")
        return False


def extract_single_residue(pdb_path, het_code):
    """Extract first occurrence of het_code (single residue)."""
    lines = []
    first_key = None
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM") and line[17:20].strip() == het_code:
                key = line[21] + line[22:26].strip()
                if first_key is None:
                    first_key = key
                if key == first_key:
                    lines.append(line)
    return lines


def extract_protein_for_chain(pdb_path, chain):
    """Extract ATOM records for given chain."""
    lines = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[21] == chain:
                lines.append(line)
    return lines


def get_coords(lines):
    coords = []
    for l in lines:
        try:
            coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        except ValueError:
            pass
    return np.array(coords)


def run_gnina(receptor_pdb, ligand_pdb, center, box, out_sdf, pdb_id):
    """Run GNINA redocking."""
    cmd = [
        GNINA,
        "-r", receptor_pdb,
        "-l", ligand_pdb,
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(box[0]),
        "--size_y", str(box[1]),
        "--size_z", str(box[2]),
        "--exhaustiveness", "16",
        "--num_modes", "5",
        "-o", out_sdf,
        "--cnn_scoring", "rescore",  # Use CNN for rescoring, Vina for sampling
        "--no_gpu",  # CPU mode
    ]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)

    if result.returncode != 0:
        print(f"  [ERROR] GNINA failed: {result.stderr[:300]}")
        return None, None, None

    # Parse output for scores
    lines = result.stdout.strip().split("\n")
    vina_score = None
    cnn_score = None
    cnn_affinity = None

    for line in lines:
        parts = line.split()
        if len(parts) >= 4 and parts[0] == "1":  # First pose
            try:
                vina_score = float(parts[1])  # Vina score
                cnn_score = float(parts[2])   # CNN score
                cnn_affinity = float(parts[3])  # CNN affinity
            except (ValueError, IndexError):
                pass
            break

    return vina_score, cnn_score, cnn_affinity


def calc_rmsd_sdf_vs_pdb(ref_pdb_lines, sdf_path):
    """Calculate RMSD between reference PDB coords and first SDF pose."""
    ref_coords = []
    for l in ref_pdb_lines:
        aname = l[12:16].strip()
        if aname[0] != "H":
            try:
                ref_coords.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            except ValueError:
                pass
    ref = np.array(ref_coords)

    # Parse first molecule from SDF
    dock_coords = []
    with open(sdf_path) as f:
        lines = f.readlines()

    # Find atom count line (4th line in SDF)
    if len(lines) < 5:
        return None

    try:
        counts_line = lines[3]
        n_atoms = int(counts_line[:3])
    except (ValueError, IndexError):
        return None

    for i in range(4, min(4 + n_atoms, len(lines))):
        parts = lines[i].split()
        if len(parts) >= 4:
            try:
                x, y, z = float(parts[0]), float(parts[1]), float(parts[2])
                elem = parts[3] if len(parts) > 3 else "C"
                if elem != "H":
                    dock_coords.append([x, y, z])
            except ValueError:
                pass

    if not dock_coords:
        return None

    dock = np.array(dock_coords)

    # Handle atom count mismatch
    if abs(len(ref) - len(dock)) > max(2, 0.3 * min(len(ref), len(dock))):
        com_d = float(np.linalg.norm(ref.mean(0) - dock.mean(0)))
        print(f"    [atom mismatch: ref={len(ref)}, dock={len(dock)}] COM dist={com_d:.2f}Å")
        return com_d

    n = min(len(ref), len(dock))
    return float(np.sqrt(np.mean(np.sum((ref[:n] - dock[:n])**2, axis=1))))


def main():
    os.makedirs(STRUCT_DIR, exist_ok=True)
    os.makedirs(LIGAND_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    print("=" * 70)
    print("Phase 0: OBP Redocking with GNINA (CNN-scored)")
    print("=" * 70)

    results = []

    for t in TARGETS:
        pdb_id = t["pdb"]
        het = t["het"]
        name = t["name"]

        print(f"\n{'─'*70}")
        print(f" {pdb_id} | {het} | {name}")
        print(f"{'─'*70}")

        # Download
        pdb_path = os.path.join(STRUCT_DIR, f"{pdb_id}.pdb")
        if not fetch_pdb(t["url"], pdb_path):
            results.append({"pdb_id": pdb_id, "status": "DOWNLOAD_FAIL"})
            continue

        # Find HET codes available
        all_hets = set()
        with open(pdb_path) as f:
            for line in f:
                if line.startswith("HETATM"):
                    rn = line[17:20].strip()
                    if rn not in ("HOH", "WAT", "DOD"):
                        all_hets.add(rn)
        print(f"  Available HET: {all_hets}")

        if het not in all_hets:
            print(f"  [ERROR] {het} not found in {pdb_id}")
            results.append({"pdb_id": pdb_id, "het": het, "name": name, "status": "HET_NOT_FOUND"})
            continue

        # Extract ligand (single residue)
        lig_lines = extract_single_residue(pdb_path, het)
        if not lig_lines:
            results.append({"pdb_id": pdb_id, "het": het, "name": name, "status": "NO_LIG"})
            continue

        lig_coords = get_coords(lig_lines)
        center = lig_coords.mean(axis=0).tolist()
        box = np.clip(lig_coords.max(0) - lig_coords.min(0) + 8.0, 15.0, 25.0).tolist()

        chain = lig_lines[0][21]
        print(f"  Ligand: {len(lig_lines)} atoms, chain {chain}")
        print(f"  Center: [{center[0]:.1f}, {center[1]:.1f}, {center[2]:.1f}]")

        # Save ligand PDB
        lig_pdb = os.path.join(LIGAND_DIR, f"{pdb_id}_{het}.pdb")
        with open(lig_pdb, 'w') as f:
            f.writelines(lig_lines)
            f.write("END\n")

        # Save receptor PDB
        prot_lines = extract_protein_for_chain(pdb_path, chain)
        rec_pdb = os.path.join(STRUCT_DIR, f"{pdb_id}_receptor.pdb")
        with open(rec_pdb, 'w') as f:
            f.writelines(prot_lines)
            f.write("END\n")
        print(f"  Receptor: {len(prot_lines)} atoms")

        # Run GNINA
        out_sdf = os.path.join(RESULT_DIR, f"{pdb_id}_redocked.sdf")
        print(f"  Running GNINA...")
        vina_sc, cnn_sc, cnn_aff = run_gnina(rec_pdb, lig_pdb, center, box, out_sdf, pdb_id)

        if vina_sc is not None:
            print(f"  Vina score: {vina_sc:.2f} | CNN score: {cnn_sc:.3f} | CNN affinity: {cnn_aff:.2f}")
        else:
            print(f"  [FAIL] No scores returned")
            results.append({"pdb_id": pdb_id, "het": het, "name": name, "status": "DOCK_FAIL"})
            continue

        # RMSD
        rmsd = None
        if os.path.exists(out_sdf):
            rmsd = calc_rmsd_sdf_vs_pdb(lig_lines, out_sdf)

        if rmsd is not None:
            tag = "GOOD" if rmsd < 2.0 else ("OK" if rmsd < 3.0 else "POOR")
            print(f"  RMSD: {rmsd:.2f}Å → {tag}")
        else:
            tag = "RMSD_FAIL"
            print(f"  RMSD: could not compute")

        results.append({
            "pdb_id": pdb_id, "het": het, "name": name,
            "vina_score": round(vina_sc, 2) if vina_sc else None,
            "cnn_score": round(cnn_sc, 3) if cnn_sc else None,
            "cnn_affinity": round(cnn_aff, 2) if cnn_aff else None,
            "rmsd": round(rmsd, 2) if rmsd else None,
            "status": tag,
        })

    # ═══════ Summary ═══════
    print(f"\n{'='*70}")
    print("GNINA REDOCKING RESULTS")
    print(f"{'='*70}")
    print(f"{'PDB':>5} | {'HET':<4} | {'Vina':>6} | {'CNN':>5} | {'Aff':>5} | {'RMSD':>6} | {'Status':<6} | Description")
    print(f"{'-'*5}-+-{'-'*4}-+-{'-'*6}-+-{'-'*5}-+-{'-'*5}-+-{'-'*6}-+-{'-'*6}-+-{'-'*30}")

    g = o = p = f = 0
    for r in results:
        vs = f"{r.get('vina_score'):.1f}" if r.get('vina_score') else "N/A"
        cs = f"{r.get('cnn_score'):.2f}" if r.get('cnn_score') else "N/A"
        ca = f"{r.get('cnn_affinity'):.1f}" if r.get('cnn_affinity') else "N/A"
        rm = f"{r.get('rmsd'):.2f}" if r.get('rmsd') else "N/A"
        st = r['status']
        print(f"{r['pdb_id']:>5} | {r.get('het','?'):<4} | {vs:>6} | {cs:>5} | {ca:>5} | {rm:>6} | {st:<6} | {r.get('name','')}")
        if st == "GOOD": g += 1
        elif st == "OK": o += 1
        elif st == "POOR": p += 1
        else: f += 1

    docked = g + o + p
    total = len(results)
    print(f"\nTotal: {total} | Docked: {docked} | Failed: {f}")
    if docked > 0:
        print(f"RMSD < 2Å: {g}/{docked} ({g/docked*100:.0f}%)")
        print(f"RMSD < 3Å: {g+o}/{docked} ({(g+o)/docked*100:.0f}%)")

        print(f"\n{'='*70}")
        rate = (g + o) / docked
        if g / docked >= 0.5:
            print("VERDICT: GREEN LIGHT")
            print("  GNINA recovers crystal poses. Proceed to Kd correlation.")
        elif rate >= 0.5:
            print("VERDICT: YELLOW LIGHT")
            print("  Partial success. Usable with careful validation.")
        else:
            print("VERDICT: RED LIGHT")
            print("  GNINA also struggles. Consider ML-based approach.")
        print(f"{'='*70}")

    with open(os.path.join(RESULT_DIR, "gnina_results.json"), 'w') as fout:
        json.dump(results, fout, indent=2)
    print(f"\nSaved: results/gnina_results.json")


if __name__ == "__main__":
    main()
