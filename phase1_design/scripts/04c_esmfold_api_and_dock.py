"""
Phase 1 Step 4c: Use ESMFold API to predict structures, then GNINA docking.
ESMFold API is free and doesn't require local GPU for structure prediction.
API endpoint: https://api.esmatlas.com/foldSequence/v1/pdb/
"""
import os, json, subprocess, time
import numpy as np
import urllib.request
import urllib.error

WORK_DIR = "/home/felix/biology_research/phase1_design"
GNINA = "/home/felix/biology_research/phase0_validation/gnina"
LIGAND_DIR = "/home/felix/biology_research/phase0_validation/ligands"
ESM_DIR = os.path.join(WORK_DIR, "esm_output")
DOCK_DIR = os.path.join(WORK_DIR, "gnina_screen")
RESULT_DIR = os.path.join(WORK_DIR, "results")

POCKET_CENTER = [9.1, 12.3, 32.1]
POCKET_BOX = [18.0, 18.0, 18.0]

API_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"


def predict_esmfold_api(sequence, name, out_dir):
    """Call ESMFold API to predict structure."""
    out_pdb = os.path.join(out_dir, f"{name}.pdb")
    if os.path.exists(out_pdb) and os.path.getsize(out_pdb) > 100:
        # Extract pLDDT from existing file
        plddt_vals = []
        with open(out_pdb) as f:
            for line in f:
                if line.startswith("ATOM"):
                    try:
                        plddt_vals.append(float(line[60:66]))
                    except ValueError:
                        pass
        mean_p = np.mean(plddt_vals) if plddt_vals else 0
        if mean_p < 1.0:
            mean_p *= 100
        return out_pdb, mean_p

    try:
        req = urllib.request.Request(API_URL, data=sequence.encode(), method='POST')
        req.add_header('Content-Type', 'text/plain')
        with urllib.request.urlopen(req, timeout=120) as resp:
            pdb_text = resp.read().decode()

        with open(out_pdb, 'w') as f:
            f.write(pdb_text)

        # Extract pLDDT
        plddt_vals = []
        for line in pdb_text.split('\n'):
            if line.startswith("ATOM"):
                try:
                    plddt_vals.append(float(line[60:66]))
                except ValueError:
                    pass

        mean_plddt = np.mean(plddt_vals) if plddt_vals else 0
        # Convert 0-1 to 0-100 if needed
        if mean_plddt < 1.0:
            mean_plddt *= 100
        return out_pdb, mean_plddt

    except urllib.error.HTTPError as e:
        print(f"    API error: {e.code} {e.reason}")
        return None, 0
    except Exception as e:
        print(f"    Error: {e}")
        return None, 0


POCKET_RESSEQS = [10, 50, 51, 54, 56, 71, 72, 75, 104, 107, 108, 111, 112, 113, 116]


def get_pocket_center(pdb_path, pocket_resseqs=POCKET_RESSEQS, chain="A"):
    """Dynamically calculate pocket center from CA atoms of pocket residues."""
    coords = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == chain:
                resseq = int(line[22:26])
                if resseq in pocket_resseqs:
                    coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if coords:
        return np.mean(coords, axis=0).tolist()
    return POCKET_CENTER  # fallback


def dock_hexanal(receptor_pdb, name, out_dir):
    """Dock hexanal using GNINA with dynamically computed pocket center."""
    lig_sdf = os.path.join(LIGAND_DIR, "hexanal.sdf")
    if not os.path.exists(lig_sdf):
        from rdkit import Chem
        from rdkit.Chem import AllChem
        mol = Chem.MolFromSmiles("CCCCCC=O")
        mol = Chem.AddHs(mol)
        AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMolecule(mol)
        w = Chem.SDWriter(lig_sdf)
        w.write(mol)
        w.close()

    # Dynamic pocket center for this structure
    center = get_pocket_center(receptor_pdb)

    out_sdf = os.path.join(out_dir, f"{name}_hexanal.sdf")
    cmd = [GNINA, "-r", receptor_pdb, "-l", lig_sdf,
           "--center_x", str(center[0]),
           "--center_y", str(center[1]),
           "--center_z", str(center[2]),
           "--size_x", str(POCKET_BOX[0]),
           "--size_y", str(POCKET_BOX[1]),
           "--size_z", str(POCKET_BOX[2]),
           "--exhaustiveness", "16", "--num_modes", "5",
           "-o", out_sdf, "--cnn_scoring", "rescore", "--no_gpu"]

    result = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
    if result.returncode != 0:
        return None
    for line in result.stdout.strip().split("\n"):
        parts = line.split()
        if len(parts) >= 4:
            try:
                if int(parts[0]) == 1:
                    return float(parts[1])
            except:
                pass
    return None


def main():
    os.makedirs(ESM_DIR, exist_ok=True)
    os.makedirs(DOCK_DIR, exist_ok=True)
    os.makedirs(RESULT_DIR, exist_ok=True)

    ranked_path = os.path.join(DOCK_DIR, "ranked_designs.json")
    with open(ranked_path) as f:
        designs = json.load(f)

    wt = next(d for d in designs if d["id"] == "wildtype")
    top = [wt] + [d for d in designs if d["id"] != "wildtype"][:30]

    print("=" * 70)
    print(f"Phase 1: ESMFold API + GNINA ({len(top)} designs)")
    print("=" * 70)

    results = []
    t0 = time.time()

    for i, d in enumerate(top):
        name = d["id"]
        seq = d["seq"]
        print(f"\n[{i+1}/{len(top)}] {name} ({d.get('n_mut',0)} mut)")

        # ESMFold API
        print(f"  Predicting structure (API)...")
        pdb_path, plddt = predict_esmfold_api(seq, name, ESM_DIR)

        if pdb_path is None:
            print(f"  [FAIL] Structure prediction failed")
            results.append({**d, "plddt": 0, "hexanal_vina": None, "status": "ESM_FAIL"})
            time.sleep(2)  # Rate limit
            continue

        print(f"  pLDDT: {plddt:.1f}")

        # ESMFold API returns pLDDT in 0-1 range; convert to 0-100 for consistency
        if plddt < 1.0:
            plddt = plddt * 100
        if plddt < 50:
            print(f"  [SKIP] Low confidence ({plddt:.1f}), likely misfolded")
            results.append({**d, "plddt": round(plddt,1), "hexanal_vina": None, "status": "LOW_PLDDT"})
            time.sleep(1)
            continue

        # GNINA docking
        print(f"  Docking hexanal...")
        vina = dock_hexanal(pdb_path, name, DOCK_DIR)
        if vina is not None:
            print(f"  Vina: {vina:.2f}")
        else:
            print(f"  [FAIL] Docking failed")

        results.append({
            "id": name,
            "n_mut": d.get("n_mut", 0),
            "mpnn_score": d.get("score", 0),
            "plddt": round(plddt, 1),
            "hexanal_vina": round(vina, 2) if vina else None,
            "pocket_mutation_str": d.get("pocket_mutation_str", "WT"),
            "seq": d["seq"],
            "status": "OK" if vina else "DOCK_FAIL",
        })

        time.sleep(1)  # Be polite to API

    elapsed = time.time() - t0
    print(f"\nCompleted in {elapsed/60:.1f} minutes")

    # Rank
    ok = [r for r in results if r["status"] == "OK" and r["hexanal_vina"] is not None]
    ok.sort(key=lambda x: x["hexanal_vina"])
    wt_score = next((r["hexanal_vina"] for r in ok if r["id"] == "wildtype"), None)

    print(f"\n{'='*70}")
    print(f"FINAL RANKING (ESMFold structures + GNINA docking)")
    print(f"{'='*70}")
    print(f"{'Rank':>4} | {'ID':<14} | {'Vina':>6} | {'ΔVina':>6} | {'pLDDT':>5} | {'#Mut':>4} | Mutations")
    print(f"{'-'*4}-+-{'-'*14}-+-{'-'*6}-+-{'-'*6}-+-{'-'*5}-+-{'-'*4}-+-{'-'*40}")

    for i, r in enumerate(ok):
        dv = r["hexanal_vina"] - wt_score if wt_score else 0
        tag = " ***" if dv < -0.5 else (" **" if dv < -0.3 else (" *" if dv < 0 else ""))
        print(f"{i+1:>4} | {r['id']:<14} | {r['hexanal_vina']:>6.2f} | {dv:>+6.2f} | {r['plddt']:>5.1f} | {r['n_mut']:>4} | {r['pocket_mutation_str']}{tag}")

    improved = [r for r in ok if r["id"] != "wildtype" and wt_score and r["hexanal_vina"] < wt_score]
    sig_improved = [r for r in ok if r["id"] != "wildtype" and wt_score and r["hexanal_vina"] < wt_score - 0.3]

    print(f"\nWT score: {wt_score}")
    print(f"Better than WT: {len(improved)}/{len(ok)-1}")
    print(f"Better by >0.3 kcal/mol: {len(sig_improved)}/{len(ok)-1}")

    if ok:
        print(f"\n{'='*70}")
        print("TOP 5 CANDIDATES FOR SYNTHESIS")
        print(f"{'='*70}")
        count = 0
        for r in ok:
            if r["id"] == "wildtype":
                continue
            count += 1
            if count > 5:
                break
            dv = r["hexanal_vina"] - wt_score if wt_score else 0
            print(f"\n  #{count}: {r['id']}")
            print(f"      Vina: {r['hexanal_vina']:.2f} (ΔVina = {dv:+.2f} kcal/mol)")
            print(f"      pLDDT: {r['plddt']:.1f}")
            print(f"      Mutations: {r['pocket_mutation_str']}")
            print(f"      Sequence: {r['seq']}")

    # Save
    out_path = os.path.join(RESULT_DIR, "final_ranking_esmfold.json")
    with open(out_path, 'w') as f:
        json.dump(ok, f, indent=2)
    print(f"\nSaved: {out_path}")

    fasta_path = os.path.join(RESULT_DIR, "top5_esmfold.fasta")
    with open(fasta_path, 'w') as f:
        count = 0
        for r in ok:
            if r["id"] == "wildtype":
                continue
            count += 1
            if count > 5:
                break
            f.write(f">{r['id']} | {r['pocket_mutation_str']} | Vina={r['hexanal_vina']} | pLDDT={r['plddt']}\n")
            f.write(f"{r['seq']}\n")
    print(f"Top 5 FASTA: {fasta_path}")


if __name__ == "__main__":
    main()
