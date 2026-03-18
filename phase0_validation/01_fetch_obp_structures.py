"""
Phase 0 Step 1: Fetch OBP crystal structures with bound ligands from PDB.

Known insect OBP structures with co-crystallized ligands:
- 3K1E: AmelOBP14 (honeybee) with 1-NPN (fluorescent probe), 2.10Å
- 1OOH: LUSH/OBP76a (Drosophila) with ethanol, 1.25Å
- 1OOI: LUSH/OBP76a (Drosophila) with butanol, 1.40Å
- 3B6X: AgamOBP1 (mosquito) with PEG, 1.60Å
- 1DQE: BmorPBP (silkworm) with bombykol, 1.80Å
- 2GTE: AmelASP1 (honeybee) with citralva (geranyl nitrile), 1.60Å
- 3R72: CquiOBP1 (Culex mosquito) with MOP (6-methyl-5-hepten-2-one), 1.30Å
- 3OGN: CquiOBP1 with indole, 1.90Å
- 2ERB: AgamOBP4 (mosquito) with indole, 2.00Å
- 2L2C: AmelOBP14 (honeybee) NMR with citralva
"""

import os
import urllib.request
import sys

WORK_DIR = os.path.dirname(os.path.abspath(__file__))
STRUCT_DIR = os.path.join(WORK_DIR, "structures")

# OBP structures with known ligands - curated list
OBP_ENTRIES = [
    {"pdb": "3K1E", "species": "Apis mellifera", "protein": "AmelOBP14", "ligand": "1-NPN", "resolution": 2.10},
    {"pdb": "1OOH", "species": "Drosophila melanogaster", "protein": "LUSH/OBP76a", "ligand": "ethanol", "resolution": 1.25},
    {"pdb": "1OOI", "species": "Drosophila melanogaster", "protein": "LUSH/OBP76a", "ligand": "butanol", "resolution": 1.40},
    {"pdb": "1DQE", "species": "Bombyx mori", "protein": "BmorPBP", "ligand": "bombykol", "resolution": 1.80},
    {"pdb": "3R72", "species": "Culex quinquefasciatus", "protein": "CquiOBP1", "ligand": "MOP", "resolution": 1.30},
    {"pdb": "3OGN", "species": "Culex quinquefasciatus", "protein": "CquiOBP1", "ligand": "indole", "resolution": 1.90},
    {"pdb": "2ERB", "species": "Anopheles gambiae", "protein": "AgamOBP4", "ligand": "indole", "resolution": 2.00},
    {"pdb": "2GTE", "species": "Apis mellifera", "protein": "AmelASP1", "ligand": "citralva", "resolution": 1.60},
]

def fetch_pdb(pdb_id, out_dir):
    """Download PDB file from RCSB."""
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    out_path = os.path.join(out_dir, f"{pdb_id}.pdb")
    if os.path.exists(out_path):
        print(f"  [skip] {pdb_id}.pdb already exists")
        return out_path
    try:
        print(f"  [fetch] {pdb_id} from RCSB...")
        urllib.request.urlretrieve(url, out_path)
        print(f"  [done] saved to {out_path}")
        return out_path
    except Exception as e:
        print(f"  [ERROR] Failed to fetch {pdb_id}: {e}")
        return None

def main():
    os.makedirs(STRUCT_DIR, exist_ok=True)

    print("=" * 60)
    print("Phase 0: Fetching OBP crystal structures from PDB")
    print("=" * 60)

    success = 0
    for entry in OBP_ENTRIES:
        pdb_id = entry["pdb"]
        print(f"\n{entry['protein']} ({entry['species']}) - {entry['ligand']} [{entry['resolution']}Å]")
        path = fetch_pdb(pdb_id, STRUCT_DIR)
        if path:
            success += 1

    print(f"\n{'=' * 60}")
    print(f"Downloaded {success}/{len(OBP_ENTRIES)} structures")
    print(f"{'=' * 60}")

if __name__ == "__main__":
    main()
