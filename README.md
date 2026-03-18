# AI-Guided Redesign of AmelOBP14 for Aldehyde VOC Detection

Computational pipeline for engineering insect odorant binding proteins (OBPs) toward enhanced hexanal recognition using ProteinMPNN, ESMFold, GNINA, and AlphaFold 3.

## Key Results

- **Docking validation**: GNINA Vina score vs experimental Ki correlation r = 0.91 (n=15 ligands)
- **Design success**: 19/30 ProteinMPNN designs improved over wildtype (63%)
- **Best candidate**: ΔVina = -1.02 kcal/mol (~5-6x predicted affinity improvement)
- **AlphaFold 3 validation**: All designs pTM ≥ 0.87, pLDDT ≥ 91.4
- **Consensus mutation**: K111V (charge removal) found in 100% of improved designs

## Repository Structure

```
├── manuscript/           # Paper (LaTeX + PDF) and cover letter
├── figures/              # All publication figures
├── phase0_validation/    # Docking validation scripts and results
│   ├── structures/       # PDB crystal structures
│   ├── ligands/          # Ligand files
│   └── results/          # Redocking and Ki correlation results
├── phase1_design/        # ProteinMPNN design pipeline
│   ├── scripts/          # All analysis scripts
│   ├── mpnn_output/      # ProteinMPNN designed sequences
│   ├── esm_output/       # ESMFold predicted structures
│   └── results/          # Final rankings and selectivity data
├── alphafold_all/        # AlphaFold 3 Server validation results
├── tools/                # ProteinMPNN installation
├── Phase0_Report.md      # Chinese Phase 0 report
├── Phase1_Report.md      # Chinese Phase 1 report
├── literature_review.md  # Literature review
└── research_proposal.md  # Research proposal
```

## Pipeline Overview

![Pipeline](figures/fig0_pipeline_v2.png)

## Requirements

- Python 3.11+
- GNINA v1.1
- ProteinMPNN
- RDKit, BioPython, SciPy, matplotlib
- PyMOL (for structure visualization)

## Top 5 Candidate Sequences

See `phase1_design/results/top5_esmfold.fasta`

## Citation

If you use this work, please cite:

> Wan, L. (2026). AI-Guided Redesign of Insect Odorant Binding Protein for Enhanced Aldehyde VOC Detection. *bioRxiv*. https://github.com/WanLanglin/AmelOBP14-hexanal_ai-obp-engineering-

## License

MIT
