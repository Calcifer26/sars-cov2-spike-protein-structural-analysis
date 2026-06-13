# SARS-CoV-2 Spike Protein Structural Analysis

**Course**: Bioinformatics Capstone: Big Data in Biology  
**Institution**: University of California San Diego (Coursera)  
**Module**: 3 - SARS-CoV-2 Spike Protein Structure Analysis  
**Author**: Mahmud Hossain Shanto ([@Calcifer26](https://github.com/Calcifer26))

---

## Overview

This project analyzes the 3D structure of the SARS-CoV-2 spike protein through two sequential analyses:

1. **Homology Modeling & RMSD Analysis**: predicting the spike protein structure using SWISS-MODEL and evaluating prediction quality against experimentally validated structures using ProDy and VMD/Multiseq
2. **NAMD Energy Analysis**: calculating bonded energies of the SARS-CoV-2 and SARS-CoV spike protein receptor-binding domains (RBD) in complex with the human ACE2 enzyme to quantify structural stability differences

---

## Repository Structure

```
sars-cov2-spike-protein-structural-analysis/
│
├── module-3-spike-protein-analysis/            # Part 1: Homology Modeling & RMSD Analysis
│   ├── notebooks/
│   │   ├── swiss_model_1_RMSD.ipynb
│   │   ├── swiss_model_2_RMSD.ipynb
│   │   ├── swiss_model_3_RMSD.ipynb
│   │   └── SARS_CoV2_vs_SARS_CoV_RMSD.ipynb
│   ├── structures/
│   │   ├── swiss_model_1.pdb
│   │   ├── swiss_model_2.pdb
│   │   ├── swiss_model_3.pdb
│   │   └── 6vxx.pdb
│   └── results/
│       ├── swiss_model_1_RMSD.png
│       ├── swiss_model_2_RMSD.png
│       └── swiss_model_3_RMSD.png
│
└── namd-energy-analysis/                          # Part 2: NAMD Energy Analysis
    ├── namd_energy_analysis.tcl
    ├── 6VW1_autopsf.psf
    ├── 6VW1_autopsf.pdb
    ├── 2AJF_autopsf.psf
    └── 2AJF_autopsf.pdb
```

---

## Part 1: Homology Modeling & RMSD Analysis

### What Was Done

- Generated homology models of the SARS-CoV-2 spike protein using SWISS-MODEL
- Calculated RMSD between each predicted model and the experimentally validated SARS-CoV-2 spike protein structure (PDB: 6vxx) using ProDy
- Compared SARS-CoV-2 (6vxx) and SARS-CoV (6crx) structures to establish a benchmark
- Performed structural alignment using VMD/Multiseq with STAMP and applied Qres coloring to identify regions of structural difference between SARS-CoV-2 and SARS-CoV

### Structures Used

| PDB ID | Description |
|--------|-------------|
| [6vxx](https://www.rcsb.org/structure/6VXX) | Experimentally validated SARS-CoV-2 spike protein (target structure) |
| [6crx](https://www.rcsb.org/structure/6CRX) | SARS-CoV spike protein (benchmark comparison) |
| [6VW1](https://www.rcsb.org/structure/6VW1) | SARS-CoV-2 chimeric RBD in complex with human ACE2 (VMD/Multiseq) |
| [2AJF](https://www.rcsb.org/structure/2AJF) | SARS-CoV RBD in complex with human ACE2 (VMD/Multiseq) |

### SWISS-MODEL Templates

| Model | Template | Organism | Sequence Identity |
|-------|----------|----------|-------------------|
| Model 1 | 8wly.1.A | Bat WIV1 coronavirus | 78.82% |
| Model 2 | 8wlu.1.A | Bat RsSHC014 coronavirus | 79.07% |
| Model 3 | 8h3d.1.A | SARS-CoV-2 | 99.60% |

### Notebooks

| File | Description |
|------|-------------|
| `swiss_model_1_RMSD.ipynb` | RMSD between SWISS-MODEL predicted structure (Model 1) and 6vxx |
| `swiss_model_2_RMSD.ipynb` | RMSD between SWISS-MODEL predicted structure (Model 2) and 6vxx |
| `swiss_model_3_RMSD.ipynb` | RMSD between SWISS-MODEL predicted structure (Model 3) and 6vxx |
| `SARS_CoV2_vs_SARS_CoV_RMSD.ipynb` | RMSD between 6vxx (SARS-CoV-2) and 6crx (SARS-CoV) as a benchmark |

### Key Findings

- The RMSD between SARS-CoV-2 (6vxx) and SARS-CoV (6crx) is **22.72 Å**, establishing the baseline for how structurally different these two spike proteins are
- Model 1 (78.82% sequence identity, bat WIV1 template) achieved an RMSD of **29.7034 Å** against 6vxx
- Model 2 (79.07% sequence identity, bat RsSHC014 template) achieved an RMSD of **47.2497 Å** against 6vxx
- Model 3 (99.60% sequence identity, SARS-CoV-2 template) achieved an RMSD of **6.3756 Å** against 6vxx. This is significantly better than the SARS-CoV baseline

*Note on Models 1 and 2: The high RMSD values are valid results, not calculation errors. They reflect three compounding factors: (1) at ~79% sequence identity, loop regions can differ significantly from the experimental structure; (2) the spike protein is a homotrimer, and differences in trimeric arrangement between the predicted model and 6vxx inflate the full-protein RMSD even after Kabsch alignment; and (3) the bat RsSHC014 template (Model 2) has a slightly different trimeric arrangement than WIV1 (Model 1), explaining why Model 2 is higher despite nearly identical sequence identity. Model 3 is the most reliable prediction.*

- VMD/Multiseq STAMP alignment identified two low-Qres regions in the RBD:
  - **Residues 476–486** (SARS-CoV-2) / **463–472** (SARS-CoV): primary RBD binding site
  - **Residues 50–65**: interior RBD region showing structural divergence between the two viruses

### Tools Used

- [SWISS-MODEL](https://swissmodel.expasy.org/) - Homology modeling
- [ProDy](http://prody.csb.pitt.edu/) - Protein structural dynamics and RMSD calculation
- [VMD](https://www.ks.uiuc.edu/Research/vmd/) - Molecular visualization and Multiseq/STAMP alignment
- [Jupyter Notebook](https://jupyter.org/) / [Google Colab](https://colab.research.google.com/) - Interactive computing

---

## Part 2: NAMD Energy Analysis

### What Was Done

- Generated PSF topology files for both structures using AutoPSF in VMD with the CHARMM36 force field
- Used the NAMD Energy plugin to calculate bonded energies under three conditions: global, RBD binding site, and interior region
- Compared bonded energy profiles between SARS-CoV-2 and SARS-CoV to interpret structural stability differences

### Structures Used

| PDB ID | Description |
|--------|-------------|
| [6VW1](https://www.rcsb.org/structure/6VW1) | SARS-CoV-2 chimeric RBD in complex with human ACE2 |
| [2AJF](https://www.rcsb.org/structure/2AJF) | SARS-CoV RBD in complex with human ACE2 |

### Files

| File | Description |
|------|-------------|
| `namd_energy_analysis.tcl` | Tcl script to reproduce all NAMD Energy calculations in VMD |
| `6VW1_autopsf.psf` | PSF topology file for SARS-CoV-2 complex (generated via AutoPSF) |
| `6VW1_autopsf.pdb` | PDB coordinate file for SARS-CoV-2 complex (generated via AutoPSF) |
| `2AJF_autopsf.psf` | PSF topology file for SARS-CoV complex (generated via AutoPSF) |
| `2AJF_autopsf.pdb` | PDB coordinate file for SARS-CoV complex (generated via AutoPSF) |

### Requirements

- [VMD 1.9.4+](https://www.ks.uiuc.edu/Research/vmd/)
- [NAMD 3.0](https://www.ks.uiuc.edu/Research/namd/)
- CHARMM36 force field (`par_all36_prot.prm`, included with VMD)

### How to Run

1. Download `6VW1.pdb` and `2AJF.pdb` from [RCSB PDB](https://www.rcsb.org/)
2. Open VMD and load both structures
3. Generate PSF files using **Extensions → Modeling → Automatic PSF Builder (AutoPSF)**
4. If AutoPSF produces a PDB with formatting issues, reformat it via TkConsole before proceeding:
   ```tcl
   # Replace the molecule ID (e.g. 4) with the actual ID shown in your VMD Main window
   set sel [atomselect 4 all]
   $sel writepdb 6VW1_autopsf_formatted.pdb
   ```
5. Open TkConsole (**Extensions → Tk Console**)
6. Update the `CONFIGURATION` section of `namd_energy_analysis.tcl` with your file paths
7. Run:
   ```tcl
   source namd_energy_analysis.tcl
   ```

### Results

#### Bond Energy Summary (kcal/mol)

| Structure | Region | Chains | Bond Energy |
|-----------|--------|--------|-------------|
| SARS-CoV-2 (6VW1) | Global | B + F | 1044.84 |
| SARS-CoV-2 (6VW1) | RBD site (res 476–486) | B + F | 22.35 |
| SARS-CoV-2 (6VW1) | Interior region (res 50–65) | B | 16.98 |
| SARS-CoV (2AJF) | Global | B + E | 1243.63 |
| SARS-CoV (2AJF) | RBD site (res 463–472) | E | 13.37 |
| SARS-CoV (2AJF) | Interior region (res 50–65) | B | 20.37 |

#### Key Finding

SARS-CoV-2 shows a lower global bonded energy (1044.84 kcal/mol) compared to SARS-CoV (1243.63 kcal/mol), indicating that the SARS-CoV-2 spike protein forms a more stable and tightly bound complex with human ACE2. This is consistent with experimental evidence of SARS-CoV-2's higher infectivity and stronger ACE2 binding affinity.

### Tools Used

- [VMD](https://www.ks.uiuc.edu/Research/vmd/) - Molecular visualization and NAMD Energy plugin
- [NAMD 3.0](https://www.ks.uiuc.edu/Research/namd/) - Energy calculations
- CHARMM36 force field - Molecular mechanics parameters

---

## References

Bioinformatics Capstone: Big Data in Biology. University of California San Diego / Coursera.
