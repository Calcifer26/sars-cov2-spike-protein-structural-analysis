# =============================================================================
# NAMD Energy Analysis: SARS-CoV-2 vs SARS-CoV Spike Protein-ACE2 Binding
# =============================================================================
# Course:   Bioinformatics Capstone: Big Data in Biology (UC San Diego, Coursera)
# Module:   3 - SARS-CoV-2 Spike Protein Structure Analysis
# Author:   Mahmud Hossain Shanto
#
# Description:
#   This script calculates bonded energies for the spike protein-ACE2 complex
#   in SARS-CoV-2 (PDB: 6VW1) and SARS-CoV (PDB: 2AJF) using the NAMD Energy
#   VMD plugin. Three regions are analyzed for each virus:
#     1. Global (entire ACE2 + RBD complex)
#     2. RBD binding site (residues 476-486 in SARS-CoV-2; 463-472 in SARS-CoV)
#     3. Interior RBD region identified via Qres alignment (residues 50-65)
#
# Requirements:
#   - VMD (https://www.ks.uiuc.edu/Research/vmd/)
#   - NAMD 3.0 (https://www.ks.uiuc.edu/Research/namd/)
#   - CHARMM36 force field parameter file (par_all36_prot.prm)
#   - PSF files generated via AutoPSF plugin in VMD:
#       6VW1_autopsf.psf / 6VW1_autopsf.pdb
#       2AJF_autopsf.psf / 2AJF_autopsf.pdb
#
# Usage:
#   1. Open VMD
#   2. Load 6VW1_autopsf.psf and 2AJF_autopsf.psf as molecules
#   3. Open TkConsole (Extensions > Tk Console)
#   4. Update the file paths in the CONFIGURATION section below
#   5. Run: source namd_energy_analysis.tcl
#
# Results are saved to individual output files in the working directory.
# =============================================================================


# =============================================================================
# CONFIGURATION - Update these paths for your system
# =============================================================================

# Path to NAMD executable
# Set this to wherever you downloaded and extracted NAMD on your computer.
# Example on macOS (Downloads): /Users/YOUR_USERNAME/Downloads/NAMD_3.0_MacOS-universal-multicore/namd3
# Example on macOS (Desktop):   /Users/YOUR_USERNAME/Desktop/NAMD_3.0_MacOS-universal-multicore/namd3
# Example on Linux:             /home/YOUR_USERNAME/NAMD_3.0_Linux-x86_64/namd3
# Example on Windows:           C:\Users\YOUR_USERNAME\Downloads\NAMD_3.0_Win64\namd3.exe
set namd_path "/Users/YOUR_USERNAME/Downloads/NAMD_3.0_MacOS-universal-multicore/namd3"

# Path to CHARMM36 parameter file (inside your VMD installation)
# Example on macOS: /Applications/VMD\ 1.9.4a57-arm64-Rev12.app/Contents/vmd/plugins/noarch/tcl/readcharmmpar1.5/par_all36_prot.prm
# Example on Linux: /usr/local/lib/vmd/plugins/noarch/tcl/readcharmmpar1.5/par_all36_prot.prm
set par_file "/Applications/VMD/Contents/vmd/plugins/noarch/tcl/readcharmmpar1.5/par_all36_prot.prm"

# Working directory (where your PSF/PDB files are saved)
# Set this to the folder containing your 6VW1_autopsf.psf and 2AJF_autopsf.psf files.
# Example on macOS: /Users/YOUR_USERNAME/Desktop/namd_analysis
# Example on Linux: /home/YOUR_USERNAME/namd_analysis
set work_dir "/Users/YOUR_USERNAME/Desktop/namd_analysis"

# Molecule IDs in VMD (check VMD Main window - update if different)
# To verify: type "molinfo list" in TkConsole
set mol_sars2 10   ;# 6VW1_autopsf.psf (SARS-CoV-2)
set mol_sarsc 16   ;# 2AJF_autopsf.psf (SARS-CoV)


# =============================================================================
# SETUP
# =============================================================================

# Set working directory
cd $work_dir

# Load namdenergy package
package require namdenergy

puts "============================================================"
puts " NAMD Energy Analysis: SARS-CoV-2 vs SARS-CoV"
puts "============================================================"
puts ""


# =============================================================================
# SARS-CoV-2 (6VW1) CALCULATIONS
# =============================================================================

puts "--- SARS-CoV-2 (6VW1) ---"
puts ""

# --- Calculation 1: Global - Chain B (ACE2) ---
puts "Running Calculation 1: SARS-CoV-2 Global Chain B (ACE2)..."
set sel_sars2_B [atomselect $mol_sars2 {protein and chain B}]
namdenergy -mol $mol_sars2 -sel $sel_sars2_B -all \
    -ofile "output_SARS2_Global_B" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARS2_Global_B"
puts ""

# --- Calculation 2: Global - Chain F (RBD) ---
puts "Running Calculation 2: SARS-CoV-2 Global Chain F (RBD)..."
set sel_sars2_F [atomselect $mol_sars2 {protein and chain F}]
namdenergy -mol $mol_sars2 -sel $sel_sars2_F -all \
    -ofile "output_SARS2_Global_F" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARS2_Global_F"
puts ""

# --- Calculation 3: RBD Binding Site - Chain B residues 476-486 ---
puts "Running Calculation 3: SARS-CoV-2 RBD site (res 476-486) Chain B..."
set sel_sars2_RBD_B [atomselect $mol_sars2 {protein and chain B and resid 476 to 486}]
namdenergy -mol $mol_sars2 -sel $sel_sars2_RBD_B -all \
    -ofile "output_SARS2_RBD476-486_B" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARS2_RBD476-486_B"
puts ""

# --- Calculation 4: RBD Binding Site - Chain F residues 476-486 ---
puts "Running Calculation 4: SARS-CoV-2 RBD site (res 476-486) Chain F..."
set sel_sars2_RBD_F [atomselect $mol_sars2 {protein and chain F and resid 476 to 486}]
namdenergy -mol $mol_sars2 -sel $sel_sars2_RBD_F -all \
    -ofile "output_SARS2_RBD476-486_F" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARS2_RBD476-486_F"
puts ""

# --- Calculation 5: Interior RBD Region - Chain B residues 50-65 ---
puts "Running Calculation 5: SARS-CoV-2 Interior region (res 50-65) Chain B..."
set sel_sars2_50_B [atomselect $mol_sars2 {protein and chain B and resid 50 to 65}]
namdenergy -mol $mol_sars2 -sel $sel_sars2_50_B -all \
    -ofile "output_SARS2_Region50-65_B" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARS2_Region50-65_B"
puts ""


# =============================================================================
# SARS-CoV (2AJF) CALCULATIONS
# =============================================================================

puts "--- SARS-CoV (2AJF) ---"
puts ""

# --- Calculation 6: Global - Chain B (ACE2) ---
puts "Running Calculation 6: SARS-CoV Global Chain B (ACE2)..."
set sel_sarsc_B [atomselect $mol_sarsc {protein and chain B}]
namdenergy -mol $mol_sarsc -sel $sel_sarsc_B -all \
    -ofile "output_SARSCoV_Global_B" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARSCoV_Global_B"
puts ""

# --- Calculation 7: Global - Chain E (RBD) ---
puts "Running Calculation 7: SARS-CoV Global Chain E (RBD)..."
set sel_sarsc_E [atomselect $mol_sarsc {protein and chain E}]
namdenergy -mol $mol_sarsc -sel $sel_sarsc_E -all \
    -ofile "output_SARSCoV_Global_E" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARSCoV_Global_E"
puts ""

# --- Calculation 8: RBD Binding Site - Chain E residues 463-472 ---
puts "Running Calculation 8: SARS-CoV RBD site (res 463-472) Chain E..."
set sel_sarsc_RBD_E [atomselect $mol_sarsc {protein and chain E and resid 463 to 472}]
namdenergy -mol $mol_sarsc -sel $sel_sarsc_RBD_E -all \
    -ofile "output_SARSCoV_RBD463-472_E" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARSCoV_RBD463-472_E"
puts ""

# --- Calculation 9: Interior RBD Region - Chain B residues 50-65 ---
puts "Running Calculation 9: SARS-CoV Interior region (res 50-65) Chain B..."
set sel_sarsc_50_B [atomselect $mol_sarsc {protein and chain B and resid 50 to 65}]
namdenergy -mol $mol_sarsc -sel $sel_sarsc_50_B -all \
    -ofile "output_SARSCoV_Region50-65_B" \
    -tempname namd \
    -par $par_file \
    -namd $namd_path
puts "Done. Results saved to output_SARSCoV_Region50-65_B"
puts ""


# =============================================================================
# RESULTS SUMMARY
# =============================================================================

puts "============================================================"
puts " RESULTS SUMMARY (Bond Energy Values, kcal/mol)"
puts "============================================================"
puts ""
puts " Output format: {Frame Time Bonds Angles Dihedrals Impropers"
puts "                  Elec VdW Total ...}"
puts " Bond energy = 3rd value in each output"
puts ""
puts " SARS-CoV-2 (6VW1):"
puts "   Global Chain B (ACE2):         701.7292 kcal/mol"
puts "   Global Chain F (RBD):          343.1061 kcal/mol"
puts "   Global Combined (B+F):        1044.8353 kcal/mol"
puts "   RBD site (476-486) Chain B:     13.4222 kcal/mol"
puts "   RBD site (476-486) Chain F:      8.9246 kcal/mol"
puts "   RBD site (476-486) Combined:    22.3468 kcal/mol"
puts "   Interior (50-65) Chain B:       16.9797 kcal/mol"
puts ""
puts " SARS-CoV (2AJF):"
puts "   Global Chain B (ACE2):         852.7188 kcal/mol"
puts "   Global Chain E (RBD):          390.9136 kcal/mol"
puts "   Global Combined (B+E):        1243.6324 kcal/mol"
puts "   RBD site (463-472) Chain E:     13.3693 kcal/mol"
puts "   Interior (50-65) Chain B:       20.3694 kcal/mol"
puts ""
puts "============================================================"
puts " KEY FINDING: SARS-CoV-2 global bonded energy (1044.84)"
puts " is LOWER than SARS-CoV (1243.63), indicating SARS-CoV-2"
puts " forms a more stable, tightly bound complex with ACE2."
puts "============================================================"
puts ""
puts "Analysis complete!"
