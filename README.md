# Cardiac T1rho Mapping at 3T

MATLAB analysis pipeline for quantitative myocardial $T_{1\rho}$ mapping at 3T. The project covers phantom calibration on a T1MES phantom (Parts 1, 2, and 5) and *in vivo* left-ventricular mapping on a healthy volunteer (Parts 3 and 4).

## Repository Structure

```text
cardiac-t1rho-mapping-3t/
├── code/
│   ├── common/     # Philips DICOM loader, dictionary, exponential fitters, vial detector
│   ├── part1/      # Part 1: 2P vs. 3P (+SAT) model calibration
│   ├── part2/      # Part 2: Balanced (B-SL) vs. composite (C-SL) comparison
│   ├── part3/      # Part 3: In vivo B-SL mapping and Slicer NIfTI export
│   ├── part4/      # Part 4: In vivo adiabatic SL mapping and Slicer NIfTI export
│   ├── part5/      # Part 5: Recovery-delay sensitivity sweep (2000-6000 ms)
│   └── appendix/   # Appendix B: Manual 3D Slicer vs. MedSAM cross-check
├── figures/        # Final plots and full multi-scan maps organized by part
├── masks/          # Shared 6-vial phantom ROIs, 3D Slicer NIfTI masks, and MedSAM masks
└── results/        # Quantitative CSV summary tables for Parts 1-5 and Appendix B
```

## Scripts and Outputs

| Section | Script | Purpose | Outputs |
| :--- | :--- | :--- | :--- |
| Part 1 | [`code/part1/part1_fitting_comparison.m`](code/part1/part1_fitting_comparison.m) | Compare 2P vs. 3P (+SAT) fitting on T1MES phantom (`B-SL`, 6 myocardial vials) | [`results/part1_metrics.csv`](results/part1_metrics.csv), [`figures/part1/`](figures/part1/) |
| Part 2 | [`code/part2/part2_bsl_vs_csl.m`](code/part2/part2_bsl_vs_csl.m) | Compare balanced (`B-SL`) vs. composite (`C-SL`) modules across 5 scans | [`results/part2_metrics.csv`](results/part2_metrics.csv), [`figures/part2/`](figures/part2/) |
| Part 3 | [`code/part3/part3_invivo_bsl.m`](code/part3/part3_invivo_bsl.m) | Reconstruct *in vivo* 3P `B-SL` maps across 3 short-axis slices | [`results/part3_metrics.csv`](results/part3_metrics.csv), [`figures/part3/`](figures/part3/) |
| Part 3 helper | [`code/part3/export_part3_for_slicer.m`](code/part3/export_part3_for_slicer.m) | Export rescaled $\tau_{\text{SL}}=0\,\text{ms}$ frames to 2D NIfTI | `masks/slicer_part3/slice*.nii` |
| Part 4 | [`code/part4/part4_invivo_adiabatic.m`](code/part4/part4_invivo_adiabatic.m) | Reconstruct *in vivo* 3P adiabatic SL maps across 3 short-axis slices | [`results/part4_metrics.csv`](results/part4_metrics.csv), [`figures/part4/`](figures/part4/) |
| Part 4 helper | [`code/part4/export_part4_for_slicer.m`](code/part4/export_part4_for_slicer.m) | Export rescaled $\tau_{\text{SL}}=0\,\text{ms}$ frames to 2D NIfTI | `masks/slicer_part4/slice*.nii` |
| Part 5 | [`code/part5/part5_recovery_delay.m`](code/part5/part5_recovery_delay.m) | Sweep recovery delay ($2\text{--}6\,\text{s}$) for adiabatic vs. non-adiabatic SL | [`results/part5_metrics.csv`](results/part5_metrics.csv), [`figures/part5/`](figures/part5/) |
| Appendix B | [`code/appendix/compare_manual_vs_medsam.m`](code/appendix/compare_manual_vs_medsam.m) | Cross-check manual 3D Slicer contours against zero-shot MedSAM (`2-box`) | [`results/medsam_vs_manual_metrics.csv`](results/medsam_vs_manual_metrics.csv), [`figures/appendix/`](figures/appendix/) |

Only the 6 left myocardium-mimicking T1MES vials are included in quantitative phantom statistics; the 3 right blood-mimicking vials are excluded.

## Figures Overview

- **Part 1 ([`figures/part1/`](figures/part1/)):** `part1_bars.png` (paper bar summary), `part1_vial_rois.png` (numbered 1–6 myocardial ROIs from `masks/phantom_rois_6vials.mat` and 3 excluded blood vials), `part1_vial5_decay_fit.png` (Vial 5 steady-state bSSFP offset and 2P vs. 3P decay fit), and `part1_2p_vs_3p_maps_all5scans.png` ($2\times 5$ maps across all 5 scans).
- **Part 2 ([`figures/part2/`](figures/part2/)):** `part2_maps.png` and `part2_bars.png` (paper figures), plus `part2_bsl_vs_csl_maps_all5scans.png` and `part2_bsl_vs_csl_r2_all5scans.png` (all 5 repetitions).
- **Part 3 ([`figures/part3/`](figures/part3/)):** `part3_invivo_bsl.png` (anatomical ROIs and $T_{1\rho}$ maps for all 3 slices) and `part3_r2_maps.png` ($R^2$ maps).
- **Part 4 ([`figures/part4/`](figures/part4/)):** `part4_invivo_adiabatic.png` (anatomical ROIs and $T_{1\rho,\text{adiab}}$ maps for all 3 slices) and `part4_r2_maps.png` ($R^2$ maps).
- **Part 5 ([`figures/part5/`](figures/part5/)):** `part5_recovery_delay_trends.png` (delay curves for Vials 1–6 using the shared phantom ROIs) and `part5_recovery_delay_maps_all10scans.png` ($2\times 5$ maps across all 10 scans).
- **Appendix ([`figures/appendix/`](figures/appendix/)):** `slicer_manual_screenshots.png`, `appendix_medsam_anatomical_overlay.png`, and `appendix_medsam_vs_manual.png` (manual vs. MedSAM across all 6 *in vivo* scans).

## Dataset Notice

The raw Philips enhanced DICOM datasets (`part1` through `part5`) were provided by the course instructors and are not included in this repository. To run the scripts locally, place the course folders under `data/` using this layout:

```text
data/
├── part1/IM_*
├── part2/IM_*
├── part3/IM_*
├── part4/IM_*
└── part5/IM_*
```

The Philips DICOM loader (`code/common/loadPhillipsDicom.m`) and its private tag dictionary (`code/common/dicom-dict-philips.txt`) are included so rescaling works from any working directory.

## Requirements and Solver Notes

- **MATLAB** (tested on R2024b) with **Image Processing Toolbox** (`regionprops`, `bwboundaries`, `drawcircle`, `niftiread`).
- **Optimization Toolbox** (optional): Parts 1 and 2 (`code/common/reconstructT1rhoMap.m`) use `lsqcurvefit` when installed and automatically fall back to base MATLAB `fminsearch` otherwise. Parts 3 to 5 (`code/common/fit_t1rho_map.m`) use `fminsearch` with log-linear initialization. Both solvers produce numerically equivalent results across Parts 1 to 5 (maximum difference $\le 0.01\,\text{ms}$).
- **Statistics and Machine Learning Toolbox** (optional): used for the Wilcoxon signed-rank test (`signrank`) in `part1_fitting_comparison.m`; skipped cleanly if unavailable.

## How to Run

Open MATLAB in the repository root and run any script directly:

```matlab
run('code/part1/part1_fitting_comparison.m')
run('code/part2/part2_bsl_vs_csl.m')
run('code/part3/part3_invivo_bsl.m')
run('code/part4/part4_invivo_adiabatic.m')
run('code/part5/part5_recovery_delay.m')
```

`masks/phantom_rois_6vials.mat` is already included in the repository, so Parts 1, 2, and 5 reproduce the report tables without manually redrawing ROIs. Run `part3_invivo_bsl.m` and `part4_invivo_adiabatic.m` before `code/appendix/compare_manual_vs_medsam.m`.
