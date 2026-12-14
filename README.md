# Cardiac T1rho Mapping at 3T (AP3232)

MATLAB analysis pipeline for quantitative myocardial $T_{1\rho}$ mapping at 3T (TU Delft, AP3232 Medical Imaging Signals and Systems). The project covers phantom calibration on a T1MES phantom (Parts 1, 2, and 5) and *in vivo* left-ventricular mapping on a healthy volunteer (Parts 3 and 4).

## Repository Structure

```text
cardiac-t1rho-mapping-3t/
├── scripts/        # Analysis scripts for Parts 1-5, Slicer export, and MedSAM check
├── functions/      # Philips DICOM loader, dictionary, exponential fitters, vial detector
├── masks/          # Manual 3D Slicer NIfTI masks (Parts 3-4) and MedSAM 2-box masks
├── results/        # Summary CSV tables for Parts 3-5 and MedSAM comparison
└── figures/        # Figures generated for the final report
```

## Scripts

| Part | Script | Purpose | Key Outputs |
| :--- | :--- | :--- | :--- |
| Part 1 | `scripts/part1_fitting_comparison.m` | Compare 2P vs. 3P (+SAT) fitting on T1MES phantom (`B-SL`, 6 left myocardial vials) | `figures/part1_bars.png` |
| Part 2 | `scripts/part2_bsl_vs_csl.m` | Compare balanced (`B-SL`) vs. composite (`C-SL`) spin-lock modules | `figures/part2_maps.png`, `figures/part2_bars.png` |
| Part 3 | `scripts/part3_invivo_bsl.m` | Reconstruct *in vivo* 3P `B-SL` maps across 3 short-axis slices | `figures/part3_invivo_bsl.png`, `results/part3_metrics.csv` |
| Part 4 | `scripts/part4_invivo_adiabatic.m` | Reconstruct *in vivo* 3P adiabatic SL maps across 3 short-axis slices | `figures/part4_invivo_adiabatic.png`, `results/part4_metrics.csv` |
| Part 5 | `scripts/part5_recovery_delay.m` | Sweep recovery delay ($2\text{--}6\,\text{s}$) for adiabatic vs. non-adiabatic SL | `figures/part5_recovery_delay_trends.png`, `results/part5_metrics_myo6.csv` |
| Helper | `scripts/export_part3_for_slicer.m` | Export rescaled $\tau_{\text{SL}}=0\,\text{ms}$ DICOM frames to 2D NIfTI (Part 3) | `masks/slicer_part3/slice*.nii` |
| Helper | `scripts/export_part4_for_slicer.m` | Export rescaled $\tau_{\text{SL}}=0\,\text{ms}$ DICOM frames to 2D NIfTI (Part 4) | `masks/slicer_part4/slice*.nii` |
| Appendix B | `scripts/compare_manual_vs_medsam.m` | Cross-check manual 3D Slicer contours against zero-shot MedSAM (`2-box`) | `figures/appendix_medsam_anatomical_overlay.png`, `results/medsam_vs_manual_metrics.csv` |

Only the 6 left myocardium-mimicking T1MES vials are included in quantitative phantom statistics; the 3 right blood-mimicking vials are excluded.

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

The Philips DICOM loader (`functions/loadPhillipsDicom.m`) and its private tag dictionary (`functions/dicom-dict-philips.txt`) are included in `functions/` so rescaling works directly from any working directory.

## Requirements and Solver Notes

- **MATLAB** (tested on R2024b) with **Image Processing Toolbox** (`regionprops`, `bwboundaries`, `drawcircle`, `niftiread`).
- **Optimization Toolbox** (optional): Parts 1 and 2 (`functions/reconstructT1rhoMap.m`) use `lsqcurvefit` when installed and automatically fall back to base MATLAB `fminsearch` otherwise. Parts 3 to 5 (`functions/fit_t1rho_map.m`) use `fminsearch` with log-linear initialization. Both solvers produce numerically equivalent results across Parts 3 to 5 (maximum slice-mean difference $\le 0.01\,\text{ms}$).
- **Statistics and Machine Learning Toolbox** (optional): used for the Wilcoxon signed-rank test (`signrank`) in `part1_fitting_comparison.m`; skipped cleanly if unavailable.

## How to Run

Open MATLAB in the repository root and run any script directly from `scripts/`:

```matlab
run('scripts/part3_invivo_bsl.m')
run('scripts/part4_invivo_adiabatic.m')
run('scripts/part5_recovery_delay.m')
```

Run `scripts/part1_fitting_comparison.m` before `scripts/part2_bsl_vs_csl.m` to generate the shared 6-vial phantom ROI file (`masks/phantom_rois_6vials.mat`). Run `scripts/part3_invivo_bsl.m` and `scripts/part4_invivo_adiabatic.m` before `scripts/compare_manual_vs_medsam.m`.
