# HrtProp_FD2026 — Fourier-demodulation analysis of Hartmann patterns

MATLAB code accompanying the article *Wavefront sensing for highly focusing extreme ultraviolet optics* (M. Ruiz-Lopez et al.).

`HrtProp_FD2026` retrieves the intensity, the wavefront slopes and the Zernike coefficients from a single Hartmann pattern (Hartmanngram) by Fourier demodulation. It works with any Hartmann or Shack-Hartmann sensor with a square grid of holes or lenslets. The code:

- does **not** need to assign each spot to a reference spot, so it can be used without a reference pattern, or with a reference of a different divergence;
- obtains the Zernike coefficients by a **direct modal fit** of the analytic Zernike derivatives to the demodulated slopes, with no slope integration, so there are no boundary errors;
- handles **obscured and segmented pupils**, such as the three sectors of a Schwarzschild objective, because the fit uses only the measured pupil points.

No MATLAB toolboxes are required.

## Contents

| File | Purpose |
|---|---|
| `HrtProp_FD2026.m` | Main function: analysis of any Hartmann pattern |
| `run_HrtProp_example.m` | Example: how to set the sensor parameters and run the analysis |
| `HaPro/` | Sub-algorithms used by the main function and the scripts (see below) |
| `fig_fd_validation_gauss.m` | Validation, stage 1 (paper Fig. S1): synthetic pattern with localized bumps, demodulation + `cos_s2p` integration |
| `fig_fd_validation_circ_annu.m` | Validation, stage 2 (paper Fig. 2, Table S1): known Zernike wavefront, circular and annular pupil, direct modal fit vs. `cos_s2p` |
| `fig3_fl24_compare.m` | Paper Fig. 3 and Table 3: comparison with the centroid method (MrBeam) at FLASH FL24 |
| `fig9_schwarzschild.m` | Paper Fig. 9: Schwarzschild objective, four sensor positions, ten shots each |
| `fig10_pmma_propagation.m` | Paper Fig. 10: PMMA imprints vs. scalar (Debye) propagation of the measured pupil |

### Sub-algorithms (`HaPro/`)

| File | Description | Author |
|---|---|---|
| `CosBell.m` | Raised-cosine window (spectral window of the demodulation, test bumps) | E. N. Ribak |
| `unwrapc.m` | 2D phase unwrapping starting from the centre | E. N. Ribak |
| `cos_s2p.m` | Slope-to-phase integration with a cosine transform (Neumann boundary condition); used only for comparison | E. N. Ribak |
| `bwconncomp_fast.m` | Connected components (8-connectivity), replaces the Image Processing Toolbox function | M. Ruiz-Lopez |
| `findpeaks.m` | Simple peak finder, replaces the Signal Processing Toolbox function (used by the validation scripts) | M. Ruiz-Lopez |
| `ZernikeCalc.m` | Zernike polynomials on a grid | R. W. Gray and J. M. Howard (third party, see below) |
| `readSPE.m` | Reader for Princeton Instruments .SPE files | C. Hall (third party, see below) |

## Quick start

```matlab
addpath(pwd); addpath(fullfile(pwd, 'HaPro'));
P = struct('pixel_um', 13.5, 'pitch_um', 150, 'l_um', 45e3, 'wl_nm', 13.5);
R = HrtProp_FD2026('my_hartmanngram.SPE', '', P);   % '' = no reference
disp(1e3 * R.c_modal)                                % Zernike coefficients [nm]
```

See `run_HrtProp_example.m` for a complete example.

## Main parameters (`P` struct)

| Field | Default | Meaning |
|---|---|---|
| `pixel_um` | 7.4 | Camera pixel size [µm] |
| `pitch_um` | 250 | Pitch of the Hartmann plate [µm] |
| `l_um` | 199953 | Distance Hartmann plate – camera [µm] |
| `wl_nm` | 13.5 | Wavelength [nm] |
| `refmode` | `'calibrated'` | `'calibrated'`: divide out the demodulated reference (removes the sensor aberrations); `'carrier'`: use only the carrier frequencies of the reference; `'none'`: no reference |
| `mask_mode` | `'intensity'` | Pupil from the demodulated intensity (`'intensity'`) or from the modulation of both side lobes (`'modulation'`, recommended for segmented pupils with diffuse light between the sectors) |
| `mask_frac`, `mod_frac` | 0.15, 0.3 | Thresholds of the two pupil masks |
| `erode_pitch` | 1 | Erosion of the pupil mask, in spot pitches |
| `unwrap` | `true` | Phase unwrapping; set `false` when the carrier phase stays within ±π |
| `R_mm` | `[]` | Zernike unit-circle radius at the plate [mm]; `[]` = circumscribed circle of the pupil |
| `R_theta` | `[]` | Unit circle fixed in angle seen from the focus: R = `R_theta` × d′ (for comparing different distances) |
| `do_cos` | `true` | Also compute the `cos_s2p` integration (comparison only) |

Outputs (struct `R`): intensity `I`, pupil `mask`, slopes `sx`, `sy` [rad], Zernike list `names`/`nm`, coefficients `c_modal` [µm] (OSA/ANSI normalisation), wavefront `W_modal` [nm, without piston, tilt and defocus], and `info` (carriers, magnification, distance focus–plate `d_from_m_mm`, unit-circle radius, …).

## What is (and is not) measured without a reference

- Defocus, and the 0° astigmatism caused by different magnifications along x and y, are absorbed by the carrier frequencies. The focus–plate distance d′ is obtained instead from the magnification of the pattern, m = 1 + l/d′.
- Tip and tilt are only defined modulo one pitch and are not evaluated.
- Deviations of the hole grid from a regular grid (sensor aberrations) appear in the result. With a collimated or weakly divergent beam they affect only defocus and astigmatism, and a single reference pattern of any divergence removes them (`refmode = 'calibrated'`). In strongly divergent beams (NA ≈ 0.2), angle-dependent effects of the sensor also produce coma, trefoil and spherical aberration; they are only removed by a reference with the same numerical aperture (see the article, Section 3).

## Data

The measured data used in the article (FLASH FL24, Schwarzschild objective at FLASH2, PMMA micrographs) are not part of this repository; they may be obtained from the authors upon reasonable request. The scripts `fig3_fl24_compare.m`, `fig9_schwarzschild.m` and `fig10_pmma_propagation.m` take the file names as arguments or use default paths at the top of each script; adapt them to the location of the data. The validation scripts generate their own synthetic data and run without any input.

## Third-party code

- `HaPro/ZernikeCalc.m`: © 2011–2013 R. W. Gray and J. M. Howard, distributed through MATLAB Central File Exchange.
- `HaPro/readSPE.m`: C. Hall (2012), distributed through MATLAB Central File Exchange.

Please respect the licences of these files; they are included here unchanged, only for convenience.

## Citation

If you use this code, please cite the article (reference to be completed after publication).

## Licence

<!-- to be chosen by the authors, e.g. BSD-3-Clause or MIT -->
