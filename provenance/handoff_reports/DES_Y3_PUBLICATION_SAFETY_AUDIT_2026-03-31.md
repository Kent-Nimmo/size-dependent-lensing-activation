DES Y3 publication-safety audit
Date: 2026-03-31

Verdict
- The current WSL TreeCorr production configuration is not publication-safe.
- The run should be restarted only after the DES Y3 weak-lensing source selection and response treatment are corrected.
- I stopped the live WSL production process after this audit rather than continue measuring on a non-publication source sample.

1. Exact production source group
- Live production source scan path:
  - `main()` -> `inspect_des_metacal_file(args.des_dir)` when `--engine treecorr` and `--max-sources` is unset.
  - `build_clean_treecorr_source_file(source_info, results_dir)` then reopens the same `data_group`.
- Code references:
  - `scripts/cc_des_y3_activation_test.py:469-583`
  - `scripts/cc_des_y3_activation_test.py:594-697`
  - `scripts/cc_des_y3_activation_test.py:2410-2519`
- The production code explicitly searches `["catalog/unsheared", "catalog", ""]` and selects `catalog/unsheared`.
- Production is reading only `catalog/unsheared` from the raw HDF5 file. It is not reading the whole file, and it is not using the sheared groups in the production source build.
- Runtime confirmation from the production stdout:
  - `Using group: 'catalog/unsheared'`
  - Logged in `C:\Users\kent\wsl_des_y3_treecorr_prod.out`

2. Publication-safe source counts for the actual production path
- Raw rows in exact production group `catalog/unsheared`: `399,263,026`
- Rows after `flags == 0`: `391,741,087`
- Rows after explicit finite filter on `ra/dec/g1/g2/weight`: `391,741,087`
- Rows removed by explicit finite filter: `0`
- Final source rows actually passed to TreeCorr: `391,741,087`
- Cross-check file:
  - `/home/kent-nimmo/work/des_y3_treecorr_file_smoke3/results/treecorr/des_y3_treecorr_sources_clean_summary.json`
  - Summary contents:
    - `n_total = 399263026`
    - `n_post_flag = 391741087`
    - `n_removed_nonfinite = 0`
    - `n_final = 391741087`

3. Metacal response used in production
- Exact means on the production sample (`catalog/unsheared`, after `flags == 0`):
  - `mean(R11) = 0.36957574267707166`
  - `mean(R22) = 0.37113726122119556`
  - production scalar `R = 0.5 * (mean(R11) + mean(R22)) = 0.3703565019491336`
- Code references:
  - `scripts/cc_des_y3_activation_test.py:429-466`
  - `scripts/cc_des_y3_activation_test.py:563-580`
  - `scripts/cc_des_y3_activation_test.py:637-638`
- Convention used by the current code:
  - divide the unsheared `e_1` and `e_2` columns by the scalar average of the diagonal per-object responses
  - this is a diagonalized mean `R_gamma` style correction on the broad `flags == 0` sample
- Why this is not publication-safe:
  - The DES Y3 shape-catalog paper states the total ensemble response is
    `<R> = <R_gamma> + <R_s>`
    where `R_s` is the selection response induced by the science-sample cuts.
  - The current production path never computes `R_s`, because it never applies the sheared-catalog selection workflow.
  - The raw file contains the standard metacal sheared groups:
    - `catalog/sheared_1p`
    - `catalog/sheared_1m`
    - `catalog/sheared_2p`
    - `catalog/sheared_2m`
    but the current production path does not use them.
  - The DES Y3 paper also says the typical diagonal shear-response elements are of order `~0.6` for DES galaxies, while the current production scalar is `0.3703565` on the broad flags-only sample.
- Judgment on `R = 0.3703565`:
  - It is internally consistent with the current code's convention on the current sample.
  - It is not the publication-safe DES Y3 weak-lensing response because the source sample is not the official selected sample and the selection-response term is omitted.

4. Lens-side documentation
- Exact lens file:
  - `/mnt/g/DES_Y3/DES_Y3_lens_catalogue.fits`
- Code references:
  - `scripts/cc_des_y3_activation_test.py:720-873`
  - `scripts/cc_des_y3_activation_test.py:876-990`
- Raw lens count: `151,492,219`
- After `extended_class_sof >= 2`: `151,492,219`
- After mass cut `10.0 <= log_mstar_bell03 < 12.0`: `112,533,079`
- After DES size cut `0.5 <= r_half_kpc <= 15.0`: `109,277,907`
- Exact columns present in the lens FITS:
  - `coadd_object_id`
  - `ra`
  - `dec`
  - `zmean_sof`
  - `zmc_sof`
  - `sof_cm_t`
  - `r_half_arcsec`
  - `r_half_kpc`
  - `log_mstar_bell03`
  - `mag_i`
  - `mag_g`
  - `mag_r`
  - `mag_z`
  - `g_minus_i`
  - `extended_class_sof`
- Exact columns used by the DES activation pipeline:
  - `ra`
  - `dec`
  - `r_half_kpc` -> `R_G_kpc`
  - `log_mstar_bell03` -> `log_Mstar`
  - `zmean_sof` -> `photo_z`
  - `extended_class_sof` -> `gal_flag`
- DES size definition used here:
  - `R_G = r_half_kpc`
  - This is the physical half-light radius in kpc.
- DES vs KiDS size definition:
  - DES here uses half-light radius in kpc (`r_half_kpc`).
  - KiDS in the earlier project uses an isophotal size proxy based on image axes, effectively `sqrt(A * B)` converted to kpc.
  - These are not the same size measurement pipeline.

5. Measurement settings relevant for publication
- Angular-bin construction:
  - `min_sep = 0.5 arcmin`
  - `max_sep = 30.0 arcmin`
  - `nbins = 15`
  - `bin_type = Log`
- Code references:
  - `scripts/cc_des_y3_activation_test.py:117-120`
  - `scripts/cc_des_y3_activation_test.py:306-311`
  - `scripts/cc_des_y3_activation_test.py:1684-1690`
- Exact angular-bin edges in arcmin:
  - `[0.5, 0.656921, 0.863091, 1.133967, 1.489854, 1.957434, 2.57176, 3.378889, 4.439329, 5.832581, 7.663094, 10.068102, 13.227903, 17.379386, 22.833781, 30.0]`
- Exact bin midpoints in arcmin:
  - `[0.573115, 0.752983, 0.989301, 1.299786, 1.707715, 2.243669, 2.947828, 3.872983, 5.088491, 6.685478, 8.783667, 11.540358, 15.162217, 19.92077, 26.172761]`
- Plateau extraction range:
  - `5.0 <= theta <= 30.0 arcmin`
- Plateau bins actually used:
  - midpoint bins `[5.088491, 6.685478, 8.783667, 11.540358, 15.162217, 19.92077, 26.172761]`
- This matches the script's intended DES/KiDS comparison design.
- Note:
  - the KDTree path uses `MAX_SEPARATION_ARCMIN = 32.0` only as a search radius buffer
  - the actual measured correlation bins still run only to `30.0 arcmin`

6. External publication check
- Official DES Y3 weak-lensing shape-catalog paper:
  - Gatti et al. 2021, MNRAS 504(3), 4312
  - https://academic.oup.com/mnras/article/504/3/4312/6211014
- Relevant statements from the paper:
  - The standard DES Y3 weak-lensing selection is described in Section 4.2.
  - The final number of objects passing that selection is `100,204,026`.
  - The total metacal response should be treated as
    `<R> = <R_gamma> + <R_s>`
    where `R_s` is the selection response.
- Comparison to current production source build:
  - Current production final source count: `391,741,087`
  - Official DES Y3 weak-lensing selected count: `100,204,026`
  - This mismatch is too large to treat as a harmless convention difference.

Final judgment
- The current production run must be restarted after fixing the source definition.
- The critical publication issue is on the source side, not the lens binning or TreeCorr measurement geometry.
- Specifically, the current run is not publication-safe because:
  - it uses a broad `flags == 0` unsheared metacal sample rather than the official DES Y3 weak-lensing selected sample
  - it does not apply the Section 4.2 DES Y3 weak-lensing selections
  - it uses only a mean diagonal `R11/R22` response term on that broad sample
  - it omits the selection-response contribution `R_s`
- The lens-side definition and the angular/plateau settings are internally consistent with the current project design, but the source-selection/response issue is sufficient by itself to invalidate the current production run for publication use.

Practical next step
- Rebuild the TreeCorr production source ingest around the official DES Y3 weak-lensing selection, then recompute:
  - raw source count
  - post-selection count
  - finite-filter count
  - `mean(R11)`
  - `mean(R22)`
  - total response treatment under the chosen publication convention
- Only then restart the full DES TreeCorr production run.
