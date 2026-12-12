# Changelog

## Unreleased

- Add `aspcap.rbf.fit_apstar`: a blind RBF fit of an apStar row, with the LSF from the file's `LSF TABLE`, and
  `StartLibrary.from_spectra` so the start library's model spectra are computed once and reused across stars.
- Add installation checks: `aspcap check mock` / `aspcap.rbf.check_mock` (mock apStar spectra with known labels
  and abundances) and `aspcap check real` / `aspcap.rbf.check_real` (a DR17 M67 giant, shipped in
  `aspcap/data/checks`, against a stored hge-rbf-v0.3 reference fit); see `docs/checks.rst`.

- Add `aspcap.rbf`: a FERRE-free spectral model built on an irregular synthetic grid. A PCA-compressed cubic RBF
  core over six labels plus an RBF-interpolated element response expansion (quadratic, cubic/quartic and pair
  terms) for individual elements; regions split at C/O = 1 with blended Teff bins.
- Add on-the-fly LSF convolution and resampling in one sparse matrix (Gaussian, APOGEE Gauss-Hermite, sampled
  LSFs and apStar matching kernels), and a bounded Levenberg-Marquardt fitter of labels, all element offsets and
  a per-chip continuum (Chebyshev by variable projection, or running mean), with blind starts and Spec1D input.
- Add `aspcap.airvac` (Ciddor air/vacuum conversion), so air-wavelength spectra are converted, not rejected.
- Add `aspcap.rbf.fetch_model` and the pinned `hge-rbf-v0.1` model release (16 elements, 2800-5500 K).
- Document the RBF model and the HGE irregular grid; add the grid synthesis and model-building scripts under
  `examples/rbf/grid` as a record.

- Add `aspcap.lsf` for matching Gaussian-preconvolved synthetic grids to
  row-specific apStar LSFs, including subpixel validation, masks, diagnostic
  plots, NPZ persistence and wavelength-dependent FERRE `LSF=12` export.
- Read packed apStar LSF coefficients without importing APOGEE DRP or Doppler.
- Add a kernel-preparation example and LSF matching documentation. Pipeline
  installation of the exported kernels and masks remains explicit.

## 0.7.0 — 2026-11-09

- Add `Grid.from_download` and the pinned `hge-giants-test-v1` catalog entry, with anonymous Google Drive downloads, progress, safe resume, publisher checksum verification and offline cache reuse. The loader defaults to direct disk access.
- Add reusable blockwise `PCABasis` training and recompression, including existing nonorthogonal PCA representations and streaming batches.
- Expand grid handling for sparse/nonuniform and PCA libraries, Spec1D inputs and outputs, element weights and parameter ties.
- Add multi-order Spec1D data, external continuum normalization, pipeline recipes and batch processing.
- Bundle DR17 element-window weights, custom weight/window readers and a catalog of production libraries.
- Expand documentation for observed spectra, grids, LSF, FERRE, fitting, pipelines, PCA and installation. Include reproducible HGE grid builders and validation examples.

The multi-gigabyte HGE test grid is downloaded separately; it is not bundled in the Python wheel. Its source is DR17 Synspec NLTE APOGEE-N LSF-a, with a prescribed raw-gravity microturbulence relation and 105 shared PCA components per block. It remains an initial test library.
