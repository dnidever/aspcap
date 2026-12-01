# aspcap

ASPCAP provides multi-order spectral data objects, external continuum
normalization, and element-abundance fitting with FERRE for HGE.

- [Spec1D objects](https://github.com/dnidever/aspcap/blob/main/docs/spectrum.rst): single or multiple orders, unequal chip
  lengths, masks, uncertainties, copying, and native-grid mapping.
- [External continuum normalization](https://github.com/dnidever/aspcap/blob/main/docs/continuum.rst): polynomial, spline,
  median, percentile, and model-ratio methods with diagnostics.
- [FERRE abundance fitting](https://github.com/dnidever/aspcap/blob/main/docs/quickstart.rst): fit an element using fixed
  global parameters and a supplied continuum.

## The ASPCAP workflow

ASPCAP (the APOGEE Stellar Parameters and Chemical Abundances Pipeline) compares observed spectra with synthetic spectral grids using FERRE. The workflow combines continuum normalization with two fitting stages: a global stellar-parameter fit and individual-element abundance fits.

1. **Prepare and normalize the spectrum.** Keep wavelengths, flux, uncertainties, and bad-pixel masks together, preserving separate orders or detector chips where appropriate. Estimate the continuum and divide both flux and uncertainty by it. Observations and models must use compatible normalization and wavelength conventions.

2. **Fit global stellar parameters.** Fit the usable spectrum jointly across a multidimensional synthetic grid. The planned HGE global fit has six free labels: effective temperature, surface gravity (log g), overall metallicity [M/H], alpha enhancement [alpha/M], carbon [C/M], and nitrogen [N/M]. Microturbulence is prescribed by a relation with log g rather than fitted as an independent parameter. These labels describe effects across the spectrum, including molecular absorption. The relation and its coefficients must be specified consistently with the synthetic grid; this overview does not prescribe a particular calibration.

3. **Fit individual elemental abundances.** Start from the global solution and hold all grid dimensions fixed except the abundance dimension, which is varied to fit the target element's abundance. Fit selected element-sensitive wavelength windows, with pixel weights emphasizing useful features and excluding unsuitable pixels. Alpha elements can use [alpha/M], carbon and nitrogen their respective coordinates, and other elements [M/H]. The coordinate is a proxy for the target element within its windows: changing an alpha or metallicity coordinate changes multiple elements in the synthetic grid. Convert the fitted coordinate to [X/H] according to the grid's abundance convention and the fixed global labels.

   We are also developing an alternative called mini-grids. Each mini-grid adds a dedicated seventh dimension to the six global stellar labels, varying the abundance of a single target element. During that element's abundance fit, the six global labels are held at their global-fit values and only the dedicated element-abundance dimension is varied. This provides an element-specific fitting coordinate instead of using the shared alpha or metallicity coordinate as a proxy.

See the [DR17 ASPCAP description](https://www.sdss4.org/dr17/irspec/aspcap/) for the survey workflow and its grid-dependent choices.

### Matching the instrumental LSF

`aspcap.lsf` derives wavelength-dependent additional convolution kernels to
match a Gaussian-preconvolved synthetic grid to a selected apStar flux row.
It reads the new APOGEE DRP `LSF TABLE` directly, without importing DRP or Doppler,
and provides validation masks, diagnostic plots and FERRE `LSF=12` export.
The synthetic grid must use exactly the same wavelength array and declared
Gaussian broadening. See [LSF matching](docs/lsf-matching.rst) and
[the runnable example](examples/derive_grid_kernel.py). The production Gaussian
width is still under evaluation; `Grid.fit` does not apply this matching automatically.

### What this package currently provides

This HGE package provides Spec1D objects, external continuum estimators, a Grid interface for FERRE interpolation and fits with multiple free labels, and fit_abundance plus a command-line interface for individual-element fits. A global fit can be performed with Grid.fit using a suitable supplied grid. Pipeline now coordinates normalization, global fitting, and the configured element fits for one prepared spectrum. Grids, starting parameters, and continuum settings are supplied explicitly; apStar FITS and prepared CSV readers are provided, while automatic survey grid selection is not. Batch methods process lists of spectra.

The fit_abundance interface accepts supplied global parameters and a fixed continuum. It supports element-specific fractional pixel weights, inclusive wavelength windows, or both. Bad pixels receive zero weight; FERRE combines the remaining weights with measurement uncertainties. Pipeline element configurations support the same prescriptions. External normalization is separate from FERRE's internal continuum controls.

Install the latest release from PyPI with:

```sh
python -m pip install --upgrade aspcap
```

The spectrum and continuum modules do not need a FERRE executable or Doppler
model files. FERRE is installed automatically as a dependency of ASPCAP
starting with version 0.2.1. See the [Installation guide](https://aspcap.readthedocs.io/en/latest/installation.html)
for platform support and verification.

### Element windows and weights

Use **one file per element** with two columns, wavelength and weight. Positive
weights define the windows and their relative importance; zero excludes a
pixel. No separate window file is required.

```python
from aspcap import windows

_, weights = windows.load_weights("Mg_weights.txt", wavelength=grid.wavelengths)
fit = grid.fit(spec, start=parameters, free_labels="ALPHA", weights=weights)
```

The label and abundance conversion depend on your grid. Original DR17 weights
are bundled (`windows.load_dr17("Mg")`). Legacy one-column weights and simple
interval files are also supported. See the
[Element Windows and Weights guide](https://aspcap.readthedocs.io/en/latest/element-windows.html)
for file formats, conversion, and fitting examples. Both `Grid.fit_abundance` and pipeline element configurations accept the
loaded fractional weights.

## Try the worked example

Install Python 3.9 or later; installing ASPCAP also installs FERRE.
The example was verified with FERRE 5.1.3. From the repository checkout, run:

```sh
python -m pip install -e .
aspcap abundances examples/one-star.json --output abundance.csv --pixels pixels.csv
```

If `ferre` is outside your PATH, add `--ferre /path/to/ferre`. The example
uses a synthetic spectrum and a toy grid. Expect a raw `ALPHA` coordinate of
about 0.20 and a reported `[Mg/H]` of about −0.05, using four pixels and fixed
`METALS = -0.25`. The pixel CSV shows the normalized flux, uncertainty, model,
and whether each pixel was used. Add `--keep-runs` to inspect FERRE's input
files after a successful fit. A failed fit keeps its files and reports their
location.

## Run your own fit

1. Copy [one-star.json](https://github.com/dnidever/aspcap/blob/main/examples/one-star.json) and point it to your inputs.
   Relative paths are resolved from the configuration file. Supply the global
   fit as a dictionary with one starting value per grid label.
2. Supply a spectrum CSV with `wavelength,flux,error,continuum` columns. The
   spectrum must already be on the native rest-frame grid in the library's
   wavelength units and air/vacuum convention. Give flux and one-sigma error
   in the same units as the positive global continuum. The wrapper divides
   both by that continuum and holds it fixed during the fit.
3. Copy [mg.json](https://github.com/dnidever/aspcap/blob/main/examples/mg.json) and set the species, the one free grid label,
   and one or more inclusive wavelength windows. Overlapping windows still
   give each pixel weight one. Nonfinite flux and nonpositive or nonfinite
   uncertainties get zero weight. Use `add_labels` to list any fixed logarithmic
   coordinates to add to the fitted coordinate to report `[X/H]`. Leave it empty
   if the fitted coordinate is already `[X/H]`. Verify this mapping and the
   wavelength windows against the scientific conventions of your grid.

The Grid interface accepts FERRE ASCII, binary, and formatted direct-access
libraries, including PCA compression, multiple spectral segments, transposed
storage, and sparse coordinate tables. FERRE reads the original payload and
reconstructs model flux; ASPCAP reads the output geometry from the headers.
See the [grid guide](https://aspcap.readthedocs.io/en/latest/grid.html) for formats
and explicit access controls. The fit uses linear interpolation. The reported error is conditional on the
fixed global parameters and continuum. The reduced χ² column comes from FERRE.

## Run the pipeline

```python
from aspcap import Pipeline

pipeline = Pipeline(grid=grid, elements=element_config, continuum=continuum_options)
result = pipeline.fit(spectrum, initial=initial_parameters)
print(result.parameters, result.abundances, result.flags)
```

See the [Pipeline guide](https://aspcap.readthedocs.io/en/latest/pipeline.html)
for a complete example, intermediate results, and failure handling.

## Use from Python

```python
from aspcap import Grid

grid = Grid.read("examples/toy-grid.dat")
result, pixels = grid.fit_abundance(
    wavelength, flux, error, continuum,
    {"ALPHA": 0.0, "METALS": -0.25},
    star_id="my-star", species="Mg", label="ALPHA",
    windows=[(15002, 15005)], add_labels=["METALS"],
)
```

Pass the four CSV columns as sequences. `result` is a dictionary and `pixels`
iterates over the diagnostic rows.

From ASPCAP 0.3.0, `grid(parameters)` returns a `Spec1D` model; batches return lists of
spectra. Use `as_dict=True` for the earlier wave/flux dictionary.
`grid.fit(spec, start=...)` accepts a prepared `Spec1D`, using its errors and
mask and checking its native wavelengths. Separate flux/error arrays still work.

The FERRE protocol lives in `aspcap/ferre.py`, the abundance logic in
`aspcap/abundances.py`, and file input and output in `aspcap/cli.py`. Run
`python -m unittest discover -s tests -v` for the tests. Set
`ASPCAP_TEST_FERRE=/path/to/ferre` to include the integration test if FERRE
is outside your PATH.

## Documentation

The [user guide](https://github.com/dnidever/aspcap/blob/main/docs/index.rst) includes a quickstart, input reference,
[Spec1D guide](https://github.com/dnidever/aspcap/blob/main/docs/spectrum.rst), [continuum methods](https://github.com/dnidever/aspcap/blob/main/docs/continuum.rst), and
Python API. The repository includes Read the Docs build configuration. To
preview the guide locally after installing ASPCAP:

```sh
python -m pip install -r docs/requirements.txt
python -m sphinx -W -b html docs docs/_build/html
```


The full-wavelength APOGEE DR17 M-giant test grid and detector weights are
included in ASPCAP installations.

See the [Grid walkthrough](https://github.com/dnidever/aspcap/blob/main/docs/grid.rst#fit-the-full-apogee-dr17-wavelength-grid)
for an example using the installed files.


## Multi-order spectra and external continuum fitting

`Spec1D` follows Doppler's `(pixels, orders)` layout, accepts unequal-length
orders, preserves masks/metadata, and can map detector chips back to a native
wavelength grid. It imports no Doppler fitting code or model loaders. Existing
Doppler objects can be used directly with the continuum functions.

```python
from aspcap import Spec1D, continuum

spec = Spec1D(flux_orders, wave=wavelength_orders, err=error_orders)
result = continuum.fit(spec, method="chebyshev", degree=4)
normalized = result.apply(spec)  # independent copy
```

Choose the estimator with `continuum.fit(spec, method=...)`:

| Method | Useful options | Defaults |
|---|---|---|
| `chebyshev` / `polynomial` | `degree`, `weighted`, `clip` | Degree 4, unweighted, no clipping |
| `spline` | `degree`, `smoothing`, `weighted`, `clip` | Degree 3, noise-based smoothing |
| `median` | `window`, `mode` | 151 pixels, mirror edges |
| `percentile` | `percentile`, `bins` | 90th percentile, 20 bins |
| `model_ratio` | `model`, `window`, `ratio_bounds`, `mode` | Model required; 151 pixels; ratios 0.1–10 |

Methods operate independently per order. Use `result.fit_mask`, `result.flags`,
`result.parameters`, and `result.settings` to inspect the estimate. Invalid
orders raise an error by default; `on_failure="mask"` returns flagged, masked
results instead. `result.apply(spec)` returns a copy; `inplace=True` updates the
input explicitly. All normalization here is outside FERRE. Applying a
continuum rescales both flux and error; it does not include uncertainty in the
continuum estimate. See [the spectrum guide](https://github.com/dnidever/aspcap/blob/main/docs/spectrum.rst),
[the continuum guide](https://github.com/dnidever/aspcap/blob/main/docs/continuum.rst), and the runnable
[example](https://github.com/dnidever/aspcap/blob/main/examples/spectrum_continuum.py). The core design is adapted from
[Doppler Spec1D](https://github.com/dnidever/doppler/blob/6e165f87c6d766eff6eaa1fbee2c82be5bb30cc0/doppler/spec1d.py);
its MIT notice is retained in `LICENSE-DOPPLER`.

### Optional parameter ties

`Grid.fit`, `Grid.fit_abundance`, and pipeline configurations accept explicit
parameter ties. For example, `ties={"ALPHA": {"METALS": -1.0}}` changes ALPHA
by minus the change in METALS, preserving [alpha/H] for that grid convention.
No ties are applied by default. Absolute affine relations are also supported;
see the [grid guide](https://aspcap.readthedocs.io/en/latest/grid.html#optional-parameter-ties).

### Pipelines described in text files

`PipelineRecipe` runs an ordered ASCII JSON recipe. Steps can prepare a
spectrum, normalize it, supply initial labels, compare multiple fit starts or
compatible grids, refine the continuum and fit again, then measure elements.

```sh
aspcap run examples/pipeline-basic.json examples/pipeline-spectrum.csv --output result.json
```

The basic example is runnable from a checkout; recipe and test files are also
included under `aspcap/data/recipes` after installation.
`examples/pipeline-dr17-style.json` is an editable template with the archived
DR17 masks, 24 attempted species, and abundance ties. It requires production
grids and label/start adjustments. It approximates the fitting stages and does
not reproduce all historical FERRE settings, survey selection, or calibrations.
See [Text Pipeline Recipes](https://aspcap.readthedocs.io/en/latest/pipeline-recipes.html).

### Many spectra

```python
items = pipeline.fit([spec1, spec2])
stage_items = pipeline.normalize([spec1, spec2])
recipe_items = recipe.fit([spec1, spec2], stop_after=4)
```

Results stay in input order; each item has `value`, `error`, `star_id`, and
`success`. Processing is serial and failures are isolated per spectrum.

```sh
aspcap run pipeline.json "star1.fits,star2.fits" --output results.json
aspcap run pipeline.json @spectra.txt --output results.json
```

List files contain one path per line, relative to the list file. Use
`--fits-row` to select the actual apStar row, and `--stop-after` to execute a
recipe prefix. See [Batch Processing](https://aspcap.readthedocs.io/en/latest/batch.html).

### Browse and download production grids

```sh
aspcap grids list --family M-giant --synthesis synspec-nlte --instrument apogee-n
aspcap grids download dr17-synspec-nlte-apogee-n-mg-a --dry-run
aspcap grids download dr17-synspec-nlte-apogee-n-mg-a --directory grids
```

```python
from aspcap import Grid, grids

choices = grids.available(family="M-giant", synthesis="synspec-nlte")
header = grids.download(choices[0]["id"], directory="grids")
grid = Grid(header)
```

The catalog includes 162 verified DR17 bundles with source metadata and sizes.
Production grids can require many GB; use `info` or `--dry-run` to inspect a
selection. Downloads preserve complete file sets, resume interrupted transfers,
and verify cached files. See [Browse and Download Grids](https://aspcap.readthedocs.io/en/latest/grid-downloads.html).

### Derived six-label giant grid

The HGE grid builder combines the DR17 M- and GK-giant Synspec NLTE APOGEE-N
LSF-a libraries, covering 3000–5500 K and ending at raw log g=3. It retains
85 temperature/gravity combinations, prescribes microturbulence from the new
DR17 RGB relation, and stores 673,200 spectra in sparse NODEFILE format.
The adopted grid uses 105 shared PCA components per block; its coefficient file is approximately 3.16 GiB and is not bundled in the package.
See [Reduced HGE Giant Grid](https://aspcap.readthedocs.io/en/latest/hge-giant-grid.html)
and `examples/hge-giant-grid` for the node list and reproducible builder.

Reusable PCA training and compression are available through `aspcap.PCABasis`.
It supports raw spectra, streaming batches, and recompression from existing
PCA coefficients. See the [PCA compression guide](https://aspcap.readthedocs.io/en/latest/pca-compression.html)
and `examples/hge-giant-grid/recompress_ferre.py`.

Download the adopted HGE grid from the [Google Drive release folder](https://drive.google.com/drive/folders/1h4xmyQoyWUpuAnaJu-75_YtOw7m4Aab5).
Keep the `.hdr`, `.nodes`, and `.unf` files together and verify `SHA256SUMS`.
The shared folder includes source provenance, the PCA basis and validation reports.

In ASPCAP 0.7.0 and later, open the initial versioned test grid with
automatic download, verification, and offline cache reuse:

```python
from aspcap import Grid

grid = Grid.from_download("hge-giants-test-v1")
spectrum = grid({"TEFF": 4500, "LOGG": 1.5, "METALS": -0.5,
                 "C": 0, "N": 0, "O Mg Si S Ca Ti": 0})
```

Or download from the command line: `aspcap grids download hge-giants-test-v1`.
The first download is about 3.20 GiB. Direct disk access is the default; no
Google sign-in is needed. This is the APOGEE-N **LSF-a** test version, with
105 shared PCA components per block. Later versions will have distinct IDs.
