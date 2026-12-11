# Automated XRD Analysis

Version 0.2.0 — initial implementation for isolated diffraction peaks.

## Installation

Use Python 3.10+ in a virtual environment.

```bash
git clone https://github.com/pauloernestom/automated-xrd-analysis.git
cd automated-xrd-analysis
python -m pip install -e ".[dev]"
python data/generate_synthetic.py
pytest -q
```

Open notebooks/01_synthetic_analysis.ipynb in VS Code and select the environment as the Jupyter kernel.

## Example

```python
from xrd_analysis import load_pattern, analyze
x, y = load_pattern("data/synthetic.csv", delimiter=",", skiprows=1)
results = analyze(x, y, prominence=50, half_window=1.0, wavelength=1.5406)
print(results)
```

## Method

Inputs are increasing 2theta in degrees and intensity. A rolling 20th percentile (101 points) estimates the baseline for peak detection. Each detected peak is fitted independently to a height-normalized pseudo-Voigt profile plus a local linear baseline using bounded nonlinear least squares. The output includes center, height, FWHM, Lorentzian mixing fraction, approximate center standard error, d-spacing in angstroms and local residual RMSE. Bragg's law assumes first order diffraction. Adjust wavelength, prominence and window for the instrument and sampling.

## Numerical validation

The deterministic synthetic example contains three separated peaks at 14.1, 28.4 and 40.5 degrees with FWHM 0.24, 0.32 and 0.28 degrees. Acceptance thresholds: center error below 0.01 degrees, FWHM error below 0.02 degrees and local RMSE below 4 intensity units. Tests also cover Bragg's law, profile half maximum, CSV round-trip and invalid angles/order. GitHub Actions is configured to run tests and execute the notebook on Python 3.10–3.12.

## Limitations

Synthetic validation is not experimental validation. Independent peak fitting is unsuitable for strongly overlapping reflections; the baseline window is sampling dependent. Covariance-derived errors are approximate and exclude calibration and systematic uncertainties. Fit failures may raise exceptions. No instrumental broadening correction, phase identification, lattice refinement or GSAS-II integration is implemented yet. Synthetic peak positions are illustrative, not a phase reference.

## Experimental analysis (0.2.0)

Use `from xrd_analysis.experimental import read_pattern, read_area_ascii, integrate_area, read_bitmap` for XY, PANalytical CSV, Bruker RAW4 text, profile ASCII text, 2D ASC, BMP and the specific HDF5 entry/data layout. ASC integration sums selected gamma rows; it is not a reciprocal-space or solid-angle correction. BMP is display only. HDF5 layouts other than the documented layout are not supported.

Use `from xrd_analysis.wh import fit_reflections, williamson_hall, adjust_angles`. Select isolated reflections of the same phase. Widths are FWHM in degrees; wavelength is Å; size is nm; strain is dimensionless. Regression uses 4 sin(theta). Instrumental widths are optional, with Gaussian or Lorentzian correction only; uncorrected results are apparent size/strain. Negative intercept gives NaN size. Mixed-profile deconvolution is not implemented. Inspect fit quality and exclude overlapping peaks before regression.

Use `from xrd_analysis.lattice import read_cell` to read CIF cell parameters and uncertainties (None if absent). See notebooks/02_experimental_wh.ipynb. Experimental files remain local and are not published.

## Roadmap

- [x] Basic text import, peak detection, fitting and d-spacing.
- [x] Deterministic synthetic generator, example notebook and regression tests.
- [ ] Improve fit diagnostics, overlapping peaks and uncertainty handling.
- [ ] Add reference phase matching and instrument calibration.
- [ ] Integrate GSAS-II and validate against licensed experimental datasets.

Maintainer: Paulo Ernesto Marchezi, PhD. See LICENSE.


