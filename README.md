# Automated XRD Analysis

> **Status: planned / documentation only.** No implementation or validated results are claimed yet.

## Objective

Build reproducible diffraction analysis for semiconductor thin films and powders.

## Planned technology stack

NumPy, SciPy, pandas, Matplotlib, GSAS-II (optional).

## Initial scientific case study

Synthetic patterns with known peak centers, widths and noise; openly licensed experimental patterns later.

## Development roadmap

- [ ] **M1:** Import XY/CSV data and validate units.
- [ ] **M2:** estimate background and detect peaks.
- [ ] **M3:** fit pseudo-Voigt profiles with uncertainty.
- [ ] **M4:** calculate d-spacings and compare candidate phases.
- [ ] **M5:** integrate GSAS-II and document instrument calibration.

## Scientific validation and acceptance criteria

Recover synthetic peak parameters within predefined tolerances; report residuals and uncertainty; distinguish peak matching from quantitative phase refinement.

## Proposed repository structure

```text
src/          # reusable implementation
notebooks/    # executable examples and explanations
tests/        # numerical and software regression tests
data/         # small synthetic or licensed inputs and provenance
examples/     # reproducible workflows
docs/         # methodology and validation notes
```

## Reproducibility

The first implementation milestone will establish installation instructions, dependency versions, example inputs and test commands. Notebooks will support VS Code/Jupyter. Record units, random seeds where applicable, numerical settings and data provenance. Do not commit credentials, confidential research data or large generated outputs.

## Planned deliverables

A documented runnable workflow, automated tests, a reproducible case study and a versioned release with clearly stated scientific limitations.

## Maintainer

Paulo Ernesto Marchezi, PhD — [scientific computing portfolio](https://github.com/pauloernestom).

See the repository LICENSE for licensing terms.
