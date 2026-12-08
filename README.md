# INR-Gate

[![Repository checks](https://github.com/vxxqv/INR_Gate/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/vxxqv/INR_Gate/actions/workflows/tests.yml)

[Verification and examples](docs/verification.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md)

[Latest research release](https://github.com/vxxqv/INR_Gate/releases/latest) · [Zenodo archive (all versions)](https://doi.org/10.5281/zenodo.21955068)

The [original v1.0.0 archive](https://doi.org/10.5281/zenodo.21955069) is the source of the original figure simulations. The v1.0.1 patch corrects the marker-derived tumor-fraction bound without changing the figure simulation outputs.

Python reference code for the Informative-Negative Rechallenge Gate (INR-Gate), a statistical simulation framework for interpreting a plasma ctDNA result with no covered anti-EGFR resistance SNV/indel detected in metastatic colorectal cancer.

## Important scope

This repository contains deterministic synthetic data only. It does not contain patient-level CHRONOS data, estimate treatment benefit, make treatment recommendations, or establish clinical validation. The implementation supports only SNV/indel mutant-molecule observations; CNVs, amplifications, fusions, structural variants, MSI, methylation, expression, and raw-read-depth proxies are outside its certificate scope.

## Run the synthetic demonstration

Python 3.11 or newer is required.

```bash
python -m venv .venv
# Windows: .venv\\Scripts\\activate
# macOS/Linux: source .venv/bin/activate
python -m pip install -e .
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m inrg synthetic-demo --config configs/synthetic_demo.toml --output-dir synthetic_run
```

To regenerate the four composite simulation figures, run:

```bash
python -m inrg figures --config configs/synthetic_demo.toml --output-dir figure_run
```

## License

The [MIT License](LICENSE) covers project-authored source code and its software documentation. Synthetic examples retain their existing attribution and scope.
