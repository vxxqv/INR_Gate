# Verify the project and inspect an example

## Install and check

From the repository root, use Python 3.11. A fresh virtual environment keeps the check independent of other projects.

```bash
python -m venv .venv
# macOS or Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -e .
python -m unittest discover -s tests -v
```

The tests check the certificate inputs, analytical bounds and synthetic output. Generate optional figures with the `figures` extra installed.

For anchor-derived tumor fraction, provide one row for every anchor fixed in advance for that specimen, including
zero-support or QC-failed anchors. Do not supply a detected-only list. The tumor-fraction error budget is divided
by the full set size before filtering. Failed anchors do not contribute a bound, but their share is not reallocated.
Duplicate or blank anchor IDs prevent the derivation. The high-depth regression checks the Clopper–Pearson bound
against an independent numerical reference for both 4,000 and 10,000 molecules.

The original v1.0.0 archive is the frozen source of the manuscript figures. Its figure generator uses specified
tumor-fraction inputs rather than deriving them from observed anchor counts, so the anchor correction does not
change the plotted data.

## Example

Run the README's `synthetic-demo` command with `configs/synthetic_demo.toml` and a new output directory.

Use only synthetic examples in issues, tests and attachments. The package is research software and its outputs do not guide treatment.

For the full workflow and project context, see the [README](../README.md).
