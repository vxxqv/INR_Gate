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

## Example

Run the README's `synthetic-demo` command with `configs/synthetic_demo.toml` and a new output directory.

Use only synthetic examples in issues, tests and attachments. The package is research software and its outputs do not guide treatment.

For the full workflow and project context, see the [README](../README.md).
