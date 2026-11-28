# Verify the project and inspect an example

## Install and check

From the repository root, use Python 3.12. A fresh virtual environment keeps the check independent of other projects.

```bash
python -m venv .venv
# macOS or Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m unittest discover -s tests -v
```

The archive check parses the deposit metadata and bundled Python source, and checks for the license, citation, and archive guide.

## Example

Inspect the versioned [Zenodo record](https://doi.org/10.5281/zenodo.22065858) for the archived publication files and citation information.

Identify the release and affected file in reports about the archive. The software license covers project-authored code.

For the full workflow and project context, see the [README](../README.md).
