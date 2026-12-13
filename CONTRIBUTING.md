# Contributing

Install in a Python 3.12 virtual environment or Conda environment (see
[docs/INSTALL.md](docs/INSTALL.md)), then run the unit test suite and dual-mode
peptide quickstart from the repository root:

```sh
python -B -m unittest discover -s tests -v
python examples/quickstart/run_quickstart.py --mode both --output-dir work/quickstart_check
```

For documentation or prose changes, keep scientific quantities in readable
Unicode plain text (e.g., `−COO⁻`, `+2 e`, `kcal/(mol Å²)`), verify all
internal Markdown links, and ensure no local or machine-specific paths appear
in committed files.

Report bugs or feature requests through
[GitHub Issues](https://github.com/CalzaAlessandro/supercharge-protein/issues).
