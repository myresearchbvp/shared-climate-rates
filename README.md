# Financing local biodiversity safeguards in shared climate payment schemes

The analysis covers 87,644 land units in 23 EU countries. The national coefficients come from [Hawthorne et al. (2026)](https://doi.org/10.5061/dryad.b2rbnzsvt). Both input parts are included.

[Open the CPU notebook in Colab](https://colab.research.google.com/github/myresearchbvp/shared-climate-rates/blob/main/notebooks/reproduce.ipynb) and run both cells. The download includes the national accounts, certificates, figures and the revision used.

## Local use

Use Python 3.11 or 3.12 with NumPy and Matplotlib. Give each run a new output directory.

```sh
python -m pip install -r requirements.txt
python code/reproduce.py --quick --output quick_results
python code/reproduce.py --output core_results
python code/reproduce.py --full --output full_results
```

Choose one run after installation. Quick checks the data, certificates and offers. Core also repeats the main rate searches. Full adds the independent envelope calculation and sensitivity analyses. Allow about a minute for Quick, 6 minutes for Core or 15 minutes for Full on a multicore computer. Installation and download time are separate. The file `run.txt` lists any tables taken from the archive.

[Methods and results](docs/replication.md) · [MIT for code, CC BY 4.0 for original materials and CC0 for source data](LICENSES/README.md)
