# NIRB Scripts

## Extract tumour fractions from ichorCNA

`extract_ichorcna_tumour_fractions.py` collects the tumour-fraction estimates
from the `Sample` / `Tumor Fraction` table at the start of ichorCNA
`.params.txt` output files. It does not estimate fractions from QDNAseq files.

Run it on one parameter file:

```bash
python extract_ichorcna_tumour_fractions.py \
  --input /path/to/sample.params.txt \
  --output tumour_fractions.csv
```

Or pass a directory to recursively process all `.params.txt` files:

```bash
python extract_ichorcna_tumour_fractions.py \
  --input /path/to/ichorcna/results \
  --output tumour_fractions.csv
```

The CSV contains `sample`, `tumour_fraction` (a value from 0 to 1), and
`source_file`. The expected table format follows the
[ichorCNA output implementation](https://github.com/broadinstitute/ichorCNA/blob/master/R/output.R).
