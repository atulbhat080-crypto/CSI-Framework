# CSI Tool — Simple User Guide

This is the plain, step-by-step guide to running the Chemotype Similarity Index
tool on your own data. No prior Python experience is assumed. If you want the
scientific background instead, read `README.md`.

---

## What you need

- A computer with Python 3.10 or newer installed.
- Two data files (described in Step 2).
- About ten minutes the first time.

To check you have Python, open a terminal (Command Prompt on Windows, Terminal
on Mac or Linux) and type:

```bash
python --version
```

If it prints a number 3.10 or higher, you are ready. If not, install Python from
python.org first.

---

## Step 1 — Download and set up the tool

1. Download the `csi-framework` folder (from GitHub: click **Code → Download
   ZIP**, then unzip it; or from Zenodo, download and unzip the archive).
2. Open a terminal and move into the folder:

   ```bash
   cd path/to/csi-framework
   ```

3. Install the required packages (one time only):

   ```bash
   pip install -r requirements.txt
   ```

---

## Step 2 — Prepare your two data files

You need two spreadsheet files saved as CSV. You can build them in Excel, Google
Sheets, or any spreadsheet program, then choose **Save As → CSV**.

### File 1: `compositions.csv` (your GC–MS data)

- First column: the name of each preparation (one per row).
- Other columns: one per compound detected by GC–MS.
- Cells: the relative abundance of that compound (e.g. the GC–MS percentage).
- If a compound was not detected in a preparation, leave the cell blank or put 0.

Example:

```
preparation,Linalool,Linalyl-acetate,Geranial,b-Caryophyllene
Lavender,24.8,36.13,0,7.9
Lemongrass,0,0,43.33,3.9
doTERRA,7.3,14.14,0,5.28
```

### File 2: `mic_data.csv` (your antimicrobial results)

- First column: the same preparation names, spelled exactly as in File 1.
- Other columns: one per bacterial strain you tested.
- Cells: the MIC value (use the same unit throughout, e.g. mg/mL).

Example:

```
preparation,MRSA,MSSA,E.coli
Lavender,0.39,1.56,1.56
Lemongrass,0.39,0.39,0.78
doTERRA,0.39,3.13,12.5
```

**Important:** the preparation names must match exactly between the two files
(same spelling, same capitalisation). The tool will warn you if they do not.

---

## Step 3 — Run the tool

In the terminal, from inside the `csi-framework` folder, type:

```bash
python csi_analysis.py --compositions compositions.csv --mic mic_data.csv --output-dir results/
```

Replace `compositions.csv` and `mic_data.csv` with the paths to your own files
if they are saved elsewhere.

That is the whole command. It runs in a second or two.

---

## Step 4 — Read your results

Look inside the new `results/` folder. You will find:

1. **`csi_matrix.csv`** — a table showing how chemically similar every pair of
   preparations is. Values near +1 mean very similar composition; values near
   −1 mean opposite composition; values near 0 mean unrelated.

2. **`pairwise_csi_mic.csv`** — a table with one row for each pair of
   preparations against each strain. It shows the CSI similarity score next to
   how far apart their MIC values are (in dilution steps). This is the main
   results table.

3. **`csi_vs_mic_<strain>.png`** — one chart per strain. Each dot is a pair of
   preparations. The horizontal position is how similar their chemistry is; the
   vertical position is how different their activity is. The *shape* tells you
   the story:
   - dots flat along the bottom → activity is **convergent** (chemistry does
     not predict activity for this strain);
   - dots sloping up as you move left → **monotonic** (less similar chemistry
     means more different activity);
   - similar-chemistry pairs sitting high up → **inverted** (similar chemistry,
     very different activity).

---

## Step 5 (optional) — Check the tool works correctly

The download includes a small synthetic dataset. Run it to confirm everything
is installed properly:

```bash
python csi_analysis.py --compositions test_data/compositions.csv --mic test_data/mic_data.csv --output-dir check/
```

If a `check/` folder appears with a matrix, a table, and three PNG charts, your
installation is working.

You can also run the automated tests (this confirms the tool reproduces the
published manuscript values):

```bash
pytest tests/
```

You should see all tests pass.

---

## Optional settings

- Add `--no-labels` to the command if you have many preparations and the chart
  labels overlap:

  ```bash
  python csi_analysis.py --compositions compositions.csv --mic mic_data.csv --output-dir results/ --no-labels
  ```

- Add `--normalise` only if you specifically want each preparation rescaled to
  proportions summing to 1. Note this changes the numbers and will **not** match
  the published manuscript values. Most users should leave it off.

---

## Common problems

**"No preparation names are shared between the two files."**
The names in column 1 of your two files do not match. Check spelling, spaces,
and capitalisation — `doTERRA` and `Doterra` are treated as different.

**"file not found."**
The path you typed does not point to your file. Either move into the folder
containing your files, or type the full path to each file.

**A pair shows `NaN` in the matrix.**
That preparation had no compositional variation (e.g. all zeros), so a
correlation cannot be calculated. Check that preparation's row in your
compositions file.

---

## Getting help and citing

If you use this tool in your own research, please cite the software and the
accompanying manuscript (see the Citation section of `README.md`).

The CSI framework and analysis were developed by Atul Bhat; the code was
implemented with AI assistance and its results are verified against the
published values. Full details are in `README.md`.
