# CD7 staining at overlapping RNA counts in CD8-like cells

[Interactive research note](https://synthoryai.github.io/cd7-cite-seq/) · [Analysis specification](METHODS.md) · [Estimates](docs/estimates.csv) · [Complete results](docs/evidence.json) · [Reproduction checks](https://github.com/synthoryai/cd7-cite-seq/actions)

Within shared positive CD7 RNA count bins, experienced-like cells had lower adjusted CD7 staining than early-like cells in 55 of 57 eligible donors. The third cohort repeated the direction but left the size of the difference uncertain.

The first two cohorts met the internally specified joint criterion with a mean of −0.763 log₂ units (95% CI −0.845 to −0.681). In the third cohort 19/21 estimates were negative, but its mean of −0.360 (−0.500 to −0.221) left the −0.30 magnitude criterion inconclusive. The internal plans were described publicly after analysis. Eligibility depended on measured antibody counts. All three cohorts used clone 6B7. None of the public datasets reviewed provided an independently calibrated surface-abundance measurement linked to comparable CD7 RNA counts. This is a measured staining association in a broad CD8 RNA gate. Surface abundance, true transcript levels and mechanism remain unresolved.

## Reproduction

Use 64-bit Python 3.13 in an isolated environment. Run these commands from a fresh directory. Use the Python executable from the activated environment. Do not use Python optimization flags because the checks require assertions.

```sh
git clone https://github.com/synthoryai/cd7-cite-seq.git
cd cd7-cite-seq
python -m venv .venv
# In PowerShell use .\.venv\Scripts\Activate.ps1 in place of the next line.
. .venv/bin/activate
python -m pip install -r requirements.txt
python reproduce.py --quick
python build_page.py
python -m unittest -v
git diff --exit-code -- docs
```

This offline analysis after dependency installation recalculates the published estimates from [donor coefficients](coefficients.json) stripped of donor labels and sorted by estimate. It omits the cell-level fit. It compares the results with the public JSON, then rebuilds the figure and CSV from the checked release. Continuous results allow absolute differences up to 1e−7 or relative differences up to 2e−7. Counts and decisions must match exactly.

### Following a run

Run `python reproduce.py --quick` for the offline check or `python reproduce.py` for the public-data run. An interactive terminal shows a live checklist, a ten-block progress bar and elapsed time since the run started. The percentage uses weighted stages, download bytes and donor counts. Redirected output and `--plain` use a line-by-line log.

The quick run checks the bundled files and recalculates the summaries for eligible donors. The full run also distinguishes downloads from cached data, checks sample identities and processes all candidate donors, including people later excluded. The final sample count is the number of eligible donors in both modes.

“Computationally reproduced” appears only after all published result fields match under the stated tolerances and the local report has been built. The percentage counts scalar fields in `docs/evidence.json`, including estimates, counts and decisions. It does not measure scientific confidence. A failed check stops the run and returns a nonzero exit code. The environment label uses `GITHUB_ACTIONS=true` for Actions jobs and shows the local operating system otherwise.

Open `work/index.html` for figures and the report, `work/estimates.csv` for estimates and `work/results.json` for the full recalculation. The separate `python build_page.py` command rebuilds the published copy in `docs/`.

### Full run

Use 64-bit Python 3.13. The Python package pyreadr reads the original GEO metadata directly. The full run retrieves about 9.2 GB of public CITE-seq data, including a verified byte range from Zenodo. Allow at least 15 GB of free disk and 12 GB RAM. Expect approximately 10 GB of stored files.

```sh
python reproduce.py
python build_page.py
python -m unittest -v
git diff --exit-code -- docs
```

The full workflow verifies the [GEO, Zenodo and Cell Atlas releases](inputs.json), recreates barcode joins and qualifications, fits each donor twice by different linear algebra procedures and compares all 57 rows with the release. The third-cohort full run requires HTTPS byte-range support on the Sanger mirror. Downloaded studies and intermediates remain under the ignored work/ folder. The recalculated results are in work/results.json. A rerun rechecks cached downloads. If a data host is unavailable, try again later. Investigate a failed checksum before considering any new release.

The automated job checks the intermediate-data analysis on every push. A separate job runs the full count reconstruction. See [sources and decisions](METHODS.md). The original investigators and participants made this secondary analysis possible. Respect the source repositories’ usage conditions. This study is for research only.

## Full run in PowerShell

The quick mode takes seconds after setup and runs offline with 1 GB free for outputs and 2 GB RAM. Budget several minutes for a full 9.2 GB run, depending on the network. Allow 15 GB free and 12 GB RAM. These are planning estimates. No credentials are needed for the study downloads.

```powershell
git clone https://github.com/synthoryai/cd7-cite-seq.git
Set-Location cd7-cite-seq
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
.\.venv\Scripts\python.exe -m unittest -v
.\.venv\Scripts\python.exe build_page.py
git diff --exit-code -- docs
Start-Process .\work\index.html
```

The terminal shows elapsed time and progress weighted by stage. Use `--plain` for a log. The recalculated report links to local CSV and JSON results. The separate `docs/` build is the public release. Check the revision and any local changes in the run receipt.

The [reference calculation](https://github.com/synthoryai/cd7-cite-seq/actions/runs/52642468162) ran at [7cb31d7](https://github.com/synthoryai/cd7-cite-seq/tree/7cb31d74ef76c6f0b85618649b79a411cd1b0662). For later commits, open [Actions](https://github.com/synthoryai/cd7-cite-seq/actions/workflows/reproduce.yml) and verify the full `counts` job at the matching revision.
