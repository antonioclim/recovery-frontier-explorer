# Recovery Frontier Explorer — version 1.1.0

Companion to *Equal distances, unequal recoverability under constrained physical access*.

This distribution contains the reproducibility materials for the associated research manuscript. The software evaluates mathematical models; it neither measures devices nor estimates physical erasure rates. No network service is required by the explorer. The project includes the numerical results and exact inputs supporting the manuscript, six figure sets and a clean reproduction driver.

## Scope of version 1.1.0

The original explorer and its numerical models are preserved. The new `balanced_recovery/` component covers a single common complement bit, simultaneous column balance and rate one-half, the noiseless exponent, the four-message comparator, the absolute-success bound and exact examples. It is not a new general-purpose explorer for lifted codes. The full-read threshold and Gaussian window implemented by the HTML/CLI refer to the unlifted four-message products. Repeated partitions are allowed, relative minimum distance vanishes and absolute success may decay even when the relative ranking reverses. See `balanced_recovery/model_and_proof.md` and `docs/Claim_Evidence_Map.tsv`.

The original release remains citable, with version DOI https://doi.org/10.5281/zenodo.24742774. No DOI is preassigned here. The numerical source names are kept for backwards compatibility. `exploratory/` preserves a bounded negative search for stronger invariants; it is not evidence of a universal impossibility. Six source-data workbooks are supplied as display representations; exact JSON/TSV remain authoritative.

## Start here

Open `Recovery_Frontier_Explorer.html` in a recent browser with JavaScript and BigInt support. The page calculates both code families, displays the exact worst-endpoint success and minimum robust budget, and exports rational JSON certificates and exact common-denominator CSV. It also exposes a separate exact small-code reference, the one-block ternary boundary and a labelled Gaussian-limit calculator. A managed browser may disallow local files or workers; no browser policy needs to be changed. If local hosting is permitted, run `python -m http.server 8765 --bind 127.0.0.1` from the extracted directory and open `http://127.0.0.1:8765/Recovery_Frontier_Explorer.html`. Stop the local server with Ctrl+C. The exact CLI does not require the browser.

### Exact command-line calculation (PowerShell 5.1 or a POSIX shell)

Use Python 3.10+ for the explorer; tested with Python 3.13.5 on Linux. Run commands from the extracted package root. The output filenames must not already exist. No additional libraries are necessary for the following commands.

```powershell
python -B src/explorer.py certificate --family O --blocks 1 --delta-lo 2/5 --delta-hi 1/2 --target 73/100 --budget 4 --output ../certificate_O.json
python -B src/explorer.py verify ../certificate_O.json
python -B src/explorer.py frontier --family E --blocks 1 --delta-lo 2/5 --delta-hi 1/2 --output ../frontier_E.csv
python -B src/explorer.py ternary --delta 1/2 --q 1/20
python -B tests/test_release.py
```

Expected robust result at target 0.73: E is infeasible at full access, O requires four reads and has success 47/64 at the worst endpoint. At target 0.55, E requires two reads and O three. Verify a downloaded JSON certificate with the same `verify` command, substituting its real path. Exit code 0 denotes an accepted exact certificate; invalid inputs or rejected certificates produce a nonzero exit code. This is a calculation certificate for the declared model, not verification of the supplied physical interval.

Small-code reference: create a plain UTF-8 text file containing 2–8 distinct binary rows of equal length (1–6), then run `python -B src/explorer.py geometry --codebook ../codebook.txt --delta 1/2 --output ../geometry.json`. Labels are zero-based in the JSON export and one-based in the displayed HTML distances.

## Reproduce the research evidence and figures

The full reproduction additionally needs the packages pinned in `requirements.txt`, an installed native Cairo library and Liberation Sans fonts. No fonts, binary dependencies or third-party repositories are bundled. The tested environment is described in `docs/Environment.json`. Installing dependencies requires a suitable local package cache or access to a package index; the numerical reproduction itself makes no network requests. Use a disposable environment. Under Windows the tested full-reproduction environment is Linux; WSL is an alternative environment to configure, not a validated Windows run. The commands below assume Python and native prerequisites are installed.

```powershell
python -m venv .venv
# Windows PowerShell, without changing execution policy:
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py --output ../RecoveryReproduction --mode full
```

Linux shell:

```bash
python -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py --output ../RecoveryReproduction --mode full
```

The output directory must be new and outside the sealed package. The driver copies the archived input tree to a new work directory, removes each expected output before running its generator, compares SHA-256 after regeneration and stops on a discrepancy. `--mode figures` regenerates figures from the archived tables, without recomputing the original numerical experiments. `--mode math` omits the minimax benchmark and the graphics. `python -B check_claims.py` reconciles headline numerical statements with the exact archived result records. Full byte identity is a test of the recorded environment, not a portability guarantee across numerical libraries, operating systems or font renderers. Inspect `report.json` and the per-script logs if any comparison fails.

## Scientific contract and limits

The scalable model uses independent uniform four-label blocks, fixed common homogeneous independent BEC erasure probability, one read per coordinate, no cross-block tests, unit read costs and a worst-path budget. It is exact for E/O only, not for arbitrary codes. Inputs are probability strings (reduced denominator ≤ 1,000,000), 1–512 blocks and nonnegative integer budget up to 1,000,000,000 in the interface. Larger budgets simply saturate; they do not enable rereads. For large parameter denominators exact rational numbers can be very long. The browser caps CSV export at 64 blocks to control memory; the Python CLI streams exact rows for the full supported block range. Display values and plot coordinates are approximate; JSON/CSV retain integers or rational strings. In the CSV each endpoint probability is the indicated numerator divided by its denominator; these common-denominator fractions need not be reduced. The relative ratio must not be interpreted as absolute success. Ternary calculations are limited to the four-message E/O families, symmetric independent observations and conditional crossover q ≤ 1/2. The Gaussian critical-window panel is an asymptotic approximation only.

`docs/Correction_Record.md` describes the earlier orientation restriction and the three corrected configurations. `Decoder_10.json`, `Aggregate_10.json` and the decoder portion of `Figure_Source_10.tsv` are retained historical records; the current corrected global and local comparisons are in `Decoder_Audit_11.json`, with the independent check in `Raw_Affected_11.json`. The static six-site audit is unaffected. No original case was removed. Use the corrected supplementary figure and current result tables for manuscript comparisons.

## Contents

- `src/`: exact algorithms, independent reference routines, historical research scripts, figure generator and vector canvas.
- `results/`: archived numerical records and fixed plans, including corrected and historical results.
- `source_data/`: figure source tables; `figures/`: five main and one supplementary figure, ODG/SVG/PNG.
- `explorer/`: browser source and HTML template; `build_explorer.py`: deterministic single-file build.
- `tests/`: dependency-free CLI conformance tests and optional browser interaction tests.
- `docs/`: model proofs, claim-to-evidence map, source provenance and environment/licence inspection.

To rebuild the HTML: `python -B build_explorer.py`. Browser acceptance requires the separate `requirements-browser.txt` and an installed supported Chromium executable. Run `python -B tests/test_browser.py --output ../BrowserAcceptance --chromium /path/to/chromium`. The supplied browser test loads the actual HTML bytes in an offline Chromium document, exercises the UI and downloads and checks certificates via the Python oracle. It does not assert local file navigation on a managed machine.

## Integrity, release and citation

Run `python -B verify_manifest.py` on a freshly extracted distribution or a clean checkout before creating output files. The manifests cover the exact files and exclude themselves. Use `python -B reproduce.py` in a new directory; never overwrite the sealed input. See `CITATION.cff` for citation metadata and `LICENSING.md` for the separate code and research-asset licences. The version DOI of the original 1.0.0 material is https://doi.org/10.5281/zenodo.24742774. It does not identify this 1.1.0 distribution. Cite the actual version-specific identifier of 1.1.0 when assigned.

## Added exact checks and unified reproduction

From the package root, run `python -B verify_manifest.py`, then `python -B reproduce_all.py --output ../RecoveryReproduction110` with all dependencies installed. The output directory must be new and outside the package. This verifies the original 17-script workflow, the new standard-library exact calculations and their archived JSON, including the absolute-success bounds. `python -B reproduce_all.py --output ../BalancedOnly --balanced-only` needs only Python. The finite computations are not a formal proof or device validation. The optional negative search is reproduced separately as documented in `exploratory/README.md`. Run `python -B tests/test_manifest.py` to test the integrity checker. A clean Git checkout may have a `.git` directory, which is outside the manifest scope; no other directories or extra files are ignored. Use `-B` to avoid bytecode caches and put all generated outputs outside the distributed tree.
