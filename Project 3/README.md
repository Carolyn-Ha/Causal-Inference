# Project 3 — Milkman et al. (2021)

## Structure
- `Replication 1/`: Extended Data Table 6 replication, stored results and diagnostics.
- `Extension 2/`: repeated train/test treatment selection (short-term vs. post-intervention), stored results and diagnostics.
- Each folder has an identical copy of `milkman_common.py` so it runs independently. Keep the copies synchronized if the estimator changes.

## Setup and execution
Use Python 3. Install dependencies from the Project 3 directory:

```sh
python -m pip install -r requirements.txt
```

Download the original OSF archive from https://osf.io/9av87/ and place it at `Project 3/data/9av87-osfstorage-archive.zip`. Raw data are not included or tracked in Git.

From `Project 3`, run:

```sh
cd "Replication 1"
python replication.py --archive ../data/9av87-osfstorage-archive.zip
cd "../Extension 2"
python extension2.py --archive ../data/9av87-osfstorage-archive.zip --splits 100 --seed 2026
```

Saved CSV and JSON results are located directly alongside each script. Each script writes new results to its own `results_new/` by default to preserve the saved outputs. Use `--out .` only if you intend to replace the saved CSV/JSON results. Both also accept `--local-data` for the extracted original data.

## Scope and provenance
The CSV/JSON outputs are copied from the prior reorganized analysis, not regenerated from raw data. Code syntax was checked after the folder reorganization. The shared estimator and selection logic are unchanged; only default output paths were adapted. Extension 1 (variance trimming) and the original Figure 1 prediction comparison are not included. Split weights use fixed original Ngc counts; repeated split variability is descriptive.
