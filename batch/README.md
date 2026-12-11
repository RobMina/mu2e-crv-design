# Batch drivers

Slurm scripts for the tests and the study runs. Nothing site-specific is stored here: the account, the container
image, the checkouts and the work area come from environment variables (`site.env.example`; copy it to `site.env`,
which git ignores) and the resource request from the `sbatch` command line.

| Script | What it runs | Suggested request |
|---|---|---|
| `pytest_fastsim.sbatch` | the whole test suite, `fastsim` tests included, in the mu2e-fastsim image, float64 then float32 | `-p standard -c 1 --mem=2G -t 0:05:00` (measured: 58 s, 1.0 GB) |
| `study.sbatch` | one study job, `python -m MODULE ARGS` (the scan tool or a study driver), with the Run 2 lookup tables fetched into node scratch (argument `@LOOKUP@`) and the muon sample checked against its sha256 | from the study README's measured cost |

Size each request from a measured run of the same job before scaling it up; the study READMEs give the measured
cost of their drivers.
