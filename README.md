# SmogCast — Phase 1 (Analyze and Baseline)

CC425 Parallel & Distributed Computing · Complex Computing Problem CCP-1 · Fall 2026
Group: **[Group name]** — Moeez Shah, [Member 2], [Member 3], [Member 4]

## Contents

| File / folder | Content |
|---|---|
| `01_Problem_Analysis.pdf` | Problem, stakeholders, requirements, conflicts, acceptance criteria, assumptions (A1.1) |
| `02_Decomposition_Design.pdf` | Dependencies, partition diagram, Foster's steps, halos, OpenMP/MPI/CUDA strategies, rejected alternatives (A1.2) |
| `03_Serial_Baseline/` | Serial C++ source, config, run scripts, test mode, sample output (A1.3) |
| `04_Baseline_Performance.pdf` | Platform, methodology, timings, profile, performance model, Amdahl, predictions (A1.3/A1.4) |
| `Contribution_Log.pdf` | Work done by each member |

## Requirements

* A C++17 compiler: **g++ (MinGW-w64)** on Windows, g++ on Linux/macOS.
* Python 3 (optional, only for `compare.py`).

## Build

```bash
cd 03_Serial_Baseline
g++ -O2 -std=c++17 serial.cpp -o serial          # Windows produces serial.exe
```

## Run

```bash
./serial --test                                   # built-in verification tests (must say ALL TESTS PASSED)
./serial --config smogcast.cfg                    # full run as configured (tier S, 16 members)
./serial --config smogcast.cfg --tier M --members 1 --out output_M
./serial --tier S --members 1 --no-output         # timing only, no files
```

Options: `--tier S|M|L|XL`, `--members N`, `--hours H`, `--out DIR`, `--no-output`, `--config FILE`, `--test`.
On Windows PowerShell use `.\serial.exe` instead of `./serial`.

**Complete benchmark (tests + bandwidth + 5 timed repetitions + reference outputs):**

```bash
bash run_baseline.sh 5                                            # Linux / Git-Bash
powershell -ExecutionPolicy Bypass -File run_baseline.ps1 -Reps 5   # Windows
```

## Output files (in `out_dir`)

| File | Content |
|---|---|
| `hourly_stats.csv` | member, hour, district, mean, max, population-weighted exposure, cells > 150, cells > 250 |
| `hotspots.csv` | top-20 cells per member and hour (grid index, km position, PM2.5) |
| `exceedance_prob_1km.csv` | 1 km map: probability (over members) that the 48-h max of the hourly 1 km mean exceeds 150 / 250 µg/m³ |
| `district_advisory.csv` | P(district hourly mean > 150 at any hour) and CLOSE_SCHOOLS / OPEN (rule: P ≥ 0.5) |
| `final_field_member0_<tier>.bin` | Final field of member 0 (int32 NX, int32 NY, NX·NY doubles) — the reference for Phase 2 |
| `timing.csv` (in working dir) | One line per run with all timer regions |

Compare two fields (Phase 2 correctness check): `python compare.py ref.bin candidate.bin 1e-6 1e-9`

## Input data

The guidelines require the instructor-supplied synthetic data. Until it is released, `input_mode = builtin`
generates deterministic **placeholder** fields (same physics; invented magnitudes; documented as assumption A10).
When the instructor's files arrive, set `input_mode = files` and `input_dir = <folder>`. The reader currently expects
(to be adapted to the announced format — do not rename instructor files):

* `emission_traffic.csv`, `emission_industry.csv`, `emission_crop.csv`, `population.csv`, `district_mask.csv` (values 1–9):
  NY rows × NX comma-separated values, first row = northern-most row;
* `winds.csv`: `member,hour,u,v` (m/s), one line per member and hour.

The original input files must be kept unchanged; record the configuration used for every experiment.

## Reproducibility

Fixed seed (`seed = 2026`), fixed configuration file, identical compiler flags for every version.
Reference checksums (placeholder data, member 0) — Windows laptop, g++ 16.2.0: tier S `6c76bb52628f2793`, tier M `0309a6e3fdf84dae`; Linux, g++ 13.3.0: tier S `68ad07d8901d229a`, tier M `2e78eeb3335e9781`. Checksums are platform-specific; use compare.py with a tolerance across machines.

## AI assistance disclosure

AI assistance (Claude, Anthropic) was used to help draft the serial code structure, test cases, scripts and report
text. All group members reviewed, ran and understand every submitted line; measurements were taken by the group.
