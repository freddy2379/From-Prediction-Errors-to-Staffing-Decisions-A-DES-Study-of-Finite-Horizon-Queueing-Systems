# From Prediction Errors to Staffing Decisions: A Discrete-Event Simulation Study of Finite-Horizon Queueing Systems

Code and results of the paper by **Freddy Monthe Tomta** (Carleton University), **Gisa Ngenzi Euclide** (University of Ottawa) and **Abdullah Kadri** (Carleton University).

The study compares two steady-state approximations, Erlang C and the two-moment M/G/k approximation, with a discrete-event simulation (DES) of a bank day. The day starts empty, may have a lunch-time peak, and ends with the service of the customers still waiting after closing. The work is organized in seven stages.

## Files

| File | Content |
|------|---------|
| `baseline.c` | DES of a bank day, Erlang C and the exact transient M/M/k values; Stages 1 (verification) and 2 (finite horizon) |
| `stages34.c` | Stages 3 (service variability, gamma) and 4 (distribution shape: lognormal, triangular) |
| `stage5.c` | Stage 5 (lunch-time peak, formulas applied per period) |
| `stage6_kD.c` | Stage 6, part 1: number of tellers required by the DES for Stages 2–4; days are added until the 95% confidence interval of P(W_Q ≤ τ) excludes 0.8 (at most 100,000 days) |
| `stage6.c` | Stage 6, part 2: number of tellers recommended by Erlang C, Stage 5 staffing, staffing disagreement ΔTH, and the Erlang C schedules simulated with the DES (target met or missed) |
| `stage7.c` | Stage 7: regression metamodel |
| `figures.c`, `figures34.c`, `figures5.c`, `figures67.c`, `paper_figures.c` | Figures |
| `run_all.sh` | Compiles and runs everything in order |
| `results/` | CSV and text outputs obtained with this code |
| `figures/` | Figures obtained with this code |
| `docs/` | Literature review |

## Requirements

- A C compiler (`gcc`) and the math library.
- A POSIX system (Linux or macOS), because the random numbers come from `erand48`.
- For the figures only: the Cairo graphics library and `pkg-config`
  (Ubuntu/Debian: `sudo apt install libcairo2-dev pkg-config`; macOS: `brew install cairo pkg-config`).

## How to run

```bash
bash run_all.sh
```

The script compiles each program, runs the seven stages (about 40 minutes in total, mostly Stage 6), and writes the `.csv`, `.txt` and `.png` files in the same folder. The seeds are fixed, so the outputs can be compared with those in `results/` and `figures/`.

A single program can also be compiled and run on its own, for example:

```bash
gcc -O2 -o baseline baseline.c -lm
./baseline
```

`stage6.c` needs the file `stage6_kD.csv`, so run `stage6_kD` before `stage6`.
