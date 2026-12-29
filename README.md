# Code and data for "Initial time derivatives, traveling waves and relative periodic solutions in the wave formulation of the 2D anisotropic Boussinesq system"

**Authors**

- Jiahong Wu, Department of Mathematics, University of Notre Dame, Notre Dame, IN 46556
- Xiaoming Zheng, Department of Mathematics, Central Michigan University, Mount Pleasant, MI 48858

**License:** MIT for the code, CC BY 4.0 for the data (see [License](#license)). **DOI:** [10.5281/zenodo.25739813](https://doi.org/10.5281/zenodo.25739813)

The package contains the solver, the parameters of every run, the data behind the figures and tables, and one script for each figure and table.

## Quick start

    pip install -r requirements.txt
    python3 make_all.py

This draws all figures and prints all tables from the stored data, in about one minute, into `output/`. No run is needed. Each script also works alone, for example `python3 figures/fig06.py`. On Windows, type `python` in place of `python3`. The solver itself is for Linux or another system with MPI and FFTW 3.

## Contents

| Folder | Contents |
|---|---|
| `solver/` | `boussinesq.c`, the solver (C, MPI, FFTW 3), and its `Makefile` |
| `runs/` | `runs.csv`, the parameters of all 109 runs, and `run.py`, which starts one of them |
| `analysis/` | reduction of a run to the stored data (`collect.py`), traveling-wave measure and period (`traveling.py`), relative periodicity (`recurrence.py`), the same check for the velocity (`velocity_check.py`), comparison of a new run with the stored data (`compare.py`) |
| `data/runs/` | one small file per run: norms, temperature at three points, and the fields shown in the figures |
| `data/long_runs/` | results of the runs to t = 100000: period, measure, recurrence; and of the velocity checks (`velocity_check.csv`) |
| `figures/` | the scripts below |
| `output/` | the figures (PNG, 600 dpi) and tables that the scripts produce |
| `movie/` | movies (MP4) of 10 cases of Section 6, see [movie/README.md](movie/README.md) |

## Which script makes what

| Paper | Script | Runs |
|---|---|---|
| Figure 1, initial values | `figures/fig01.py` | none (formulas) |
| Figure 2, both choices of data | `figures/fig02.py` | eps = 0.2, unforced and interchanged data, to t = 10000 |
| Figure 3, unforced data, final shear | `figures/fig03.py` | unforced, eps = 0.001, 0.02, 0.2, 1, 5 |
| Figure 4, stratification | `figures/fig04.py` | first set, eta = 1, nu = 1 and 2, eps = 1e-2 to 1e-6, to t = 2000 |
| Figure 5, non-stratified steady state | `figures/fig05.py` | second set, nu = eta = 1, eps = 6 |
| Figures 6, 7, 8, traveling wave | `figures/fig06.py`, `fig07.py`, `fig08.py` | first set, nu = eta = 1, eps = 0.2 |
| Figures 9, 10, periodic solution | `figures/fig09.py`, `fig10.py` | second set, nu = eta = 1, eps = 7 |
| Figures 11, 12, relative periodic solution | `figures/fig11.py`, `fig12.py` | first set, nu = eta = 1, eps = 0.6 |
| Figures 13, 14, bounded oscillation | `figures/fig13.py`, `fig14.py` | second set, nu = eta = 0.5, eps = 15; Figure 14 from a separate run to t = 600 |
| Tables 3 and 4, types of behavior (also the examples in Table 1) | `figures/tables34.py` | all runs with nu = eta |
| Table 5, relative periodic cases | `figures/table5.py` | four cases of Table 3 |
| Numbers in the text of Sections 4.1, 5, 6.1, 6.2 and 6.3 (two meshes, linear solution, rounding level, two steady states, mesh differences, waves for nu != eta) | `figures/text_values.py` | see the script |
| Section 6.4, theta and u repeat after T = 5.0873 | `analysis/velocity_check.py` | `set2_interchanged_nu1_eta1_eps7_N192_velocity` |
| Section 6.5, theta and u repeat with the same P and s | `analysis/velocity_check.py` | `set1_interchanged_nu1_eta1_eps0.6_N128_velocity` |

Table 2 is analytical. The column `used_for` of `runs/runs.csv` gives the same information for each run. The scripts put the panels of a figure on one canvas, so the layout can differ slightly from the paper.

## The computation

The solver advances the vorticity and the temperature of the first-order system with the forcing R, which is equivalent to the wave formulation (see the paper). Space: Fourier pseudo-spectral with the 2/3 rule on an N x N grid. Time: fourth-order Runge-Kutta with an exact integrating factor. R is advanced exactly, mode by mode.

**Initial data.** u(0) = eps u_0 and theta(0) = eps theta_0, computed in the solver from the formulas of the paper:

- `data_set` 1 or 2: the first or second set of initial values (theta_0 differs, u_0 is the same).
- `interchanged` 0: the unforced data (9)-(10), so R = 0. `interchanged` 1: the interchanged data (11)-(12), so R(0) = (nu (d22 - d11) u(0), eta (d11 - d22) theta(0)).

So the parameters in `runs.csv` define each run completely.

**Columns of `runs.csv`.** `nu`, `eta`, `epsilon`, `N`; end time `TMAX`; time step `dt` (`dt_first` up to time `t_first`, where a smaller first step is used); output intervals `dt_norms` and `dt_print`; start times `windows` of intervals of length `len_measure` in which the state is saved every `dt_measure`, with the modes up to `K_measure` (0 = all); times `snapshots` of the stored fields.

## Running a case

    cd solver && make && cd ../runs
    python3 run.py --list
    python3 run.py set1_interchanged_nu1_eta1_eps0.2_N256_early -np 4
    python3 ../analysis/collect.py set1_interchanged_nu1_eta1_eps0.2_N256_early new.npz
    python3 ../analysis/compare.py new.npz set1_interchanged_nu1_eta1_eps0.2_N256_early

`run.py NAME --prepare` only writes the folder with the file `input`, for use in a batch job. For runs with saved windows, `python3 analysis/traveling.py runs/NAME` and `python3 analysis/recurrence.py runs/NAME [guess of P]` compute the period and the measures.

The two velocity checks need their runs first (about 5 minutes on one core and about 20 minutes on 3 cores):

    python3 run.py set1_interchanged_nu1_eta1_eps0.6_N128_velocity -np 1
    python3 ../analysis/velocity_check.py set1_interchanged_nu1_eta1_eps0.6_N128_velocity 3.902385 -0.2613783
    python3 run.py set2_interchanged_nu1_eta1_eps7_N192_velocity -np 3
    python3 ../analysis/velocity_check.py set2_interchanged_nu1_eta1_eps7_N192_velocity 5.0873

The last case of Table 5 (eps = 2) can be checked in the same way with states saved every 0.02 time units (about 15 minutes on 4 cores). The period and the shift are the same as in the table. The mismatch is 6e-9, below the value 2e-8 in the table, which is from a run continued from a saved state near t = 9940.

    python3 run.py set1_interchanged_nu2_eta2_eps2_N128_fine -np 4
    python3 ../analysis/velocity_check.py set1_interchanged_nu2_eta2_eps2_N128_fine 2.023208 0.221535

One time step takes about 2.3 ms for N = 128 on one processor core. The short runs need minutes, the runs to t = 100000 need 3 to 30 hours on 4 to 8 cores.

## Notes on the data

- Files `*.npz` are read with `numpy.load`. `norms` has the columns listed in `columns`, in single precision. W1 and W2 are the norms of Section 4.2. The column W3 is t (||u~||_H1^2 + ||theta~||_H1^2), where ~ is the part with zero horizontal mean. The paper does not use it. `tracking` is theta at the points (57,49), (80,98), (121,13) times 2 pi/128. Fields have the first index in x_1 and are given on a 128 x 128 grid.
- W1 contains H^2 norms of the first few time units, which are not resolved for the larger eps. For such runs the level of W1 depends on N. Its late slope and the other norms do not have this problem.
- Bounded oscillations are sensitive to small changes. A new run gives the same type of behavior, not the same values at a given time. For nu = eta = 0.5, eps = 15, N = 256, two runs agreed to about 1e-7 up to t = 28 and were completely different after t = 50. So the fields of Figure 14 are examples, and a new run gives other fields at the same times.
- The long traveling-wave runs were continued from saved states, for N = 128 and 192 with smaller time steps at the start.
- The full output of the runs is not included: saved states and windows, about 20 GB in total. It can be computed again with `run.py`. The stored values that need it are the shift s and the mismatch in Table 5 and the values in `data/long_runs/`.

## License

- The code is under the MIT License, see [LICENSE](LICENSE).
- The data in `data/`, the figures and tables in `output/` and the movies in `movie/` are under the [Creative Commons Attribution 4.0 International License](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see [data/LICENSE](data/LICENSE).

To cite this package, see [CITATION.cff](CITATION.cff).
