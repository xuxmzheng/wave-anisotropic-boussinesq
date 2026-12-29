# Movies

Movies of 10 cases in Section 6 of the paper, all with the interchanged data. The file name gives the initial values (`set1` or `set2`), nu, eta, eps and the type of behavior. Left: temperature theta. Right: velocity u, with max|u| below it. The colors are scaled in each frame. The movies play 10 frames per second, and the bounded oscillations play 20.

| File | In the paper | Time | Time between frames |
|---|---|---|---|
| `set1_nu1_eta1_eps0.2_traveling_wave.mp4` | Table 3, Figures 6-8 | 500 to 600 | 1 |
| `set1_nu1_eta1_eps0.6_relative_periodic.mp4` | Table 3, Figures 11, 12 | 500 to 560 | 1 |
| `set1_nu1_eta1_eps0.8_bounded_oscillation.mp4` | Table 3 | 600 to 660 | 0.1 |
| `set1_nu1_eta1_eps1_bounded_oscillation.mp4` | Table 3 | 600 to 660 | 0.1 |
| `set1_nu0.5_eta0.5_eps0.1_traveling_wave.mp4` | Table 3 | 500 to 1000 | 10 |
| `set2_nu1_eta1_eps3_steady.mp4` | Table 4 | 500 to 1340 | 10 |
| `set2_nu1_eta1_eps6_steady.mp4` | Table 4, Figure 5 | 10000 to 10010 | 0.5 |
| `set2_nu1_eta1_eps7_periodic.mp4` | Table 4, Figures 9, 10 | 1000 to 1050 | 1 |
| `set2_nu1_eta1_eps15_bounded_oscillation.mp4` | Table 4 | 340 to 400 | 0.1 |
| `set2_nu0.5_eta0.5_eps15_bounded_oscillation.mp4` | Table 4, Figures 13, 14 | 340 to 400 | 0.1 |

- **Steady state for eps = 3.** The movie shows the first of the two steady states described in the paper, with max|u| = 1.78.
- **Bounded oscillations.** These solutions are very sensitive to rounding, so a new run shows the same kind of behavior but not the same fields at a given time. The frames of these movies therefore do not match the stored runs or Figure 14 one by one.

The four movies of bounded oscillations come from runs with the solver of this package, with N = 192 and the time steps of the runs with N = 192 in `runs/runs.csv`. The other movies come from separate runs with a second-order (BDF2) code for the wave formulation, with the same initial data and parameters. The scripts in this package do not make the movies. Where stored fields exist at the same times (eps = 0.2, 0.6 and 7), the movies agree with them.

License: CC BY 4.0, as for the data, see [data/LICENSE](../data/LICENSE).
