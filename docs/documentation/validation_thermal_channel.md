@page validation_thermal_channel Thermally Developed Channel

# Thermally developed plane channel: the mean-temperature source and the developed Nusselt number {#sec-validation-mean-forcing-channel}

**Status:** validated (plane channel; the same source in particle arrays is not). **Code:** `master` at 1e3f1be0b, with the thermally developed source `mean_temp_wall` of #2200. **Example:** `examples/2D_thermal_channel`.

Periodic flow with a heated or cooled wall never reaches a uniform temperature. Thus, the mean-temperature source (`mean_temp`, `mean_temp_wall`) removes the streamwise decay. The source solves for the periodic part $\psi$ of the thermally developed state $T = T_s + \psi\,e^{-\beta x}$ \cite Sun2015 and holds the mixing-cup temperature at its target. Because a plane channel with isothermal walls has an exact developed Nusselt number, it tests the source, its decay rate $\beta$ and the wall heat transfer together.

| Item | Value |
| :--- | :--- |
| Geometry | 2D plane channel, gap $H$ = 34.28 um ($D_h = 2H$), periodic length 25 cells |
| Gas | air (O2 0.233, N2 0.767 by mass, `h2o2.yaml`, reactions off), 1 atm, mixing-cup $T_m$ held at 300 K, bulk Mach 0.1 ($U_b$ = 34.8 m/s), $\mathrm{Re}_{D_h}$ = 150, $\mathrm{Pe}_H$ = 53.3 |
| Boundaries | `x` periodic; `y` no-slip isothermal walls (`bc_y%%beg = bc_y%%end = -16`) at $T_s$ = 330 K (hot) or 270 K (cold) |
| Numerics | WENO5 (mapped), HLLC, SSP-RK3, `fd_order = 4`, mixture-averaged transport, fixed $\Delta t$ = 0.4 $\Delta y/(U_b + a)$ |
| Drive and source | `mean_mflux` and `mean_dpdx` (gain 0.05); `mean_temp` = 300 K (gain 0.05) with `mean_temp_wall` = $T_s$ |
| Reference | constant-property laminar flow between parallel plates, constant wall temperature, fully developed: Nu = 7.5407 \cite ShahLondon1978. With axial conduction at the run's $\mathrm{Pe}_H$, the eigenproblem $\psi'' + (6\,\mathrm{Pe}_H\,\eta(1-\eta)\,b + b^2)\psi = 0$, $\psi(0) = \psi(1) = 0$, $b = \beta H$, gives Nu = 7.5417 and $\beta H$ = 0.14122; `check_nu.py` solves it |
| Measured | `mean_temp.dat` ($T_m$, $\dot q$, $V_f$, $\beta$) and the last save, by `check_nu.py` |

$\mathrm{Nu}_\mathrm{src} = q_w D_h/(k(T_s - T_m))$ takes the wall heat from the source total, $q_w = -\dot q V_f/(2L_x)$, which equals it at steady state. $\mathrm{Nu}_\mathrm{grad}$ takes it from the temperature gradient at the walls (second-order one-sided) and does not use the source. The pair value uses half-differences between the hot and the cold run, which cancels viscous heating and the first-order property asymmetry. Averages are over the last 10 % of the steps. The state is developed by about 0.1 $H^2/\alpha$.

| Cells across $H$ | Run [$H^2/\alpha$] | $T_m$ hold (max error) | $\beta H$ hot / cold (exact 0.1412) | $\mathrm{Nu}_\mathrm{src}$ pair | $\mathrm{Nu}_\mathrm{grad}$ pair |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0.3 | 2e-8 | 0.1457 / 0.1371 | 7.552 (+0.13 %) | 7.554 (+0.16 %) |
| 64 | 0.15 | 7e-9 | 0.1456 / 0.1371 | 7.546 (+0.05 %) | 7.546 (+0.05 %) |

The rows above predate the removal of the viscous dissipation in this mode (`mean_temp_wall` with `viscous`, \cite Patankar1977). For the runs with the dissipation removed (32 cells, 0.3 $H^2/\alpha$, NVHPC 25.11 CPU build, one rank):

| Mach | $\mathrm{Nu}_\mathrm{src}$ hot / cold | $\mathrm{Nu}_\mathrm{grad}$ hot / cold | pair $\mathrm{Nu}_\mathrm{src}$ / $\mathrm{Nu}_\mathrm{grad}$ | before the removal: $\mathrm{Nu}_\mathrm{src}$ / $\mathrm{Nu}_\mathrm{grad}$ hot |
| ---: | ---: | ---: | ---: | ---: |
| 0.1 | 7.375 / 7.746 | 7.342 / 7.771 | 7.553 (+0.16 %) / 7.549 (+0.09 %) | 7.507 / 7.141 |
| 0.3 | 7.380 / 7.745 | 7.300 / 7.771 | 7.556 (+0.19 %) / 7.527 (-0.20 %) | 8.565 / 5.385 |

- Before the removal, viscous heating and the property change across the gap biased a single run with opposite sign for the hot and the cold wall (32 cells: $\mathrm{Nu}_\mathrm{src}$ 7.507 (-0.46 %) hot, 7.600 (+0.77 %) cold; $\mathrm{Nu}_\mathrm{grad}$ 7.141 (-5.3 %) and 7.998 (+6.1 %)). After the removal, the two estimates of a single run agree within 0.4 % at Mach 0.1, and the remaining difference (hot -2.2 %, cold +2.7 %) is the property asymmetry, which the pair cancels. For Mach 0.3, the hot run's estimates differ by 1.1 %, which is the near-wall part of the dissipation that the cell-centre $\tau : \nabla u$ misses.
- $\beta H$ of the pair mean is 0.1414 at 32 cells (+0.15 % relative to 0.1412) and 0.1413 at 64 (+0.06 %). The hot and the cold value differ from it by the property effect on the Peclet number.
- The source total and the wall gradient agree within 0.1 % after pairing. The source removes the heat that crosses the walls, which closes the fluid energy budget.
- The mixing-cup temperature is held to 2e-8 (32 cells) and 7e-9 (64 cells) of its target.

Limits:
- **Plane channel only.** In periodic arrays of spheres, $\beta$ drifted by more than 1 %, and the hot-wall and cold-wall runs disagreed (12 cells per diameter, cause not understood). Do not take an array Nusselt number from this source (note under `mean_temp_wall` in the case-file documentation). The viscous dissipation is removed with the cell-centre velocity gradients, which miss about 1 % of the wall heat next to the walls at Mach 0.3.
- **Near-wall velocity sawtooth (open).** For the no-slip isothermal wall (`bc_y%%beg = -16`), the streamwise velocity in the first four cells next to each wall alternates about the Poiseuille profile by up to 12 % of $U_b$ (32 cells, hot wall: $u/U_b$ = 0.195, 0.147, 0.459, 0.543 compared with 0.092, 0.268, 0.432, 0.584). The sawtooth is steady, uniform in $x$ and symmetric, and the temperature is smooth. The Nusselt numbers above are not affected at the 0.2 % level. The cause is not verified.
- **Round-off sensitivity.** For the default mapped WENO5 and `weno_eps = 1e-16`, the transverse momentum in the wall rows differs by 2 to 3 % between a GNU 13 `-O3` build and a debug build after 20 to 200 steps. Thus, the registered test uses non-mapped WENO3 with `weno_eps = 1e-6`, for which the builds agree to 5e-8 (relative). An AMD MI250X (Cray Fortran, OpenMP offload, one GCD) run agrees with the GNU CPU golden to 8e-8.

## Reproduce {#sec-validation-mean-forcing-channel-run}

```

./mfc.sh run examples/2D_thermal_channel/case.py -t pre_process simulation -n 1 -- --ny 32 --nx 25 --tw 330 --tend 0.3
python3 examples/2D_thermal_channel/check_nu.py <hot run directory> <cold run directory>
```

The cold run uses `--tw 270` in a copy of the directory (the output is written next to `case.py`). The tables were measured with GNU 13.3 (CPU, one rank, `-O3`). The suite runs the first 100 steps of the hot case as `2D -> Chemistry -> Thermal Channel -> Wall Temperature`. The golden of that test holds the conservative fields with a tolerance of 1e-6. The GNU 13 double -O3, reldebug and debug builds agree to 5e-8, and the AMD MI250X and an AMD CPU build agree to 8e-8 and 6e-8, respectively. Because single precision differs from double by 4e-4, the test is skipped in that lane.
