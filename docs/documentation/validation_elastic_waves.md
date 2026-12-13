@page validation_elastic_waves Hypoelastic Wave Speeds

# Hypoelastic solids: longitudinal and shear Riemann problems

**Status:** validated (first order in the jump, at small jumps). **Code:** `master` at 5838b641c. **Examples:** `examples/1D_sodHypo`, `examples/2D_hypo_shear_contact`. See also @ref validation.

For `hypoelasticity = T`, the deviatoric stress obeys $\dot\tau = 2G\,\mathrm{dev}(D)$ plus the objective rotation terms. Thus, a 1D compression changes $\tau_{xx}$ at the rate $\frac{4}{3}G\,\partial_x u$, and a shear changes $\tau_{xy}$ at $G\,\partial_x v$. Linear elastodynamics then predicts longitudinal waves at $c_L = \sqrt{(K + 4G/3)/\rho}$, with $K = \gamma(p + \pi_\infty)$ the bulk modulus of the stiffened gas, and shear waves at $c_S = \sqrt{G/\rho}$. For a jump at rest, the Riemann solution of the linear system is

- normal stress $\sigma = -p + \tau_{xx}$: $u^* = (\sigma_R - \sigma_L)/(Z_l + Z_r)$ with $Z = \rho c_L$. Across each longitudinal wave, $dp = -(K/M)\,d\sigma$ and $d\tau_{xx} = (4G/3)/M\,d\sigma$, with $M = K + 4G/3$.
- shear stress: $v^* - v_0 = (\tau_{xy,R} - \tau_{xy,L})/(Z_l + Z_r)$ with $Z = \rho c_S$, and $\tau_{xy}^* = \tau_{xy,L} + Z_l (v^* - v_0)$.

`examples/1D_sodHypo/check_elastic.py` measures the plateau values (median over the middle 60 % of each plateau) and the front positions (where u, or $v - v_0$, crosses half its plateau value) before printing their errors against these formulas. All tables were measured with GNU 13.3 (CPU, one rank, double precision) on `master` at 5838b641c. One resolution of each was repeated on an NVIDIA A100 (NVHPC 25.11, OpenACC) and gave the same digits shown, except where noted.

## Longitudinal waves {#sec-validation-elastic-longitudinal}

| Item | Value |
| :--- | :--- |
| Material | water, stiffened gas $\gamma$ = 4.4, $\pi_\infty$ = 6e8 Pa, 1000 kg/m^3, G = 10 GPa: $c_L$ = 3997 m/s against a sound speed of 1625 m/s |
| Riemann problem | $x \in [0, 1]$ m, jump at 0.5 m: left pressure `--pL` (1e8 Pa in the example, 1e6 Pa for the small-jump sweep), right 1e5 Pa, $\tau = 0$, at rest |
| Numerics | WENO5, HLL, SSP-RK3, `fd_order` = 4, 200 steps to 64 us (202 cells; dt scales with the cells); extrapolation ends |
| Measured | $u^*$, $p^*$ and $\tau_{xx}^*$ on both sides of the contact (errors relative to the jump: $\vert u^*\vert$ for $u^*$, $\vert \Delta\sigma\vert$ on that side otherwise), front speeds |

Small jump (`--pL 1e6`, $\Delta\sigma/M$ = 6e-5):

| cells | $u^*$ error | worst $p^*$, $\tau_{xx}^*$ error | left front speed - 1 | right front speed - 1 |
| ---: | ---: | ---: | ---: | ---: |
| 202 | +6.6e-5 | +1.2e-4 | +5.9e-4 | +6.2e-4 |
| 404 | +1.0e-5 | +3.9e-5 | +1.7e-4 | +2.0e-4 |
| 808 | +7.6e-7 | +2.6e-5 | +8.6e-5 | +1.1e-4 |
| 1616 | +1.2e-7 | +2.4e-5 | +3.5e-5 | +6.1e-5 |

The front speeds converge to $c_L$ (to 4e-5 at 1616 cells). The plateau stresses level off at 2.4e-5 of the jump, which is the size of the neglected second-order terms ($\Delta\sigma/M$ = 6e-5). The 404-cell run on the A100 gives the same values to the digits printed.

For the example jump (1e8 Pa, $\Delta\sigma/M$ = 6e-3) on 202 cells, the errors are +6.1e-5 in $u^*$, +2.8e-3 in the worst plateau stress, and -1.4e-3 and +2.3e-3 in the front speeds. The errors are O($\Delta\sigma/M$), as expected of a first-order prediction for a jump this size. The speed of the compressive (right-moving) wave is above $c_L$ and that of the expansion below it.

## Shear waves {#sec-validation-elastic-shear}

| Item | Value |
| :--- | :--- |
| Material | ideal gas $\gamma$ = 1.4, G = 1, p = 1, density 1 (left) and 2 (right) of x = 0.5 (two identical components), $c_S$ = 1 (left) and 0.7071 (right) |
| Riemann problem | $\tau_{xy}$ = 0 (left) and 1e-3 (right), uniform tangential velocity $v_0$ = 1, periodic in y (8 cells) |
| Numerics | first-order MUSCL, HLLD, forward Euler, CFL 0.5 on $c_L$, t = 0.25 (`--steps` = ceil(0.8265 N)) |
| Measured | $v^* - v_0$, $\tau_{xy}^*$ (relative errors), shear front speeds |

| cells | $v^* - v_0$ error | $\tau_{xy}^*$ error | left front speed - 1 | right front speed - 1 |
| ---: | ---: | ---: | ---: | ---: |
| 64 | -3.6e-5 | +4.9e-5 | +1.37e-2 | -1.50e-2 |
| 128 | +8.9e-11 | +1.4e-8 | +7.2e-3 | -7.4e-3 |
| 256 | +1.3e-10 | -3.6e-11 | +3.7e-3 | -3.7e-3 |
| 512 | +7.8e-11 | -3.2e-11 | +1.9e-3 | -1.8e-3 |

The plateau is exact to round-off once the waves have left the contact region (at 64 cells the plateau is only a few cells wide). The front speeds converge at first order, which is the order of the scheme. At every resolution, both measured fronts sit about 0.2 cells to the left of the linear positions, which makes the left wave look fast and the right one slow by the same amount. The 128-cell run on the A100 gives the same values.

Limits: the tests cover only linear waves (the jumps are small or their nonlinear error is reported) in one material per test, without plastic or damage models.

## Reproduce {#sec-validation-elastic-run}

```

./mfc.sh run examples/1D_sodHypo/case.py -t pre_process simulation post_process -n 1 -- -N 404 --pL 1e6
python3 examples/1D_sodHypo/check_elastic.py examples/1D_sodHypo --case-args "-N 404 --pL 1e6"
./mfc.sh run examples/2D_hypo_shear_contact/case.py -t pre_process simulation post_process -n 1 -- -N 128 --steps 106
python3 examples/1D_sodHypo/check_elastic.py examples/2D_hypo_shear_contact --case-args "-N 128 --steps 106"
```
