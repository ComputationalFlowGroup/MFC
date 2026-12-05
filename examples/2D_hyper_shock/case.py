#!/usr/bin/env python3
"""2D shock in water striking a Neo-Hookean solid slab.

The 2D counterpart of 3D_hyper_shock, and the pattern to copy for a hyperelastic case: the drive is a
shock, so the solid is loaded by what arrives at it rather than by a stress written into the initial
condition. That matters, because a hyperelastic initial stress cannot be prescribed at all --
patch_icpp%tau_e is read only under hypoelasticity, and hyperelastic stress is recomputed every RHS
call from the gradient of the reference map, which pre-process can only seed as the identity. See
examples/2D_hypo_shear_contact for the hypoelastic problem that does prescribe its stress.

Three patches, all full-height: a shocked water state on the left, ambient water on the right, and a
solid slab in the middle that the shock runs into. Everything is non-dimensionalised on water's
density and sound speed, as in the 3D case.

    ./mfc.sh run examples/2D_hyper_shock/case.py -t pre_process simulation -n 1
"""

import argparse
import json
import math

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--mfc", type=json.loads, default={})
parser.add_argument("--solver", choices=("hll", "hllc"), default="hllc")
parser.add_argument("--hyper-model", type=int, choices=(1, 2), default=1, help="1 Neo-Hookean, 2 Mooney-Rivlin")
parser.add_argument("-N", type=int, default=200, help="Cells across the long (x) direction")
parser.add_argument("--ny", type=int, default=40)
parser.add_argument("--steps", type=int, default=None, help="Override the wave-transit step count")
args = parser.parse_args()

patmos = 101325.0
eps = 1.0e-6

# Water, stiffened gas.
rho_w, gamma_w, K_w = 1000.0, 7.12, 2.2e9
B_w = K_w / gamma_w - patmos
c_w = math.sqrt(gamma_w * (patmos + B_w) / rho_w)

# Solid: same equation of state as the water, plus a shear modulus.
E0 = 1.0e9
Ca_inv = E0 / 2
rho_s, gamma_s, K_s = 1000.0, gamma_w, K_w
B_s = K_s / gamma_s - patmos

# Shock strength.
P_amp = 200000.0 + patmos

# Non-dimensionalisation, on water's density and acoustic scale.
stress_char = rho_w * c_w**2 / gamma_w
B_w_n, B_s_n = B_w / stress_char, B_s / stress_char
p_r_n, p_l_n = patmos / stress_char, P_amp / stress_char
rho_w_n, rho_s_n = rho_w / rho_w, rho_s / rho_w
c_w_n = math.sqrt(gamma_w * (p_r_n + B_w_n) / rho_w_n)
Ca_inv_nd = Ca_inv / stress_char

# Grid: a long channel, square cells.
Nx, Ny = args.N, args.ny
Lx = 4.0
dx = Lx / Nx
Ly = Ny * dx

# Post-shock state, from the stiffened-gas shock relations (as in 3D_hyper_shock).
g, p_l, p_r, B_r, r_r, c_r = gamma_w, p_l_n, p_r_n, B_w_n, rho_w_n, c_w_n
rho_shock_l = (((g + 1) / (g - 1)) * ((p_l + B_r) / (p_r + B_r)) + 1) / ((g + 1) / (g - 1) + (p_l + B_r) / (p_r + B_r)) * r_r
shock_l = (c_r / g) * ((p_l / p_r) - 1) * (p_r / (p_r + B_r)) / (math.sqrt(((g + 1) / (2 * g)) * ((p_l / p_r) - 1) * (p_r / (p_r + B_r)) + 1))
s_nd = c_r * math.sqrt((g + 1.0) / (2.0 * g) * (((p_l + B_r) / (p_r + B_r)) - 1.0) + 1.0)

# Run until the shock has crossed the slab and a little beyond.
dt = 0.0005
t_end = 1.1 * (0.75 * Lx - 0.1 * Lx) / s_nd
Nt = args.steps if args.steps is not None else int(math.ceil(t_end / dt))

case = {
    "run_time_info": "T",
    "x_domain%beg": 0.0,
    "x_domain%end": Lx,
    "y_domain%beg": 0.0,
    "y_domain%end": Ly,
    "m": Nx - 1,
    "n": Ny - 1,
    "p": 0,
    "dt": dt,
    "t_step_start": 0,
    "t_step_stop": Nt,
    "t_step_save": max(1, Nt // 20),
    "num_patches": 3,
    "model_eqns": 2,  # hyperelasticity requires the 5-equation model
    "num_fluids": 2,
    "mpp_lim": "T",
    "mixture_err": "T",
    "time_stepper": 3,
    "weno_order": 5,
    "weno_eps": 1.0e-16,
    "weno_Re_flux": "F",
    "weno_avg": "F",
    "mapped_weno": "T",
    "null_weights": "F",
    "mp_weno": "F",
    "riemann_solver": {"hll": 1, "hllc": 2}[args.solver],
    "wave_speeds": 1,
    "avg_state": 2,
    # x: the shock runs out of the right end. y: periodic, so the slab is effectively of infinite extent
    # across the channel and the loading stays one-dimensional until the slab deforms.
    "bc_x%beg": -3,
    "bc_x%end": -3,
    "bc_y%beg": -1,
    "bc_y%end": -1,
    "format": 2,
    "precision": 2,
    "prim_vars_wrt": "T",
    "parallel_io": "T",
    # Hyperelasticity: the reference map is advected (rmt), and the deformation gradient is recovered
    # from it with an fd_order-wide stencil.
    "hyperelasticity": "T",
    "rmt": "T",
    "hyper_model": args.hyper_model,
    "fd_order": 4,
    # Fluid 1: water, no shear strength.
    "fluid_pp(1)%gamma": 1.0 / (gamma_w - 1.0),
    "fluid_pp(1)%eos": "stiffened_gas",
    "fluid_pp(1)%pi_inf": gamma_w * B_w_n / (gamma_w - 1.0),
    "fluid_pp(1)%Ca_inv": 0,
    # Fluid 2: the solid.
    "fluid_pp(2)%gamma": 1.0 / (gamma_s - 1.0),
    "fluid_pp(2)%eos": "stiffened_gas",
    "fluid_pp(2)%pi_inf": gamma_s * B_s_n / (gamma_s - 1.0),
    "fluid_pp(2)%Ca_inv": Ca_inv_nd,
    # Patch 1: the post-shock water driving from the left.
    "patch_icpp(1)%geometry": 3,
    "patch_icpp(1)%x_centroid": 0.05 * Lx,
    "patch_icpp(1)%y_centroid": Ly / 2,
    "patch_icpp(1)%length_x": 0.1 * Lx,
    "patch_icpp(1)%length_y": Ly,
    "patch_icpp(1)%vel(1)": shock_l,
    "patch_icpp(1)%vel(2)": 0.0,
    "patch_icpp(1)%pres": p_l_n,
    "patch_icpp(1)%alpha_rho(1)": (1.0 - eps) * rho_shock_l,
    "patch_icpp(1)%alpha_rho(2)": eps * rho_s_n,
    "patch_icpp(1)%alpha(1)": 1.0 - eps,
    "patch_icpp(1)%alpha(2)": eps,
    # Patch 2: ambient water filling the rest.
    "patch_icpp(2)%geometry": 3,
    "patch_icpp(2)%x_centroid": 0.55 * Lx,
    "patch_icpp(2)%y_centroid": Ly / 2,
    "patch_icpp(2)%length_x": 0.9 * Lx,
    "patch_icpp(2)%length_y": Ly,
    "patch_icpp(2)%vel(1)": 0.0,
    "patch_icpp(2)%vel(2)": 0.0,
    "patch_icpp(2)%pres": p_r_n,
    "patch_icpp(2)%alpha_rho(1)": (1.0 - eps) * rho_w_n,
    "patch_icpp(2)%alpha_rho(2)": eps * rho_s_n,
    "patch_icpp(2)%alpha(1)": 1.0 - eps,
    "patch_icpp(2)%alpha(2)": eps,
    # Patch 3: the solid slab the shock runs into, overwriting the middle of patch 2.
    "patch_icpp(3)%geometry": 3,
    "patch_icpp(3)%x_centroid": 0.5 * Lx,
    "patch_icpp(3)%y_centroid": Ly / 2,
    "patch_icpp(3)%length_x": 0.3 * Lx,
    "patch_icpp(3)%length_y": Ly,
    "patch_icpp(3)%vel(1)": 0.0,
    "patch_icpp(3)%vel(2)": 0.0,
    "patch_icpp(3)%pres": p_r_n,
    "patch_icpp(3)%alpha_rho(1)": eps * rho_w_n,
    "patch_icpp(3)%alpha_rho(2)": (1.0 - eps) * rho_s_n,
    "patch_icpp(3)%alpha(1)": eps,
    "patch_icpp(3)%alpha(2)": 1.0 - eps,
    "patch_icpp(3)%alter_patch(2)": "T",
}

print(json.dumps(case))
