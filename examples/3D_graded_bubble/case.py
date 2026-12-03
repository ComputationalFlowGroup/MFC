#!/usr/bin/env python3
import json
import math
import sys

R0    = 1.0e-03      # initial bubble radius
rho_l = 1000.0
rho_g = 1.0
p_amb = 10.0e06
p_b0  = 3550.0

n_l   = 4.4          # stiffened gas EOS, water
Pi_l  = 6.0e08
n_b   = 1.4          # air
Pi_b  = 0.0

G_in  = 8.0e03       # soft end of the gradient, Pa
G_out = 28.0e03      # stiff end of the gradient, Pa

# Characteristic values
Rc = R0
rhoc = rho_l
Pc = p_amb
uc = math.sqrt(Pc/rhoc)
tc = Rc/uc

gamma_l  = 1.0 / (n_l - 1.0)
pinf_l   = n_l * (Pi_l / Pc) / (n_l - 1.0)
gamma_g  = 1.0 / (n_b - 1.0)
pinf_g   = n_b * (Pi_b / Pc) / (n_b - 1.0)
rho_l_nd = rho_l / rhoc
rho_g_nd = rho_g / rhoc
p_amb_nd = p_amb / Pc
p_b0_nd  = p_b0 / Pc

c_l = math.sqrt(n_l * (p_amb + Pi_l) / rho_l)
c_l_nd = c_l / uc

Ca_in  = G_in/Pc     # 0.078954
Ca_out = G_out/Pc    # 0.276339

# Grid
L = 4.0
N = 256
dx = L/N
x_a = -1.5
x_b_s = 1.5
a_s = 4.0
ppbr = 1.0/dx

dp = p_amb - p_b0
t_R = 0.915 * R0 * math.sqrt(rho_l / dp) / tc
dt = 1.7562e-04
Nt = int(1.4*t_R/dt)
N_save = max(1, Nt//100)
alpha_eps = 1.0e-06

r0         = 2.04    # bubble distance from the grading center, in R0 (= mm)
r_grad_beg = 1.0
r_grad_end = 3.0
_sl  = (Ca_out - Ca_in)/(r_grad_end - r_grad_beg)
_c0  = Ca_in + _sl*(r0 - r_grad_beg)
_gam = _sl/_c0
_cs  = Ca_in + _sl*min(max(r0 - 1.0 - r_grad_beg, 0.0), r_grad_end - r_grad_beg)
_cf  = Ca_in + _sl*min(max(r0 + 1.0 - r_grad_beg, 0.0), r_grad_end - r_grad_beg)

print(
    json.dumps(
        {
            "run_time_info": "T",
            "x_domain%beg": -L,           # quarter
            "x_domain%end": L,
            "y_domain%beg": 0.0,
            "y_domain%end": L,
            "z_domain%beg": 0.0,
            "z_domain%end": L,
            "stretch_x": "T", "a_x": a_s, "x_a": x_a, "x_b": x_b_s, "loops_x": 1,
            "stretch_y": "T", "a_y": a_s, "y_a": x_a, "y_b": x_b_s, "loops_y": 1,
            "stretch_z": "T", "a_z": a_s, "z_a": x_a, "z_b": x_b_s, "loops_z": 1,
            "cyl_coord": "F",
            "m": 2*N - 1,       
            "n": N - 1,
            "p": N - 1,
            "dt": dt,
            "t_step_start": 0,
            "t_step_stop": Nt,
            "t_step_save": N_save,
            "num_patches": 2,
            "model_eqns": 2,
            "alt_soundspeed": "F",
            "num_fluids": 2,
            "mpp_lim": "T",
            "mixture_err": "T",
            "time_stepper": 3,
            "weno_order": 3,
            "weno_eps": 1.0e-16,
            "weno_Re_flux": "F",
            "weno_avg": "F",
            "avg_state": 2,
            "mapped_weno": "T",
            "null_weights": "F",
            "mp_weno": "F",
            "riemann_solver": 1,
            "wave_speeds": 1,
            "fd_order": 4,
            "bc_x%beg": -6,             
            "bc_x%end": -6,
            "bc_y%beg": -2,
            "bc_y%end": -6,
            "bc_z%beg": -2,
            "bc_z%end": -6,
            "format": 1,
            "precision": 1,
            "prim_vars_wrt": "T",
            "parallel_io": "T",
            "hypoelasticity": "T",
            "graded": "T",
            "viscous": "F",               
            "probe_wrt": "T",
            "num_probes": 9,
            "probe(1)%x":  0.0, "probe(1)%y": 0.0, "probe(1)%z": 0.0,
            "probe(2)%x": -1.5, "probe(2)%y": 0.0, "probe(2)%z": 0.0,
            "probe(3)%x":  1.5, "probe(3)%y": 0.0, "probe(3)%z": 0.0,
            "probe(4)%x": -3.0, "probe(4)%y": 0.0, "probe(4)%z": 0.0,
            "probe(5)%x":  3.0, "probe(5)%y": 0.0, "probe(5)%z": 0.0,
            "probe(6)%x":  0.0, "probe(6)%y": 1.5, "probe(6)%z": 0.0,
            "probe(7)%x":  0.0, "probe(7)%y": 3.0, "probe(7)%z": 0.0,
            "probe(8)%x": -8.0, "probe(8)%y": 0.0, "probe(8)%z": 0.0,
            "probe(9)%x":  8.0, "probe(9)%y": 0.0, "probe(9)%z": 0.0,
            "patch_icpp(1)%geometry": 9,
            "patch_icpp(1)%x_centroid": 0.0,
            "patch_icpp(1)%y_centroid": 0.0,
            "patch_icpp(1)%z_centroid": 0.0,
            "patch_icpp(1)%length_x": 500.0,
            "patch_icpp(1)%length_y": 500.0,
            "patch_icpp(1)%length_z": 500.0,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%vel(3)": 0.0,
            "patch_icpp(1)%pres": p_amb_nd,
            "patch_icpp(1)%alpha_rho(1)": (1.0 - alpha_eps)*rho_l_nd,
            "patch_icpp(1)%alpha_rho(2)": alpha_eps*rho_g_nd,
            "patch_icpp(1)%alpha(1)": 1.0 - alpha_eps,
            "patch_icpp(1)%alpha(2)": alpha_eps,
            "patch_icpp(2)%geometry": 8,
            "patch_icpp(2)%smoothen": "T",
            "patch_icpp(2)%smooth_patch_id": 1,
            "patch_icpp(2)%smooth_coeff": 1.0,
            "patch_icpp(2)%x_centroid": 0.0,
            "patch_icpp(2)%y_centroid": 0.0,
            "patch_icpp(2)%z_centroid": 0.0,
            "patch_icpp(2)%radius": 1.0,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%vel(3)": 0.0,
            "patch_icpp(2)%pres": p_b0_nd,
            "patch_icpp(2)%alpha_rho(1)": alpha_eps*rho_l_nd,
            "patch_icpp(2)%alpha_rho(2)": (1.0 - alpha_eps)*rho_g_nd,
            "patch_icpp(2)%alpha(1)": alpha_eps,
            "patch_icpp(2)%alpha(2)": 1.0 - alpha_eps,
            "fluid_pp(1)%gamma": gamma_l,
            "fluid_pp(1)%pi_inf": pinf_l,
            "fluid_pp(1)%Ca_inv": Ca_in,
            "fluid_pp(1)%graded_Ca_inv": "T",
            "fluid_pp(1)%graded_Re": "F",
            "fluid_pp(1)%graded_type": 2,         # radial
            "fluid_pp(1)%graded_profile": 1,      # linear
            "fluid_pp(1)%graded_Ca_inv_init": Ca_in,
            "fluid_pp(1)%graded_Ca_inv_end": Ca_out,
            "fluid_pp(1)%graded_center_loc(1)": -r0,   
            "fluid_pp(1)%graded_center_loc(2)": 0.0,
            "fluid_pp(1)%graded_center_loc(3)": 0.0,
            "fluid_pp(1)%graded_r_beg": r_grad_beg,
            "fluid_pp(1)%graded_r_end": r_grad_end,
            "fluid_pp(2)%gamma": gamma_g,
            "fluid_pp(2)%pi_inf": pinf_g,
            "fluid_pp(2)%Ca_inv": 0.0,
            "fluid_pp(2)%graded_Ca_inv": "F",
            "fluid_pp(2)%graded_Re": "F",
        }
    )
)
