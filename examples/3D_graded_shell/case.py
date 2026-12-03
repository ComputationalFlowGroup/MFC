#!/usr/bin/env python3

import math
import json

# match reference case from matlab
beta    = 5       # b/a  or beta
nu0     = 0.25       # Poisson's ratio 0
E0_bar  = 1000.0    # E0/p_i or E0_bar
n_exp   = 2       # power-law exponent

# Derived nondimensional material properties
a_nd     = 1.0                              # inner radius
b_nd     = beta * a_nd                      # outer radius
p_i_nd   = 1.0                              # internal pressure
p_ext_nd = 0.001                              # exterior pressure (sigma_r(b)=0)

rho_solid_nd = 1.0
rho_gas_nd   = 1.0e-3                       # lighter gas

G0_nd = E0_bar / (2.0 * (1.0 + nu0))        # G0/p_i
K0_nd = E0_bar / (3.0 * (1.0 - 2.0 * nu0))  # K0/p_i, constant
#modify
G_inner = G0_nd * (a_nd / a_nd) ** n_exp    # = G0_nd
G_outer = G0_nd * (b_nd / a_nd) ** n_exp

# Stiffened-gas parameters for the solid
n_liq        = 2.35
Pi_inf_solid = (K0_nd + 4.0 * G0_nd / 3.0) / n_liq
n_gas        = 1.4

# wave speed at the stiffest point (outer wall) -- sets dt 
cl_max = math.sqrt((K0_nd + 4.0 * G_outer / 3.0) / rho_solid_nd)

buf = 3 * a_nd                 # buffer of gas outside the shell
L   = b_nd + buf
N = 128                           
dx = L / N

# cells across the shell thickness
cells_in_shell = (b_nd - a_nd) / dx

#cfl = 0.05 #replace w adapt cfl?
#dt  = cfl * dx / cl_max

# run long enough to ring several times about equilibrium, then average ?
t_ring   = 2.0 * (b_nd - a_nd) / cl_max      # one radial round trip
n_rings  = 20
t_end    = n_rings * t_ring
t_save   = t_end/100.0
#Nt       = int(math.ceil(t_end / dt))
#Nsave    = max(1, Nt // 200)        

alph_eps = 1.0e-6

# =============================================================================
print(
    json.dumps(
         {
            # Logistics
            "run_time_info": "T",
            # Computational Domain Parameters
            "x_domain%beg": 0.0,
            "x_domain%end": L,
            "y_domain%beg": 0.0,
            "y_domain%end": L,
            "z_domain%beg": 0.0, 
            "z_domain%end": L,
            "stretch_x":    "F",
            "loops_x":      2, #check
            "a_x":          4.0e0, #placeholder
            "x_a":          0,             
            "x_b":          b_nd,
            "stretch_y":    "F",
            "loops_y":      2, #check
            "a_y":          4.0e0, 
            "y_a":          0,
            "y_b":          b_nd,
            "stretch_z":    "F",
            "loops_z":      2, 
            "a_z":          4.0e0,
            "z_a":          0,
            "z_b":          b_nd,
            "cyl_coord": "F",
            "m": N - 1, 
            "n": N - 1,
            "p": N - 1,
            "cfl_adap_dt": "T",
            "cfl_target": 0.1,
            "n_start": 0,
            "t_stop": t_end,
            "t_save": t_save,
            # Simulation Algorithm Parameters
            "num_patches": 3,
            "model_eqns": 2,
            "alt_soundspeed": "F",
            "num_fluids": 2,
            "mpp_lim": "T",
            "mixture_err": "T",
            "time_stepper": 3,
            "weno_order": 3,
            "weno_eps": 1.0e-16,
            "mapped_weno": "T",
            "null_weights": "F",
            "weno_avg": "F",
            "riemann_solver": 1,
            "wave_speeds": 1,
            "avg_state": 2,
            "fd_order": 4,
            "bc_x%beg": -2,
            "bc_x%end": -6,
            "bc_y%beg": -2,
            "bc_y%end": -6,
            "bc_z%beg": -2,
            "bc_z%end": -6,
            # Patch 1: background gas
            "patch_icpp(1)%geometry": 9,
            "patch_icpp(1)%x_centroid": L/2,
            "patch_icpp(1)%y_centroid": L/2,
            "patch_icpp(1)%z_centroid": L/2,
            "patch_icpp(1)%length_x": L,
            "patch_icpp(1)%length_y": L,
            "patch_icpp(1)%length_z": L,
            "patch_icpp(1)%vel(1)": 0.0,
            "patch_icpp(1)%vel(2)": 0.0,
            "patch_icpp(1)%vel(3)": 0.0,
            "patch_icpp(1)%pres": max(p_ext_nd, 1.0e-3),
            "patch_icpp(1)%alpha_rho(1)": alph_eps * rho_solid_nd,
            "patch_icpp(1)%alpha_rho(2)": (1.0 - alph_eps) * rho_gas_nd,
            "patch_icpp(1)%alpha(1)": alph_eps,
            "patch_icpp(1)%alpha(2)": 1.0 - alph_eps,
            "patch_icpp(1)%tau_e(1)": 0.0,
            "patch_icpp(1)%tau_e(2)": 0.0,
            "patch_icpp(1)%tau_e(3)": 0.0,
            "patch_icpp(1)%tau_e(4)": 0.0,
            "patch_icpp(1)%tau_e(5)": 0.0,
            "patch_icpp(1)%tau_e(6)": 0.0,
            # Patch 2: solid shell, sphere of radius b centered on the origin
            "patch_icpp(2)%geometry": 8,
            "patch_icpp(2)%x_centroid": 0.0,
            "patch_icpp(2)%y_centroid": 0.0,
            "patch_icpp(2)%z_centroid": 0.0,
            "patch_icpp(2)%radius": b_nd,
            "patch_icpp(2)%alter_patch(1)": "T",
            "patch_icpp(2)%vel(1)": 0.0,
            "patch_icpp(2)%vel(2)": 0.0,
            "patch_icpp(2)%vel(3)": 0.0,
            "patch_icpp(2)%pres": max(p_ext_nd, 1.0e-3),
            "patch_icpp(2)%alpha_rho(1)": (1.0 - alph_eps) * rho_solid_nd,
            "patch_icpp(2)%alpha_rho(2)": alph_eps * rho_gas_nd,
            "patch_icpp(2)%alpha(1)": 1.0 - alph_eps,
            "patch_icpp(2)%alpha(2)": alph_eps,
            "patch_icpp(2)%tau_e(1)": 0.0,
            "patch_icpp(2)%tau_e(2)": 0.0,
            "patch_icpp(2)%tau_e(3)": 0.0,
            "patch_icpp(2)%tau_e(4)": 0.0,
            "patch_icpp(2)%tau_e(5)": 0.0,
            "patch_icpp(2)%tau_e(6)": 0.0,
            "patch_icpp(2)%smoothen": "T",
            "patch_icpp(2)%smooth_patch_id": 1,
            "patch_icpp(2)%smooth_coeff"    : 1.0,
            # Patch 3: pressurized cavity, sphere of radius a
            "patch_icpp(3)%geometry": 8,
            "patch_icpp(3)%x_centroid": 0.0,
            "patch_icpp(3)%y_centroid": 0.0,
            "patch_icpp(3)%z_centroid": 0.0,
            "patch_icpp(3)%radius": a_nd,
            "patch_icpp(3)%alter_patch(2)": "T",
            "patch_icpp(3)%smoothen": "F",
            "patch_icpp(3)%vel(1)": 0.0,
            "patch_icpp(3)%vel(2)": 0.0,
            "patch_icpp(3)%vel(3)": 0.0,
            "patch_icpp(3)%pres": p_i_nd,
            "patch_icpp(3)%alpha_rho(1)": alph_eps * rho_solid_nd,
            "patch_icpp(3)%alpha_rho(2)": (1.0 - alph_eps) * rho_gas_nd,
            "patch_icpp(3)%alpha(1)": alph_eps,
            "patch_icpp(3)%alpha(2)": 1.0 - alph_eps,
            "patch_icpp(3)%tau_e(1)": 0.0,
            "patch_icpp(3)%tau_e(2)": 0.0,
            "patch_icpp(3)%tau_e(3)": 0.0,
            "patch_icpp(3)%tau_e(4)": 0.0,
            "patch_icpp(3)%tau_e(5)": 0.0,
            "patch_icpp(3)%tau_e(6)": 0.0,
            "patch_icpp(3)%smoothen": "T",
            "patch_icpp(3)%smooth_patch_id": 2, 
            "patch_icpp(3)%smooth_coeff"    : 1.0, 
            "hypoelasticity": "T",
            "graded": "T",
            # ---- Fluid 1: graded solid ----
            "fluid_pp(1)%gamma": 1.0 / (n_liq - 1.0),
            "fluid_pp(1)%pi_inf": n_liq * Pi_inf_solid / (n_liq - 1.0),
            # G(r) = G0*(r/a)^n
            #"fluid_pp(1)%Ca_inv": G0_nd,
            "fluid_pp(1)%graded_Ca_inv": "T",
            "fluid_pp(1)%graded_Re": "F",
            "fluid_pp(1)%graded_type": 2,         # radial
            "fluid_pp(1)%graded_profile": 3,      # power law
            "fluid_pp(1)%graded_Ca_inv_init": G_inner,
            "fluid_pp(1)%graded_Ca_inv_end": G_outer,
            "fluid_pp(1)%graded_center_loc(1)": 0.0,
            "fluid_pp(1)%graded_center_loc(2)": 0.0,
            "fluid_pp(1)%graded_center_loc(3)": 0.0,
            "fluid_pp(1)%graded_r_beg": a_nd, 
            "fluid_pp(1)%graded_r_end": b_nd, 
            "fluid_pp(1)%graded_exp": n_exp, #n
            "fluid_pp(1)%graded_pf_coeff": a_nd, #k
            "fluid_pp(1)%graded_scaling": a_nd,
            "fluid_pp(2)%gamma": 1.0 / (n_gas - 1.0),
            "fluid_pp(2)%pi_inf": 0.0,
            "fluid_pp(2)%Ca_inv": 0.0,
            "fluid_pp(2)%graded_Ca_inv": "F",
            "fluid_pp(2)%graded_Re": "F",
            # pre stress?
            # ---- output ----
            "format": 1,
            "precision": 2,
            "prim_vars_wrt": "T", 
            "parallel_io": "T",
            "probe_wrt": "T",
            "num_probes": 5,
            "probe(1)%x": a_nd + 0.02*(b_nd - a_nd),
            "probe(1)%y": 0.0,
            "probe(1)%z": 0.0,
            "probe(2)%x": a_nd + 0.25*(b_nd - a_nd),
            "probe(2)%y": 0.0, 
            "probe(2)%z": 0.0,
            "probe(3)%x": a_nd + 0.50*(b_nd - a_nd),
            "probe(3)%y": 0.0,
            "probe(3)%z": 0.0,
            "probe(4)%x": a_nd + 0.75*(b_nd - a_nd),
            "probe(4)%y": 0.0,
            "probe(4)%z": 0.0,
            "probe(5)%x": b_nd - 0.02*(b_nd - a_nd),
            "probe(5)%y": 0.0,
            "probe(5)%z": 0.0,
        }
    )
)
