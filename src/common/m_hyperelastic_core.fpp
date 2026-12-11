!>
!! @file
!! @brief Contains module m_hyperelastic_core

#:include 'macros.fpp'
#:include 'case.fpp'

!> @brief Cell-local hyperelastic constitutive kernels, shared by every target. Given the reference map's gradient in one cell,
!! these build the left Cauchy-Green tensor B = F F^T with F = (grad xi)^-1, then the Cauchy stress, the elastic strain energy and
!! the wave-speed stash. They take no grid globals and hold no module state, so the simulation can call them from inside its GPU
!! loop over the windowed interior while pre_process computes the same quantities for the t = 0 files and post_process for output.
!! What is NOT here is the finite-difference gradient of xi itself and the loop bounds it is valid over: those are the caller's,
!! because the simulation keeps device-resident coefficient arrays and a ghost-layer window, and the host targets do not.
module m_hyperelastic_core

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion, only: s_compute_species_fraction, s_convert_species_to_mixture_variables_kernel
    use m_finite_differences, only: s_compute_finite_difference_coefficients
    use m_graded, only: s_grade_Ca_inv, Ca_inv_graded_flag

    implicit none

    private; public :: s_hyperelastic_stash_defaults, s_hyperelastic_left_cauchy_green, s_hyperelastic_cauchy_stress, &
        & s_hyperelastic_cell_materials, s_hyperelastic_stress_from_reference_map

contains

    !> Reference-state defaults for the WHOLE stash, written for every cell before the constitutive guards. A cell with no solid
    !! phase skips the elastic update, and so does a degenerate reference map (det(grad_xi) <= verysmall). But the Riemann solver
    !! reads this stash at EVERY interface whenever hyperelasticity is on, and divides by the stashed J. These slots are
    !! primitive-only -- no conservative counterpart initialises them -- so left unwritten the read is of uninitialised memory, and
    !! a zero J there gives a NaN wave speed. The undeformed state B = I is the honest default: no strain energy, tr(B) = tr(B^-1) =
    !! 3, J = 1, unit diagonals.
    subroutine s_hyperelastic_stash_defaults(q_prim_vf, j, k, l)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer, intent(in)                                    :: j, k, l
        integer                                                :: i

        q_prim_vf(eqn_idx%elastic_W)%sf(j, k, l) = 0._wp
        q_prim_vf(eqn_idx%trB)%sf(j, k, l) = 3._wp
        q_prim_vf(eqn_idx%Jdet)%sf(j, k, l) = 1._wp
        q_prim_vf(eqn_idx%trBinv)%sf(j, k, l) = 3._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_dims
            q_prim_vf(eqn_idx%Bdiag%beg - 1 + i)%sf(j, k, l) = 1._wp
            q_prim_vf(eqn_idx%Binvdiag%beg - 1 + i)%sf(j, k, l) = 1._wp
        end do

    end subroutine s_hyperelastic_stash_defaults

    !> F = (grad_xi)^-1, J = det(F) and B = F F^T from one cell's reference-map gradient, branched on num_dims at runtime (num_dims
    !! is a module variable, not an Fypp constant -- it is only available at Fypp preprocessing time under case_optimization builds,
    !! see toolchain/mfc/case.py's __get_sim_fpp). grad_xi comes in packed by column (1D: dxix_dx; 2D: dxix_dx, dxiy_dx, dxix_dy,
    !! dxiy_dy; 3D the same pattern over three columns) and is clobbered into F. btensor_c goes out holding B in the symmetric (xx,
    !! xy, yy, xz, yz, zz) order eqn_idx%stress uses, truncated to b_size - 1 entries for num_dims < 3, with J at b_size. valid is
    !! false for a degenerate map, and btensor_c is then untouched: the caller keeps the reference-state defaults.
    subroutine s_hyperelastic_left_cauchy_green(grad_xi, btensor_c, valid)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), dimension(tensor_size), intent(inout) :: grad_xi
        real(wp), dimension(b_size), intent(out)        :: btensor_c
        logical, intent(out)                            :: valid
        #:if FIXED_BOUNDS
            real(wp), dimension(10) :: adj  !< adjugate of grad_xi, its determinant at tensor_size
        #:else
            real(wp), dimension(tensor_size) :: adj
        #:endif
        integer :: i

        valid = .false.

        if (num_dims == 1) then
            ! the "determinant" of a 1x1 matrix is itself
            adj(tensor_size) = grad_xi(1)
        else if (num_dims == 2) then
            ! adjoint of a 2x2 [[a,b],[c,d]] is [[d,-b],[-c,a]]
            adj(1) = grad_xi(4)
            adj(2) = -grad_xi(2)
            adj(3) = -grad_xi(3)
            adj(4) = grad_xi(1)
            adj(tensor_size) = grad_xi(1)*grad_xi(4) - grad_xi(3)*grad_xi(2)
        else
            adj(1) = grad_xi(5)*grad_xi(9) - grad_xi(6)*grad_xi(8)
            adj(2) = -(grad_xi(2)*grad_xi(9) - grad_xi(3)*grad_xi(8))
            adj(3) = grad_xi(2)*grad_xi(6) - grad_xi(3)*grad_xi(5)
            adj(4) = -(grad_xi(4)*grad_xi(9) - grad_xi(6)*grad_xi(7))
            adj(5) = grad_xi(1)*grad_xi(9) - grad_xi(3)*grad_xi(7)
            adj(6) = -(grad_xi(1)*grad_xi(6) - grad_xi(4)*grad_xi(3))
            adj(7) = grad_xi(4)*grad_xi(8) - grad_xi(5)*grad_xi(7)
            adj(8) = -(grad_xi(1)*grad_xi(8) - grad_xi(2)*grad_xi(7))
            adj(9) = grad_xi(1)*grad_xi(5) - grad_xi(2)*grad_xi(4)
            adj(tensor_size) = grad_xi(1)*(grad_xi(5)*grad_xi(9) - grad_xi(6)*grad_xi(8)) - grad_xi(2)*(grad_xi(4)*grad_xi(9) &
                & - grad_xi(6)*grad_xi(7)) + grad_xi(3)*(grad_xi(4)*grad_xi(8) - grad_xi(5)*grad_xi(7))
        end if

        if (adj(tensor_size) <= verysmall) return
        valid = .true.

        if (num_dims == 1) then
            ! F = 1/grad_xi; J = det(F) = F (1x1 again); B_xx = F**2
            grad_xi(1) = 1._wp/adj(tensor_size)
            btensor_c(b_size) = grad_xi(1)
            btensor_c(1) = grad_xi(1)**2
        else if (num_dims == 2) then
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, tensor_size - 1
                grad_xi(i) = adj(i)/adj(tensor_size)
            end do
            btensor_c(b_size) = 1._wp/adj(tensor_size)
            ! B = F F^T (grad_xi now holds F, organization 1-2: F_xx, F_yx; 3-4: F_xy, F_yy)
            btensor_c(1) = grad_xi(1)**2 + grad_xi(3)**2
            btensor_c(3) = grad_xi(2)**2 + grad_xi(4)**2
            btensor_c(2) = grad_xi(1)*grad_xi(2) + grad_xi(3)*grad_xi(4)
        else
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, tensor_size - 1
                grad_xi(i) = adj(i)/adj(tensor_size)
            end do
            btensor_c(b_size) = 1._wp/adj(tensor_size)
            ! B = F F^T, the left Cauchy-Green tensor
            btensor_c(1) = grad_xi(1)**2 + grad_xi(2)**2 + grad_xi(3)**2
            btensor_c(3) = grad_xi(4)**2 + grad_xi(5)**2 + grad_xi(6)**2
            btensor_c(6) = grad_xi(7)**2 + grad_xi(8)**2 + grad_xi(9)**2
            btensor_c(2) = grad_xi(1)*grad_xi(4) + grad_xi(2)*grad_xi(5) + grad_xi(3)*grad_xi(6)
            btensor_c(4) = grad_xi(1)*grad_xi(7) + grad_xi(2)*grad_xi(8) + grad_xi(3)*grad_xi(9)
            btensor_c(5) = grad_xi(4)*grad_xi(7) + grad_xi(5)*grad_xi(8) + grad_xi(6)*grad_xi(9)
        end if

    end subroutine s_hyperelastic_left_cauchy_green

    !> Dispatch to the constitutive model in force. Each solver writes the Cauchy stress, the full elastic strain energy and the
    !! wave-speed stash for this cell, and consumes btensor_c destructively (it is projected onto its deviator in place).
    subroutine s_hyperelastic_cauchy_stress(btensor_c, q_prim_vf, Ca_inv_param, Ca_inv_2_param, j, k, l)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        real(wp), dimension(b_size), intent(inout)             :: btensor_c
        real(wp), intent(in)                                   :: Ca_inv_param, Ca_inv_2_param
        integer, intent(in)                                    :: j, k, l

        if (hyper_model == hyper_model_neo_hookean) then
            call s_neoHookean_cauchy_solver(btensor_c, q_prim_vf, Ca_inv_param, j, k, l)
        else if (hyper_model == hyper_model_mooney_rivlin) then
            call s_Mooney_Rivlin_cauchy_solver(btensor_c, q_prim_vf, Ca_inv_param, Ca_inv_2_param, j, k, l)
        end if

    end subroutine s_hyperelastic_cauchy_stress

    !> One cell's elastic material constants: the mixture-averaged inverse Cauchy number (graded where a fluid asks for it, keyed on
    !! the reference map, so the grading follows the material and not the lab frame) and Mooney-Rivlin's second constant. Shared so
    !! the host targets mix exactly as the simulation does; the species fractions come from the PRIMITIVE array because this is also
    !! called over ghost cells, where the conserved buffers are deliberately not filled at a physical boundary.
    subroutine s_hyperelastic_cell_materials(q_prim_vf, Ca_invs_in, Ca_inv_2s_in, j, k, l, Ca_inv_cell, Ca_inv_2_cell, rho_cell, &
        & gamma_cell)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        ! Per-fluid Ca_inv and Mooney-Rivlin C2, passed in rather than read from fluid_pp: fluid_pp is a host derived type and
        ! this runs inside the simulation's device loop, so the caller owns a device-resident copy.
        real(wp), dimension(num_fluids), intent(in) :: Ca_invs_in, Ca_inv_2s_in
        integer, intent(in)                         :: j, k, l
        real(wp), intent(out)                       :: Ca_inv_cell, Ca_inv_2_cell, rho_cell, gamma_cell
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(amd_num_fluids_max) :: alpha_k, alpha_rho_k, Ca_inv_graded_loc
        #:else
            real(wp), dimension(num_fluids) :: alpha_k, alpha_rho_k, Ca_inv_graded_loc
        #:endif
        real(wp) :: pi_inf_cell, qv_cell, xi_x, xi_y, xi_z
        integer  :: i

        call s_compute_species_fraction(q_prim_vf, j, k, l, alpha_rho_k, alpha_k)

        xi_x = q_prim_vf(eqn_idx%xi%beg)%sf(j, k, l)
        xi_y = 0._wp; xi_z = 0._wp
        if (num_dims >= 2) xi_y = q_prim_vf(eqn_idx%xi%beg + 1)%sf(j, k, l)
        if (num_dims == 3) xi_z = q_prim_vf(eqn_idx%xi%end)%sf(j, k, l)

        ! Graded Ca_inv: default every entry to the static (non-graded) value, then override only the fluids flagged
        ! graded_Ca_inv. The graded test is load-bearing, not a shortcut: s_initialize_graded runs only when graded = T, so
        ! Ca_inv_graded_flag is unallocated otherwise and reading it would be a fault, not a false.
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            Ca_inv_graded_loc(i) = Ca_invs_in(i)
            if (graded) then
                if (Ca_inv_graded_flag(i)) call s_grade_Ca_inv(xi_x, xi_y, xi_z, i, Ca_inv_graded_loc(i))
            end if
        end do

        call s_convert_species_to_mixture_variables_kernel(rho_cell, gamma_cell, pi_inf_cell, qv_cell, alpha_k, alpha_rho_k, &
            & Ca_inv_K=Ca_inv_cell, Ca_inv=Ca_inv_graded_loc)
        rho_cell = max(rho_cell, sgm_eps)
        Ca_inv_cell = max(Ca_inv_cell, sgm_eps)

        ! Mooney-Rivlin's second material constant: a plain alpha-weighted mixture average, same as Ca_inv's own static
        ! (non-graded) mixing -- grading C2 independently is not supported.
        Ca_inv_2_cell = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            Ca_inv_2_cell = Ca_inv_2_cell + alpha_k(i)*Ca_inv_2s_in(i)
        end do

    end subroutine s_hyperelastic_cell_materials

    !> Host-side driver: fill the stress rows, the strain energy and the wave-speed stash of a primitive array over `bounds`, from
    !! the reference map that array already carries. For pre_process (so the t = 0 files hold the stress and the strain energy the
    !! deformation implies, instead of leaving the first step's pressure short by W/gamma) and for post_process (so the written
    !! stress is the stress, computed from xi by the same kernels, and not whatever the conserved rows happen to hold). The
    !! simulation does NOT use this: it has device-resident coefficients and a ghost-layer window to respect.
    !!
    !! The gradient stencil is CLAMPED to the interior: a cell nearer the domain edge than fd_number takes the deformation
    !! gradient of the nearest cell that has a full interior stencil. So this driver reads no ghost cell and needs no boundary
    !! condition, which is what lets pre_process use it at all -- its coordinate arrays stop at the interior, and f_rmt_ghost
    !! would need x_cc past it. In the interior proper the result is the simulation's own, cell for cell; in the outermost
    !! fd_number cells per side the simulation instead builds its gradient on f_rmt_ghost's ghost reference map, which holds the
    !! ghost stretch at unity whatever the interior carries, so the two differ there. That difference is a property of the
    !! reference-map boundary condition, not of this driver. A grid with fewer than 2*fd_number + 1 interior cells in any active
    !! direction cannot centre a single full stencil, and is left at the reference-state defaults.
    impure subroutine s_hyperelastic_stress_from_reference_map(q_prim_vf, bounds, subtract_strain_energy)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        type(int_bounds_info), dimension(1:3), intent(in)      :: bounds
        ! Take W/gamma back out of the primitive pressure, as s_hyperelastic_rmt_stress_update does, for a caller whose
        ! q_prim_vf(E) came from inverting an energy that already carries W -- post_process reading a restart file. A caller
        ! building an initial condition must NOT ask for it: there q_prim_vf(E) is the pressure the case file asked for, and the
        ! conversion to conservative variables is what adds W to the energy.
        logical, optional, intent(in)         :: subtract_strain_energy
        logical                               :: subtract_W
        real(wp), allocatable, dimension(:,:) :: fd_coeff_x_loc, fd_coeff_y_loc, fd_coeff_z_loc
        real(wp), dimension(num_fluids)       :: Ca_invs_loc, Ca_inv_2s_loc
        real(wp), dimension(tensor_size)      :: grad_xi
        real(wp), dimension(b_size)           :: btensor_c
        real(wp)                              :: Ca_inv_cell, Ca_inv_2_cell, rho_cell, gamma_cell
        logical                               :: valid
        integer                               :: j, k, l, r, d, jc, kc, lc

        subtract_W = .false.
        if (present(subtract_strain_energy)) subtract_W = subtract_strain_energy

        do j = 1, num_fluids
            Ca_invs_loc(j) = fluid_pp(j)%Ca_inv
            Ca_inv_2s_loc(j) = fluid_pp(j)%Ca_inv_2
        end do

        ! A direction needs 2*fd_number + 1 interior cells to centre one full stencil. With fewer, the coefficient routine
        ! builds an EMPTY interior section, so every coefficient stays undefined, and the clamp below cannot keep the stencil
        ! inside the interior either. There is no gradient to compute: leave the whole range at the reference-state defaults
        ! s_hyperelastic_stash_defaults writes (B = I, no stress, no strain energy) and return.
        if (m < 2*fd_number .or. (n > 0 .and. n < 2*fd_number) .or. (p > 0 .and. p < 2*fd_number)) then
            do l = bounds(3)%beg, bounds(3)%end
                do k = bounds(2)%beg, bounds(2)%end
                    do j = bounds(1)%beg, bounds(1)%end
                        call s_hyperelastic_stash_defaults(q_prim_vf, j, k, l)
                    end do
                end do
            end do
            return
        end if

        ! local_buff_size = 0 and an explicit interior section: the coefficients are then built only over
        ! fd_number .. q - fd_number, exactly the cells the clamp below centres a stencil on, and no coordinate outside the
        ! interior is read. Allocated wider so the clamped index is always in bounds.
        allocate (fd_coeff_x_loc(-fd_number:fd_number,-fd_number:m + fd_number))
        call s_compute_finite_difference_coefficients(m, x_cc(0:m), fd_coeff_x_loc, 0, fd_number, fd_order)
        if (n > 0) then
            allocate (fd_coeff_y_loc(-fd_number:fd_number,-fd_number:n + fd_number))
            call s_compute_finite_difference_coefficients(n, y_cc(0:n), fd_coeff_y_loc, 0, fd_number, fd_order)
        end if
        if (p > 0) then
            allocate (fd_coeff_z_loc(-fd_number:fd_number,-fd_number:p + fd_number))
            call s_compute_finite_difference_coefficients(p, z_cc(0:p), fd_coeff_z_loc, 0, fd_number, fd_order)
        end if

        do l = bounds(3)%beg, bounds(3)%end
            lc = max(fd_number, min(l, p - fd_number))
            do k = bounds(2)%beg, bounds(2)%end
                kc = max(fd_number, min(k, n - fd_number))
                do j = bounds(1)%beg, bounds(1)%end
                    jc = max(fd_number, min(j, m - fd_number))

                    call s_hyperelastic_stash_defaults(q_prim_vf, j, k, l)
                    call s_hyperelastic_cell_materials(q_prim_vf, Ca_invs_loc, Ca_inv_2s_loc, j, k, l, Ca_inv_cell, &
                                                       & Ca_inv_2_cell, rho_cell, gamma_cell)
                    if (Ca_inv_cell <= verysmall) cycle

                    do r = 1, tensor_size
                        grad_xi(r) = 0._wp
                    end do
                    ! Packed by column, in the order s_hyperelastic_left_cauchy_green documents
                    do r = -fd_number, fd_number
                        do d = 1, num_dims
                            grad_xi(d) = grad_xi(d) + q_prim_vf(eqn_idx%xi%beg - 1 + d)%sf(jc + r, k, l)*fd_coeff_x_loc(r, jc)
                        end do
                    end do
                    if (n > 0) then
                        do r = -fd_number, fd_number
                            do d = 1, num_dims
                                grad_xi(num_dims + d) = grad_xi(num_dims + d) + q_prim_vf(eqn_idx%xi%beg - 1 + d)%sf(j, kc + r, &
                                        & l)*fd_coeff_y_loc(r, kc)
                            end do
                        end do
                    end if
                    if (p > 0) then
                        do r = -fd_number, fd_number
                            do d = 1, num_dims
                                grad_xi(2*num_dims + d) = grad_xi(2*num_dims + d) + q_prim_vf(eqn_idx%xi%beg - 1 + d)%sf(j, k, &
                                        & lc + r)*fd_coeff_z_loc(r, lc)
                            end do
                        end do
                    end if

                    call s_hyperelastic_left_cauchy_green(grad_xi, btensor_c, valid)
                    if (.not. valid) cycle
                    call s_hyperelastic_cauchy_stress(btensor_c, q_prim_vf, Ca_inv_cell, Ca_inv_2_cell, j, k, l)
                    if (subtract_W) q_prim_vf(eqn_idx%E)%sf(j, k, l) = q_prim_vf(eqn_idx%E)%sf(j, k, &
                        & l) - q_prim_vf(eqn_idx%elastic_W)%sf(j, k, l)/gamma_cell
                end do
            end do
        end do

        deallocate (fd_coeff_x_loc)
        if (n > 0) deallocate (fd_coeff_y_loc)
        if (p > 0) deallocate (fd_coeff_z_loc)

    end subroutine s_hyperelastic_stress_from_reference_map

    !> Trace of B (the full 3D invariant I1, with (3 - num_dims) added for the directions frozen at identity stretch -- see
    !! misc/hyperelastic_acoustic_tensor.py's plane_strain_reduction() for the derivation) and the in-place deviatoric projection
    !! dev(B) = B - tr(B)/3 * I. Shared by both Cauchy-stress solvers below. The diagonal positions in the symmetric (xx, xy, yy,
    !! xz, yz, zz) storage order are the triangular numbers k(k+1)/2 for k = 1..num_dims, so a single runtime loop over num_dims
    !! covers every dimensionality with no branching at all.
    subroutine s_hyperelastic_trace_and_deviator(btensor_c, trace)

        $:GPU_ROUTINE(parallelism='[seq]')
        real(wp), dimension(b_size), intent(inout) :: btensor_c
        real(wp), intent(out)                      :: trace
        real(wp), parameter                        :: f13 = 1._wp/3._wp
        integer                                    :: dk, diag_idx

        trace = real(3 - num_dims, wp)
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            trace = trace + btensor_c(dk*(dk + 1)/2)
        end do

        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            diag_idx = dk*(dk + 1)/2
            btensor_c(diag_idx) = btensor_c(diag_idx) - f13*trace
        end do

    end subroutine s_hyperelastic_trace_and_deviator

    !> Compute the neo-Hookean Cauchy stress from the left Cauchy-Green tensor
    subroutine s_neoHookean_cauchy_solver(btensor_c, q_prim_vf, Ca_inv_param, j, k, l)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        real(wp), dimension(b_size), intent(inout)             :: btensor_c
        real(wp), intent(in)                                   :: Ca_inv_param
        integer, intent(in)                                    :: j, k, l
        real(wp)                                               :: trace
        integer                                                :: i, dk  !< Generic loop iterators

        call s_hyperelastic_trace_and_deviator(btensor_c, trace)

        ! dividing by the jacobian for neo-Hookean model setting the tensor to the stresses for riemann solver
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, b_size - 1
            q_prim_vf(eqn_idx%stress%beg + i - 1)%sf(j, k, l) = Ca_inv_param*btensor_c(i)/btensor_c(b_size)
        end do
        ! First invariant strain energy: W = Ca_inv/2 * (I1 - 3), neo-Hookean model. Stashed as the FULL energy (already scaled
        ! by Ca_inv_param), not energy-per-unit-modulus, because Mooney-Rivlin has two independent constants that do not scale
        ! together.
        q_prim_vf(eqn_idx%elastic_W)%sf(j, k, l) = 0.5_wp*Ca_inv_param*(trace - 3.0_wp)/btensor_c(b_size)
        ! tr(B) and J = det(F), stashed for the Riemann solver's direct wave speed (see m_riemann_solver_hll.fpp)
        q_prim_vf(eqn_idx%trB)%sf(j, k, l) = trace
        q_prim_vf(eqn_idx%Jdet)%sf(j, k, l) = btensor_c(b_size)
        ! Direction-aligned diagonal entries of B itself, for the Riemann solver's exact B_nn at whichever direction it is
        ! sweeping (replaces the old tau_nn-based substitution, which stopped being exact once Mooney-Rivlin's C2 term could also
        ! contribute to tau_nn -- see m_riemann_state.fpp). btensor_c now holds dev(B) (mutated in place by
        ! s_hyperelastic_trace_and_deviator above), so B_dd = dev(B)_dd + trace/3.
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            q_prim_vf(eqn_idx%Bdiag%beg - 1 + dk)%sf(j, k, l) = btensor_c(dk*(dk + 1)/2) + trace/3._wp
        end do
        ! tr(B^-1) and B^-1's diagonal are left at the reference-state defaults the caller already wrote: this model has no B^-1
        ! at all, and Ca_inv_2 is prohibited under hyper_model = 1, so the C2 term they feed is identically zero. Writing nothing
        ! here keeps one owner for that default rather than two conventions.

    end subroutine s_neoHookean_cauchy_solver

    !> Compute the Mooney-Rivlin Cauchy stress from the left Cauchy-Green tensor: tau = (1/J)*(2*C1*dev(B) - 2*C2*dev(B^-1)), C1 =
    !! Ca_inv_param/2, C2 = Ca_inv_2_param (reduces exactly to neo-Hookean at C2 = 0). Derived and verified in
    !! misc/hyperelastic_acoustic_tensor.py's mooney_rivlin() (the continuum form) and mooney_rivlin_implementation_check() (the
    !! discrete identities used below: B^-1 computed via its own adjoint/determinant rather than a second grad_xi inversion, the
    !! second invariant I2 = 0.5*(tr(B)^2 - tr(B^2)), and the 1D/2D frozen-direction convention for tr(B^2)).
    subroutine s_Mooney_Rivlin_cauchy_solver(btensor_c, q_prim_vf, Ca_inv_param, Ca_inv_2_param, j, k, l)

        $:GPU_ROUTINE(parallelism='[seq]')
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        real(wp), dimension(b_size), intent(inout)             :: btensor_c
        real(wp), intent(in)                                   :: Ca_inv_param, Ca_inv_2_param
        integer, intent(in)                                    :: j, k, l
        real(wp)                                               :: trB, trB2, trBinv, I2, C1, C2, J_det, detB
        real(wp)                                               :: sum_all, sum_diag
        real(wp), parameter                                    :: f13 = 1._wp/3._wp
        real(wp), dimension(6)                                 :: Binv
        integer                                                :: i, dk, diag_idx

        C1 = 0.5_wp*Ca_inv_param
        C2 = Ca_inv_2_param
        J_det = btensor_c(b_size)
        detB = J_det*J_det

        ! tr(B^2), via tr(B^2) = 2*sum(all stored components^2) - sum(diagonal components^2) + (3 - num_dims) for the frozen
        ! directions' unit diagonal entries (each off-diagonal component appears twice in the full symmetric matrix, each diagonal
        ! component once) -- avoids a per-component diagonal/off-diagonal branch.
        sum_all = 0._wp; sum_diag = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, b_size - 1
            sum_all = sum_all + btensor_c(i)**2
        end do
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            sum_diag = sum_diag + btensor_c(dk*(dk + 1)/2)**2
        end do
        trB2 = 2._wp*sum_all - sum_diag + real(3 - num_dims, wp)

        ! B^-1 via its own adjoint/determinant (determinant of B is J**2), the same cofactor pattern already used to invert
        ! grad_xi -- computed from B directly (not grad_xi) so this routine does not need grad_xi's pre-inversion value, which is
        ! no longer available by this point.
        if (num_dims == 1) then
            Binv(1) = 1._wp/btensor_c(1)
        else if (num_dims == 2) then
            Binv(1) = btensor_c(3)/detB
            Binv(3) = btensor_c(1)/detB
            Binv(2) = -btensor_c(2)/detB
        else
            Binv(1) = (btensor_c(3)*btensor_c(6) - btensor_c(5)**2)/detB
            Binv(3) = (btensor_c(1)*btensor_c(6) - btensor_c(4)**2)/detB
            Binv(6) = (btensor_c(1)*btensor_c(3) - btensor_c(2)**2)/detB
            Binv(2) = (btensor_c(4)*btensor_c(5) - btensor_c(2)*btensor_c(6))/detB
            Binv(4) = (btensor_c(2)*btensor_c(5) - btensor_c(3)*btensor_c(4))/detB
            Binv(5) = (btensor_c(2)*btensor_c(4) - btensor_c(1)*btensor_c(5))/detB
        end if

        trBinv = real(3 - num_dims, wp)
        ! Stash B^-1's raw (pre-deviatoric) direction-aligned diagonal entries for the Riemann solver's exact B^-1_nn at whichever
        ! direction it sweeps, before the dev(B^-1) projection below overwrites them.
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            trBinv = trBinv + Binv(dk*(dk + 1)/2)
            q_prim_vf(eqn_idx%Binvdiag%beg - 1 + dk)%sf(j, k, l) = Binv(dk*(dk + 1)/2)
        end do

        ! dev(B^-1) in place in the local Binv array (dev(B) itself is taken care of by the trace-and-deviator call below, which
        ! mutates btensor_c into dev(B) in place -- after that call, both arrays hold the deviatoric tensor, so the stress loop
        ! further down needs no diagonal/off-diagonal branch either)
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            diag_idx = dk*(dk + 1)/2
            Binv(diag_idx) = Binv(diag_idx) - f13*trBinv
        end do

        ! Likewise, stash B's own raw diagonal entries before the trace-and-deviator call below mutates btensor_c into dev(B) in
        ! place.
        $:GPU_LOOP(parallelism='[seq]')
        do dk = 1, num_dims
            q_prim_vf(eqn_idx%Bdiag%beg - 1 + dk)%sf(j, k, l) = btensor_c(dk*(dk + 1)/2)
        end do

        call s_hyperelastic_trace_and_deviator(btensor_c, trB)
        I2 = 0.5_wp*(trB*trB - trB2)

        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, b_size - 1
            q_prim_vf(eqn_idx%stress%beg + i - 1)%sf(j, k, l) = (2._wp*C1*btensor_c(i) - 2._wp*C2*Binv(i))/J_det
        end do

        ! Strain energy W = C1*(I1 - 3) + C2*(I2 - 3), stashed as the full energy
        q_prim_vf(eqn_idx%elastic_W)%sf(j, k, l) = (C1*(trB - 3._wp) + C2*(I2 - 3._wp))/J_det
        ! tr(B), J = det(F), and tr(B^-1) (already computed above), stashed for the Riemann solver's direct wave speed (see
        ! m_riemann_solver_hll.fpp). The direction-aligned B_nn/B^-1_nn diagonal entries (eqn_idx%Bdiag and eqn_idx%Binvdiag) were
        ! already stashed above, before this call mutated btensor_c/Binv into deviatoric form.
        q_prim_vf(eqn_idx%trB)%sf(j, k, l) = trB
        q_prim_vf(eqn_idx%Jdet)%sf(j, k, l) = J_det
        q_prim_vf(eqn_idx%trBinv)%sf(j, k, l) = trBinv

    end subroutine s_Mooney_Rivlin_cauchy_solver

end module m_hyperelastic_core
