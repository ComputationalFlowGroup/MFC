!>
!! @file
!! @brief Contains module m_hyperelastic

#:include 'macros.fpp'

!> @brief Computes the left Cauchy-Green deformation tensor and hyperelastic stress source terms, from the reference map (Reference
!! Map Technique, rmt) advected by m_riemann_solver_hll.fpp

module m_hyperelastic

    use m_derived_types
    use m_global_parameters
    use m_variables_conversion
    use m_finite_differences
    use m_hyperelastic_core, only: s_hyperelastic_stash_defaults, s_hyperelastic_cell_materials, &
        & s_hyperelastic_left_cauchy_green, s_hyperelastic_cauchy_stress
    use m_boundary_common, only: s_populate_variables_buffers

    implicit none

    private; public :: s_hyperelastic_rmt_stress_update, s_initialize_hyperelastic_module, s_finalize_hyperelastic_module, &
        & s_hyperelastic_update_fd_coeffs, s_hyperelastic_refresh_stash, s_hyperelastic_seed_stash

    real(wp), allocatable, dimension(:,:) :: fd_coeff_x_hyper
    real(wp), allocatable, dimension(:,:) :: fd_coeff_y_hyper
    real(wp), allocatable, dimension(:,:) :: fd_coeff_z_hyper
    $:GPU_DECLARE(create='[fd_coeff_x_hyper, fd_coeff_y_hyper, fd_coeff_z_hyper]')
    real(wp), allocatable, dimension(:) :: Ca_invs_hyper
    $:GPU_DECLARE(create='[Ca_invs_hyper]')
    real(wp), allocatable, dimension(:) :: Ca_inv_2s_hyper  !< Mooney-Rivlin's second material constant (C2), per fluid
    $:GPU_DECLARE(create='[Ca_inv_2s_hyper]')

    !> Ghost layers the stress update extends into, per direction. The constitutive update is cell-local but its reference-map
    !! gradient reads xi at j +/- fd_number, so how far past the interior it can run is bounded by two things: fd_coeff_*_hyper is
    !! dimensioned from -fd_number (see the allocation below), and the xi it reads must stay inside buff_size. Hence min(fd_number,
    !! buff_size - fd_number), and zero in an inactive direction. Covering those layers matters because the frame interior alone
    !! leaves the ghost ring holding an uncorrected pressure -- too high by W/gamma -- and an unwritten stash, which the
    !! reconstruction then reads.
    integer :: hyper_wx = 0, hyper_wy = 0, hyper_wz = 0
    $:GPU_DECLARE(create='[hyper_wx, hyper_wy, hyper_wz]')

contains

    !> Initialize the hyperelastic module
    impure subroutine s_initialize_hyperelastic_module

        integer :: i  !< generic iterator

        ! Sized to m_alloc/n_alloc/p_alloc (the largest AMR fine-block batch extent, not the coarse grid's own m/n/p): the
        ! AMR fine advance swaps m/n/p to a block's (or batch's) own values and reuses this same module-level workspace.

        hyper_wx = max(0, min(fd_number, buff_size - fd_number))
        hyper_wy = 0; if (n > 0) hyper_wy = hyper_wx
        hyper_wz = 0; if (p > 0) hyper_wz = hyper_wx
        $:GPU_UPDATE(device='[hyper_wx, hyper_wy, hyper_wz]')

        @:ALLOCATE(Ca_invs_hyper(1:num_fluids), Ca_inv_2s_hyper(1:num_fluids))
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            Ca_invs_hyper(i) = fluid_pp(i)%Ca_inv
            Ca_inv_2s_hyper(i) = fluid_pp(i)%Ca_inv_2
        end do
        $:GPU_UPDATE(device='[Ca_invs_hyper, Ca_inv_2s_hyper]')

        ! s_compute_finite_difference_coefficients always extends fd_number beyond the interior on each side
        @:ALLOCATE(fd_coeff_x_hyper(-fd_number:fd_number, -fd_number:m_alloc + fd_number))
        if (n > 0) then
            @:ALLOCATE(fd_coeff_y_hyper(-fd_number:fd_number, -fd_number:n_alloc + fd_number))
        end if
        if (p > 0) then
            @:ALLOCATE(fd_coeff_z_hyper(-fd_number:fd_number, -fd_number:p_alloc + fd_number))
        end if

        ! Computing centered finite difference coefficients
        call s_hyperelastic_update_fd_coeffs()

    end subroutine s_initialize_hyperelastic_module

    !> (Re)compute the centered finite-difference coefficients from the current grid globals (m/n/p, x/y/z_cc) and push them to the
    !! device. Called at init and by the AMR fine-block swap/restore (m_amr_frame.fpp), where the grid globals flip between the
    !! coarse grid and a fine block: the coefficients are spacing-dependent, so reusing coarse ones on the fine grid would silently
    !! corrupt every deformation-gradient component the stress and wave-speed correction are built from.
    impure subroutine s_hyperelastic_update_fd_coeffs()

        ! the AMR fine-IB setup swaps grids before this module initializes (s_initialize_modules order); no RHS runs until
        ! after init, so skipping is correct -- init then computes the coarse coefficients and every subsequent swap/restore
        ! recomputes for the active grid
        if (.not. allocated(fd_coeff_x_hyper)) return

        call s_compute_finite_difference_coefficients(m, x_cc, fd_coeff_x_hyper, buff_size, fd_number, fd_order)
        $:GPU_UPDATE(device='[fd_coeff_x_hyper]')
        if (n > 0) then
            call s_compute_finite_difference_coefficients(n, y_cc, fd_coeff_y_hyper, buff_size, fd_number, fd_order)
            $:GPU_UPDATE(device='[fd_coeff_y_hyper]')
        end if
        if (p > 0) then
            call s_compute_finite_difference_coefficients(p, z_cc, fd_coeff_z_hyper, buff_size, fd_number, fd_order)
            $:GPU_UPDATE(device='[fd_coeff_z_hyper]')
        end if

    end subroutine s_hyperelastic_update_fd_coeffs

    !> Compute the left Cauchy-Green deformation tensor and update the hyperelastic stress
    subroutine s_hyperelastic_rmt_stress_update(q_cons_vf, q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf

        #:if FIXED_BOUNDS
            real(wp), dimension(10) :: grad_xi
            real(wp), dimension(7)  :: btensor_c
        #:else
            real(wp), dimension(tensor_size) :: grad_xi
            real(wp), dimension(b_size)      :: btensor_c
        #:endif
        real(wp) :: rho, gamma
        real(wp) :: Ca_inv_local, Ca_inv_2_local
        logical  :: valid
        integer  :: j, k, l, i, r

        $:GPU_PARALLEL_LOOP(collapse=3, &
                            & private='[i, j, k, l, r, rho, gamma, Ca_inv_local, Ca_inv_2_local, grad_xi, btensor_c, valid]')
        do l = -hyper_wz, p + hyper_wz
            do k = -hyper_wy, n + hyper_wy
                do j = -hyper_wx, m + hyper_wx
                    ! Reference-state defaults for the whole stash first, for every cell: the Riemann solver reads the stash at
                    ! every interface and divides by the stashed J, and either guard below can skip the elastic update.
                    call s_hyperelastic_stash_defaults(q_prim_vf, j, k, l)
                    ! The species fractions this reads come from the PRIMITIVE array, not the conserved one, because this loop
                    ! runs into the ghost shells. m_rhs.fpp fills the conserved buffers only under igr, and its conversion range
                    ! cv_int widens into the buffer only where bc >= 0 -- at a physical boundary the conserved ghosts are
                    ! deliberately not read, the primitive ones being filled from the boundary conditions instead.
                    call s_hyperelastic_cell_materials(q_prim_vf, Ca_invs_hyper, Ca_inv_2s_hyper, j, k, l, Ca_inv_local, &
                                                       & Ca_inv_2_local, rho, gamma)

                    ! Ca_inv_local is clamped only to sgm_eps = 1e-16, which is below verysmall = 1e-12, so this guard really
                    ! does reject a cell with no solid phase.
                    if (Ca_inv_local > verysmall) then
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, tensor_size
                            grad_xi(i) = 0._wp
                        end do
                        ! grad_xi, packed by column in the order s_hyperelastic_left_cauchy_green documents, branched on
                        ! num_dims at runtime (num_dims is a module variable here, not an fypp constant -- it is only available
                        ! at Fypp preprocessing time under case_optimization builds, see toolchain/mfc/case.py's __get_sim_fpp).
                        ! The accumulation stays here rather than in the shared core because the coefficients are this module's
                        ! device-resident arrays.
                        if (num_dims == 1) then
                            ! grad_xi is the scalar d(xi_x)/dx
                            $:GPU_LOOP(parallelism='[seq]')
                            do r = -fd_number, fd_number
                                grad_xi(1) = grad_xi(1) + q_prim_vf(eqn_idx%xi%beg)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                            end do
                        else if (num_dims == 2) then
                            ! grad_xi is 2x2: 1-2: dxix_dx, dxiy_dx; 3-4: dxix_dy, dxiy_dy
                            $:GPU_LOOP(parallelism='[seq]')
                            do r = -fd_number, fd_number
                                grad_xi(1) = grad_xi(1) + q_prim_vf(eqn_idx%xi%beg)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                                grad_xi(2) = grad_xi(2) + q_prim_vf(eqn_idx%xi%beg + 1)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                                grad_xi(3) = grad_xi(3) + q_prim_vf(eqn_idx%xi%beg)%sf(j, k + r, l)*fd_coeff_y_hyper(r, k)
                                grad_xi(4) = grad_xi(4) + q_prim_vf(eqn_idx%xi%beg + 1)%sf(j, k + r, l)*fd_coeff_y_hyper(r, k)
                            end do
                        else
                            ! grad_xi is 3x3: 1-3: dxix_dx, dxiy_dx, dxiz_dx; 4-6: dxix_dy, dxiy_dy, dxiz_dy; 7-9: dxix_dz,
                            ! dxiy_dz, dxiz_dz
                            $:GPU_LOOP(parallelism='[seq]')
                            do r = -fd_number, fd_number
                                ! derivatives in the x-direction
                                grad_xi(1) = grad_xi(1) + q_prim_vf(eqn_idx%xi%beg)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                                grad_xi(2) = grad_xi(2) + q_prim_vf(eqn_idx%xi%beg + 1)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                                grad_xi(3) = grad_xi(3) + q_prim_vf(eqn_idx%xi%end)%sf(j + r, k, l)*fd_coeff_x_hyper(r, j)
                                ! derivatives in the y-direction
                                grad_xi(4) = grad_xi(4) + q_prim_vf(eqn_idx%xi%beg)%sf(j, k + r, l)*fd_coeff_y_hyper(r, k)
                                grad_xi(5) = grad_xi(5) + q_prim_vf(eqn_idx%xi%beg + 1)%sf(j, k + r, l)*fd_coeff_y_hyper(r, k)
                                grad_xi(6) = grad_xi(6) + q_prim_vf(eqn_idx%xi%end)%sf(j, k + r, l)*fd_coeff_y_hyper(r, k)
                                ! derivatives in the z-direction
                                grad_xi(7) = grad_xi(7) + q_prim_vf(eqn_idx%xi%beg)%sf(j, k, l + r)*fd_coeff_z_hyper(r, l)
                                grad_xi(8) = grad_xi(8) + q_prim_vf(eqn_idx%xi%beg + 1)%sf(j, k, l + r)*fd_coeff_z_hyper(r, l)
                                grad_xi(9) = grad_xi(9) + q_prim_vf(eqn_idx%xi%end)%sf(j, k, l + r)*fd_coeff_z_hyper(r, l)
                            end do
                        end if

                        call s_hyperelastic_left_cauchy_green(grad_xi, btensor_c, valid)

                        if (valid) then
                            call s_hyperelastic_cauchy_stress(btensor_c, q_prim_vf, Ca_inv_local, Ca_inv_2_local, j, k, l)
                            ! Take the elastic strain energy back out of the pressure. Both Cauchy solvers stash the FULL strain
                            ! energy (already scaled by their own material constant(s)), not energy-per-unit-modulus, since
                            ! Mooney-Rivlin has two independent constants that do not scale together.
                            q_prim_vf(eqn_idx%E)%sf(j, k, l) = q_prim_vf(eqn_idx%E)%sf(j, k, &
                                      & l) - q_prim_vf(eqn_idx%elastic_W)%sf(j, k, l)/gamma
                            ! The Cauchy stress conservative scalar field
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, b_size - 1
                                q_cons_vf(eqn_idx%stress%beg + i - 1)%sf(j, k, &
                                          & l) = rho*q_prim_vf(eqn_idx%stress%beg + i - 1)%sf(j, k, l)
                            end do
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_hyperelastic_rmt_stress_update

    !> Refresh the stash against the state q_cons_vf holds now, for a consumer that runs outside the RHS. The stash is recomputed
    !! every RHS call, so after a completed time step it describes the last RHS stage, not the updated state. This repeats the
    !! sequence s_compute_rhs uses -- convert, fill the primitive buffers the reference-map gradient stencil reads, then the stress
    !! update -- and introduces no state of its own.
    !!
    !! q_cons_vf is intent(inout), not intent(in): the stress update's last step writes the conservative Cauchy stress back as
    !! rho times the primitive stress it has just recomputed, so the conserved array does not fall out of step with the stash.
    !! Every caller holds that array writably and hands it straight on to s_infinite_relaxation_k, which is itself inout.
    !! @param skip_bc Suppress the buffer fill. An AMR fine block takes .true.: its ghosts come from the coarse level
    !!   through amr_cons_br, not from this frame's boundary conditions or MPI faces, and s_populate_variables_buffers
    !!   would act on the block frame as though it were the domain. Those ghosts are one update old, so the block's
    !!   outermost interior cells carry an O(dt) stash error; every other cell is exact. Pass ibounds covering the
    !!   buffered extent there, so the ghosts come from the block's own register rather than from shared scratch.
    impure subroutine s_hyperelastic_refresh_stash(q_cons_vf, q_prim_vf, q_T_sf, bc_type, ibounds, skip_bc, pb_in, mv_in)

        type(scalar_field), dimension(sys_size), intent(inout)                                               :: q_cons_vf
        type(scalar_field), dimension(sys_size), intent(inout)                                               :: q_prim_vf
        type(scalar_field), intent(inout)                                                                    :: q_T_sf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                           :: bc_type
        type(int_bounds_info), dimension(1:3), intent(in)                                                    :: ibounds
        logical, intent(in)                                                                                  :: skip_bc
        real(stp), optional, dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in

        call s_convert_conservative_to_primitive_variables(q_cons_vf, q_T_sf, q_prim_vf, ibounds)
        if (.not. skip_bc) call s_populate_variables_buffers(bc_type, q_prim_vf, pb_in, mv_in, q_T_sf)
        call s_hyperelastic_rmt_stress_update(q_cons_vf, q_prim_vf)

    end subroutine s_hyperelastic_refresh_stash

    !> Seed the stash over a primitive array's whole extent, buffer region included, with the undeformed reference state B = I.
    !! These slots are primitive-only: no conservative counterpart initialises them, and s_hyperelastic_rmt_stress_update writes
    !! only the frame interior (j = 0..m, k = 0..n, l = 0..p), so without a seed the first step reconstructs ghost-cell interfaces
    !! from uninitialised memory -- and the wave speed divides by the stashed J. @:ALLOCATE maps device memory with `create`, not
    !! `copyin`, so the host assignment alone would leave the device copy uninitialised: each field is pushed over. The same
    !! defaults s_hyperelastic_rmt_stress_update writes per interior cell every RHS call, kept in one place because every primitive
    !! array that carries the stash needs them -- the time-stepper's q_prim_vf and the AMR advance scratch.
    impure subroutine s_hyperelastic_seed_stash(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_prim_vf
        integer                                                :: i

        do i = eqn_idx%elastic_W, eqn_idx%Binvdiag%end
            if (i == eqn_idx%elastic_W) then
                q_prim_vf(i)%sf = 0._wp  ! strain energy
            else if (i == eqn_idx%trB .or. i == eqn_idx%trBinv) then
                q_prim_vf(i)%sf = 3._wp  ! tr(B), tr(B^-1)
            else
                q_prim_vf(i)%sf = 1._wp  ! J, and B/B^-1's unit diagonals
            end if
            $:GPU_UPDATE(device='[q_prim_vf(i)%sf]')
        end do

    end subroutine s_hyperelastic_seed_stash

    !> Finalize the hyperelastic module
    impure subroutine s_finalize_hyperelastic_module()

        @:DEALLOCATE(Ca_invs_hyper, Ca_inv_2s_hyper)
        @:DEALLOCATE(fd_coeff_x_hyper)
        if (n > 0) then
            @:DEALLOCATE(fd_coeff_y_hyper)
            if (p > 0) then
                @:DEALLOCATE(fd_coeff_z_hyper)
            end if
        end if

    end subroutine s_finalize_hyperelastic_module

end module m_hyperelastic
