!
! © 2025-2026. Triad National Security, LLC. All rights reserved.
!
! This program was produced under U.S. Government contract 89233218CNA000001
! for Los Alamos National Laboratory (LANL), which is operated by
! Triad National Security, LLC for the U.S. Department of Energy/National Nuclear
! Security Administration. All rights in the program are reserved by
! Triad National Security, LLC, and the U.S. Department of Energy/National
! Nuclear Security Administration. The Government is granted for itself and
! others acting on its behalf a nonexclusive, paid-up, irrevocable worldwide
! license in this material to reproduce, prepare derivative works,
! distribute copies to the public, perform publicly and display publicly,
! and to permit others to do so.
!
! Author:
!    Kai Gao, kaigao@lanl.gov
!


submodule(elastic_tti_2d) elastic_tti_2d_fwi_gradient

    use libflit
    use elastic_tti_2d_vars
    use elastic_tti_2d_boundary_saving
    use elastic_tti_2d_wavefield
    use mod_anisotropy
#ifdef _use_hdf5_io_
    use mod_utility, only: output_snapshot_hdf5, output_snapshot_curvilinear_hdf5
#endif

    implicit none

#include '../../lib/macro_thomsen_2d.f90'
#include '../../lib/macro_alkhalifah_tsvankin_2d.f90'

    ! Near the energy-preserving free surface, the integer row j is not midway between the half-integer rows j and
    ! j + 1. These terms correct the average of the two rows, also averaged in the directions given in the name
#define correct_rows_x(w) (0.5*(wz_i(j) - 0.5)*sum(w(i:i + 1, j + 1) - w(i:i + 1, j)))
#define correct_rows(w) ((wz_i(j) - 0.5)*(w(i, j + 1) - w(i, j)))

contains

    module subroutine compute_adjoint(this)

        class(wave_solver_elastic_tti_2d), intent(inout) :: this

        integer :: l, ir
        type(grid2) :: grd
        integer :: i, j, t
        real :: amp1, amp2, col
        logical :: yn_image

        call prepare_modeling(this)
        call compute_cfspml_damping_coef
        call alloc_forward_wavefield
        call alloc_adjoint_wavefield

        yn_energy_precond = this%energy_precond

        ! Adjoint source
        if (yn_compx) then
            call this%seis_vxr%load(tidy(dir_adjoint)//'/shot_'//num2str(sgmtr%id)//'_seismogram_x.su')
            call this%seis_vxr%resamp(nnt=nt, ddt=dt)
        else
            call this%seis_vxr%init(nt=nt, dt=dt, nr=sgmtr%nr)
        end if

        if (yn_compz) then
            call this%seis_vzr%load(tidy(dir_adjoint)//'/shot_'//num2str(sgmtr%id)//'_seismogram_z.su')
            call this%seis_vzr%resamp(nnt=nt, ddt=dt)
        else
            call this%seis_vzr%init(nt=nt, dt=dt, nr=sgmtr%nr)
        end if

        ! Elastic compliances
        call alloc_array(s11, [1, nx, 1, nz], pad=pml + 1)
        call alloc_array(s13, [1, nx, 1, nz], pad=pml + 1)
        call alloc_array(s15, [1, nx, 1, nz], pad=pml + 1)
        call alloc_array(s33, [1, nx, 1, nz], pad=pml + 1)
        call alloc_array(s35, [1, nx, 1, nz], pad=pml + 1)
        call alloc_array(s55, [1, nx, 1, nz], pad=pml + 1)
        !$omp parallel do private(i, j)
        do j = -pml, nz + pml + 1
            do i = -pml, nx + pml + 1
                call cij_to_sij(c11(i, j), c13(i, j), c15(i, j), c33(i, j), c35(i, j), c55(i, j), &
                    s11(i, j), s13(i, j), s15(i, j), s33(i, j), s35(i, j), s55(i, j))
            end do
        end do
        !$omp end parallel do

        call alloc_array(snapvx, [1, nx, 1, nz], pad=pml)
        call alloc_array(snapvz, [1, nx, 1, nz], pad=pml)

        grad_c11 = zeros(nx, nz)
        grad_c13 = zeros(nx, nz)
        grad_c15 = zeros(nx, nz)
        grad_c33 = zeros(nx, nz)
        grad_c35 = zeros(nx, nz)
        grad_c55 = zeros(nx, nz)
        grad_rho = zeros(nx, nz)
        grad_mt = zeros(nc_mt)

        energy_src_v = zeros(nx, nz)
        energy_rec_v = zeros(nx, nz)
        energy_src_a = zeros(nx, nz)
        energy_rec_a = zeros(nx, nz)

        ! Source wavefields
        call alloc_array(strainxx, [1, nx, 1, nz], pad=pml)
        call alloc_array(strainzz, [1, nx, 1, nz], pad=pml)
        call alloc_array(strainxz, [1, nx, 1, nz], pad=pml)
        call alloc_array(strainxxr, [1, nx, 1, nz], pad=pml)
        call alloc_array(strainzzr, [1, nx, 1, nz], pad=pml)
        call alloc_array(strainxzr, [1, nx, 1, nz], pad=pml)
        call alloc_array(src_vx, [1, nx, 1, nz], pad=pml)
        call alloc_array(rec_vx, [1, nx, 1, nz], pad=pml)
        call alloc_array(src_vz, [1, nx, 1, nz], pad=pml)
        call alloc_array(rec_vz, [1, nx, 1, nz], pad=pml)

        ! Previous step wavefields
        call alloc_array(prev_stressxx_ixiz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_stressxx_hxhz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_stresszz_ixiz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_stresszz_hxhz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_stressxz_ixiz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_stressxz_hxhz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_vx_hxiz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_vx_ixhz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_vz_hxiz, [1, nx, 1, nz], pad=pml + fdhalf)
        call alloc_array(prev_vz_ixhz, [1, nx, 1, nz], pad=pml + fdhalf)

        call alloc_array(strainxx_lrsh, [1, nx], pad=pml)
        call alloc_array(strainxx_lrrh, [1, nx], pad=pml)
        call alloc_array(strainzz_lrsh, [1, nx], pad=pml)
        call alloc_array(strainzz_lrrh, [1, nx], pad=pml)
        call alloc_array(strainxz_lrsh, [1, nx], pad=pml)
        call alloc_array(strainxz_lrrh, [1, nx], pad=pml)

        call alloc_array(strainxx_udsh, [1, nz], pad=pml)
        call alloc_array(strainxx_udrh, [1, nz], pad=pml)
        call alloc_array(strainzz_udsh, [1, nz], pad=pml)
        call alloc_array(strainzz_udrh, [1, nz], pad=pml)
        call alloc_array(strainxz_udsh, [1, nz], pad=pml)
        call alloc_array(strainxz_udrh, [1, nz], pad=pml)

        call alloc_array(p_lrsh, [1, nx], pad=pml)
        call alloc_array(p_lrrh, [1, nx], pad=pml)
        call alloc_array(p_udsh, [1, nz], pad=pml)
        call alloc_array(p_udrh, [1, nz], pad=pml)

        ! prepare boundary saving
        call prepare_boundary_saving
        call open_boundary_saving

        l = np
        do t = nt, 1, -1

            if (yn_update_medium .and. t >= sgmtr%srcr(1)%hnt) then

                prev_stressxx_ixiz = stressxx_ixiz
                prev_stressxx_hxhz = stressxx_hxhz
                prev_stresszz_ixiz = stresszz_ixiz
                prev_stresszz_hxhz = stresszz_hxhz
                prev_stressxz_ixiz = stressxz_ixiz
                prev_stressxz_hxhz = stressxz_hxhz
                prev_vx_hxiz = vx_hxiz
                prev_vx_ixhz = vx_ixhz
                prev_vz_hxiz = vz_hxiz
                prev_vz_ixhz = vz_ixhz

                ! -------------- Forward wavefield reconstruction -----------------------
                if (yn_free_surface) then
                    select case (this%free_surface_method)
                        case ('energy-preserving')
                            call update_wavefield_free_surface_energy_preserving(-dt, &
                                stressxx_ixiz, stresszz_ixiz, stressxz_ixiz, &
                                stressxx_hxhz, stresszz_hxhz, stressxz_hxhz, &
                                vx_ixhz, vz_ixhz, &
                                vx_hxiz, vz_hxiz, &
                                memory_pdxvx_hxhz, &
                                memory_pdxvz_hxhz, &
                                memory_pdxvx_ixiz, &
                                memory_pdxvz_ixiz, &
                                memory_pdxxx_hxiz, &
                                memory_pdxxz_hxiz, &
                                memory_pdxxx_ixhz, &
                                memory_pdxxz_ixhz, &
                                memory_pdzvx_hxhz, &
                                memory_pdzvz_hxhz, &
                                memory_pdzvx_ixiz, &
                                memory_pdzvz_ixiz, &
                                memory_pdzxz_hxiz, &
                                memory_pdzzz_hxiz, &
                                memory_pdzxz_ixhz, &
                                memory_pdzzz_ixhz)
                        case ('refined-mesh')
                            call update_wavefield_free_surface(-dt, &
                                stressxx_ixiz, stresszz_ixiz, stressxz_ixiz, &
                                stressxx_hxhz, stresszz_hxhz, stressxz_hxhz, &
                                vx_ixhz, vz_ixhz, &
                                vx_hxiz, vz_hxiz, &
                                memory_pdxvx_hxhz, &
                                memory_pdxvz_hxhz, &
                                memory_pdxvx_ixiz, &
                                memory_pdxvz_ixiz, &
                                memory_pdxxx_hxiz, &
                                memory_pdxxz_hxiz, &
                                memory_pdxxx_ixhz, &
                                memory_pdxxz_ixhz, &
                                memory_pdzvx_hxhz, &
                                memory_pdzvz_hxhz, &
                                memory_pdzvx_ixiz, &
                                memory_pdzvz_ixiz, &
                                memory_pdzxx_hxiz, &
                                memory_pdzxz_hxiz, &
                                memory_pdzzz_hxiz, &
                                memory_pdzxx_ixhz, &
                                memory_pdzxz_ixhz, &
                                memory_pdzzz_ixhz)
                    end select
                else
                    call update_wavefield(-dt, &
                        stressxx_ixiz, stresszz_ixiz, stressxz_ixiz, &
                        stressxx_hxhz, stresszz_hxhz, stressxz_hxhz, &
                        vx_ixhz, vz_ixhz, &
                        vx_hxiz, vz_hxiz, &
                        memory_pdxvx_hxhz, &
                        memory_pdxvz_hxhz, &
                        memory_pdxvx_ixiz, &
                        memory_pdxvz_ixiz, &
                        memory_pdxxx_hxiz, &
                        memory_pdxxz_hxiz, &
                        memory_pdxxx_ixhz, &
                        memory_pdxxz_ixhz, &
                        memory_pdzvx_hxhz, &
                        memory_pdzvz_hxhz, &
                        memory_pdzvx_ixiz, &
                        memory_pdzvz_ixiz, &
                        memory_pdzxz_hxiz, &
                        memory_pdzzz_hxiz, &
                        memory_pdzxz_ixhz, &
                        memory_pdzzz_ixhz)
                end if

                ! Read final step wavefield
                if (t == nt) then
                    call input_final_step_wavefield
                end if

                ! Read boundary wavefield
                call inject_boundary_wavefield(t)

                ! Record wavefield snapshot if necessary
                if (np /= 0 .and. l >= 1) then
                    if (t - 1 == nint(snaps(l)/dt)) then

                        if (yn_free_surface) then

                            call alloc_array(snapvx, [1, nx, 1, nz], pad=pml)
                            call alloc_array(snapvz, [1, nx, 1, nz], pad=pml)

                            if (yn_energy_preserving) then
                                ! As in the forward snapshots
                                !$omp parallel do private(i, j) collapse(2)
                                do j = 1, nz + pml
                                    do i = -pml + 1, nx + pml
                                        snapvx(i, j) = 0.5*sum(vx_hxiz(i:i + 1, j))
                                        snapvz(i, j) = 0.5*sum(vz_hxiz(i:i + 1, j))
                                    end do
                                end do
                                !$omp end parallel do
                            else
                                !$omp parallel do private(i, j) collapse(2)
                                do j = -pml + 1, nz + pml
                                    do i = -pml + 1, nx + pml
                                        snapvx(i, j) = 0.5*(0.5*sum(vx_hxiz(i:i + 1, j)) + 0.5*sum(vx_ixhz(i, j:j + 1)))
                                        snapvz(i, j) = 0.5*(0.5*sum(vz_hxiz(i:i + 1, j)) + 0.5*sum(vz_ixhz(i, j:j + 1)))
                                    end do
                                end do
                                !$omp end parallel do
                            end if

#ifdef _use_hdf5_io_
                            call output_snapshot_curvilinear_hdf5(tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_curvilinear_' &
                                //num2str(l)//'.h5', &
                                [((i - 1)*dx + ox, i = -pml + 1, nx + pml)], &
                                transpose(zz_i(-pml + 1:nx + pml, 1:nz + pml)), &
                                transpose(snapvx(-pml + 1:nx + pml, 1:nz + pml)), &
                                transpose(snapvz(-pml + 1:nx + pml, 1:nz + pml)), &
                                (t - 1)*dt)
#else
                            open(3, file=tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_x_' &
                                //num2str(l)//'.txt')
                            do i = -pml + 1, nx + pml
                                do j = 1, nz + pml
                                    write(3, *) (i - 1)*dx + ox, zz_i(i, j), snapvx(i, j)
                                end do
                            end do
                            close(3)

                            open(3, file=tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_z_' &
                                //num2str(l)//'.txt')
                            do i = -pml + 1, nx + pml
                                do j = 1, nz + pml
                                    write(3, *) (i - 1)*dx + ox, zz_i(i, j), snapvz(i, j)
                                end do
                            end do
                            close(3)
#endif

                            call map_irregular_to_regular(snapvx, this, [1, this%nx, 1, this%nz])
                            call map_irregular_to_regular(snapvz, this, [1, this%nx, 1, this%nz])

#ifdef _use_hdf5_io_
                            call output_snapshot_hdf5(tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_' &
                                //num2str(l)//'.h5', 'vx', transpose(snapvx), &
                                [this%nz, 1, this%nx], [this%dz, 1.0, dx], [-topo_max, 0.0, ox], (t - 1)*dt)
                            call output_snapshot_hdf5(tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_' &
                                //num2str(l)//'.h5', 'vz', transpose(snapvz), append=.true.)
#else
                            call output_array(snapvx, tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_x_' &
                                //num2str(l)//'.bin', transp=.true.)
                            call output_array(snapvz, tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_z_' &
                                //num2str(l)//'.bin', transp=.true.)
#endif

                        else

                            !$omp parallel do private(i, j) collapse(2)
                            do j = -pml + 1, nz + pml - 1
                                do i = -pml + 1, nx + pml - 1
                                    snapvx(i, j) = 0.5*(0.5*sum(vx_hxiz(i:i + 1, j)) + 0.5*sum(vx_ixhz(i, j:j + 1)))
                                    snapvz(i, j) = 0.5*(0.5*sum(vz_hxiz(i:i + 1, j)) + 0.5*sum(vz_ixhz(i, j:j + 1)))
                                end do
                            end do

#ifdef _use_hdf5_io_
                            call output_snapshot_hdf5(tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_' &
                                //num2str(l)//'.h5', 'vx', transpose(snapvx(1:nx, 1:nz)), &
                                [nz, 1, nx], [dz, 1.0, dx], [oz, 0.0, ox], (t - 1)*dt)
                            call output_snapshot_hdf5(tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_' &
                                //num2str(l)//'.h5', 'vz', transpose(snapvz(1:nx, 1:nz)), append=.true.)
#else
                            call output_array(snapvx(1:nx, 1:nz), tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_x_' &
                                //num2str(l)//'.bin', transp=.true.)
                            call output_array(snapvz(1:nx, 1:nz), tidy(dir_working)//'/shot_' &
                                //num2str(sgmtr%id) &
                                //'_reconstructed_wavefield_z_' &
                                //num2str(l)//'.bin', transp=.true.)
#endif

                        end if


                        l = l - 1
                    end if
                end if

            end if

            ! -------------- Adjoint wavefield reverse-time propagation -----------------------
            if (yn_free_surface) then
                select case (this%free_surface_method)
                    case ('energy-preserving')
                        call update_wavefield_free_surface_energy_preserving(-dt, &
                            stressxxr_ixiz, stresszzr_ixiz, stressxzr_ixiz, &
                            stressxxr_hxhz, stresszzr_hxhz, stressxzr_hxhz, &
                            vxr_ixhz, vzr_ixhz, &
                            vxr_hxiz, vzr_hxiz, &
                            memory_pdxvxr_hxhz, &
                            memory_pdxvzr_hxhz, &
                            memory_pdxvxr_ixiz, &
                            memory_pdxvzr_ixiz, &
                            memory_pdxxxr_hxiz, &
                            memory_pdxxzr_hxiz, &
                            memory_pdxxxr_ixhz, &
                            memory_pdxxzr_ixhz, &
                            memory_pdzvxr_hxhz, &
                            memory_pdzvzr_hxhz, &
                            memory_pdzvxr_ixiz, &
                            memory_pdzvzr_ixiz, &
                            memory_pdzxzr_hxiz, &
                            memory_pdzzzr_hxiz, &
                            memory_pdzxzr_ixhz, &
                            memory_pdzzzr_ixhz)
                    case ('refined-mesh')
                        call update_wavefield_free_surface(-dt, &
                            stressxxr_ixiz, stresszzr_ixiz, stressxzr_ixiz, &
                            stressxxr_hxhz, stresszzr_hxhz, stressxzr_hxhz, &
                            vxr_ixhz, vzr_ixhz, &
                            vxr_hxiz, vzr_hxiz, &
                            memory_pdxvxr_hxhz, &
                            memory_pdxvzr_hxhz, &
                            memory_pdxvxr_ixiz, &
                            memory_pdxvzr_ixiz, &
                            memory_pdxxxr_hxiz, &
                            memory_pdxxzr_hxiz, &
                            memory_pdxxxr_ixhz, &
                            memory_pdxxzr_ixhz, &
                            memory_pdzvxr_hxhz, &
                            memory_pdzvzr_hxhz, &
                            memory_pdzvxr_ixiz, &
                            memory_pdzvzr_ixiz, &
                            memory_pdzxxr_hxiz, &
                            memory_pdzxzr_hxiz, &
                            memory_pdzzzr_hxiz, &
                            memory_pdzxxr_ixhz, &
                            memory_pdzxzr_ixhz, &
                            memory_pdzzzr_ixhz)
                end select
            else
                call update_wavefield(-dt, &
                    stressxxr_ixiz, stresszzr_ixiz, stressxzr_ixiz, &
                    stressxxr_hxhz, stresszzr_hxhz, stressxzr_hxhz, &
                    vxr_ixhz, vzr_ixhz, &
                    vxr_hxiz, vzr_hxiz, &
                    memory_pdxvxr_hxhz, &
                    memory_pdxvzr_hxhz, &
                    memory_pdxvxr_ixiz, &
                    memory_pdxvzr_ixiz, &
                    memory_pdxxxr_hxiz, &
                    memory_pdxxzr_hxiz, &
                    memory_pdxxxr_ixhz, &
                    memory_pdxxzr_ixhz, &
                    memory_pdzvxr_hxhz, &
                    memory_pdzvzr_hxhz, &
                    memory_pdzvxr_ixiz, &
                    memory_pdzvzr_ixiz, &
                    memory_pdzxzr_hxiz, &
                    memory_pdzzzr_hxiz, &
                    memory_pdzxzr_ixhz, &
                    memory_pdzzzr_ixhz)
            end if

            ! Add the adjoint sources: the data residuals as forces at the receivers on both velocity
            ! sets (the receivers average the two sets), injected as a force source (add_source: mirror
            ! images under a free surface, cell-height scaling on the refined mesh), which makes them
            ! the adjoint of the receiver sampling. Adjacent receivers may add to the same grid points,
            ! hence the serial loop.
            ! The energy-preserving free surface needs no mirror images.
            yn_image = yn_free_surface .and. .not. yn_energy_preserving
            do ir = 1, sgmtr%nr
                if (sgmtr%recr(ir)%weight /= 0) then
                    associate (r => sgmtr%recr(ir))
                    col = 1.0
                    if (yn_free_surface) then
                        col = (topo_max + depth_max)/(topo_i(r%gx) + depth_max)
                    end if
                    amp1 = this%seis_vxr%trace(ir)%data(t)*r%weight*0.5*col
                    amp2 = this%seis_vzr%trace(ir)%data(t)*r%weight*0.5*col
                    call add_source_value_2d(vxr_hxiz, r%hx, r%gz, r%interp_hx, r%interp_iz, amp1, amp1, .false., &
                        yn_image, eta_dz_scaling_i)
                    call add_source_value_2d(vzr_hxiz, r%hx, r%gz, r%interp_hx, r%interp_iz, amp2, amp2, .false., &
                        yn_image, eta_dz_scaling_i)
                    call add_source_value_2d(vxr_ixhz, r%gx, r%hz, r%interp_ix, r%interp_hz, amp1, amp1, .true., &
                        yn_image, eta_dz_scaling_h)
                    call add_source_value_2d(vzr_ixhz, r%gx, r%hz, r%interp_ix, r%interp_hz, amp2, amp2, .true., &
                        yn_image, eta_dz_scaling_h)
                    end associate
                end if
            end do

            ! Compute gradients
            if (mod(t, cc_step_interval) == 0) then
                if (yn_update_medium .and. t >= sgmtr%srcr(1)%hnt) then
                    call compute_gradient
                end if
                if (yn_update_source) then
                    call compute_gradient_source(t)
                end if
            end if

            if (verbose .and. (mod(t, max(nint(nt/10.0), 1)) == 0 .or. t == 1 .or. t == nt)) then

                call warn(date_time_compact()//' >> Shot '//num2str(sgmtr%id) &
                    //' FWI gradient computation step '//num2str(t)//' of '//num2str(nt))
                if (any(isnan(vxr_ixhz)) .or. any(isnan(vzr_ixhz))) then
                    call warn(date_time_compact()//' >> Vxr, Vzr contain NaN!')
                    stop
                else
                    call warn(date_time_compact()//' >> Vxr, Vzr value range = ')
                    call warn(date_time_compact()//'      '//num2str(min(minval(vxr_hxiz), minval(vxr_ixhz)), '(es)') &
                        //' ~ '//num2str(max(maxval(vxr_hxiz), maxval(vxr_ixhz)), '(es)'))
                    call warn(date_time_compact()//'      '//num2str(min(minval(vzr_hxiz), minval(vzr_ixhz)), '(es)') &
                        //' ~ '//num2str(max(maxval(vzr_hxiz), maxval(vzr_ixhz)), '(es)'))
                end if
            end if

        end do

        ! Delete temporary files
        call close_boundary_saving(delete=.true.)

        ! Output source parameter gradient
        if (yn_update_source) then
            call grd%init(n=[nc_mt, 1], d=[1.0, 1.0], o=[0.0, 0.0])
            grd%array = -reshape(grad_mt/maxval(abs(grad_mt)), [nc_mt, 1])
            call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_mt.grd')
        end if

        if (.not. yn_update_medium) then
            return
        end if

        ! Output medium parameter gradient
        if (yn_energy_precond) then

            energy_src_v = energy_src_v + 1.0e-3*maxval(energy_src_v)
            energy_rec_v = energy_rec_v + 1.0e-3*maxval(energy_rec_v)
            ! The product of two small energies can underflow in single precision
            energy_src_v = sqrt(energy_src_v)*sqrt(energy_rec_v)
            grad_c11 = grad_c11/energy_src_v
            grad_c13 = grad_c13/energy_src_v
            grad_c15 = grad_c15/energy_src_v
            grad_c33 = grad_c33/energy_src_v
            grad_c35 = grad_c35/energy_src_v
            grad_c55 = grad_c55/energy_src_v

            energy_src_a = energy_src_a + 1.0e-3*maxval(energy_src_a)
            energy_rec_a = energy_rec_a + 1.0e-3*maxval(energy_rec_a)
            energy_src_a = sqrt(energy_src_a)*sqrt(energy_rec_a)
            grad_rho = grad_rho/energy_src_a

        end if

        nx = this%nx
        nz = this%nz

        ! For free-surface model, map computed gradients to regular mesh
        if (yn_free_surface) then

            call map_irregular_to_regular(grad_c11, this, [1, nx, 1, nz])
            call map_irregular_to_regular(grad_c13, this, [1, nx, 1, nz])
            call map_irregular_to_regular(grad_c15, this, [1, nx, 1, nz])
            call map_irregular_to_regular(grad_c33, this, [1, nx, 1, nz])
            call map_irregular_to_regular(grad_c35, this, [1, nx, 1, nz])
            call map_irregular_to_regular(grad_c55, this, [1, nx, 1, nz])

            call map_irregular_to_regular(grad_rho, this, [1, nx, 1, nz])

        end if

        ! Output
        call grd%init(n=[nz, nx], d=[dz, dx], o=[oz, ox])

        if (yn_free_surface) then
            rho = rho*1.0e-3
            call map_irregular_to_regular(rho, this, [1, nx, 1, nz])
        else
            rho = rho(1:nx, 1:nz)*1.0e-3
        end if

        ! Compute for medium parameter gradients using first-order optimization
        select case (aniso_param)

            case ('iso')

                vp = vp(1:nx, 1:nz)*1.0e-3
                vs = vs(1:nx, 1:nz)*1.0e-3

                ! Using chain rule to compute the gradients of Vp and Vs from the gradients of Cij
                grad_vp = grad_c11 + grad_c13 + grad_c33
                grad_vp = 2*rho*vp*grad_vp

                grad_vs = grad_c55 - 2*grad_c13
                grad_vs = 2*rho*vs*grad_vs

                grd%array = transpose(return_normal(grad_vp))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vp.grd')

                grd%array = transpose(return_normal(grad_vs))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vs.grd')

            case ('thomsen')

                vp = vp(1:nx, 1:nz)*1.0e-3
                vs = vs(1:nx, 1:nz)*1.0e-3
                tieps = tieps(1:nx, 1:nz)
                tidel = tidel(1:nx, 1:nz)
                tithe = -tithe(1:nx, 1:nz)

                grad_vp = thomsen_dc11_dvp*grad_c11 &
                    + thomsen_dc13_dvp*grad_c13 &
                    + thomsen_dc15_dvp*grad_c15 &
                    + thomsen_dc33_dvp*grad_c33 &
                    + thomsen_dc35_dvp*grad_c35 &
                    + thomsen_dc55_dvp*grad_c55

                grad_vs = thomsen_dc11_dvs*grad_c11 &
                    + thomsen_dc13_dvs*grad_c13 &
                    + thomsen_dc15_dvs*grad_c15 &
                    + thomsen_dc33_dvs*grad_c33 &
                    + thomsen_dc35_dvs*grad_c35 &
                    + thomsen_dc55_dvs*grad_c55

                grad_epsilon = thomsen_dc11_deps*grad_c11 &
                    + thomsen_dc13_deps*grad_c13 &
                    + thomsen_dc15_deps*grad_c15 &
                    + thomsen_dc33_deps*grad_c33 &
                    + thomsen_dc35_deps*grad_c35 &
                    + thomsen_dc55_deps*grad_c55

                grad_delta = thomsen_dc11_ddel*grad_c11 &
                    + thomsen_dc13_ddel*grad_c13 &
                    + thomsen_dc15_ddel*grad_c15 &
                    + thomsen_dc33_ddel*grad_c33 &
                    + thomsen_dc35_ddel*grad_c35 &
                    + thomsen_dc55_ddel*grad_c55

                grd%array = transpose(return_normal(grad_vp))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vp.grd')

                grd%array = transpose(return_normal(grad_vs))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vs.grd')

                grd%array = transpose(return_normal(grad_epsilon))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_epsilon.grd')

                grd%array = transpose(return_normal(grad_delta))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_delta.grd')

            case ('a-t')

                vp = vp(1:nx, 1:nz)*1.0e-3
                vs = vs(1:nx, 1:nz)*1.0e-3
                tieps = tieps(1:nx, 1:nz)
                tieta = tieta(1:nx, 1:nz)
                tithe = -tithe(1:nx, 1:nz)

                grad_vp = alkhalifah_tsvankin_dc11_dvp*grad_c11 &
                    + alkhalifah_tsvankin_dc13_dvp*grad_c13 &
                    + alkhalifah_tsvankin_dc15_dvp*grad_c15 &
                    + alkhalifah_tsvankin_dc33_dvp*grad_c33 &
                    + alkhalifah_tsvankin_dc35_dvp*grad_c35 &
                    + alkhalifah_tsvankin_dc55_dvp*grad_c55

                grad_vs = alkhalifah_tsvankin_dc11_dvs*grad_c11 &
                    + alkhalifah_tsvankin_dc13_dvs*grad_c13 &
                    + alkhalifah_tsvankin_dc15_dvs*grad_c15 &
                    + alkhalifah_tsvankin_dc33_dvs*grad_c33 &
                    + alkhalifah_tsvankin_dc35_dvs*grad_c35 &
                    + alkhalifah_tsvankin_dc55_dvs*grad_c55

                grad_epsilon = alkhalifah_tsvankin_dc11_deps*grad_c11 &
                    + alkhalifah_tsvankin_dc13_deps*grad_c13 &
                    + alkhalifah_tsvankin_dc15_deps*grad_c15 &
                    + alkhalifah_tsvankin_dc33_deps*grad_c33 &
                    + alkhalifah_tsvankin_dc35_deps*grad_c35 &
                    + alkhalifah_tsvankin_dc55_deps*grad_c55

                grad_eta = alkhalifah_tsvankin_dc11_deta*grad_c11 &
                    + alkhalifah_tsvankin_dc13_deta*grad_c13 &
                    + alkhalifah_tsvankin_dc15_deta*grad_c15 &
                    + alkhalifah_tsvankin_dc33_deta*grad_c33 &
                    + alkhalifah_tsvankin_dc35_deta*grad_c35 &
                    + alkhalifah_tsvankin_dc55_deta*grad_c55

                grd%array = transpose(return_normal(grad_vp))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vp.grd')

                grd%array = transpose(return_normal(grad_vs))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_vs.grd')

                grd%array = transpose(return_normal(grad_epsilon))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_epsilon.grd')

                grd%array = transpose(return_normal(grad_eta))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_eta.grd')

            case ('cij')

                grd%array = transpose(return_normal(grad_c11))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c11.grd')

                grd%array = transpose(return_normal(grad_c13))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c13.grd')

                grd%array = transpose(return_normal(grad_c15))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c15.grd')

                grd%array = transpose(return_normal(grad_c33))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c33.grd')

                grd%array = transpose(return_normal(grad_c35))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c35.grd')

                grd%array = transpose(return_normal(grad_c55))
                call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_c55.grd')

        end select

        grd%array = transpose(return_normal(grad_rho))
        call grd%output(tidy(dir_working)//'/shot_'//num2str(sgmtr%id)//'_grad_rho.grd')

        call mpibarrier_group

    end subroutine

    subroutine compute_gradient

        integer :: i, j
        real :: tmpxx, tmpzz, tmpxz, tmpxxr, tmpzzr, tmpxzr

        !$omp parallel do private(i, j, tmpxx, tmpzz, tmpxz, tmpxxr, tmpzzr, tmpxzr) collapse(2) schedule(auto)
        do j = -pml + 1, nz + pml
            do i = -pml + 1, nx + pml

                tmpxx = (stressxx_ixiz(i, j) + 0.25*sum(stressxx_hxhz(i:i + 1, j:j + 1))) &
                    - (prev_stressxx_ixiz(i, j) + 0.25*sum(prev_stressxx_hxhz(i:i + 1, j:j + 1)))
                tmpzz = (stresszz_ixiz(i, j) + 0.25*sum(stresszz_hxhz(i:i + 1, j:j + 1))) &
                    - (prev_stresszz_ixiz(i, j) + 0.25*sum(prev_stresszz_hxhz(i:i + 1, j:j + 1)))
                tmpxz = (stressxz_ixiz(i, j) + 0.25*sum(stressxz_hxhz(i:i + 1, j:j + 1))) &
                    - (prev_stressxz_ixiz(i, j) + 0.25*sum(prev_stressxz_hxhz(i:i + 1, j:j + 1)))

                tmpxxr = stressxxr_ixiz(i, j) + 0.25*sum(stressxxr_hxhz(i:i + 1, j:j + 1))
                tmpzzr = stresszzr_ixiz(i, j) + 0.25*sum(stresszzr_hxhz(i:i + 1, j:j + 1))
                tmpxzr = stressxzr_ixiz(i, j) + 0.25*sum(stressxzr_hxhz(i:i + 1, j:j + 1))

                if (yn_energy_preserving .and. j <= fs_m) then
                    tmpxx = tmpxx + correct_rows_x(stressxx_hxhz) - correct_rows_x(prev_stressxx_hxhz)
                    tmpzz = tmpzz + correct_rows_x(stresszz_hxhz) - correct_rows_x(prev_stresszz_hxhz)
                    tmpxz = tmpxz + correct_rows_x(stressxz_hxhz) - correct_rows_x(prev_stressxz_hxhz)
                    tmpxxr = tmpxxr + correct_rows_x(stressxxr_hxhz)
                    tmpzzr = tmpzzr + correct_rows_x(stresszzr_hxhz)
                    tmpxzr = tmpxzr + correct_rows_x(stressxzr_hxhz)
                end if

                strainxx(i, j) = s11(i, j)*tmpxx + s13(i, j)*tmpzz + s15(i, j)*tmpxz
                strainzz(i, j) = s13(i, j)*tmpxx + s33(i, j)*tmpzz + s35(i, j)*tmpxz
                strainxz(i, j) = s15(i, j)*tmpxx + s35(i, j)*tmpzz + s55(i, j)*tmpxz
                strainxxr(i, j) = s11(i, j)*tmpxxr + s13(i, j)*tmpzzr + s15(i, j)*tmpxzr
                strainzzr(i, j) = s13(i, j)*tmpxxr + s33(i, j)*tmpzzr + s35(i, j)*tmpxzr
                strainxzr(i, j) = s15(i, j)*tmpxxr + s35(i, j)*tmpzzr + s55(i, j)*tmpxzr

            end do
        end do
        !$omp end parallel do

        !$omp parallel do private(i, j) collapse(2) schedule(auto)
        do j = 1, nz
            do i = 1, nx

                grad_c11(i, j) = grad_c11(i, j) - (strainxxr(i, j)*strainxx(i, j))
                grad_c13(i, j) = grad_c13(i, j) - (strainxxr(i, j)*strainzz(i, j) &
                    + strainzzr(i, j)*strainxx(i, j))
                grad_c15(i, j) = grad_c15(i, j) - (strainxxr(i, j)*strainxz(i, j) &
                    + strainxx(i, j)*strainxzr(i, j))
                grad_c33(i, j) = grad_c33(i, j) - (strainzzr(i, j)*strainzz(i, j))
                grad_c35(i, j) = grad_c35(i, j) - (strainzzr(i, j)*strainxz(i, j) &
                    + strainzz(i, j)*strainxzr(i, j))
                grad_c55(i, j) = grad_c55(i, j) - (strainxzr(i, j)*strainxz(i, j))

            end do
        end do
        !$omp end parallel do

        if (yn_energy_precond) then

            !$omp parallel do private(i, j) collapse(2) schedule(auto)
            do j = 1, nz
                do i = 1, nx
                    energy_src_v(i, j) = energy_src_v(i, j) + strainxx(i, j)**2 + strainzz(i, j)**2 + 2*strainxz(i, j)**2
                    energy_rec_v(i, j) = energy_rec_v(i, j) + strainxxr(i, j)**2 + strainzzr(i, j)**2 + 2*strainxzr(i, j)**2
                end do
            end do
            !$omp end parallel do

        end if

        !$omp parallel do private(i, j) collapse(2) schedule(auto)
        do j = -pml + 1, nz + pml
            do i = -pml + 1, nx + pml

                src_vx(i, j) = (0.5*sum(vx_hxiz(i:i + 1, j)) + 0.5*sum(vx_ixhz(i, j:j + 1))) &
                    - (0.5*sum(prev_vx_hxiz(i:i + 1, j)) + 0.5*sum(prev_vx_ixhz(i, j:j + 1)))
                rec_vx(i, j) = 0.5*sum(vxr_hxiz(i:i + 1, j)) + 0.5*sum(vxr_ixhz(i, j:j + 1))

                src_vz(i, j) = (0.5*sum(vz_hxiz(i:i + 1, j)) + 0.5*sum(vz_ixhz(i, j:j + 1))) &
                    - (0.5*sum(prev_vz_hxiz(i:i + 1, j)) + 0.5*sum(prev_vz_ixhz(i, j:j + 1)))
                rec_vz(i, j) = 0.5*sum(vzr_hxiz(i:i + 1, j)) + 0.5*sum(vzr_ixhz(i, j:j + 1))

                if (yn_energy_preserving .and. j <= fs_m) then
                    src_vx(i, j) = src_vx(i, j) + correct_rows(vx_ixhz) - correct_rows(prev_vx_ixhz)
                    rec_vx(i, j) = rec_vx(i, j) + correct_rows(vxr_ixhz)
                    src_vz(i, j) = src_vz(i, j) + correct_rows(vz_ixhz) - correct_rows(prev_vz_ixhz)
                    rec_vz(i, j) = rec_vz(i, j) + correct_rows(vzr_ixhz)
                end if

            end do
        end do
        !$omp end parallel do

        !$omp parallel do private(i, j) collapse(2) schedule(auto)
        do j = 1, nz
            do i = 1, nx
                grad_rho(i, j) = grad_rho(i, j) + src_vx(i, j)*rec_vx(i, j) + src_vz(i, j)*rec_vz(i, j)
            end do
        end do
        !$omp end parallel do

        if (yn_energy_precond) then

            !$omp parallel do private(i, j) collapse(2) schedule(auto)
            do j = 1, nz
                do i = 1, nx
                    energy_src_a(i, j) = energy_src_a(i, j) + src_vx(i, j)**2 + src_vz(i, j)**2
                    energy_rec_a(i, j) = energy_rec_a(i, j) + rec_vx(i, j)**2 + rec_vz(i, j)**2
                end do
            end do
            !$omp end parallel do

        end if

    end subroutine

    !
    !> Compute source parameter gradients: the strain of the adjoint wavefield at the source, interpolated with
    !> the weights of the source, times the source time function. This is the transpose of the moment-tensor
    !> injection of add_source. In add_source, the mirror image of a moment tensor m is 2*surface_moment(m) - m
    !> = b m; therefore, the strain e below the free surface gives the strain b^T e in the rows above it.
    !
    subroutine compute_gradient_source(t)

        integer, intent(in) :: t

        integer :: k, l, i, j, d, irx, irz
        logical :: yn_image, mirror
        real, dimension(3) :: e, g
        real, dimension(3, 3) :: b

        ! The energy-preserving free surface needs no mirror images
        yn_image = yn_free_surface .and. .not. yn_energy_preserving

        do k = 1, sgmtr%ns

            associate (s => sgmtr%srcr(k))

            ! Time step t records the data before it adds the source; therefore, the adjoint wavefield of
            ! step t belongs to the source sample of step t - 1
            l = t - 1 - nint(s%t0/dt)

            if (l >= 1 .and. l <= s%nt) then

                ! Images of the unit moment tensors (columns of b)
                b = 0
                if (yn_image) then
                    do d = 1, 3
                        e = 0
                        e(d) = 1.0
                        b(:, d) = 2.0*surface_moment(s%gx, e) - e
                    end do
                end if

                ! Order of the components: xx, zz, xz
                g = 0
                do irz = -nkw, nkw
                    do irx = -nkw, nkw

                        i = s%gx + irx
                        j = s%gz + irz
                        mirror = yn_image .and. j < 1
                        if (mirror) then
                            j = 2 - j
                        end if
                        e = adjoint_strain(i, j, .false., [stressxxr_ixiz(i, j), stresszzr_ixiz(i, j), stressxzr_ixiz(i, j)])
                        if (mirror) then
                            e = matmul(e, b)
                        else if (yn_image .and. j == 1) then
                            ! On the surface, the source and its mirror image coincide
                            e = 0.5*(e + matmul(e, b))
                        end if
                        g = g + s%interp_ix(irx)*s%interp_iz(irz)*e

                        i = s%hx + irx
                        j = s%hz + irz
                        mirror = yn_image .and. j < 2
                        if (mirror) then
                            j = 3 - j
                        end if
                        e = adjoint_strain(i, j, .true., [stressxxr_hxhz(i, j), stresszzr_hxhz(i, j), stressxzr_hxhz(i, j)])
                        if (mirror) then
                            e = matmul(e, b)
                        end if
                        g = g + s%interp_hx(irx)*s%interp_hz(irz)*e

                    end do
                end do

                grad_mt([1, 3, 5]) = grad_mt([1, 3, 5]) + g*s%stf(l)*s%amp

            end if

            end associate

        end do

    end subroutine

    !
    !> Strain (xx, zz, 2*xz) of the adjoint stress r (xx, zz, xz) at the integer (half = .false.) or the
    !> half-integer (half = .true.) grid point (i, j)
    !
    function adjoint_strain(i, j, half, r) result(e)

        integer, intent(in) :: i, j
        logical, intent(in) :: half
        real, dimension(3), intent(in) :: r
        real, dimension(3) :: e

        real, dimension(3, 3) :: c

        c = stress_stiffness(i, j, half)
        if (c(3, 3) > 0) then
            e = solve(c, r)
        else
            ! The strain of a fluid does not follow from its stress
            e = 0
        end if

    end function

end submodule
