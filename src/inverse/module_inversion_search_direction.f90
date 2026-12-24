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


module inversion_search_direction

    use libflit
    use mod_parameters
    use mod_utility
    use vars
    use gradient, only: process_model_single_parameter

    implicit none

    ! Set L-BFGS maximum layers
    integer :: nstep_lbfgs = 10
    integer :: ng

contains

    !
    !> Calculate search direction in Conjugate-Gradient framework
    !
    function compute_search_direction_cg_single_parameter(parameter_name) result(srch)

        character(len=*), intent(in) :: parameter_name
        real, allocatable, dimension(:) :: srch

        real, allocatable, dimension(:) :: prev_grad, prev_srch, grad
        real :: s1, s2, beta

        ! Initialize search directions
        prev_grad = zeros(ng)
        prev_srch = zeros(ng)
        grad = zeros(ng)
        srch = zeros(ng)

        if (iter == 1) then
            ! Iteration 1

            ! Input current gradient
            call input_array(grad, dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin')

            ! Calculate current search direction
            srch = -grad

        else
            ! For other iterations update search direction

            ! Input previous gradient
            call input_array(prev_grad, dir_iter_model(iter - 1)//'/grad_'//tidy(parameter_name)//'.bin')

            ! Input previous search direction
            call input_array(prev_srch, dir_iter_model(iter - 1)//'/srch_'//tidy(parameter_name)//'.bin')

            ! Input current gradient
            call input_array(grad, dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin')

            s1 = 0.0
            s2 = 0.0

            ! Polak-Ribière formula
            s1 = sum(prev_grad*prev_grad)
            s2 = sum(grad*(grad - prev_grad))

            if (s1 == 0) then
                beta = 0.0
            else
                beta = max(0.0, s2/s1)
            end if

            ! Update search direction
            srch = -grad + beta*prev_srch

            ! Restart with the steepest descent when the direction is not a descent direction
            if (sum(grad*srch) >= 0) then
                srch = -grad
            end if

        end if

    end function compute_search_direction_cg_single_parameter

    !
    !> Calculate search direction in Conjugate-Gradient framework separately for each shot
    !
    !> The data of a shot depend only on its own moment tensor; therefore, the Polak-Ribière formula uses only
    !> the gradients of this shot. Double precision avoids an underflow of the sums for weak shots
    !
    function compute_search_direction_cg_per_shot(parameter_name) result(srch)

        character(len=*), intent(in) :: parameter_name
        real, allocatable, dimension(:) :: srch

        real, allocatable, dimension(:, :) :: prev_grad, prev_srch, grad, w
        double precision :: s1, s2
        integer :: i

        ! Input current gradient
        grad = zeros(nc_mt, ns)
        call input_array(grad, dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin')

        w = -grad

        if (iter > 1) then
            ! For other iterations update search direction

            ! Input previous gradient and search direction
            prev_grad = zeros(nc_mt, ns)
            prev_srch = zeros(nc_mt, ns)
            call input_array(prev_grad, dir_iter_model(iter - 1)//'/grad_'//tidy(parameter_name)//'.bin')
            call input_array(prev_srch, dir_iter_model(iter - 1)//'/srch_'//tidy(parameter_name)//'.bin')

            do i = 1, ns

                ! Polak-Ribière formula
                s1 = sum(dble(prev_grad(:, i))**2)
                s2 = sum(dble(grad(:, i))*(dble(grad(:, i)) - prev_grad(:, i)))

                if (s1 > 0 .and. s2 > 0) then

                    w(:, i) = -grad(:, i) + real(s2/s1)*prev_srch(:, i)

                    ! Restart with the steepest descent when the direction is not a descent direction
                    if (sum(dble(grad(:, i))*w(:, i)) >= 0) then
                        w(:, i) = -grad(:, i)
                    end if

                end if

            end do

        end if

        srch = flatten(w)

    end function

    !
    !> Caclulate search directions in Limited-memory BFGS framework
    !
    function compute_search_direction_lbfgs_single_parameter(parameter_name) result(srch)

        character(len=*), intent(in) :: parameter_name
        real, allocatable, dimension(:) :: srch

        character(len=1024) :: infile
        real, allocatable, dimension(:) :: grad, q, xi, xii, gi, gii, si, yi
        real, allocatable, dimension(:) :: alpha
        real :: beta
        real :: s1, s2
        integer :: i, l

        ! Allocate memory
        srch = zeros(ng)

        if (iter == 1) then
            ! For iter = 1, search direction the steepest-decent direction

            ! Allocate memory
            grad = zeros(ng)

            ! Input current gradient
            call input_array(grad, dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin')

            ! Calculate current search direction
            srch = -grad

        else
            ! For iter >= 2, update search direction based on two-loop recursive l-BFGS formulas

            ! Allocate memory
            q = zeros(ng)
            xi = zeros(ng)
            xii = zeros(ng)
            gi = zeros(ng)
            gii = zeros(ng)
            si = zeros(ng)
            yi = zeros(ng)
            alpha = zeros(nstep_lbfgs)

            ! Current gradient
            infile = dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin'
            call input_array(q, infile)

            ! Loop 1
            l = 1
            do i = iter - 1, max(iter - nstep_lbfgs, 1), -1

                ! model at iter = i+1 is the updated model at iter = i
                call input_updated_model(xii, i, parameter_name)

                ! model at iter = i is the updated model at iter = i-1
                if (i - 1 == 0) then
                    call input_array(xi, dir_iter_model(i - 1)//'/'//tidy(parameter_name)//'.bin')
                else
                    call input_updated_model(xi, i - 1, parameter_name)
                end if

                ! grad at iter = i+1
                call input_array(gii, dir_iter_model(i + 1)//'/grad_'//tidy(parameter_name)//'.bin')

                ! grad at iter = i
                call input_array(gi, dir_iter_model(i)//'/grad_'//tidy(parameter_name)//'.bin')

                s1 = 0.0
                s2 = 0.0

                yi = gii - gi
                si = xii - xi
                s1 = sum(si*q)
                s2 = sum(yi*si)
                if (s2 == 0.0) then
                    alpha(l) = 0.0
                else
                    alpha(l) = s1/s2
                end if

                q = q - alpha(l)*yi
                l = l + 1

            end do

            ! Initialize search direction

            ! model at iter = iter is the updated model at iter = iter-1
            call input_updated_model(xii, iter - 1, parameter_name)

            ! model at iter = iter-1 is the updated model at iter = iter - 2
            if (iter - 2 == 0) then
                call input_array(xi, dir_iter_model(iter - 2)//'/'//tidy(parameter_name)//'.bin')
            else
                call input_updated_model(xi, iter - 2, parameter_name)
            end if

            ! grad at iter = iter
            call input_array(gii, dir_iter_model(iter)//'/grad_'//tidy(parameter_name)//'.bin')

            ! grad at iter = iter-1
            call input_array(gi, dir_iter_model(iter - 1)//'/grad_'//tidy(parameter_name)//'.bin')

            s1 = 0.0
            s2 = 0.0

            yi = gii - gi
            si = xii - xi
            s1 = sum(si*yi)
            s2 = sum(yi*yi)
            if (s2 == 0.0) then
                srch = 0.0*q
            else
                srch = (s1/s2)*q
            end if

            ! Loop 2
            l = l - 1
            do i = max(iter - nstep_lbfgs, 1), iter - 1

                ! model at iter = i+1 is the updated model at iter = i
                call input_updated_model(xii, i, parameter_name)

                ! model at iter = i is the updated model at iter = i - 1
                if (i - 1 == 0) then
                    call input_array(xi, dir_iter_model(i - 1)//'/'//tidy(parameter_name)//'.bin')
                else
                    call input_updated_model(xi, i - 1, parameter_name)
                end if

                ! grad at iter = i+1
                call input_array(gii, dir_iter_model(i + 1)//'/grad_'//tidy(parameter_name)//'.bin')

                ! grad at iter = i
                call input_array(gi, dir_iter_model(i)//'/grad_'//tidy(parameter_name)//'.bin')

                s1 = 0.0
                s2 = 0.0

                yi = gii - gi
                si = xii - xi
                s1 = sum(yi*srch)
                s2 = sum(yi*si)
                if (s2 == 0.0) then
                    beta = 0.0
                else
                    beta = s1/s2
                end if

                srch = srch + si*(alpha(l) - beta)
                l = l - 1

            end do

            srch = -srch

        end if

    end function compute_search_direction_lbfgs_single_parameter

    !
    !> For L-BFGS framework, copy initial models to iteration 0 directories
    !
    subroutine init_lbfgs

        integer :: i

        if (to_lower(search_method) == 'l-bfgs' .and. rankid == 0) then
            call make_directory(dir_iter_model(0))
            do i = 1, nmodel
#ifdef _use_hdf5_io_
                ! As the input models: one file per parameter, the dataset /<name> with the axes (z, x) or
                ! (z, y, x) and the model grid as attributes (none for mt and stf, nc_mt x ns)
                if (any(model_name(i) == ['mt ', 'stf'])) then
                    call output_model_hdf5(dir_iter_model(0)//'/updated_'//tidy(model_name(i))//'.h5', &
                        tidy(model_name(i)), model_m(i)%array)
                else
#ifdef _dim2_
                    call output_model_hdf5(dir_iter_model(0)//'/updated_'//tidy(model_name(i))//'.h5', &
                        tidy(model_name(i)), model_m(i)%array, [nz, 1, nx], [dz, 1.0, dx], [oz, 0.0, ox])
#endif
#ifdef _dim3_
                    call output_model_hdf5(dir_iter_model(0)//'/updated_'//tidy(model_name(i))//'.h5', &
                        tidy(model_name(i)), model_m(i)%array, [nz, ny, nx], [dz, dy, dx], [oz, oy, ox])
#endif
                end if
#else
                call output_array(model_m(i)%array, &
                    dir_iter_model(0)//'/updated_'//tidy(model_name(i))//'.bin')
#endif
            end do
        end if

    end subroutine init_lbfgs

    !
    !> The updated model of a parameter at iteration it, as a vector
    !
    subroutine input_updated_model(x, it, name)

        real, dimension(:), intent(inout) :: x
        integer, intent(in) :: it
        character(len=*), intent(in) :: name

#ifdef _use_hdf5_io_
        call input_vector_hdf5(x, dir_iter_model(it)//'/updated_'//tidy(name)//'.h5', name)
#else
        call input_array(x, dir_iter_model(it)//'/updated_'//tidy(name)//'.bin')
#endif

    end subroutine input_updated_model

    !
    !> Calculate search directions
    !
    subroutine compute_search_direction

        real, allocatable, dimension(:) :: tmp
        integer :: i

        do i = 1, nmodel

            select case(model_name(i))

                case default

                    ng = nx*ny*nz
                    tmp = zeros(ng)

                    select case(model_search_method(i))
                        case ('SD', 'sd', 'steepest-descent')
                            tmp = -flatten(model_grad(i)%array)
                        case ('CG', 'cg', 'conjugate-gradient')
                            tmp = compute_search_direction_cg_single_parameter(model_name(i))
                        case ('L-BFGS', 'l-bfgs', 'l-BFGS')
                            tmp = compute_search_direction_lbfgs_single_parameter(model_name(i))
                    end select

#ifdef _dim2_
                    model_srch(i)%array = reshape(tmp, [nz, nx])
#endif
#ifdef _dim3_
                    model_srch(i)%array = reshape(tmp, [nz, ny, nx])
#endif

                case('mt')

                    ng = nc_mt*ns
                    tmp = zeros(ng)

                    select case(model_search_method(i))
                        case ('SD', 'sd', 'steepest-descent')
                            tmp = -flatten(model_grad(i)%array)
                        case ('CG', 'cg', 'conjugate-gradient')
                            if (yn_step_per_shot) then
                                tmp = compute_search_direction_cg_per_shot(model_name(i))
                            else
                                tmp = compute_search_direction_cg_single_parameter(model_name(i))
                            end if
                        case ('L-BFGS', 'l-bfgs', 'l-BFGS')
                            tmp = compute_search_direction_lbfgs_single_parameter(model_name(i))
                    end select

#ifdef _dim2_
                    model_srch(i)%array = reshape(tmp, [nc_mt, ns])
#endif
#ifdef _dim3_
                    model_srch(i)%array = reshape(tmp, [nc_mt, ns, 1])
#endif

            end select

            if (rankid == 0) then
                call output_array(model_srch(i)%array, dir_iter_model(iter)//'/srch_'//tidy(model_name(i))//'.bin')
            end if

        end do

        call mpibarrier

        ! Print info
        if (rankid == 0) then
            call warn(date_time_compact()//' >>>>>>>>>> Search direction computation completed. ')
        end if

    end subroutine

end module
