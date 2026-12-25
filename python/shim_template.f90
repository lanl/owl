!
! © 2026. Triad National Security, LLC. All rights reserved.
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

!
! C-interoperable interface to the OWL solvers for the Python interface.
!
! The source is python/shim_template.f90. The build (ruby install.rb python=yes in src) generates
! module_owl_c.f90 from it and from the solver types in src/solver/*/interface.f90, with
! python/generate_shim.py. To change the interface, edit the template, not module_owl_c.f90.
!

module owl_c

    use, intrinsic :: iso_c_binding
    use mpi_f08, only: mpi_group, mpi_comm_world, mpi_initialized, mpi_finalized, mpi_finalize, &
        mpi_comm_size, mpi_comm_rank, mpi_comm_group, mpi_group_range_incl, mpi_comm_create_group
    use libflit
    use mod_su
    use mod_parameters, only: file_parameter
    use mod_source_receiver, only: source_receiver_geometry
!USE_SOLVERS

    implicit none

    ! Whether a solver is running
    logical :: running = .false.
    ! Whether this module has started MPI
    logical :: started_mpi = .false.

    interface

        function c_atexit(f) bind(c, name='atexit') result(failed)
            import :: c_funptr, c_int
            type(c_funptr), value :: f
            integer(c_int) :: failed
        end function

        subroutine c_exit(status) bind(c, name='_exit')
            import :: c_int
            integer(c_int), value :: status
        end subroutine

        subroutine c_write(unit, text, n) bind(c, name='write')
            import :: c_int, c_char, c_size_t
            integer(c_int), value :: unit
            character(kind=c_char), dimension(*), intent(in) :: text
            integer(c_size_t), value :: n
        end subroutine

    end interface

contains

    !
    !> Convert a C string to a Fortran string
    !
    function f_string(c) result(f)

        character(kind=c_char), dimension(*), intent(in) :: c
        character(len=:), allocatable :: f

        integer :: i, n

        n = 0
        do while (c(n + 1) /= c_null_char)
            n = n + 1
        end do
        allocate (character(len=n) :: f)
        do i = 1, n
            f(i:i) = c(i)
        end do

    end function

    !
    !> Start MPI, unless the process has already started it
    !
    subroutine owl_start(rank, n) bind(c, name='owl_start')

        integer(c_int), intent(out) :: rank, n

        logical :: started

        call mpi_initialized(started)
        if (started) then
            call mpi_comm_size(mpi_comm_world, nrank)
            call mpi_comm_rank(mpi_comm_world, rankid)
        else
            call mpistart
            started_mpi = .true.
        end if
        rank = rankid
        n = nrank

        ! There is no parameter file; the solver types hold the parameters
        file_parameter = '/dev/null'

        call assert(c_atexit(c_funloc(owl_exit)) == 0, ' <owl_start> Error: Cannot register the exit handler. ')

    end subroutine

    !
    !> Divide the MPI ranks into shot groups of rankx*ranky*rankz ranks each. Unlike mpistart_group,
    !> this needs no communication between the groups, so that a group without a shot blocks no other group
    !
    subroutine owl_set_group(rankx, ranky, rankz) bind(c, name='owl_set_group')

        integer(c_int), value :: rankx, ranky, rankz

        type(mpi_group) :: world, group
        integer :: n

        n = rankx*ranky*rankz
        rank1_group = rankx
        rank2_group = ranky
        rank3_group = rankz
        ngroup = nrank/n
        groupid = rankid/n

        call mpi_comm_group(mpi_comm_world, world)
        call mpi_group_range_incl(world, 1, reshape([groupid*n, groupid*n + n - 1, 1], [3, 1]), group)
        call mpi_comm_create_group(mpi_comm_world, group, 0, mpi_group_comm)
        call mpi_comm_size(mpi_group_comm, nrank_group)
        call mpi_comm_rank(mpi_group_comm, rankid_group)

    end subroutine

    !
    !> End MPI if this module has started it
    !
    subroutine owl_finalize() bind(c, name='owl_finalize')

        logical :: ended

        call mpi_finalized(ended)
        if (started_mpi .and. .not. ended) then
            call mpi_finalize
        end if

    end subroutine

    !
    !> Exit handler. An error in a solver ends the process with stop, which returns the status 0;
    !> report it and return 1
    !
    subroutine owl_exit() bind(c)

        character(len=*), parameter :: message = ' OWL stopped the program. See the message above. '//new_line('a')

        if (running) then
            call c_write(2, message, len(message, kind=c_size_t))
            call c_exit(1)
        end if

    end subroutine

    !
    !> Set the shot id, the receivers, and the number of point sources of a geometry
    !
    subroutine owl_set_geometry(h, id, f0factor, ns, nr, x, y, z, weight) bind(c, name='owl_set_geometry')

        type(c_ptr), value :: h
        integer(c_int), value :: id, ns, nr
        real(c_double), value :: f0factor
        real(c_double), dimension(nr), intent(in) :: x, y, z, weight

        type(source_receiver_geometry), pointer :: g

        call c_f_pointer(h, g)
        g%id = id
        g%f0factor = real(f0factor)
        g%ns = ns
        allocate (g%srcr(1:ns))
        g%nr = nr
        allocate (g%recr(1:nr))
        g%recr(:)%x = real(x)
        g%recr(:)%y = real(y)
        g%recr(:)%z = real(z)
        g%recr(:)%weight = real(weight)

    end subroutine

    !
    !> Set the point source i of a geometry, with v = x, y, z, f0, amp, t0, polar and azimuth in degrees,
    !> Mxx, Myy, Mzz, Mxy, Mxz, Myz, and the four Ormsby frequencies
    !
    subroutine owl_set_source(h, i, mechanism, wavelet, file_stf, morlet_cycle, v) bind(c, name='owl_set_source')

        type(c_ptr), value :: h
        integer(c_int), value :: i, morlet_cycle
        character(kind=c_char), dimension(*), intent(in) :: mechanism, wavelet, file_stf
        real(c_double), dimension(18), intent(in) :: v

        type(source_receiver_geometry), pointer :: g

        call c_f_pointer(h, g)
        g%srcr(i)%mechanism = f_string(mechanism)
        g%srcr(i)%wavelet = f_string(wavelet)
        g%srcr(i)%file_custom_stf = f_string(file_stf)
        g%srcr(i)%morlet_cycle = morlet_cycle
        g%srcr(i)%nt = 0
        g%srcr(i)%x = real(v(1))
        g%srcr(i)%y = real(v(2))
        g%srcr(i)%z = real(v(3))
        g%srcr(i)%f0 = real(v(4))
        g%srcr(i)%amp = real(v(5))
        g%srcr(i)%t0 = real(v(6))
        g%srcr(i)%polar = real(v(7))*const_deg2rad
        g%srcr(i)%azimuth = real(v(8))*const_deg2rad
        g%srcr(i)%moment_tensor = 0.0
        g%srcr(i)%moment_tensor(1, 1) = real(v(9))
        g%srcr(i)%moment_tensor(2, 2) = real(v(10))
        g%srcr(i)%moment_tensor(3, 3) = real(v(11))
        g%srcr(i)%moment_tensor(1, 2) = real(v(12))
        g%srcr(i)%moment_tensor(1, 3) = real(v(13))
        g%srcr(i)%moment_tensor(2, 3) = real(v(14))
        g%srcr(i)%ormsby_freqs = real(v(15:18))

    end subroutine

    !
    !> Numbers of samples and traces of a gather
    !
    subroutine owl_get_shape(h, n) bind(c, name='owl_get_shape')

        type(c_ptr), value :: h
        integer(c_int), dimension(2), intent(out) :: n

        type(su), pointer :: d

        call c_f_pointer(h, d)
        n = [d%nt, d%nr]

    end subroutine

    !
    !> Samples of a gather
    !
    subroutine owl_get_data(h, nt, nr, v) bind(c, name='owl_get_data')

        type(c_ptr), value :: h
        integer(c_int), value :: nt, nr
        real(c_float), dimension(nt, nr), intent(out) :: v

        type(su), pointer :: d

        call c_f_pointer(h, d)
        v = d%to_array()

    end subroutine

!SOLVER_PART
    ! ==============================================================================
    ! SOLVER

    !
    !> Write the names, kinds, and defaults of the parameters to a C string of at most n characters
    !
    subroutine table_SOLVER(n, text) bind(c, name='owl_SOLVER_table')

        integer(c_int), value :: n
        character(kind=c_char), dimension(n), intent(out) :: text

        integer :: i
        character(len=*), parameter :: table = &
!TABLE

        text = c_null_char
        do i = 1, min(len(table), n - 1)
            text(i) = table(i:i)
        end do

    end subroutine

    function create_SOLVER() result(h) bind(c, name='owl_SOLVER_create')

        type(c_ptr) :: h

        type(wave_solver_SOLVER), pointer :: p

        allocate (p)
        h = c_loc(p)

    end function

    subroutine free_SOLVER(h) bind(c, name='owl_SOLVER_free')

        type(c_ptr), value :: h

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        deallocate (p)

    end subroutine

    !
    !> Set an integer, real, or logical parameter; the result is 0 if there is no such parameter
    !
    function set_num_SOLVER(h, name, v) result(ok) bind(c, name='owl_SOLVER_set_num')

        type(c_ptr), value :: h
        character(kind=c_char), dimension(*), intent(in) :: name
        real(c_double), value :: v
        integer(c_int) :: ok

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        ok = 1
        select case (f_string(name))
!NUM_CASES
            case default
                ok = 0
        end select

    end function

    function set_string_SOLVER(h, name, v) result(ok) bind(c, name='owl_SOLVER_set_string')

        type(c_ptr), value :: h
        character(kind=c_char), dimension(*), intent(in) :: name, v
        integer(c_int) :: ok

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        ok = 1
        select case (f_string(name))
!STRING_CASES
            case default
                ok = 0
        end select

    end function

    function set_array_SOLVER(h, name, n1, n2, n3, v) result(ok) bind(c, name='owl_SOLVER_set_array')

        type(c_ptr), value :: h
        character(kind=c_char), dimension(*), intent(in) :: name
        integer(c_int), value :: n1, n2, n3
        real(c_float), dimension(n1, n2, n3), intent(in) :: v
        integer(c_int) :: ok

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        ok = 1
        select case (f_string(name))
!ARRAY_CASES
            case default
                ok = 0
        end select

    end function

    function geometry_SOLVER(h) result(g) bind(c, name='owl_SOLVER_geometry')

        type(c_ptr), value :: h
        type(c_ptr) :: g

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        g = c_loc(p%gmtr)

    end function

    subroutine forward_SOLVER(h) bind(c, name='owl_SOLVER_forward')

        type(c_ptr), value :: h

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        running = .true.
        call p%forward
        running = .false.

    end subroutine

    !
    !> Gather of the data component p, x, y, or z
    !
    function gather_SOLVER(h, name) result(d) bind(c, name='owl_SOLVER_gather')

        type(c_ptr), value :: h
        character(kind=c_char), dimension(*), intent(in) :: name
        type(c_ptr) :: d

        type(wave_solver_SOLVER), pointer :: p

        call c_f_pointer(h, p)
        d = c_null_ptr
        select case (f_string(name))
!GATHER_CASES
        end select

    end function

    !
    !> Time step of the last run, and whether the solver has used its point sources and receivers (1) or not (0)
    !
    subroutine state_SOLVER(dt, ns, source_used, nr, receiver_used) bind(c, name='owl_SOLVER_state')

        real(c_float), intent(out) :: dt
        integer(c_int), value :: ns, nr
        integer(c_int), intent(out) :: source_used(ns), receiver_used(nr)

        dt = SOLVER_dt
        source_used = merge(1, 0, SOLVER_sgmtr%srcr(1:ns)%valid)
        receiver_used = merge(1, 0, SOLVER_sgmtr%recr(1:nr)%valid)

    end subroutine
