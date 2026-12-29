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


module elastic_tti_3d

    use libflit
    use mod_fdcoef
    use mod_su
    use mod_grid
    use mod_source_receiver, only: source_receiver_geometry

    implicit none

    type wave_solver_elastic_tti_3d

        integer :: nx = 0, ny = 0, nz = 0
        real :: dx = 0, dy = 0, dz = 0
        real :: ox = 0, oy = 0, oz = 0
        real :: tmax = 1.0
        real :: dt = 0
        real :: data_tmax = 1.0
        real :: data_dt = 0
        integer :: pml = 15
        logical :: free_surface = .false.
        real, allocatable, dimension(:, :, :) :: vp, vs, rho
        real, allocatable, dimension(:, :, :) :: tieps, tidel, tigam, tithe, tiphi, tieta
        real, allocatable, dimension(:, :, :) :: c11, c12, c13, c14, c15, c16
        real, allocatable, dimension(:, :, :) :: c22, c23, c24, c25, c26
        real, allocatable, dimension(:, :, :) :: c33, c34, c35, c36
        real, allocatable, dimension(:, :, :) :: c44, c45, c46
        real, allocatable, dimension(:, :, :) :: c55, c56
        real, allocatable, dimension(:, :, :) :: c66
        character(len=1024) :: dir_synthetic = './'
        character(len=1024) :: dir_adjoint = './'
        character(len=1024) :: dir_snapshot = './'
        character(len=1024) :: dir_working = './'
        integer :: cc_step_interval = 1
        logical :: verbose = .false.
        real, allocatable, dimension(:) :: snaps
        type(source_receiver_geometry) :: gmtr
        logical :: energy_precond = .false.
        logical :: reconstruct = .false.

        character(len=12) :: anisotropy_type = 'iso'

        type(su) :: seis_vx, seis_vy, seis_vz, seis_vxr, seis_vyr, seis_vzr

        logical :: compx = .true.
        logical :: compy = .true.
        logical :: compz = .true.

        ! Free-surface method: refined-mesh (mirrored fields on a mesh refined near the surface)
        ! or energy-preserving (one-sided stencils in the first rows of the regular mesh)
        character(len=24) :: free_surface_method = 'refined-mesh'
        real :: free_surface_dz_refine = 4.0
        ! Stiffness at the half-integer rows with the energy-preserving method: arithmetic (average of the neighbors)
        ! or layered (equivalent medium of two horizontal layers)
        character(len=24) :: medium_average = 'layered'
        character(len=1024) :: file_topo = ''
        logical :: measure_source_depth_from_surface = .false.
        logical :: measure_receiver_depth_from_surface = .false.
        logical :: source_vertical_to_surface = .false.
        logical :: receiver_vertical_to_surface = .false.
        character(len=12) :: topo_interp = 'cubic'
        real :: dz_max = 0

        logical :: save_mesh = .false.

        integer :: nc_mt = 6
        real, allocatable, dimension(:) :: mt
        real, allocatable, dimension(:) :: stf

        logical :: yn_update_medium = .true.
        logical :: yn_update_source = .false.

        real :: mpml_min_ratio = 0.0

    contains

        procedure, public :: forward => compute_forward
#ifdef _fwi_
        procedure, public :: adjoint => compute_adjoint
#endif
    end type


    interface
        module subroutine compute_forward(this)
            class(wave_solver_elastic_tti_3d), intent(inout) :: this
        end subroutine
#ifdef _fwi_
        module subroutine compute_adjoint(this)
            class(wave_solver_elastic_tti_3d), intent(inout) :: this
        end subroutine
#endif
    end interface


    private
    public :: wave_solver_elastic_tti_3d

end module elastic_tti_3d
