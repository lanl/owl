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
!> Energy-preserving free-surface boundary condition for staggered grids
!
!> The first fs_m rows below the free surface use their own z-derivative stencils, and the first few
!> rows lie at adapted depths (fs_zi, fs_zh, in units of dz). For a particle velocity v and a traction tau,
!> integration by parts over the depth gives
!>
!>     int v*d(tau)/dz dz = -int tau*d(v)/dz dz     for every v if and only if tau = 0 on the surface.
!>
!> The tables satisfy the discrete form of this equation, where fs_hi and fs_hh are the heights of the rows,
!>
!>     fs_hi*fs_thi = -transpose(fs_dih)*fs_hh,     fs_hh*fs_tih = -transpose(fs_dhi)*fs_hi,
!>
!> so that the discrete elastic energy is preserved for any medium, and the traction-free condition is
!> part of the stencils that act on the tractions: no values above the surface are needed. This is the
!> summation-by-parts property.
!>
!> The values in free_surface_tables.f90 are computed once for each order of the stencils; they do not depend
!> on the model. The unknowns are fs_dih, fs_dhi, fs_hi, fs_hh, and the depths of the second and third rows;
!> the equations above then give fs_thi and fs_tih. A weighted least-squares fit (Levenberg-Marquardt, each
!> iteration solves a convex quadratic problem) minimizes the errors of the numerical solution against the
!> exact solution in a homogeneous, isotropic half-space:
!>
!>     - phase velocity and amplitude of the Rayleigh wave,
!>     - reflection coefficients and near-surface motion of plane P and S waves, angles of incidence of
!>       2 to 80 degrees,
!>
!> for 2.3 to 50 grid points per S wavelength and vp/vs of 1.45 to 5. The constraints are
!>
!>     - exact derivatives of constant and linear functions,
!>     - positive row heights,
!>     - a largest wavenumber of the stencils of at most 1.5 times that of the interior stencils, because it
!>       reduces the stable time step (fs_sigma).
!>
!> Conventional summation-by-parts stencils for staggered grids keep the regular depths of the rows, their
!> coefficients differentiate polynomials of a given degree exactly, and a penalty term is added for the
!> free-surface condition.
!>
!> Rows: "i" rows are the integer rows of OWL (j = 1 is the surface), "h" rows are the half-integer rows
!> (OWL index j + 1 between the integer rows j and j + 1 of the regular mesh). The h row 2 is on the surface
!> as well, so that every particle velocity has values on the surface.
!> fs_dih(p, q): particle velocity on i rows p   -> derivative on h row q + 1
!> fs_dhi(p, q): particle velocity on h rows p+1 -> derivative on i row q        (q >= 2)
!> fs_tih(p, q): traction on i rows p            -> derivative on h row q + 1    (traction(1) = 0)
!> fs_thi(p, q): traction on h rows p + 1        -> derivative on i row q
!
module mod_free_surface

    use libflit
    use mod_source_receiver, only: source_receiver_geometry, nkw

    implicit none

#include 'free_surface_tables.f90'

    ! A medium with a shear stiffness below fs_fluid*c33 is treated as a fluid, for which the traction-free
    ! condition on the surface is that the pressure is zero
    real, parameter :: fs_fluid = 1.0e-6

    private :: fs_interp_weights

contains

    !
    !> Depths of the integer and half-integer rows (in units of dz), with n integer rows below the surface;
    !> below the adapted rows both grids coincide with the regular grid. zi and zh have the bounds [1 - npad, n + npad]
    !
    subroutine fs_set_rows(n, npad, zi, zh)

        integer, intent(in) :: n, npad
        real, allocatable, dimension(:), intent(inout) :: zi, zh

        integer :: j

        call alloc_array(zi, [1 - npad, n + npad])
        call alloc_array(zh, [1 - npad, n + npad])

        do j = 1 - npad, n + npad
            zi(j) = j - 1.0 - fs_extra
            zh(j) = j - 1.5 - fs_extra
        end do
        zi(1:fs_nzi) = fs_zi
        zh(2:fs_nzh + 1) = fs_zh

        ! Rows above the surface do not exist; keep the depths increasing for index searches
        do j = 0, 1 - npad, -1
            zi(j) = zi(1) + (j - 1)*1.0
        end do
        do j = 1, 1 - npad, -1
            zh(j) = zh(2) + (j - 2)*1.0
        end do

    end subroutine fs_set_rows

    !
    !> Linear interpolation between the integer and half-integer rows. From the integer rows, the value at the
    !> half-integer row j + 1 is (1 - wz(j))*q(jz(j)) + wz(j)*q(jz(j) + 1). From the half-integer rows, the value
    !> at the integer row j is (1 - wi(j))*q(j) + wi(j)*q(j + 1). On the regular rows these are the usual averages
    !
    subroutine fs_set_average(n, npad, zi, zh, jz, wz, wi)

        integer, intent(in) :: n, npad
        real, allocatable, dimension(:), intent(in) :: zi, zh
        integer, allocatable, dimension(:), intent(inout) :: jz
        real, allocatable, dimension(:), intent(inout) :: wz, wi

        integer :: j, l

        call alloc_array(jz, [1 - npad, n + npad])
        call alloc_array(wz, [1 - npad, n + npad])
        call alloc_array(wi, [1 - npad, n + npad])
        do j = 1 - npad, n + npad
            jz(j) = j
        end do
        wz = 0.5
        wi = 0.5

        do j = 1, fs_m
            l = 1
            do while (zi(l + 1) <= zh(j + 1))
                l = l + 1
            end do
            jz(j) = l
            wz(j) = (zh(j + 1) - zi(l))/(zi(l + 1) - zi(l))
            wi(j) = (zi(j) - zh(j))/(zh(j + 1) - zh(j))
        end do

    end subroutine fs_set_average

    !
    !> Interpolation weights for a value at depth z from the values at the depths zn: least squares over
    !> evanescent and propagating fields with k up to about four points per wavelength. The fields are 1 at
    !> the depth z, because a surface wave is much stronger at the rows above z than at z itself.
    !> Used for receivers; the transpose divided by the row weights is the matching point source.
    !
    function fs_interp_weights(z, zn) result(w)

        real, intent(in) :: z
        real, dimension(:), intent(in) :: zn
        real, allocatable, dimension(:) :: w

        integer, parameter :: nk = 16
        double precision, allocatable, dimension(:, :) :: a
        double precision, allocatable, dimension(:) :: b, x, d
        double precision :: k, wt
        integer :: n, i, j, l

        ! All in double precision, including the products of the depths: the system is ill-conditioned
        n = size(zn)
        allocate(a(n, n), b(n), d(n))
        a = 0
        b = 0
        d = zn
        d = d - z

        do l = 1, nk
            ! The weights favor small wavenumbers, where a field deserves a small relative error
            k = 1.6d0*l/nk
            wt = 1.0d0/k**4
            do j = 1, n
                do i = 1, n
                    a(i, j) = a(i, j) + wt*(cos(k*(d(i) - d(j))) + exp(-k*(d(i) + d(j))))
                end do
                b(j) = b(j) + wt*(cos(k*d(j)) + exp(-k*d(j)))
            end do
        end do
        ! Constants and linear functions
        do j = 1, n
            do i = 1, n
                a(i, j) = a(i, j) + 1.0d6*(1.0d0 + d(i)*d(j))
            end do
            b(j) = b(j) + 1.0d6
            a(j, j) = a(j, j) + 1.0d-7
        end do

        x = solve(a, b)
        w = real(x)

    end function fs_interp_weights

    !
    !> Sources and receivers whose interpolation window touches the first rows: use the 2*nkw + 1 rows
    !> next to the surface and the weights of fs_interp_weights. sgmtr is given in the depths of the
    !> modified mesh, zi and zh are the depths of the rows, and dz is the grid spacing
    !
    subroutine fs_set_source_receiver(sgmtr, dz, zi, zh)

        type(source_receiver_geometry), intent(inout) :: sgmtr
        real, intent(in) :: dz
        real, allocatable, dimension(:), intent(in) :: zi, zh

        integer :: i, k, k1

        k1 = nkw + 1 + max(fs_nzi, fs_nzh)

        do i = 1, sgmtr%ns
            if (sgmtr%srcr(i)%valid) then
                if (sgmtr%srcr(i)%gz <= k1) then
                    k = max(sgmtr%srcr(i)%gz, nkw + 1)
                    sgmtr%srcr(i)%gz = k
                    sgmtr%srcr(i)%interp_iz(-nkw:nkw) = fs_interp_weights((sgmtr%srcr(i)%z - sgmtr%oz)/dz, zi(k - nkw:k + nkw)/dz)
                end if
                if (sgmtr%srcr(i)%hz <= k1 + 1) then
                    k = max(sgmtr%srcr(i)%hz, nkw + 2)
                    sgmtr%srcr(i)%hz = k
                    sgmtr%srcr(i)%interp_hz(-nkw:nkw) = fs_interp_weights((sgmtr%srcr(i)%z - sgmtr%oz)/dz, zh(k - nkw:k + nkw)/dz)
                end if
            end if
        end do

        do i = 1, sgmtr%nr
            if (sgmtr%recr(i)%weight /= 0) then
                if (sgmtr%recr(i)%gz <= k1) then
                    k = max(sgmtr%recr(i)%gz, nkw + 1)
                    sgmtr%recr(i)%gz = k
                    sgmtr%recr(i)%interp_iz(-nkw:nkw) = fs_interp_weights((sgmtr%recr(i)%z - sgmtr%oz)/dz, zi(k - nkw:k + nkw)/dz)
                end if
                if (sgmtr%recr(i)%hz <= k1 + 1) then
                    k = max(sgmtr%recr(i)%hz, nkw + 2)
                    sgmtr%recr(i)%hz = k
                    sgmtr%recr(i)%interp_hz(-nkw:nkw) = fs_interp_weights((sgmtr%recr(i)%z - sgmtr%oz)/dz, zh(k - nkw:k + nkw)/dz)
                end if
            end if
        end do

    end subroutine fs_set_source_receiver

end module mod_free_surface
