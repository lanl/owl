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


module elastic_tti_3d_wavefield

    use libflit
    use elastic_tti_3d_vars
    use elastic_tti_3d_cfspml

    implicit none

    ! FD stencil
#include 'macro_fd_stencil.f90'

    ! Averages of the stiffness c at the half-integer row k + 1 for the energy-preserving free surface, l = jz_h(k)
    ! and w = wz_h(k)
#define average_hxiyhz(c) (0.5*((1.0 - w)*sum(c(i:i + 1, j, l)) + w*sum(c(i:i + 1, j, l + 1))))
#define average_ixhyhz(c) (0.5*((1.0 - w)*sum(c(i, j:j + 1, l)) + w*sum(c(i, j:j + 1, l + 1))))

    ! Macros for MPML wavefield damping
#define damp_coef(dt, a_, b_, a, b) \
    a = -2.0*abs(dt)*a_/(2.0 + abs(dt)*b_); \
    b = (2.0 - abs(dt)*b_)/(2.0 + abs(dt)*b_);

#define damp_wavefield(w, v, da, db, dk, i, j, k) \
    w(i, j, k) = da*v + db*w(i, j, k); \
    v = (v + w(i, j, k))/dk;

contains

    !
    !> Update wavefields in 3D general anisotropic linear elastic media
    !
    subroutine update_wavefield(dt, &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxz_hxiyiz, &
            memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxz_ixhyiz, &
            memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxz_ixiyhz, &
            memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxz_hxhyhz, &
            memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz)

        ! Arguments
        real, intent(in) :: dt
        real, allocatable, dimension(:, :, :), intent(inout) :: &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxz_hxiyiz, &
            memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxz_ixhyiz, &
            memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxz_ixiyhz, &
            memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxz_hxhyhz, &
            memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz

        integer :: i, j, k
        real :: pdxvx, pdyvx, pdzvx
        real :: pdxvy, pdyvy, pdzvy
        real :: pdxvz, pdyvz, pdzvz
        real :: pdxxx, pdyxy, pdzxz
        real :: pdxxy, pdyyy, pdzyz
        real :: pdxxz, pdyyz, pdzzz
        real :: pd1, pd2, pd3, pd4, pd5, pd6
        real :: c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz
        real :: c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz
        real :: c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz
        real :: c44_ixiyiz, c45_ixiyiz, c46_ixiyiz
        real :: c55_ixiyiz, c56_ixiyiz
        real :: c66_ixiyiz
        real :: c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz
        real :: c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz
        real :: c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz
        real :: c44_hxhyiz, c45_hxhyiz, c46_hxhyiz
        real :: c55_hxhyiz, c56_hxhyiz
        real :: c66_hxhyiz
        real :: c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz
        real :: c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz
        real :: c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz
        real :: c44_hxiyhz, c45_hxiyhz, c46_hxiyhz
        real :: c55_hxiyhz, c56_hxiyhz
        real :: c66_hxiyhz
        real :: c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz
        real :: c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz
        real :: c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz
        real :: c44_ixhyhz, c45_ixhyhz, c46_ixhyhz
        real :: c55_ixhyhz, c56_ixhyhz
        real :: c66_ixhyhz
        real :: rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz
        real :: ratiox, ratioy, ratioz
        real :: dax, day, daz
        real :: a, b, ax, ay, az, bx, by, bz, kx, ky, kz

        ! Exchange boundary wavefields
        call commute_array_group(vx_hxiyiz, fdhalf)
        call commute_array_group(vy_hxiyiz, fdhalf)
        call commute_array_group(vz_hxiyiz, fdhalf)
        call commute_array_group(vx_ixhyiz, fdhalf)
        call commute_array_group(vy_ixhyiz, fdhalf)
        call commute_array_group(vz_ixhyiz, fdhalf)
        call commute_array_group(vx_ixiyhz, fdhalf)
        call commute_array_group(vy_ixiyhz, fdhalf)
        call commute_array_group(vz_ixiyhz, fdhalf)
        call commute_array_group(vx_hxhyhz, fdhalf)
        call commute_array_group(vy_hxhyhz, fdhalf)
        call commute_array_group(vz_hxhyhz, fdhalf)

        ! Stress set a (i, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz, &
            !$omp c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz, &
            !$omp c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz, &
            !$omp c44_ixiyiz, c45_ixiyiz, c46_ixiyiz, &
            !$omp c55_ixiyiz, c56_ixiyiz, &
            !$omp c66_ixiyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1, nz2
            do j = ny1, ny2
                do i = nx1, nx2

                    c11_ixiyiz = c11(i, j, k)
                    c12_ixiyiz = c12(i, j, k)
                    c13_ixiyiz = c13(i, j, k)
                    c14_ixiyiz = c14(i, j, k)
                    c15_ixiyiz = c15(i, j, k)
                    c16_ixiyiz = c16(i, j, k)
                    c22_ixiyiz = c22(i, j, k)
                    c23_ixiyiz = c23(i, j, k)
                    c24_ixiyiz = c24(i, j, k)
                    c25_ixiyiz = c25(i, j, k)
                    c26_ixiyiz = c26(i, j, k)
                    c33_ixiyiz = c33(i, j, k)
                    c34_ixiyiz = c34(i, j, k)
                    c35_ixiyiz = c35(i, j, k)
                    c36_ixiyiz = c36(i, j, k)
                    c44_ixiyiz = c44(i, j, k)
                    c45_ixiyiz = c45(i, j, k)
                    c46_ixiyiz = c46(i, j, k)
                    c55_ixiyiz = c55(i, j, k)
                    c56_ixiyiz = c56(i, j, k)
                    c66_ixiyiz = c66(i, j, k)

                    pdxvx = pdxw_stencil(vx_hxiyiz, i, j, k)/dx
                    pdyvx = pdyw_stencil(vx_ixhyiz, i, j, k)/dy
                    pdzvx = pdzw_stencil(vx_ixiyhz, i, j, k)/dz
                    pdxvy = pdxw_stencil(vy_hxiyiz, i, j, k)/dx
                    pdyvy = pdyw_stencil(vy_ixhyiz, i, j, k)/dy
                    pdzvy = pdzw_stencil(vy_ixiyhz, i, j, k)/dz
                    pdxvz = pdxw_stencil(vz_hxiyiz, i, j, k)/dx
                    pdyvz = pdyw_stencil(vz_ixhyiz, i, j, k)/dy
                    pdzvz = pdzw_stencil(vz_ixiyhz, i, j, k)/dz

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k <= 0 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j, k)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j, k)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i, k)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i, k)
                        end if
                        if (k <= 0) then
                            ratioz = dampratio_top(i, j)
                        else if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i, j)
                        end if

                        dax = idax(i, j, k) + ratioy*iday(i, j, k) + ratioz*idaz(i, j, k)
                        a = dax/kappaxi(i, j, k)
                        b = dax/kappaxi(i, j, k) + alphaxi(i, j, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j, k)
                        damp_wavefield(memory_pdxvx_ixiyiz, pdxvx, ax, bx, kx, i, j, k)
                        damp_wavefield(memory_pdxvy_ixiyiz, pdxvy, ax, bx, kx, i, j, k)
                        damp_wavefield(memory_pdxvz_ixiyiz, pdxvz, ax, bx, kx, i, j, k)

                        day = iday(i, j, k) + ratiox*idax(i, j, k) + ratioz*idaz(i, j, k)
                        a = day/kappayi(i, j, k)
                        b = day/kappayi(i, j, k) + alphayi(i, j, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i, j, k)
                        damp_wavefield(memory_pdyvx_ixiyiz, pdyvx, ay, by, ky, i, j, k)
                        damp_wavefield(memory_pdyvy_ixiyiz, pdyvy, ay, by, ky, i, j, k)
                        damp_wavefield(memory_pdyvz_ixiyiz, pdyvz, ay, by, ky, i, j, k)

                        daz = idaz(i, j, k) + ratiox*idax(i, j, k) + ratioy*iday(i, j, k)
                        a = daz/kappazi(i, j, k)
                        b = daz/kappazi(i, j, k) + alphazi(i, j, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i, j, k)
                        damp_wavefield(memory_pdzvx_ixiyiz, pdzvx, az, bz, kz, i, j, k)
                        damp_wavefield(memory_pdzvy_ixiyiz, pdzvy, az, bz, kz, i, j, k)
                        damp_wavefield(memory_pdzvz_ixiyiz, pdzvz, az, bz, kz, i, j, k)

                    end if

                    pd1 = pdxvx
                    pd2 = pdyvy
                    pd3 = pdzvz
                    pd4 = pdzvy + pdyvz
                    pd5 = pdzvx + pdxvz
                    pd6 = pdyvx + pdxvy

                    stressxx_ixiyiz(i, j, k) = stressxx_ixiyiz(i, j, k) + dt*( &
                        c11_ixiyiz*pd1 &
                        + c12_ixiyiz*pd2 &
                        + c13_ixiyiz*pd3 &
                        + c14_ixiyiz*pd4 &
                        + c15_ixiyiz*pd5 &
                        + c16_ixiyiz*pd6)

                    stressyy_ixiyiz(i, j, k) = stressyy_ixiyiz(i, j, k) + dt*( &
                        c12_ixiyiz*pd1 &
                        + c22_ixiyiz*pd2 &
                        + c23_ixiyiz*pd3 &
                        + c24_ixiyiz*pd4 &
                        + c25_ixiyiz*pd5 &
                        + c26_ixiyiz*pd6)

                    stresszz_ixiyiz(i, j, k) = stresszz_ixiyiz(i, j, k) + dt*( &
                        c13_ixiyiz*pd1 &
                        + c23_ixiyiz*pd2 &
                        + c33_ixiyiz*pd3 &
                        + c34_ixiyiz*pd4 &
                        + c35_ixiyiz*pd5 &
                        + c36_ixiyiz*pd6)

                    stressyz_ixiyiz(i, j, k) = stressyz_ixiyiz(i, j, k) + dt*( &
                        c14_ixiyiz*pd1 &
                        + c24_ixiyiz*pd2 &
                        + c34_ixiyiz*pd3 &
                        + c44_ixiyiz*pd4 &
                        + c45_ixiyiz*pd5 &
                        + c46_ixiyiz*pd6)

                    stressxz_ixiyiz(i, j, k) = stressxz_ixiyiz(i, j, k) + dt*( &
                        c15_ixiyiz*pd1 &
                        + c25_ixiyiz*pd2 &
                        + c35_ixiyiz*pd3 &
                        + c45_ixiyiz*pd4 &
                        + c55_ixiyiz*pd5 &
                        + c56_ixiyiz*pd6)

                    stressxy_ixiyiz(i, j, k) = stressxy_ixiyiz(i, j, k) + dt*( &
                        c16_ixiyiz*pd1 &
                        + c26_ixiyiz*pd2 &
                        + c36_ixiyiz*pd3 &
                        + c46_ixiyiz*pd4 &
                        + c56_ixiyiz*pd5 &
                        + c66_ixiyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set b (i+-1/2, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz, &
            !$omp c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz, &
            !$omp c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz, &
            !$omp c44_hxhyiz, c45_hxhyiz, c46_hxhyiz, &
            !$omp c55_hxhyiz, c56_hxhyiz, &
            !$omp c66_hxhyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1, nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    c11_hxhyiz = 0.25*sum(c11(i:i + 1, j:j + 1, k))
                    c12_hxhyiz = 0.25*sum(c12(i:i + 1, j:j + 1, k))
                    c13_hxhyiz = 0.25*sum(c13(i:i + 1, j:j + 1, k))
                    c14_hxhyiz = 0.25*sum(c14(i:i + 1, j:j + 1, k))
                    c15_hxhyiz = 0.25*sum(c15(i:i + 1, j:j + 1, k))
                    c16_hxhyiz = 0.25*sum(c16(i:i + 1, j:j + 1, k))
                    c22_hxhyiz = 0.25*sum(c22(i:i + 1, j:j + 1, k))
                    c23_hxhyiz = 0.25*sum(c23(i:i + 1, j:j + 1, k))
                    c24_hxhyiz = 0.25*sum(c24(i:i + 1, j:j + 1, k))
                    c25_hxhyiz = 0.25*sum(c25(i:i + 1, j:j + 1, k))
                    c26_hxhyiz = 0.25*sum(c26(i:i + 1, j:j + 1, k))
                    c33_hxhyiz = 0.25*sum(c33(i:i + 1, j:j + 1, k))
                    c34_hxhyiz = 0.25*sum(c34(i:i + 1, j:j + 1, k))
                    c35_hxhyiz = 0.25*sum(c35(i:i + 1, j:j + 1, k))
                    c36_hxhyiz = 0.25*sum(c36(i:i + 1, j:j + 1, k))
                    c44_hxhyiz = 0.25*sum(c44(i:i + 1, j:j + 1, k))
                    c45_hxhyiz = 0.25*sum(c45(i:i + 1, j:j + 1, k))
                    c46_hxhyiz = 0.25*sum(c46(i:i + 1, j:j + 1, k))
                    c55_hxhyiz = 0.25*sum(c55(i:i + 1, j:j + 1, k))
                    c56_hxhyiz = 0.25*sum(c56(i:i + 1, j:j + 1, k))
                    c66_hxhyiz = 0.25*sum(c66(i:i + 1, j:j + 1, k))

                    pdxvx = pdxw_stencil(vx_ixhyiz, i, j + 1, k)/dx
                    pdyvx = pdyw_stencil(vx_hxiyiz, i + 1, j, k)/dy
                    pdzvx = pdzw_stencil(vx_hxhyhz, i + 1, j + 1, k)/dz
                    pdxvy = pdxw_stencil(vy_ixhyiz, i, j + 1, k)/dx
                    pdyvy = pdyw_stencil(vy_hxiyiz, i + 1, j, k)/dy
                    pdzvy = pdzw_stencil(vy_hxhyhz, i + 1, j + 1, k)/dz
                    pdxvz = pdxw_stencil(vz_ixhyiz, i, j + 1, k)/dx
                    pdyvz = pdyw_stencil(vz_hxiyiz, i + 1, j, k)/dy
                    pdzvz = pdzw_stencil(vz_hxhyhz, i + 1, j + 1, k)/dz

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k <= 0 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j + 1, k)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i + 1, k)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k)
                        end if
                        if (k <= 0) then
                            ratioz = dampratio_top(i + 1, j + 1)
                        else if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j + 1)
                        end if

                        dax = hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                        a = dax/kappaxh(i + 1, j + 1, k)
                        b = dax/kappaxh(i + 1, j + 1, k) + alphaxh(i + 1, j + 1, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvx_hxhyiz, pdxvx, ax, bx, kx, i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvy_hxhyiz, pdxvy, ax, bx, kx, i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvz_hxhyiz, pdxvz, ax, bx, kx, i + 1, j + 1, k)

                        day = hday(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                        a = day/kappayh(i + 1, j + 1, k)
                        b = day/kappayh(i + 1, j + 1, k) + alphayh(i + 1, j + 1, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvx_hxhyiz, pdyvx, ay, by, ky, i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvy_hxhyiz, pdyvy, ay, by, ky, i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvz_hxhyiz, pdyvz, ay, by, ky, i + 1, j + 1, k)

                        daz = idaz(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k)
                        a = daz/kappazi(i + 1, j + 1, k)
                        b = daz/kappazi(i + 1, j + 1, k) + alphazi(i + 1, j + 1, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvx_hxhyiz, pdzvx, az, bz, kz, i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvy_hxhyiz, pdzvy, az, bz, kz, i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvz_hxhyiz, pdzvz, az, bz, kz, i + 1, j + 1, k)

                    end if

                    pd1 = pdxvx
                    pd2 = pdyvy
                    pd3 = pdzvz
                    pd4 = pdzvy + pdyvz
                    pd5 = pdzvx + pdxvz
                    pd6 = pdyvx + pdxvy

                    stressxx_hxhyiz(i + 1, j + 1, k) = stressxx_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c11_hxhyiz*pd1 &
                        + c12_hxhyiz*pd2 &
                        + c13_hxhyiz*pd3 &
                        + c14_hxhyiz*pd4 &
                        + c15_hxhyiz*pd5 &
                        + c16_hxhyiz*pd6)

                    stressyy_hxhyiz(i + 1, j + 1, k) = stressyy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c12_hxhyiz*pd1 &
                        + c22_hxhyiz*pd2 &
                        + c23_hxhyiz*pd3 &
                        + c24_hxhyiz*pd4 &
                        + c25_hxhyiz*pd5 &
                        + c26_hxhyiz*pd6)

                    stresszz_hxhyiz(i + 1, j + 1, k) = stresszz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c13_hxhyiz*pd1 &
                        + c23_hxhyiz*pd2 &
                        + c33_hxhyiz*pd3 &
                        + c34_hxhyiz*pd4 &
                        + c35_hxhyiz*pd5 &
                        + c36_hxhyiz*pd6)

                    stressyz_hxhyiz(i + 1, j + 1, k) = stressyz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c14_hxhyiz*pd1 &
                        + c24_hxhyiz*pd2 &
                        + c34_hxhyiz*pd3 &
                        + c44_hxhyiz*pd4 &
                        + c45_hxhyiz*pd5 &
                        + c46_hxhyiz*pd6)

                    stressxz_hxhyiz(i + 1, j + 1, k) = stressxz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c15_hxhyiz*pd1 &
                        + c25_hxhyiz*pd2 &
                        + c35_hxhyiz*pd3 &
                        + c45_hxhyiz*pd4 &
                        + c55_hxhyiz*pd5 &
                        + c56_hxhyiz*pd6)

                    stressxy_hxhyiz(i + 1, j + 1, k) = stressxy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c16_hxhyiz*pd1 &
                        + c26_hxhyiz*pd2 &
                        + c36_hxhyiz*pd3 &
                        + c46_hxhyiz*pd4 &
                        + c56_hxhyiz*pd5 &
                        + c66_hxhyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set c (i+-1/2, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz, &
            !$omp c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz, &
            !$omp c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz, &
            !$omp c44_hxiyhz, c45_hxiyhz, c46_hxiyhz, &
            !$omp c55_hxiyhz, c56_hxiyhz, &
            !$omp c66_hxiyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1 - 1, nz2 - 1
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    c11_hxiyhz = 0.25*sum(c11(i:i + 1, j, k:k + 1))
                    c12_hxiyhz = 0.25*sum(c12(i:i + 1, j, k:k + 1))
                    c13_hxiyhz = 0.25*sum(c13(i:i + 1, j, k:k + 1))
                    c14_hxiyhz = 0.25*sum(c14(i:i + 1, j, k:k + 1))
                    c15_hxiyhz = 0.25*sum(c15(i:i + 1, j, k:k + 1))
                    c16_hxiyhz = 0.25*sum(c16(i:i + 1, j, k:k + 1))
                    c22_hxiyhz = 0.25*sum(c22(i:i + 1, j, k:k + 1))
                    c23_hxiyhz = 0.25*sum(c23(i:i + 1, j, k:k + 1))
                    c24_hxiyhz = 0.25*sum(c24(i:i + 1, j, k:k + 1))
                    c25_hxiyhz = 0.25*sum(c25(i:i + 1, j, k:k + 1))
                    c26_hxiyhz = 0.25*sum(c26(i:i + 1, j, k:k + 1))
                    c33_hxiyhz = 0.25*sum(c33(i:i + 1, j, k:k + 1))
                    c34_hxiyhz = 0.25*sum(c34(i:i + 1, j, k:k + 1))
                    c35_hxiyhz = 0.25*sum(c35(i:i + 1, j, k:k + 1))
                    c36_hxiyhz = 0.25*sum(c36(i:i + 1, j, k:k + 1))
                    c44_hxiyhz = 0.25*sum(c44(i:i + 1, j, k:k + 1))
                    c45_hxiyhz = 0.25*sum(c45(i:i + 1, j, k:k + 1))
                    c46_hxiyhz = 0.25*sum(c46(i:i + 1, j, k:k + 1))
                    c55_hxiyhz = 0.25*sum(c55(i:i + 1, j, k:k + 1))
                    c56_hxiyhz = 0.25*sum(c56(i:i + 1, j, k:k + 1))
                    c66_hxiyhz = 0.25*sum(c66(i:i + 1, j, k:k + 1))

                    ! Spatial derivatives of particle velocity components
                    pdxvx = pdxw_stencil(vx_ixiyhz, i, j, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvx = pdzw_stencil(vx_hxiyiz, i + 1, j, k)/dz
                    pdxvy = pdxw_stencil(vy_ixiyhz, i, j, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvy = pdzw_stencil(vy_hxiyiz, i + 1, j, k)/dz
                    pdxvz = pdxw_stencil(vz_ixiyhz, i, j, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvz = pdzw_stencil(vz_hxiyiz, i + 1, j, k)/dz

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 <= 1 .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 <= 1) then
                            ratioz = dampratio_top(i + 1, j)
                        else if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = dax/kappaxh(i + 1, j, k + 1)
                        b = dax/kappaxh(i + 1, j, k + 1) + alphaxh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvx_hxiyhz, pdxvx, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvy_hxiyhz, pdxvy, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvz_hxiyhz, pdxvz, ax, bx, kx, i + 1, j, k + 1)

                        day = iday(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = day/kappayi(i + 1, j, k + 1)
                        b = day/kappayi(i + 1, j, k + 1) + alphayi(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvx_hxiyhz, pdyvx, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvy_hxiyhz, pdyvy, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvz_hxiyhz, pdyvz, ay, by, ky, i + 1, j, k + 1)

                        daz = hdaz(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1)
                        a = daz/kappazh(i + 1, j, k + 1)
                        b = daz/kappazh(i + 1, j, k + 1) + alphazh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvx_hxiyhz, pdzvx, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvy_hxiyhz, pdzvy, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvz_hxiyhz, pdzvz, az, bz, kz, i + 1, j, k + 1)

                    end if

                    pd1 = pdxvx
                    pd2 = pdyvy
                    pd3 = pdzvz
                    pd4 = pdzvy + pdyvz
                    pd5 = pdzvx + pdxvz
                    pd6 = pdyvx + pdxvy

                    stressxx_hxiyhz(i + 1, j, k + 1) = stressxx_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c11_hxiyhz*pd1 &
                        + c12_hxiyhz*pd2 &
                        + c13_hxiyhz*pd3 &
                        + c14_hxiyhz*pd4 &
                        + c15_hxiyhz*pd5 &
                        + c16_hxiyhz*pd6)

                    stressyy_hxiyhz(i + 1, j, k + 1) = stressyy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c12_hxiyhz*pd1 &
                        + c22_hxiyhz*pd2 &
                        + c23_hxiyhz*pd3 &
                        + c24_hxiyhz*pd4 &
                        + c25_hxiyhz*pd5 &
                        + c26_hxiyhz*pd6)

                    stresszz_hxiyhz(i + 1, j, k + 1) = stresszz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c13_hxiyhz*pd1 &
                        + c23_hxiyhz*pd2 &
                        + c33_hxiyhz*pd3 &
                        + c34_hxiyhz*pd4 &
                        + c35_hxiyhz*pd5 &
                        + c36_hxiyhz*pd6)

                    stressyz_hxiyhz(i + 1, j, k + 1) = stressyz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c14_hxiyhz*pd1 &
                        + c24_hxiyhz*pd2 &
                        + c34_hxiyhz*pd3 &
                        + c44_hxiyhz*pd4 &
                        + c45_hxiyhz*pd5 &
                        + c46_hxiyhz*pd6)

                    stressxz_hxiyhz(i + 1, j, k + 1) = stressxz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c15_hxiyhz*pd1 &
                        + c25_hxiyhz*pd2 &
                        + c35_hxiyhz*pd3 &
                        + c45_hxiyhz*pd4 &
                        + c55_hxiyhz*pd5 &
                        + c56_hxiyhz*pd6)

                    stressxy_hxiyhz(i + 1, j, k + 1) = stressxy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c16_hxiyhz*pd1 &
                        + c26_hxiyhz*pd2 &
                        + c36_hxiyhz*pd3 &
                        + c46_hxiyhz*pd4 &
                        + c56_hxiyhz*pd5 &
                        + c66_hxiyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set d (i, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz, &
            !$omp c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz, &
            !$omp c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz, &
            !$omp c44_ixhyhz, c45_ixhyhz, c46_ixhyhz, &
            !$omp c55_ixhyhz, c56_ixhyhz, &
            !$omp c66_ixhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1 - 1, nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    c11_ixhyhz = 0.25*sum(c11(i, j:j + 1, k:k + 1))
                    c12_ixhyhz = 0.25*sum(c12(i, j:j + 1, k:k + 1))
                    c13_ixhyhz = 0.25*sum(c13(i, j:j + 1, k:k + 1))
                    c14_ixhyhz = 0.25*sum(c14(i, j:j + 1, k:k + 1))
                    c15_ixhyhz = 0.25*sum(c15(i, j:j + 1, k:k + 1))
                    c16_ixhyhz = 0.25*sum(c16(i, j:j + 1, k:k + 1))
                    c22_ixhyhz = 0.25*sum(c22(i, j:j + 1, k:k + 1))
                    c23_ixhyhz = 0.25*sum(c23(i, j:j + 1, k:k + 1))
                    c24_ixhyhz = 0.25*sum(c24(i, j:j + 1, k:k + 1))
                    c25_ixhyhz = 0.25*sum(c25(i, j:j + 1, k:k + 1))
                    c26_ixhyhz = 0.25*sum(c26(i, j:j + 1, k:k + 1))
                    c33_ixhyhz = 0.25*sum(c33(i, j:j + 1, k:k + 1))
                    c34_ixhyhz = 0.25*sum(c34(i, j:j + 1, k:k + 1))
                    c35_ixhyhz = 0.25*sum(c35(i, j:j + 1, k:k + 1))
                    c36_ixhyhz = 0.25*sum(c36(i, j:j + 1, k:k + 1))
                    c44_ixhyhz = 0.25*sum(c44(i, j:j + 1, k:k + 1))
                    c45_ixhyhz = 0.25*sum(c45(i, j:j + 1, k:k + 1))
                    c46_ixhyhz = 0.25*sum(c46(i, j:j + 1, k:k + 1))
                    c55_ixhyhz = 0.25*sum(c55(i, j:j + 1, k:k + 1))
                    c56_ixhyhz = 0.25*sum(c56(i, j:j + 1, k:k + 1))
                    c66_ixhyhz = 0.25*sum(c66(i, j:j + 1, k:k + 1))

                    pdxvx = pdxw_stencil(vx_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_ixiyhz, i, j, k + 1)/dy
                    pdzvx = pdzw_stencil(vx_ixhyiz, i, j + 1, k)/dz
                    pdxvy = pdxw_stencil(vy_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_ixiyhz, i, j, k + 1)/dy
                    pdzvy = pdzw_stencil(vy_ixhyiz, i, j + 1, k)/dz
                    pdxvz = pdxw_stencil(vz_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_ixiyhz, i, j, k + 1)/dy
                    pdzvz = pdzw_stencil(vz_ixhyiz, i, j + 1, k)/dz

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 <= 1 .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 <= 1) then
                            ratioz = dampratio_top(i, j + 1)
                        else if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = dax/kappaxi(i, j + 1, k + 1)
                        b = dax/kappaxi(i, j + 1, k + 1) + alphaxi(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvx_ixhyhz, pdxvx, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvy_ixhyhz, pdxvy, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvz_ixhyhz, pdxvz, ax, bx, kx, i, j + 1, k + 1)

                        day = hday(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = day/kappayh(i, j + 1, k + 1)
                        b = day/kappayh(i, j + 1, k + 1) + alphayh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvx_ixhyhz, pdyvx, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvy_ixhyhz, pdyvy, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvz_ixhyhz, pdyvz, ay, by, ky, i, j + 1, k + 1)

                        daz = hdaz(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1)
                        a = daz/kappazh(i, j + 1, k + 1)
                        b = daz/kappazh(i, j + 1, k + 1) + alphazh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvx_ixhyhz, pdzvx, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvy_ixhyhz, pdzvy, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvz_ixhyhz, pdzvz, az, bz, kz, i, j + 1, k + 1)

                    end if

                    pd1 = pdxvx
                    pd2 = pdyvy
                    pd3 = pdzvz
                    pd4 = pdzvy + pdyvz
                    pd5 = pdzvx + pdxvz
                    pd6 = pdyvx + pdxvy

                    stressxx_ixhyhz(i, j + 1, k + 1) = stressxx_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c11_ixhyhz*pd1 &
                        + c12_ixhyhz*pd2 &
                        + c13_ixhyhz*pd3 &
                        + c14_ixhyhz*pd4 &
                        + c15_ixhyhz*pd5 &
                        + c16_ixhyhz*pd6)

                    stressyy_ixhyhz(i, j + 1, k + 1) = stressyy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c12_ixhyhz*pd1 &
                        + c22_ixhyhz*pd2 &
                        + c23_ixhyhz*pd3 &
                        + c24_ixhyhz*pd4 &
                        + c25_ixhyhz*pd5 &
                        + c26_ixhyhz*pd6)

                    stresszz_ixhyhz(i, j + 1, k + 1) = stresszz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c13_ixhyhz*pd1 &
                        + c23_ixhyhz*pd2 &
                        + c33_ixhyhz*pd3 &
                        + c34_ixhyhz*pd4 &
                        + c35_ixhyhz*pd5 &
                        + c36_ixhyhz*pd6)

                    stressyz_ixhyhz(i, j + 1, k + 1) = stressyz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c14_ixhyhz*pd1 &
                        + c24_ixhyhz*pd2 &
                        + c34_ixhyhz*pd3 &
                        + c44_ixhyhz*pd4 &
                        + c45_ixhyhz*pd5 &
                        + c46_ixhyhz*pd6)

                    stressxz_ixhyhz(i, j + 1, k + 1) = stressxz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c15_ixhyhz*pd1 &
                        + c25_ixhyhz*pd2 &
                        + c35_ixhyhz*pd3 &
                        + c45_ixhyhz*pd4 &
                        + c55_ixhyhz*pd5 &
                        + c56_ixhyhz*pd6)

                    stressxy_ixhyhz(i, j + 1, k + 1) = stressxy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c16_ixhyhz*pd1 &
                        + c26_ixhyhz*pd2 &
                        + c36_ixhyhz*pd3 &
                        + c46_ixhyhz*pd4 &
                        + c56_ixhyhz*pd5 &
                        + c66_ixhyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Exchange boundary wavefields
        call commute_array_group(stressxx_ixiyiz, fdhalf)
        call commute_array_group(stressyy_ixiyiz, fdhalf)
        call commute_array_group(stresszz_ixiyiz, fdhalf)
        call commute_array_group(stressxy_ixiyiz, fdhalf)
        call commute_array_group(stressxz_ixiyiz, fdhalf)
        call commute_array_group(stressyz_ixiyiz, fdhalf)
        call commute_array_group(stressxx_hxhyiz, fdhalf)
        call commute_array_group(stressyy_hxhyiz, fdhalf)
        call commute_array_group(stresszz_hxhyiz, fdhalf)
        call commute_array_group(stressxy_hxhyiz, fdhalf)
        call commute_array_group(stressxz_hxhyiz, fdhalf)
        call commute_array_group(stressyz_hxhyiz, fdhalf)
        call commute_array_group(stressxx_hxiyhz, fdhalf)
        call commute_array_group(stressyy_hxiyhz, fdhalf)
        call commute_array_group(stresszz_hxiyhz, fdhalf)
        call commute_array_group(stressxy_hxiyhz, fdhalf)
        call commute_array_group(stressxz_hxiyhz, fdhalf)
        call commute_array_group(stressyz_hxiyhz, fdhalf)
        call commute_array_group(stressxx_ixhyhz, fdhalf)
        call commute_array_group(stressyy_ixhyhz, fdhalf)
        call commute_array_group(stresszz_ixhyhz, fdhalf)
        call commute_array_group(stressxy_ixhyhz, fdhalf)
        call commute_array_group(stressxz_ixhyhz, fdhalf)
        call commute_array_group(stressyz_ixhyhz, fdhalf)

        ! Particle velocity set a (i+-1/2, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1, nz2
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    rho_hxiyiz = 0.5*sum(rho(i:i + 1, j, k))

                    pdxxx = pdxw_stencil(stressxx_ixiyiz, i, j, k)/dx
                    pdxxy = pdxw_stencil(stressxy_ixiyiz, i, j, k)/dx
                    pdxxz = pdxw_stencil(stressxz_ixiyiz, i, j, k)/dx
                    pdyxy = pdyw_stencil(stressxy_hxhyiz, i + 1, j, k)/dy
                    pdyyy = pdyw_stencil(stressyy_hxhyiz, i + 1, j, k)/dy
                    pdyyz = pdyw_stencil(stressyz_hxhyiz, i + 1, j, k)/dy
                    pdzxz = pdzw_stencil(stressxz_hxiyhz, i + 1, j, k)/dz
                    pdzyz = pdzw_stencil(stressyz_hxiyhz, i + 1, j, k)/dz
                    pdzzz = pdzw_stencil(stresszz_hxiyhz, i + 1, j, k)/dz

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k <= 0 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k)
                        end if
                        if (k <= 0) then
                            ratioz = dampratio_top(i + 1, j)
                        else if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = dax/kappaxh(i + 1, j, k)
                        b = dax/kappaxh(i + 1, j, k) + alphaxh(i + 1, j, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k)
                        damp_wavefield(memory_pdxxx_hxiyiz, pdxxx, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxy_hxiyiz, pdxxy, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxz_hxiyiz, pdxxz, ax, bx, kx, i + 1, j, k)

                        day = iday(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = day/kappayi(i + 1, j, k)
                        b = day/kappayi(i + 1, j, k) + alphayi(i + 1, j, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k)
                        damp_wavefield(memory_pdyxy_hxiyiz, pdyxy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyy_hxiyiz, pdyyy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyz_hxiyiz, pdyyz, ay, by, ky, i + 1, j, k)

                        daz = idaz(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k)
                        a = daz/kappazi(i + 1, j, k)
                        b = daz/kappazi(i + 1, j, k) + alphazi(i + 1, j, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i + 1, j, k)
                        damp_wavefield(memory_pdzxz_hxiyiz, pdzxz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzyz_hxiyiz, pdzyz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzzz_hxiyiz, pdzzz, az, bz, kz, i + 1, j, k)

                    end if

                    pd1 = pdxxx &
                        + pdyxy &
                        + pdzxz
                    pd2 = pdxxy &
                        + pdyyy &
                        + pdzyz
                    pd3 = pdxxz &
                        + pdyyz &
                        + pdzzz

                    vx_hxiyiz(i + 1, j, k) = vx_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd1
                    vy_hxiyiz(i + 1, j, k) = vy_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd2
                    vz_hxiyiz(i + 1, j, k) = vz_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set b (i, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1, nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    rho_ixhyiz = 0.5*sum(rho(i, j:j + 1, k))

                    pdxxx = pdxw_stencil(stressxx_hxhyiz, i, j + 1, k)/dx
                    pdxxy = pdxw_stencil(stressxy_hxhyiz, i, j + 1, k)/dx
                    pdxxz = pdxw_stencil(stressxz_hxhyiz, i, j + 1, k)/dx
                    pdyxy = pdyw_stencil(stressxy_ixiyiz, i, j, k)/dy
                    pdyyy = pdyw_stencil(stressyy_ixiyiz, i, j, k)/dy
                    pdyyz = pdyw_stencil(stressyz_ixiyiz, i, j, k)/dy
                    pdzxz = pdzw_stencil(stressxz_ixhyhz, i, j + 1, k)/dz
                    pdzyz = pdzw_stencil(stressyz_ixhyhz, i, j + 1, k)/dz
                    pdzzz = pdzw_stencil(stresszz_ixhyhz, i, j + 1, k)/dz

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k <= 0 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k)
                        end if
                        if (k <= 0) then
                            ratioz = dampratio_top(i, j + 1)
                        else if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k) + ratioy*hday(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = dax/kappaxi(i, j + 1, k)
                        b = dax/kappaxi(i, j + 1, k) + alphaxi(i, j + 1, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k)
                        damp_wavefield(memory_pdxxx_ixhyiz, pdxxx, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxy_ixhyiz, pdxxy, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxz_ixhyiz, pdxxz, ax, bx, kx, i, j + 1, k)

                        day = hday(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = day/kappayh(i, j + 1, k)
                        b = day/kappayh(i, j + 1, k) + alphayh(i, j + 1, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k)
                        damp_wavefield(memory_pdyxy_ixhyiz, pdyxy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyy_ixhyiz, pdyyy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyz_ixhyiz, pdyyz, ay, by, ky, i, j + 1, k)

                        daz = idaz(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioy*hday(i, j + 1, k)
                        a = daz/kappazi(i, j + 1, k)
                        b = daz/kappazi(i, j + 1, k) + alphazi(i, j + 1, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i, j + 1, k)
                        damp_wavefield(memory_pdzxz_ixhyiz, pdzxz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzyz_ixhyiz, pdzyz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzzz_ixhyiz, pdzzz, az, bz, kz, i, j + 1, k)

                    end if

                    pd1 = pdxxx &
                        + pdyxy &
                        + pdzxz
                    pd2 = pdxxy &
                        + pdyyy &
                        + pdzyz
                    pd3 = pdxxz &
                        + pdyyz &
                        + pdzzz

                    vx_ixhyiz(i, j + 1, k) = vx_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd1
                    vy_ixhyiz(i, j + 1, k) = vy_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd2
                    vz_ixhyiz(i, j + 1, k) = vz_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set c (i, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1 - 1, nz2 - 1
            do j = ny1, ny2
                do i = nx1, nx2

                    rho_ixiyhz = 0.5*sum(rho(i, j, k:k + 1))

                    pdxxx = pdxw_stencil(stressxx_hxiyhz, i, j, k + 1)/dx
                    pdxxy = pdxw_stencil(stressxy_hxiyhz, i, j, k + 1)/dx
                    pdxxz = pdxw_stencil(stressxz_hxiyhz, i, j, k + 1)/dx
                    pdyxy = pdyw_stencil(stressxy_ixhyhz, i, j, k + 1)/dy
                    pdyyy = pdyw_stencil(stressyy_ixhyhz, i, j, k + 1)/dy
                    pdyyz = pdyw_stencil(stressyz_ixhyhz, i, j, k + 1)/dy
                    pdzxz = pdzw_stencil(stressxz_ixiyiz, i, j, k)/dz
                    pdzyz = pdzw_stencil(stressyz_ixiyiz, i, j, k)/dz
                    pdzzz = pdzw_stencil(stresszz_ixiyiz, i, j, k)/dz

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 <= 1 .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 <= 1) then
                            ratioz = dampratio_top(i, j)
                        else if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j)
                        end if

                        dax = idax(i, j, k + 1) + ratioy*iday(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = dax/kappaxi(i, j, k + 1)
                        b = dax/kappaxi(i, j, k + 1) + alphaxi(i, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j, k + 1)
                        damp_wavefield(memory_pdxxx_ixiyhz, pdxxx, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxy_ixiyhz, pdxxy, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxz_ixiyhz, pdxxz, ax, bx, kx, i, j, k + 1)

                        day = iday(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = day/kappayi(i, j, k + 1)
                        b = day/kappayi(i, j, k + 1) + alphayi(i, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i, j, k + 1)
                        damp_wavefield(memory_pdyxy_ixiyhz, pdyxy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyy_ixiyhz, pdyyy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyz_ixiyhz, pdyyz, ay, by, ky, i, j, k + 1)

                        daz = hdaz(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioy*iday(i, j, k + 1)
                        a = daz/kappazh(i, j, k + 1)
                        b = daz/kappazh(i, j, k + 1) + alphazh(i, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j, k + 1)
                        damp_wavefield(memory_pdzxz_ixiyhz, pdzxz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzyz_ixiyhz, pdzyz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzzz_ixiyhz, pdzzz, az, bz, kz, i, j, k + 1)

                    end if

                    pd1 = pdxxx &
                        + pdyxy &
                        + pdzxz
                    pd2 = pdxxy &
                        + pdyyy &
                        + pdzyz
                    pd3 = pdxxz &
                        + pdyyz &
                        + pdzzz

                    vx_ixiyhz(i, j, k + 1) = vx_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd1
                    vy_ixiyhz(i, j, k + 1) = vy_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd2
                    vz_ixiyhz(i, j, k + 1) = vz_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set d (i+-1/2, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = nz1 - 1, nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    rho_hxhyhz = 0.125*sum(rho(i:i + 1, j:j + 1, k:k + 1))

                    pdxxx = pdxw_stencil(stressxx_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxy = pdxw_stencil(stressxy_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxz = pdxw_stencil(stressxz_ixhyhz, i, j + 1, k + 1)/dx
                    pdyxy = pdyw_stencil(stressxy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyy = pdyw_stencil(stressyy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyz = pdyw_stencil(stressyz_hxiyhz, i + 1, j, k + 1)/dy
                    pdzxz = pdzw_stencil(stressxz_hxhyiz, i + 1, j + 1, k)/dz
                    pdzyz = pdzw_stencil(stressyz_hxhyiz, i + 1, j + 1, k)/dz
                    pdzzz = pdzw_stencil(stresszz_hxhyiz, i + 1, j + 1, k)/dz

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 <= 1 .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 <= 1) then
                            ratioz = dampratio_top(i + 1, j + 1)
                        else if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j + 1)
                        end if

                        dax = hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = dax/kappaxh(i + 1, j + 1, k + 1)
                        b = dax/kappaxh(i + 1, j + 1, k + 1) + alphaxh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxx_hxhyhz, pdxxx, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxy_hxhyhz, pdxxy, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxz_hxhyhz, pdxxz, ax, bx, kx, i + 1, j + 1, k + 1)

                        day = hday(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = day/kappayh(i + 1, j + 1, k + 1)
                        b = day/kappayh(i + 1, j + 1, k + 1) + alphayh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyxy_hxhyhz, pdyxy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyy_hxhyhz, pdyyy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyz_hxhyhz, pdyyz, ay, by, ky, i + 1, j + 1, k + 1)

                        daz = hdaz(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1)
                        a = daz/kappazh(i + 1, j + 1, k + 1)
                        b = daz/kappazh(i + 1, j + 1, k + 1) + alphazh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzxz_hxhyhz, pdzxz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzyz_hxhyhz, pdzyz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzzz_hxhyhz, pdzzz, az, bz, kz, i + 1, j + 1, k + 1)

                    end if

                    pd1 = pdxxx &
                        + pdyxy &
                        + pdzxz
                    pd2 = pdxxy &
                        + pdyyy &
                        + pdzyz
                    pd3 = pdxxz &
                        + pdyyz &
                        + pdzzz

                    vx_hxhyhz(i + 1, j + 1, k + 1) = vx_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd1
                    vy_hxhyhz(i + 1, j + 1, k + 1) = vy_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd2
                    vz_hxhyhz(i + 1, j + 1, k + 1) = vz_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

    end subroutine

    !
    !> Update wavefields in 3D general anisotropic linear elastic media
    !> with a topographic free surface
    !
    subroutine update_wavefield_free_surface(dt, &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxx_hxiyiz, memory_pdzxy_hxiyiz, memory_pdzxz_hxiyiz, &
            memory_pdzyy_hxiyiz, memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxx_ixhyiz, memory_pdzxy_ixhyiz, memory_pdzxz_ixhyiz, &
            memory_pdzyy_ixhyiz, memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxx_ixiyhz, memory_pdzxy_ixiyhz, memory_pdzxz_ixiyhz, &
            memory_pdzyy_ixiyhz, memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxx_hxhyhz, memory_pdzxy_hxhyhz, memory_pdzxz_hxhyhz, &
            memory_pdzyy_hxhyhz, memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz)

        ! Arguments
        real, intent(in) :: dt
        real, allocatable, dimension(:, :, :), intent(inout) :: &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxx_hxiyiz, memory_pdzxy_hxiyiz, memory_pdzxz_hxiyiz, &
            memory_pdzyy_hxiyiz, memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxx_ixhyiz, memory_pdzxy_ixhyiz, memory_pdzxz_ixhyiz, &
            memory_pdzyy_ixhyiz, memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxx_ixiyhz, memory_pdzxy_ixiyhz, memory_pdzxz_ixiyhz, &
            memory_pdzyy_ixiyhz, memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxx_hxhyhz, memory_pdzxy_hxhyhz, memory_pdzxz_hxhyhz, &
            memory_pdzyy_hxhyhz, memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz

        integer :: i, j, k
        real :: pdxvx, pdyvx, pdzvx
        real :: pdxvy, pdyvy, pdzvy
        real :: pdxvz, pdyvz, pdzvz
        real :: pdxxx, pdyxy, pdzxx, pdzxy, pdzxz
        real :: pdxxy, pdyyy, pdzyy, pdzyz
        real :: pdxxz, pdyyz, pdzzz
        real :: pd1, pd2, pd3, pd4, pd5, pd6
        real :: tpaz, tpbz, tpcz, eta
        real :: c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz
        real :: c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz
        real :: c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz
        real :: c44_ixiyiz, c45_ixiyiz, c46_ixiyiz
        real :: c55_ixiyiz, c56_ixiyiz
        real :: c66_ixiyiz
        real :: c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz
        real :: c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz
        real :: c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz
        real :: c44_hxhyiz, c45_hxhyiz, c46_hxhyiz
        real :: c55_hxhyiz, c56_hxhyiz
        real :: c66_hxhyiz
        real :: c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz
        real :: c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz
        real :: c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz
        real :: c44_hxiyhz, c45_hxiyhz, c46_hxiyhz
        real :: c55_hxiyhz, c56_hxiyhz
        real :: c66_hxiyhz
        real :: c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz
        real :: c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz
        real :: c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz
        real :: c44_ixhyhz, c45_ixhyhz, c46_ixhyhz
        real :: c55_ixhyhz, c56_ixhyhz
        real :: c66_ixhyhz
        real :: rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz
        real :: ratiox, ratioy, ratioz
        real :: dax, day, daz
        real :: a, b, ax, ay, az, bx, by, bz, kx, ky, kz

        ! Exchange boundary wavefields
        call commute_array_group(vx_hxiyiz, fdhalf)
        call commute_array_group(vy_hxiyiz, fdhalf)
        call commute_array_group(vz_hxiyiz, fdhalf)
        call commute_array_group(vx_ixhyiz, fdhalf)
        call commute_array_group(vy_ixhyiz, fdhalf)
        call commute_array_group(vz_ixhyiz, fdhalf)
        call commute_array_group(vx_ixiyhz, fdhalf)
        call commute_array_group(vy_ixiyhz, fdhalf)
        call commute_array_group(vz_ixiyhz, fdhalf)
        call commute_array_group(vx_hxhyhz, fdhalf)
        call commute_array_group(vy_hxhyhz, fdhalf)
        call commute_array_group(vz_hxhyhz, fdhalf)

        ! Mirror the particle velocities above the free surface (k = 1), v(-eta) = v(eta). The
        ! eta-derivative stencils of the stress update read up to fdhalf rows above the surface;
        ! zeros there make the velocities discontinuous at the surface, an error that does not
        ! vanish with grid refinement (surface amplitudes 6-8% too low), while the mirrored values
        ! keep them continuous. With a free surface the blocks start at k = 1, so these rows are the
        ! halo above the top block; the mirror follows the exchange so that it reads valid rows.
        !$omp parallel do private(k) schedule(auto)
        do k = 1, fdhalf
            if (1 - k >= nz1 - fdhalf .and. 1 + k <= nz2 + fdhalf) then
                vx_hxiyiz(:, :, 1 - k) = vx_hxiyiz(:, :, 1 + k)
                vy_hxiyiz(:, :, 1 - k) = vy_hxiyiz(:, :, 1 + k)
                vz_hxiyiz(:, :, 1 - k) = vz_hxiyiz(:, :, 1 + k)
                vx_ixhyiz(:, :, 1 - k) = vx_ixhyiz(:, :, 1 + k)
                vy_ixhyiz(:, :, 1 - k) = vy_ixhyiz(:, :, 1 + k)
                vz_ixhyiz(:, :, 1 - k) = vz_ixhyiz(:, :, 1 + k)
            end if
            if (2 - k >= nz1 - fdhalf .and. 1 + k <= nz2 + fdhalf) then
                vx_ixiyhz(:, :, 2 - k) = vx_ixiyhz(:, :, 1 + k)
                vy_ixiyhz(:, :, 2 - k) = vy_ixiyhz(:, :, 1 + k)
                vz_ixiyhz(:, :, 2 - k) = vz_ixiyhz(:, :, 1 + k)
                vx_hxhyhz(:, :, 2 - k) = vx_hxhyhz(:, :, 1 + k)
                vy_hxhyhz(:, :, 2 - k) = vy_hxhyhz(:, :, 1 + k)
                vz_hxhyhz(:, :, 2 - k) = vz_hxhyhz(:, :, 1 + k)
            end if
        end do
        !$omp end parallel do

        ! Stress set a (i, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz, &
            !$omp c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz, &
            !$omp c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz, &
            !$omp c44_ixiyiz, c45_ixiyiz, c46_ixiyiz, &
            !$omp c55_ixiyiz, c56_ixiyiz, &
            !$omp c66_ixiyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1, ny2
                do i = nx1, nx2

                    eta = eta_zz_i(k)
                    tpaz = max(0.0, eta_max - eta)/(topo_ixiy(i, j) + depth_max)*slopex_ixiy(i, j)
                    tpbz = max(0.0, eta_max - eta)/(topo_ixiy(i, j) + depth_max)*slopey_ixiy(i, j)
                    tpcz = eta_max/(topo_ixiy(i, j) + depth_max)

                    c11_ixiyiz = c11(i, j, k)
                    c12_ixiyiz = c12(i, j, k)
                    c13_ixiyiz = c13(i, j, k)
                    c14_ixiyiz = c14(i, j, k)
                    c15_ixiyiz = c15(i, j, k)
                    c16_ixiyiz = c16(i, j, k)
                    c22_ixiyiz = c22(i, j, k)
                    c23_ixiyiz = c23(i, j, k)
                    c24_ixiyiz = c24(i, j, k)
                    c25_ixiyiz = c25(i, j, k)
                    c26_ixiyiz = c26(i, j, k)
                    c33_ixiyiz = c33(i, j, k)
                    c34_ixiyiz = c34(i, j, k)
                    c35_ixiyiz = c35(i, j, k)
                    c36_ixiyiz = c36(i, j, k)
                    c44_ixiyiz = c44(i, j, k)
                    c45_ixiyiz = c45(i, j, k)
                    c46_ixiyiz = c46(i, j, k)
                    c55_ixiyiz = c55(i, j, k)
                    c56_ixiyiz = c56(i, j, k)
                    c66_ixiyiz = c66(i, j, k)

                    pdxvx = pdxw_stencil(vx_hxiyiz, i, j, k)/dx
                    pdyvx = pdyw_stencil(vx_ixhyiz, i, j, k)/dy
                    pdxvy = pdxw_stencil(vy_hxiyiz, i, j, k)/dx
                    pdyvy = pdyw_stencil(vy_ixhyiz, i, j, k)/dy
                    pdxvz = pdxw_stencil(vz_hxiyiz, i, j, k)/dx
                    pdyvz = pdyw_stencil(vz_ixhyiz, i, j, k)/dy

                    ! MPML
                    if (k == 1) then

                        if (i <= 0 .or. i >= nx + 1 .or. j <= 0 .or. j >= ny + 1) then

                            ratiox = 0.0
                            ratioy = 0.0
                            ratioz = 0.0

                            if (i <= 0) then
                                ratiox = dampratio_left(j, k)
                            else if (i >= nx + 1) then
                                ratiox = dampratio_right(j, k)
                            end if
                            if (j <= 0) then
                                ratioy = dampratio_front(i, k)
                            else if (j >= ny + 1) then
                                ratioy = dampratio_back(i, k)
                            end if

                            dax = idax(i, j, k) + ratioy*iday(i, j, k) + ratioz*idaz(i, j, k)
                            a = dax/kappaxi(i, j, k)
                            b = dax/kappaxi(i, j, k) + alphaxi(i, j, k)
                            damp_coef(dt, a, b, ax, bx)
                            kx = kappaxi(i, j, k)
                            damp_wavefield(memory_pdxvx_ixiyiz, pdxvx, ax, bx, kx, i, j, k)
                            damp_wavefield(memory_pdxvy_ixiyiz, pdxvy, ax, bx, kx, i, j, k)
                            damp_wavefield(memory_pdxvz_ixiyiz, pdxvz, ax, bx, kx, i, j, k)

                            day = iday(i, j, k) + ratiox*idax(i, j, k) + ratioz*idaz(i, j, k)
                            a = day/kappayi(i, j, k)
                            b = day/kappayi(i, j, k) + alphayi(i, j, k)
                            damp_coef(dt, a, b, ay, by)
                            ky = kappayi(i, j, k)
                            damp_wavefield(memory_pdyvx_ixiyiz, pdyvx, ay, by, ky, i, j, k)
                            damp_wavefield(memory_pdyvy_ixiyiz, pdyvy, ay, by, ky, i, j, k)
                            damp_wavefield(memory_pdyvz_ixiyiz, pdyvz, ay, by, ky, i, j, k)

                        end if

                        pdzvx = coefiix(i, j)%array(1, 1)*pdxvx &
                            + coefiix(i, j)%array(1, 2)*pdxvy &
                            + coefiix(i, j)%array(1, 3)*pdxvz &
                            + coefiiy(i, j)%array(1, 1)*pdyvx &
                            + coefiiy(i, j)%array(1, 2)*pdyvy &
                            + coefiiy(i, j)%array(1, 3)*pdyvz
                        pdzvy = coefiix(i, j)%array(2, 1)*pdxvx &
                            + coefiix(i, j)%array(2, 2)*pdxvy &
                            + coefiix(i, j)%array(2, 3)*pdxvz &
                            + coefiiy(i, j)%array(2, 1)*pdyvx &
                            + coefiiy(i, j)%array(2, 2)*pdyvy &
                            + coefiiy(i, j)%array(2, 3)*pdyvz
                        pdzvz = coefiix(i, j)%array(3, 1)*pdxvx &
                            + coefiix(i, j)%array(3, 2)*pdxvy &
                            + coefiix(i, j)%array(3, 3)*pdxvz &
                            + coefiiy(i, j)%array(3, 1)*pdyvx &
                            + coefiiy(i, j)%array(3, 2)*pdyvy &
                            + coefiiy(i, j)%array(3, 3)*pdyvz

                    else

                        pdzvx = pdzw_stencil(vx_ixiyhz, i, j, k)/dz*eta_dz_scaling_i(k)
                        pdzvy = pdzw_stencil(vy_ixiyhz, i, j, k)/dz*eta_dz_scaling_i(k)
                        pdzvz = pdzw_stencil(vz_ixiyhz, i, j, k)/dz*eta_dz_scaling_i(k)

                        if (i <= 0 .or. i >= nx + 1 .or. j <= 0 .or. j >= ny + 1 .or. k >= nz + 1) then

                            ratiox = 0.0
                            ratioy = 0.0
                            ratioz = 0.0

                            if (i <= 0) then
                                ratiox = dampratio_left(j, k)
                            else if (i >= nx + 1) then
                                ratiox = dampratio_right(j, k)
                            end if
                            if (j <= 0) then
                                ratioy = dampratio_front(i, k)
                            else if (j >= ny + 1) then
                                ratioy = dampratio_back(i, k)
                            end if
                            if (k >= nz + 1) then
                                ratioz = dampratio_bottom(i, j)
                            end if

                            dax = idax(i, j, k) + ratioy*iday(i, j, k) + ratioz*idaz(i, j, k)
                            a = dax/kappaxi(i, j, k)
                            b = dax/kappaxi(i, j, k) + alphaxi(i, j, k)
                            damp_coef(dt, a, b, ax, bx)
                            kx = kappaxi(i, j, k)
                            damp_wavefield(memory_pdxvx_ixiyiz, pdxvx, ax, bx, kx, i, j, k)
                            damp_wavefield(memory_pdxvy_ixiyiz, pdxvy, ax, bx, kx, i, j, k)
                            damp_wavefield(memory_pdxvz_ixiyiz, pdxvz, ax, bx, kx, i, j, k)

                            day = iday(i, j, k) + ratiox*idax(i, j, k) + ratioz*idaz(i, j, k)
                            a = day/kappayi(i, j, k)
                            b = day/kappayi(i, j, k) + alphayi(i, j, k)
                            damp_coef(dt, a, b, ay, by)
                            ky = kappayi(i, j, k)
                            damp_wavefield(memory_pdyvx_ixiyiz, pdyvx, ay, by, ky, i, j, k)
                            damp_wavefield(memory_pdyvy_ixiyiz, pdyvy, ay, by, ky, i, j, k)
                            damp_wavefield(memory_pdyvz_ixiyiz, pdyvz, ay, by, ky, i, j, k)

                            daz = idaz(i, j, k) + ratiox*idax(i, j, k) + ratioy*iday(i, j, k)
                            a = daz/kappazi(i, j, k)
                            b = daz/kappazi(i, j, k) + alphazi(i, j, k)
                            damp_coef(dt, a, b, az, bz)
                            kz = kappazi(i, j, k)
                            damp_wavefield(memory_pdzvx_ixiyiz, pdzvx, az, bz, kz, i, j, k)
                            damp_wavefield(memory_pdzvy_ixiyiz, pdzvy, az, bz, kz, i, j, k)
                            damp_wavefield(memory_pdzvz_ixiyiz, pdzvz, az, bz, kz, i, j, k)

                        end if

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_ixiyiz(i, j, k) = stressxx_ixiyiz(i, j, k) + dt*( &
                        c11_ixiyiz*pd1 &
                        + c12_ixiyiz*pd2 &
                        + c13_ixiyiz*pd3 &
                        + c14_ixiyiz*pd4 &
                        + c15_ixiyiz*pd5 &
                        + c16_ixiyiz*pd6)

                    stressyy_ixiyiz(i, j, k) = stressyy_ixiyiz(i, j, k) + dt*( &
                        c12_ixiyiz*pd1 &
                        + c22_ixiyiz*pd2 &
                        + c23_ixiyiz*pd3 &
                        + c24_ixiyiz*pd4 &
                        + c25_ixiyiz*pd5 &
                        + c26_ixiyiz*pd6)

                    stresszz_ixiyiz(i, j, k) = stresszz_ixiyiz(i, j, k) + dt*( &
                        c13_ixiyiz*pd1 &
                        + c23_ixiyiz*pd2 &
                        + c33_ixiyiz*pd3 &
                        + c34_ixiyiz*pd4 &
                        + c35_ixiyiz*pd5 &
                        + c36_ixiyiz*pd6)

                    stressyz_ixiyiz(i, j, k) = stressyz_ixiyiz(i, j, k) + dt*( &
                        c14_ixiyiz*pd1 &
                        + c24_ixiyiz*pd2 &
                        + c34_ixiyiz*pd3 &
                        + c44_ixiyiz*pd4 &
                        + c45_ixiyiz*pd5 &
                        + c46_ixiyiz*pd6)

                    stressxz_ixiyiz(i, j, k) = stressxz_ixiyiz(i, j, k) + dt*( &
                        c15_ixiyiz*pd1 &
                        + c25_ixiyiz*pd2 &
                        + c35_ixiyiz*pd3 &
                        + c45_ixiyiz*pd4 &
                        + c55_ixiyiz*pd5 &
                        + c56_ixiyiz*pd6)

                    stressxy_ixiyiz(i, j, k) = stressxy_ixiyiz(i, j, k) + dt*( &
                        c16_ixiyiz*pd1 &
                        + c26_ixiyiz*pd2 &
                        + c36_ixiyiz*pd3 &
                        + c46_ixiyiz*pd4 &
                        + c56_ixiyiz*pd5 &
                        + c66_ixiyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set b (i+-1/2, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz, &
            !$omp c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz, &
            !$omp c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz, &
            !$omp c44_hxhyiz, c45_hxhyiz, c46_hxhyiz, &
            !$omp c55_hxhyiz, c56_hxhyiz, &
            !$omp c66_hxhyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    eta = eta_zz_i(k)
                    tpaz = max(0.0, eta_max - eta)/(topo_hxhy(i + 1, j + 1) + depth_max)*slopex_hxhy(i + 1, j + 1)
                    tpbz = max(0.0, eta_max - eta)/(topo_hxhy(i + 1, j + 1) + depth_max)*slopey_hxhy(i + 1, j + 1)
                    tpcz = eta_max/(topo_hxhy(i + 1, j + 1) + depth_max)

                    c11_hxhyiz = 0.25*sum(c11(i:i + 1, j:j + 1, k))
                    c12_hxhyiz = 0.25*sum(c12(i:i + 1, j:j + 1, k))
                    c13_hxhyiz = 0.25*sum(c13(i:i + 1, j:j + 1, k))
                    c14_hxhyiz = 0.25*sum(c14(i:i + 1, j:j + 1, k))
                    c15_hxhyiz = 0.25*sum(c15(i:i + 1, j:j + 1, k))
                    c16_hxhyiz = 0.25*sum(c16(i:i + 1, j:j + 1, k))
                    c22_hxhyiz = 0.25*sum(c22(i:i + 1, j:j + 1, k))
                    c23_hxhyiz = 0.25*sum(c23(i:i + 1, j:j + 1, k))
                    c24_hxhyiz = 0.25*sum(c24(i:i + 1, j:j + 1, k))
                    c25_hxhyiz = 0.25*sum(c25(i:i + 1, j:j + 1, k))
                    c26_hxhyiz = 0.25*sum(c26(i:i + 1, j:j + 1, k))
                    c33_hxhyiz = 0.25*sum(c33(i:i + 1, j:j + 1, k))
                    c34_hxhyiz = 0.25*sum(c34(i:i + 1, j:j + 1, k))
                    c35_hxhyiz = 0.25*sum(c35(i:i + 1, j:j + 1, k))
                    c36_hxhyiz = 0.25*sum(c36(i:i + 1, j:j + 1, k))
                    c44_hxhyiz = 0.25*sum(c44(i:i + 1, j:j + 1, k))
                    c45_hxhyiz = 0.25*sum(c45(i:i + 1, j:j + 1, k))
                    c46_hxhyiz = 0.25*sum(c46(i:i + 1, j:j + 1, k))
                    c55_hxhyiz = 0.25*sum(c55(i:i + 1, j:j + 1, k))
                    c56_hxhyiz = 0.25*sum(c56(i:i + 1, j:j + 1, k))
                    c66_hxhyiz = 0.25*sum(c66(i:i + 1, j:j + 1, k))

                    pdxvx = pdxw_stencil(vx_ixhyiz, i, j + 1, k)/dx
                    pdyvx = pdyw_stencil(vx_hxiyiz, i + 1, j, k)/dy
                    pdxvy = pdxw_stencil(vy_ixhyiz, i, j + 1, k)/dx
                    pdyvy = pdyw_stencil(vy_hxiyiz, i + 1, j, k)/dy
                    pdxvz = pdxw_stencil(vz_ixhyiz, i, j + 1, k)/dx
                    pdyvz = pdyw_stencil(vz_hxiyiz, i + 1, j, k)/dy

                    if (k == 1) then

                        ! MPML
                        if (i + 1 <= 1 .or. i + 1 >= nx + 1 .or. j + 1 <= 1 .or. j + 1 >= ny + 1) then

                            ratiox = 0.0
                            ratioy = 0.0
                            ratioz = 0.0

                            if (i + 1 <= 1) then
                                ratiox = dampratio_left(j + 1, k)
                            else if (i + 1 >= nx + 1) then
                                ratiox = dampratio_right(j + 1, k)
                            end if
                            if (j + 1 <= 1) then
                                ratioy = dampratio_front(i + 1, k)
                            else if (j + 1 >= ny + 1) then
                                ratioy = dampratio_back(i + 1, k)
                            end if
                            if (k >= nz + 1) then
                                ratioz = dampratio_bottom(i + 1, j + 1)
                            end if

                            dax = hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                            a = dax/kappaxh(i + 1, j + 1, k)
                            b = dax/kappaxh(i + 1, j + 1, k) + alphaxh(i + 1, j + 1, k)
                            damp_coef(dt, a, b, ax, bx)
                            kx = kappaxh(i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvx_hxhyiz, pdxvx, ax, bx, kx, i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvy_hxhyiz, pdxvy, ax, bx, kx, i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvz_hxhyiz, pdxvz, ax, bx, kx, i + 1, j + 1, k)

                            day = hday(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                            a = day/kappayh(i + 1, j + 1, k)
                            b = day/kappayh(i + 1, j + 1, k) + alphayh(i + 1, j + 1, k)
                            damp_coef(dt, a, b, ay, by)
                            ky = kappayh(i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvx_hxhyiz, pdyvx, ay, by, ky, i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvy_hxhyiz, pdyvy, ay, by, ky, i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvz_hxhyiz, pdyvz, ay, by, ky, i + 1, j + 1, k)

                        end if

                        pdzvx = coefhhx(i + 1, j + 1)%array(1, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(1, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(1, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(1, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(1, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(1, 3)*pdyvz
                        pdzvy = coefhhx(i + 1, j + 1)%array(2, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(2, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(2, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(2, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(2, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(2, 3)*pdyvz
                        pdzvz = coefhhx(i + 1, j + 1)%array(3, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(3, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(3, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(3, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(3, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(3, 3)*pdyvz

                    else

                        pdzvx = pdzw_stencil(vx_hxhyhz, i + 1, j + 1, k)/dz*eta_dz_scaling_i(k)
                        pdzvy = pdzw_stencil(vy_hxhyhz, i + 1, j + 1, k)/dz*eta_dz_scaling_i(k)
                        pdzvz = pdzw_stencil(vz_hxhyhz, i + 1, j + 1, k)/dz*eta_dz_scaling_i(k)

                        ! MPML
                        if (i + 1 <= 1 .or. i + 1 >= nx + 1 .or. j + 1 <= 1 .or. j + 1 >= ny + 1 .or. k >= nz + 1) then

                            ratiox = 0.0
                            ratioy = 0.0
                            ratioz = 0.0

                            if (i + 1 <= 1) then
                                ratiox = dampratio_left(j + 1, k)
                            else if (i + 1 >= nx + 1) then
                                ratiox = dampratio_right(j + 1, k)
                            end if
                            if (j + 1 <= 1) then
                                ratioy = dampratio_front(i + 1, k)
                            else if (j + 1 >= ny + 1) then
                                ratioy = dampratio_back(i + 1, k)
                            end if
                            if (k >= nz + 1) then
                                ratioz = dampratio_bottom(i + 1, j + 1)
                            end if

                            dax = hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                            a = dax/kappaxh(i + 1, j + 1, k)
                            b = dax/kappaxh(i + 1, j + 1, k) + alphaxh(i + 1, j + 1, k)
                            damp_coef(dt, a, b, ax, bx)
                            kx = kappaxh(i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvx_hxhyiz, pdxvx, ax, bx, kx, i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvy_hxhyiz, pdxvy, ax, bx, kx, i + 1, j + 1, k)
                            damp_wavefield(memory_pdxvz_hxhyiz, pdxvz, ax, bx, kx, i + 1, j + 1, k)

                            day = hday(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                            a = day/kappayh(i + 1, j + 1, k)
                            b = day/kappayh(i + 1, j + 1, k) + alphayh(i + 1, j + 1, k)
                            damp_coef(dt, a, b, ay, by)
                            ky = kappayh(i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvx_hxhyiz, pdyvx, ay, by, ky, i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvy_hxhyiz, pdyvy, ay, by, ky, i + 1, j + 1, k)
                            damp_wavefield(memory_pdyvz_hxhyiz, pdyvz, ay, by, ky, i + 1, j + 1, k)

                            daz = idaz(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k)
                            a = daz/kappazi(i + 1, j + 1, k)
                            b = daz/kappazi(i + 1, j + 1, k) + alphazi(i + 1, j + 1, k)
                            damp_coef(dt, a, b, az, bz)
                            kz = kappazi(i + 1, j + 1, k)
                            damp_wavefield(memory_pdzvx_hxhyiz, pdzvx, az, bz, kz, i + 1, j + 1, k)
                            damp_wavefield(memory_pdzvy_hxhyiz, pdzvy, az, bz, kz, i + 1, j + 1, k)
                            damp_wavefield(memory_pdzvz_hxhyiz, pdzvz, az, bz, kz, i + 1, j + 1, k)

                        end if

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_hxhyiz(i + 1, j + 1, k) = stressxx_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c11_hxhyiz*pd1 &
                        + c12_hxhyiz*pd2 &
                        + c13_hxhyiz*pd3 &
                        + c14_hxhyiz*pd4 &
                        + c15_hxhyiz*pd5 &
                        + c16_hxhyiz*pd6)

                    stressyy_hxhyiz(i + 1, j + 1, k) = stressyy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c12_hxhyiz*pd1 &
                        + c22_hxhyiz*pd2 &
                        + c23_hxhyiz*pd3 &
                        + c24_hxhyiz*pd4 &
                        + c25_hxhyiz*pd5 &
                        + c26_hxhyiz*pd6)

                    stresszz_hxhyiz(i + 1, j + 1, k) = stresszz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c13_hxhyiz*pd1 &
                        + c23_hxhyiz*pd2 &
                        + c33_hxhyiz*pd3 &
                        + c34_hxhyiz*pd4 &
                        + c35_hxhyiz*pd5 &
                        + c36_hxhyiz*pd6)

                    stressyz_hxhyiz(i + 1, j + 1, k) = stressyz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c14_hxhyiz*pd1 &
                        + c24_hxhyiz*pd2 &
                        + c34_hxhyiz*pd3 &
                        + c44_hxhyiz*pd4 &
                        + c45_hxhyiz*pd5 &
                        + c46_hxhyiz*pd6)

                    stressxz_hxhyiz(i + 1, j + 1, k) = stressxz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c15_hxhyiz*pd1 &
                        + c25_hxhyiz*pd2 &
                        + c35_hxhyiz*pd3 &
                        + c45_hxhyiz*pd4 &
                        + c55_hxhyiz*pd5 &
                        + c56_hxhyiz*pd6)

                    stressxy_hxhyiz(i + 1, j + 1, k) = stressxy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c16_hxhyiz*pd1 &
                        + c26_hxhyiz*pd2 &
                        + c36_hxhyiz*pd3 &
                        + c46_hxhyiz*pd4 &
                        + c56_hxhyiz*pd5 &
                        + c66_hxhyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set c (i+-1/2, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz, &
            !$omp c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz, &
            !$omp c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz, &
            !$omp c44_hxiyhz, c45_hxiyhz, c46_hxiyhz, &
            !$omp c55_hxiyhz, c56_hxiyhz, &
            !$omp c66_hxiyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    eta = eta_zz_h(k + 1)
                    tpaz = max(0.0, eta_max - eta)/(topo_hxiy(i + 1, j) + depth_max)*slopex_hxiy(i + 1, j)
                    tpbz = max(0.0, eta_max - eta)/(topo_hxiy(i + 1, j) + depth_max)*slopey_hxiy(i + 1, j)
                    tpcz = eta_max/(topo_hxiy(i + 1, j) + depth_max)

                    c11_hxiyhz = 0.25*sum(c11(i:i + 1, j, k:k + 1))
                    c12_hxiyhz = 0.25*sum(c12(i:i + 1, j, k:k + 1))
                    c13_hxiyhz = 0.25*sum(c13(i:i + 1, j, k:k + 1))
                    c14_hxiyhz = 0.25*sum(c14(i:i + 1, j, k:k + 1))
                    c15_hxiyhz = 0.25*sum(c15(i:i + 1, j, k:k + 1))
                    c16_hxiyhz = 0.25*sum(c16(i:i + 1, j, k:k + 1))
                    c22_hxiyhz = 0.25*sum(c22(i:i + 1, j, k:k + 1))
                    c23_hxiyhz = 0.25*sum(c23(i:i + 1, j, k:k + 1))
                    c24_hxiyhz = 0.25*sum(c24(i:i + 1, j, k:k + 1))
                    c25_hxiyhz = 0.25*sum(c25(i:i + 1, j, k:k + 1))
                    c26_hxiyhz = 0.25*sum(c26(i:i + 1, j, k:k + 1))
                    c33_hxiyhz = 0.25*sum(c33(i:i + 1, j, k:k + 1))
                    c34_hxiyhz = 0.25*sum(c34(i:i + 1, j, k:k + 1))
                    c35_hxiyhz = 0.25*sum(c35(i:i + 1, j, k:k + 1))
                    c36_hxiyhz = 0.25*sum(c36(i:i + 1, j, k:k + 1))
                    c44_hxiyhz = 0.25*sum(c44(i:i + 1, j, k:k + 1))
                    c45_hxiyhz = 0.25*sum(c45(i:i + 1, j, k:k + 1))
                    c46_hxiyhz = 0.25*sum(c46(i:i + 1, j, k:k + 1))
                    c55_hxiyhz = 0.25*sum(c55(i:i + 1, j, k:k + 1))
                    c56_hxiyhz = 0.25*sum(c56(i:i + 1, j, k:k + 1))
                    c66_hxiyhz = 0.25*sum(c66(i:i + 1, j, k:k + 1))

                    ! Spatial derivatives of particle velocity components
                    pdxvx = pdxw_stencil(vx_ixiyhz, i, j, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvx = pdzw_stencil(vx_hxiyiz, i + 1, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdxvy = pdxw_stencil(vy_ixiyhz, i, j, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvy = pdzw_stencil(vy_hxiyiz, i + 1, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdxvz = pdxw_stencil(vz_ixiyhz, i, j, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_hxhyhz, i + 1, j, k + 1)/dy
                    pdzvz = pdzw_stencil(vz_hxiyiz, i + 1, j, k)/dz*eta_dz_scaling_h(k + 1)

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = dax/kappaxh(i + 1, j, k + 1)
                        b = dax/kappaxh(i + 1, j, k + 1) + alphaxh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvx_hxiyhz, pdxvx, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvy_hxiyhz, pdxvy, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvz_hxiyhz, pdxvz, ax, bx, kx, i + 1, j, k + 1)

                        day = iday(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = day/kappayi(i + 1, j, k + 1)
                        b = day/kappayi(i + 1, j, k + 1) + alphayi(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvx_hxiyhz, pdyvx, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvy_hxiyhz, pdyvy, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvz_hxiyhz, pdyvz, ay, by, ky, i + 1, j, k + 1)

                        daz = hdaz(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1)
                        a = daz/kappazh(i + 1, j, k + 1)
                        b = daz/kappazh(i + 1, j, k + 1) + alphazh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvx_hxiyhz, pdzvx, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvy_hxiyhz, pdzvy, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvz_hxiyhz, pdzvz, az, bz, kz, i + 1, j, k + 1)

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_hxiyhz(i + 1, j, k + 1) = stressxx_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c11_hxiyhz*pd1 &
                        + c12_hxiyhz*pd2 &
                        + c13_hxiyhz*pd3 &
                        + c14_hxiyhz*pd4 &
                        + c15_hxiyhz*pd5 &
                        + c16_hxiyhz*pd6)

                    stressyy_hxiyhz(i + 1, j, k + 1) = stressyy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c12_hxiyhz*pd1 &
                        + c22_hxiyhz*pd2 &
                        + c23_hxiyhz*pd3 &
                        + c24_hxiyhz*pd4 &
                        + c25_hxiyhz*pd5 &
                        + c26_hxiyhz*pd6)

                    stresszz_hxiyhz(i + 1, j, k + 1) = stresszz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c13_hxiyhz*pd1 &
                        + c23_hxiyhz*pd2 &
                        + c33_hxiyhz*pd3 &
                        + c34_hxiyhz*pd4 &
                        + c35_hxiyhz*pd5 &
                        + c36_hxiyhz*pd6)

                    stressyz_hxiyhz(i + 1, j, k + 1) = stressyz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c14_hxiyhz*pd1 &
                        + c24_hxiyhz*pd2 &
                        + c34_hxiyhz*pd3 &
                        + c44_hxiyhz*pd4 &
                        + c45_hxiyhz*pd5 &
                        + c46_hxiyhz*pd6)

                    stressxz_hxiyhz(i + 1, j, k + 1) = stressxz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c15_hxiyhz*pd1 &
                        + c25_hxiyhz*pd2 &
                        + c35_hxiyhz*pd3 &
                        + c45_hxiyhz*pd4 &
                        + c55_hxiyhz*pd5 &
                        + c56_hxiyhz*pd6)

                    stressxy_hxiyhz(i + 1, j, k + 1) = stressxy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c16_hxiyhz*pd1 &
                        + c26_hxiyhz*pd2 &
                        + c36_hxiyhz*pd3 &
                        + c46_hxiyhz*pd4 &
                        + c56_hxiyhz*pd5 &
                        + c66_hxiyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress set d (i, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz, &
            !$omp c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz, &
            !$omp c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz, &
            !$omp c44_ixhyhz, c45_ixhyhz, c46_ixhyhz, &
            !$omp c55_ixhyhz, c56_ixhyhz, &
            !$omp c66_ixhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    eta = eta_zz_h(k + 1)
                    tpaz = max(0.0, eta_max - eta)/(topo_ixhy(i, j + 1) + depth_max)*slopex_ixhy(i, j + 1)
                    tpbz = max(0.0, eta_max - eta)/(topo_ixhy(i, j + 1) + depth_max)*slopey_ixhy(i, j + 1)
                    tpcz = eta_max/(topo_ixhy(i, j + 1) + depth_max)

                    c11_ixhyhz = 0.25*sum(c11(i, j:j + 1, k:k + 1))
                    c12_ixhyhz = 0.25*sum(c12(i, j:j + 1, k:k + 1))
                    c13_ixhyhz = 0.25*sum(c13(i, j:j + 1, k:k + 1))
                    c14_ixhyhz = 0.25*sum(c14(i, j:j + 1, k:k + 1))
                    c15_ixhyhz = 0.25*sum(c15(i, j:j + 1, k:k + 1))
                    c16_ixhyhz = 0.25*sum(c16(i, j:j + 1, k:k + 1))
                    c22_ixhyhz = 0.25*sum(c22(i, j:j + 1, k:k + 1))
                    c23_ixhyhz = 0.25*sum(c23(i, j:j + 1, k:k + 1))
                    c24_ixhyhz = 0.25*sum(c24(i, j:j + 1, k:k + 1))
                    c25_ixhyhz = 0.25*sum(c25(i, j:j + 1, k:k + 1))
                    c26_ixhyhz = 0.25*sum(c26(i, j:j + 1, k:k + 1))
                    c33_ixhyhz = 0.25*sum(c33(i, j:j + 1, k:k + 1))
                    c34_ixhyhz = 0.25*sum(c34(i, j:j + 1, k:k + 1))
                    c35_ixhyhz = 0.25*sum(c35(i, j:j + 1, k:k + 1))
                    c36_ixhyhz = 0.25*sum(c36(i, j:j + 1, k:k + 1))
                    c44_ixhyhz = 0.25*sum(c44(i, j:j + 1, k:k + 1))
                    c45_ixhyhz = 0.25*sum(c45(i, j:j + 1, k:k + 1))
                    c46_ixhyhz = 0.25*sum(c46(i, j:j + 1, k:k + 1))
                    c55_ixhyhz = 0.25*sum(c55(i, j:j + 1, k:k + 1))
                    c56_ixhyhz = 0.25*sum(c56(i, j:j + 1, k:k + 1))
                    c66_ixhyhz = 0.25*sum(c66(i, j:j + 1, k:k + 1))

                    pdxvx = pdxw_stencil(vx_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_ixiyhz, i, j, k + 1)/dy
                    pdzvx = pdzw_stencil(vx_ixhyiz, i, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdxvy = pdxw_stencil(vy_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_ixiyhz, i, j, k + 1)/dy
                    pdzvy = pdzw_stencil(vy_ixhyiz, i, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdxvz = pdxw_stencil(vz_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_ixiyhz, i, j, k + 1)/dy
                    pdzvz = pdzw_stencil(vz_ixhyiz, i, j + 1, k)/dz*eta_dz_scaling_h(k + 1)

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = dax/kappaxi(i, j + 1, k + 1)
                        b = dax/kappaxi(i, j + 1, k + 1) + alphaxi(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvx_ixhyhz, pdxvx, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvy_ixhyhz, pdxvy, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvz_ixhyhz, pdxvz, ax, bx, kx, i, j + 1, k + 1)

                        day = hday(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = day/kappayh(i, j + 1, k + 1)
                        b = day/kappayh(i, j + 1, k + 1) + alphayh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvx_ixhyhz, pdyvx, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvy_ixhyhz, pdyvy, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvz_ixhyhz, pdyvz, ay, by, ky, i, j + 1, k + 1)

                        daz = hdaz(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1)
                        a = daz/kappazh(i, j + 1, k + 1)
                        b = daz/kappazh(i, j + 1, k + 1) + alphazh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvx_ixhyhz, pdzvx, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvy_ixhyhz, pdzvy, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvz_ixhyhz, pdzvz, az, bz, kz, i, j + 1, k + 1)

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_ixhyhz(i, j + 1, k + 1) = stressxx_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c11_ixhyhz*pd1 &
                        + c12_ixhyhz*pd2 &
                        + c13_ixhyhz*pd3 &
                        + c14_ixhyhz*pd4 &
                        + c15_ixhyhz*pd5 &
                        + c16_ixhyhz*pd6)

                    stressyy_ixhyhz(i, j + 1, k + 1) = stressyy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c12_ixhyhz*pd1 &
                        + c22_ixhyhz*pd2 &
                        + c23_ixhyhz*pd3 &
                        + c24_ixhyhz*pd4 &
                        + c25_ixhyhz*pd5 &
                        + c26_ixhyhz*pd6)

                    stresszz_ixhyhz(i, j + 1, k + 1) = stresszz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c13_ixhyhz*pd1 &
                        + c23_ixhyhz*pd2 &
                        + c33_ixhyhz*pd3 &
                        + c34_ixhyhz*pd4 &
                        + c35_ixhyhz*pd5 &
                        + c36_ixhyhz*pd6)

                    stressyz_ixhyhz(i, j + 1, k + 1) = stressyz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c14_ixhyhz*pd1 &
                        + c24_ixhyhz*pd2 &
                        + c34_ixhyhz*pd3 &
                        + c44_ixhyhz*pd4 &
                        + c45_ixhyhz*pd5 &
                        + c46_ixhyhz*pd6)

                    stressxz_ixhyhz(i, j + 1, k + 1) = stressxz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c15_ixhyhz*pd1 &
                        + c25_ixhyhz*pd2 &
                        + c35_ixhyhz*pd3 &
                        + c45_ixhyhz*pd4 &
                        + c55_ixhyhz*pd5 &
                        + c56_ixhyhz*pd6)

                    stressxy_ixhyhz(i, j + 1, k + 1) = stressxy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c16_ixhyhz*pd1 &
                        + c26_ixhyhz*pd2 &
                        + c36_ixhyhz*pd3 &
                        + c46_ixhyhz*pd4 &
                        + c56_ixhyhz*pd5 &
                        + c66_ixhyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Exchange boundary wavefields
        call commute_array_group(stressxx_ixiyiz, fdhalf)
        call commute_array_group(stressyy_ixiyiz, fdhalf)
        call commute_array_group(stresszz_ixiyiz, fdhalf)
        call commute_array_group(stressxy_ixiyiz, fdhalf)
        call commute_array_group(stressxz_ixiyiz, fdhalf)
        call commute_array_group(stressyz_ixiyiz, fdhalf)
        call commute_array_group(stressxx_hxhyiz, fdhalf)
        call commute_array_group(stressyy_hxhyiz, fdhalf)
        call commute_array_group(stresszz_hxhyiz, fdhalf)
        call commute_array_group(stressxy_hxhyiz, fdhalf)
        call commute_array_group(stressxz_hxhyiz, fdhalf)
        call commute_array_group(stressyz_hxhyiz, fdhalf)
        call commute_array_group(stressxx_hxiyhz, fdhalf)
        call commute_array_group(stressyy_hxiyhz, fdhalf)
        call commute_array_group(stresszz_hxiyhz, fdhalf)
        call commute_array_group(stressxy_hxiyhz, fdhalf)
        call commute_array_group(stressxz_hxiyhz, fdhalf)
        call commute_array_group(stressyz_hxiyhz, fdhalf)
        call commute_array_group(stressxx_ixhyhz, fdhalf)
        call commute_array_group(stressyy_ixhyhz, fdhalf)
        call commute_array_group(stresszz_ixhyhz, fdhalf)
        call commute_array_group(stressxy_ixhyhz, fdhalf)
        call commute_array_group(stressxz_ixhyhz, fdhalf)
        call commute_array_group(stressyz_ixhyhz, fdhalf)

        ! Apply mirror boundary condition to mimic free surface. With a free surface the blocks
        ! start at k = 1, so the rows above it are the halo above the top block. The halo
        ! exchange leaves that halo untouched, and mirroring after it also reads valid rows
        ! 1 + k in a top block thinner than fdhalf + 1
        !$omp parallel do private(k) schedule(auto)
        do k = 1, fdhalf

            if (1 - k >= nz1 - fdhalf .and. 1 + k <= nz2 + fdhalf) then
                stressxx_ixiyiz(:, :, 1 - k) = -stressxx_ixiyiz(:, :, 1 + k)
                stressyy_ixiyiz(:, :, 1 - k) = -stressyy_ixiyiz(:, :, 1 + k)
                stresszz_ixiyiz(:, :, 1 - k) = -stresszz_ixiyiz(:, :, 1 + k)
                stressyz_ixiyiz(:, :, 1 - k) = -stressyz_ixiyiz(:, :, 1 + k)
                stressxz_ixiyiz(:, :, 1 - k) = -stressxz_ixiyiz(:, :, 1 + k)
                stressxy_ixiyiz(:, :, 1 - k) = -stressxy_ixiyiz(:, :, 1 + k)

                stressxx_hxhyiz(:, :, 1 - k) = -stressxx_hxhyiz(:, :, 1 + k)
                stressyy_hxhyiz(:, :, 1 - k) = -stressyy_hxhyiz(:, :, 1 + k)
                stresszz_hxhyiz(:, :, 1 - k) = -stresszz_hxhyiz(:, :, 1 + k)
                stressyz_hxhyiz(:, :, 1 - k) = -stressyz_hxhyiz(:, :, 1 + k)
                stressxz_hxhyiz(:, :, 1 - k) = -stressxz_hxhyiz(:, :, 1 + k)
                stressxy_hxhyiz(:, :, 1 - k) = -stressxy_hxhyiz(:, :, 1 + k)
            end if

            if (2 - k >= nz1 - fdhalf .and. 1 + k <= nz2 + fdhalf) then
                stressxx_hxiyhz(:, :, 2 - k) = -stressxx_hxiyhz(:, :, 1 + k)
                stressyy_hxiyhz(:, :, 2 - k) = -stressyy_hxiyhz(:, :, 1 + k)
                stresszz_hxiyhz(:, :, 2 - k) = -stresszz_hxiyhz(:, :, 1 + k)
                stressyz_hxiyhz(:, :, 2 - k) = -stressyz_hxiyhz(:, :, 1 + k)
                stressxz_hxiyhz(:, :, 2 - k) = -stressxz_hxiyhz(:, :, 1 + k)
                stressxy_hxiyhz(:, :, 2 - k) = -stressxy_hxiyhz(:, :, 1 + k)

                stressxx_ixhyhz(:, :, 2 - k) = -stressxx_ixhyhz(:, :, 1 + k)
                stressyy_ixhyhz(:, :, 2 - k) = -stressyy_ixhyhz(:, :, 1 + k)
                stresszz_ixhyhz(:, :, 2 - k) = -stresszz_ixhyhz(:, :, 1 + k)
                stressyz_ixhyhz(:, :, 2 - k) = -stressyz_ixhyhz(:, :, 1 + k)
                stressxz_ixhyhz(:, :, 2 - k) = -stressxz_ixhyhz(:, :, 1 + k)
                stressxy_ixhyhz(:, :, 2 - k) = -stressxy_ixhyhz(:, :, 1 + k)
            end if

        end do
        !$omp end parallel do

        ! Particle velocity set a (i+-1/2, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pdzxx, pdzxy, pdzyy, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    eta = eta_zz_i(k)
                    tpaz = max(0.0, eta_max - eta)/(topo_hxiy(i + 1, j) + depth_max)*slopex_hxiy(i + 1, j)
                    tpbz = max(0.0, eta_max - eta)/(topo_hxiy(i + 1, j) + depth_max)*slopey_hxiy(i + 1, j)
                    tpcz = eta_max/(topo_hxiy(i + 1, j) + depth_max)

                    rho_hxiyiz = 0.5*sum(rho(i:i + 1, j, k))

                    pdxxx = pdxw_stencil(stressxx_ixiyiz, i, j, k)/dx
                    pdxxy = pdxw_stencil(stressxy_ixiyiz, i, j, k)/dx
                    pdxxz = pdxw_stencil(stressxz_ixiyiz, i, j, k)/dx
                    pdyxy = pdyw_stencil(stressxy_hxhyiz, i + 1, j, k)/dy
                    pdyyy = pdyw_stencil(stressyy_hxhyiz, i + 1, j, k)/dy
                    pdyyz = pdyw_stencil(stressyz_hxhyiz, i + 1, j, k)/dy

                    pdzxx = pdzw_stencil(stressxx_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)
                    pdzxy = pdzw_stencil(stressxy_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)
                    pdzxz = pdzw_stencil(stressxz_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)
                    pdzyy = pdzw_stencil(stressyy_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)
                    pdzyz = pdzw_stencil(stressyz_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)
                    pdzzz = pdzw_stencil(stresszz_hxiyhz, i + 1, j, k)/dz*eta_dz_scaling_i(k)

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = dax/kappaxh(i + 1, j, k)
                        b = dax/kappaxh(i + 1, j, k) + alphaxh(i + 1, j, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k)
                        damp_wavefield(memory_pdxxx_hxiyiz, pdxxx, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxy_hxiyiz, pdxxy, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxz_hxiyiz, pdxxz, ax, bx, kx, i + 1, j, k)

                        day = iday(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = day/kappayi(i + 1, j, k)
                        b = day/kappayi(i + 1, j, k) + alphayi(i + 1, j, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k)
                        damp_wavefield(memory_pdyxy_hxiyiz, pdyxy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyy_hxiyiz, pdyyy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyz_hxiyiz, pdyyz, ay, by, ky, i + 1, j, k)

                        daz = idaz(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k)
                        a = daz/kappazi(i + 1, j, k)
                        b = daz/kappazi(i + 1, j, k) + alphazi(i + 1, j, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i + 1, j, k)
                        damp_wavefield(memory_pdzxx_hxiyiz, pdzxx, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzxy_hxiyiz, pdzxy, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzxz_hxiyiz, pdzxz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzyy_hxiyiz, pdzyy, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzyz_hxiyiz, pdzyz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzzz_hxiyiz, pdzzz, az, bz, kz, i + 1, j, k)

                    end if

                    pd1 = pdxxx + tpaz*pdzxx &
                        + pdyxy + tpbz*pdzxy &
                        + tpcz*pdzxz
                    pd2 = pdxxy + tpaz*pdzxy &
                        + pdyyy + tpbz*pdzyy &
                        + tpcz*pdzyz
                    pd3 = pdxxz + tpaz*pdzxz &
                        + pdyyz + tpbz*pdzyz &
                        + tpcz*pdzzz

                    vx_hxiyiz(i + 1, j, k) = vx_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd1
                    vy_hxiyiz(i + 1, j, k) = vy_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd2
                    vz_hxiyiz(i + 1, j, k) = vz_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set b (i, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pdzxx, pdzxy, pdzyy, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    eta = eta_zz_i(k)
                    tpaz = max(0.0, eta_max - eta)/(topo_ixhy(i, j + 1) + depth_max)*slopex_ixhy(i, j + 1)
                    tpbz = max(0.0, eta_max - eta)/(topo_ixhy(i, j + 1) + depth_max)*slopey_ixhy(i, j + 1)
                    tpcz = eta_max/(topo_ixhy(i, j + 1) + depth_max)

                    rho_ixhyiz = 0.5*sum(rho(i, j:j + 1, k))

                    pdxxx = pdxw_stencil(stressxx_hxhyiz, i, j + 1, k)/dx
                    pdxxy = pdxw_stencil(stressxy_hxhyiz, i, j + 1, k)/dx
                    pdxxz = pdxw_stencil(stressxz_hxhyiz, i, j + 1, k)/dx
                    pdyxy = pdyw_stencil(stressxy_ixiyiz, i, j, k)/dy
                    pdyyy = pdyw_stencil(stressyy_ixiyiz, i, j, k)/dy
                    pdyyz = pdyw_stencil(stressyz_ixiyiz, i, j, k)/dy

                    pdzxx = pdzw_stencil(stressxx_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)
                    pdzxy = pdzw_stencil(stressxy_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)
                    pdzxz = pdzw_stencil(stressxz_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)
                    pdzyy = pdzw_stencil(stressyy_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)
                    pdzyz = pdzw_stencil(stressyz_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)
                    pdzzz = pdzw_stencil(stresszz_ixhyhz, i, j + 1, k)/dz*eta_dz_scaling_i(k)

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k) + ratioy*hday(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = dax/kappaxi(i, j + 1, k)
                        b = dax/kappaxi(i, j + 1, k) + alphaxi(i, j + 1, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k)
                        damp_wavefield(memory_pdxxx_ixhyiz, pdxxx, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxy_ixhyiz, pdxxy, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxz_ixhyiz, pdxxz, ax, bx, kx, i, j + 1, k)

                        day = hday(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = day/kappayh(i, j + 1, k)
                        b = day/kappayh(i, j + 1, k) + alphayh(i, j + 1, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k)
                        damp_wavefield(memory_pdyxy_ixhyiz, pdyxy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyy_ixhyiz, pdyyy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyz_ixhyiz, pdyyz, ay, by, ky, i, j + 1, k)

                        daz = idaz(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioy*hday(i, j + 1, k)
                        a = daz/kappazi(i, j + 1, k)
                        b = daz/kappazi(i, j + 1, k) + alphazi(i, j + 1, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i, j + 1, k)
                        damp_wavefield(memory_pdzxx_ixhyiz, pdzxx, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzxy_ixhyiz, pdzxy, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzxz_ixhyiz, pdzxz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzyy_ixhyiz, pdzyy, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzyz_ixhyiz, pdzyz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzzz_ixhyiz, pdzzz, az, bz, kz, i, j + 1, k)

                    end if

                    pd1 = pdxxx + tpaz*pdzxx &
                        + pdyxy + tpbz*pdzxy &
                        + tpcz*pdzxz
                    pd2 = pdxxy + tpaz*pdzxy &
                        + pdyyy + tpbz*pdzyy &
                        + tpcz*pdzyz
                    pd3 = pdxxz + tpaz*pdzxz &
                        + pdyyz + tpbz*pdzyz &
                        + tpcz*pdzzz

                    vx_ixhyiz(i, j + 1, k) = vx_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd1
                    vy_ixhyiz(i, j + 1, k) = vy_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd2
                    vz_ixhyiz(i, j + 1, k) = vz_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set c (i, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pdzxx, pdzxy, pdzyy, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1, ny2
                do i = nx1, nx2

                    eta = eta_zz_h(k + 1)
                    tpaz = max(0.0, eta_max - eta)/(topo_ixiy(i, j) + depth_max)*slopex_ixiy(i, j)
                    tpbz = max(0.0, eta_max - eta)/(topo_ixiy(i, j) + depth_max)*slopey_ixiy(i, j)
                    tpcz = eta_max/(topo_ixiy(i, j) + depth_max)

                    rho_ixiyhz = 0.5*sum(rho(i, j, k:k + 1))

                    pdxxx = pdxw_stencil(stressxx_hxiyhz, i, j, k + 1)/dx
                    pdxxy = pdxw_stencil(stressxy_hxiyhz, i, j, k + 1)/dx
                    pdxxz = pdxw_stencil(stressxz_hxiyhz, i, j, k + 1)/dx
                    pdyxy = pdyw_stencil(stressxy_ixhyhz, i, j, k + 1)/dy
                    pdyyy = pdyw_stencil(stressyy_ixhyhz, i, j, k + 1)/dy
                    pdyyz = pdyw_stencil(stressyz_ixhyhz, i, j, k + 1)/dy

                    pdzxx = pdzw_stencil(stressxx_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzxy = pdzw_stencil(stressxy_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzxz = pdzw_stencil(stressxz_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzyy = pdzw_stencil(stressyy_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzyz = pdzw_stencil(stressyz_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzzz = pdzw_stencil(stresszz_ixiyiz, i, j, k)/dz*eta_dz_scaling_h(k + 1)

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j)
                        end if

                        dax = idax(i, j, k + 1) + ratioy*iday(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = dax/kappaxi(i, j, k + 1)
                        b = dax/kappaxi(i, j, k + 1) + alphaxi(i, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j, k + 1)
                        damp_wavefield(memory_pdxxx_ixiyhz, pdxxx, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxy_ixiyhz, pdxxy, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxz_ixiyhz, pdxxz, ax, bx, kx, i, j, k + 1)

                        day = iday(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = day/kappayi(i, j, k + 1)
                        b = day/kappayi(i, j, k + 1) + alphayi(i, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i, j, k + 1)
                        damp_wavefield(memory_pdyxy_ixiyhz, pdyxy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyy_ixiyhz, pdyyy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyz_ixiyhz, pdyyz, ay, by, ky, i, j, k + 1)

                        daz = hdaz(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioy*iday(i, j, k + 1)
                        a = daz/kappazh(i, j, k + 1)
                        b = daz/kappazh(i, j, k + 1) + alphazh(i, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j, k + 1)
                        damp_wavefield(memory_pdzxx_ixiyhz, pdzxx, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzxy_ixiyhz, pdzxy, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzxz_ixiyhz, pdzxz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzyy_ixiyhz, pdzyy, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzyz_ixiyhz, pdzyz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzzz_ixiyhz, pdzzz, az, bz, kz, i, j, k + 1)

                    end if

                    pd1 = pdxxx + tpaz*pdzxx &
                        + pdyxy + tpbz*pdzxy &
                        + tpcz*pdzxz
                    pd2 = pdxxy + tpaz*pdzxy &
                        + pdyyy + tpbz*pdzyy &
                        + tpcz*pdzyz
                    pd3 = pdxxz + tpaz*pdzxz &
                        + pdyyz + tpbz*pdzyz &
                        + tpcz*pdzzz

                    vx_ixiyhz(i, j, k + 1) = vx_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd1
                    vy_ixiyhz(i, j, k + 1) = vy_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd2
                    vz_ixiyhz(i, j, k + 1) = vz_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity set d (i+-1/2, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pdzxx, pdzxy, pdzyy, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, eta, &
            !$omp rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    eta = eta_zz_h(k + 1)
                    tpaz = max(0.0, eta_max - eta)/(topo_hxhy(i + 1, j + 1) + depth_max)*slopex_hxhy(i + 1, j + 1)
                    tpbz = max(0.0, eta_max - eta)/(topo_hxhy(i + 1, j + 1) + depth_max)*slopey_hxhy(i + 1, j + 1)
                    tpcz = eta_max/(topo_hxhy(i + 1, j + 1) + depth_max)

                    rho_hxhyhz = 0.125*sum(rho(i:i + 1, j:j + 1, k:k + 1))

                    pdxxx = pdxw_stencil(stressxx_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxy = pdxw_stencil(stressxy_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxz = pdxw_stencil(stressxz_ixhyhz, i, j + 1, k + 1)/dx
                    pdyxy = pdyw_stencil(stressxy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyy = pdyw_stencil(stressyy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyz = pdyw_stencil(stressyz_hxiyhz, i + 1, j, k + 1)/dy

                    pdzxx = pdzw_stencil(stressxx_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzxy = pdzw_stencil(stressxy_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzxz = pdzw_stencil(stressxz_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzyy = pdzw_stencil(stressyy_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzyz = pdzw_stencil(stressyz_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)
                    pdzzz = pdzw_stencil(stresszz_hxhyiz, i + 1, j + 1, k)/dz*eta_dz_scaling_h(k + 1)

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j + 1)
                        end if

                        dax = hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = dax/kappaxh(i + 1, j + 1, k + 1)
                        b = dax/kappaxh(i + 1, j + 1, k + 1) + alphaxh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxx_hxhyhz, pdxxx, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxy_hxhyhz, pdxxy, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxz_hxhyhz, pdxxz, ax, bx, kx, i + 1, j + 1, k + 1)

                        day = hday(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = day/kappayh(i + 1, j + 1, k + 1)
                        b = day/kappayh(i + 1, j + 1, k + 1) + alphayh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyxy_hxhyhz, pdyxy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyy_hxhyhz, pdyyy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyz_hxhyhz, pdyyz, ay, by, ky, i + 1, j + 1, k + 1)

                        daz = hdaz(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1)
                        a = daz/kappazh(i + 1, j + 1, k + 1)
                        b = daz/kappazh(i + 1, j + 1, k + 1) + alphazh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzxx_hxhyhz, pdzxx, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzxy_hxhyhz, pdzxy, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzxz_hxhyhz, pdzxz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzyy_hxhyhz, pdzyy, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzyz_hxhyhz, pdzyz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzzz_hxhyhz, pdzzz, az, bz, kz, i + 1, j + 1, k + 1)

                    end if

                    pd1 = pdxxx + tpaz*pdzxx &
                        + pdyxy + tpbz*pdzxy &
                        + tpcz*pdzxz
                    pd2 = pdxxy + tpaz*pdzxy &
                        + pdyyy + tpbz*pdzyy &
                        + tpcz*pdzyz
                    pd3 = pdxxz + tpaz*pdzxz &
                        + pdyyz + tpbz*pdzyz &
                        + tpcz*pdzzz

                    vx_hxhyhz(i + 1, j + 1, k + 1) = vx_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd1
                    vy_hxhyhz(i + 1, j + 1, k + 1) = vy_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd2
                    vz_hxhyhz(i + 1, j + 1, k + 1) = vz_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

    end subroutine

    !
    !> Update wavefields in a model with topographic free surface, energy-preserving stencils (module_free_surface.f90)
    !
    !> The mapping is x = xi, y = psi, z = -topo(x, y) + eta*zeta(x, y) with zeta = dz/deta = (topo + depth_max)/eta_max.
    !> With seta = 1 - eta/eta_max, sx = slopex*seta, and sy = slopey*seta, the tractions on the surfaces eta = const are
    !> (times dS/dxdy)
    !>
    !>     tx = sx*sxx + sy*sxy + sxz,    ty = sx*sxy + sy*syy + syz,    tz = sx*sxz + sy*syz + szz,
    !>
    !> and the equations of motion in conservative form are
    !>
    !>     rho*zeta*dvx/dt = d(zeta*sxx)/dxi + d(zeta*sxy)/dpsi + d(tx)/deta,    and so on.
    !>
    !> The strain rates use the derivatives of the velocities with the same metric at the same points. Because
    !> the free-surface stencils of tractions and velocities are transposes of each other, the discrete elastic
    !> energy is conserved for any topography and any anisotropic medium. On the first integer row tx = ty = tz = 0
    !> holds exactly and gives the vertical derivatives of the velocities; on the first half-integer row, also on
    !> the surface, the tractions stay at the level of the truncation error.
    !
    subroutine update_wavefield_free_surface_energy_preserving(dt, &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxz_hxiyiz, &
            memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxz_ixhyiz, &
            memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxz_ixiyhz, &
            memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxz_hxhyhz, &
            memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz)

        ! Arguments
        real, intent(in) :: dt
        real, allocatable, dimension(:, :, :), intent(inout) :: &
            stressxx_ixiyiz, stressyy_ixiyiz, stresszz_ixiyiz, &
            stressxy_ixiyiz, stressxz_ixiyiz, stressyz_ixiyiz, &
            memory_pdxvx_ixiyiz, &
            memory_pdxvy_ixiyiz, &
            memory_pdxvz_ixiyiz, &
            memory_pdyvx_ixiyiz, &
            memory_pdyvy_ixiyiz, &
            memory_pdyvz_ixiyiz, &
            memory_pdzvx_ixiyiz, &
            memory_pdzvy_ixiyiz, &
            memory_pdzvz_ixiyiz, &
            stressxx_hxhyiz, stressyy_hxhyiz, stresszz_hxhyiz, &
            stressxy_hxhyiz, stressxz_hxhyiz, stressyz_hxhyiz, &
            memory_pdxvx_hxhyiz, &
            memory_pdxvy_hxhyiz, &
            memory_pdxvz_hxhyiz, &
            memory_pdyvx_hxhyiz, &
            memory_pdyvy_hxhyiz, &
            memory_pdyvz_hxhyiz, &
            memory_pdzvx_hxhyiz, &
            memory_pdzvy_hxhyiz, &
            memory_pdzvz_hxhyiz, &
            stressxx_hxiyhz, stressyy_hxiyhz, stresszz_hxiyhz, &
            stressxy_hxiyhz, stressxz_hxiyhz, stressyz_hxiyhz, &
            memory_pdxvx_hxiyhz, &
            memory_pdxvy_hxiyhz, &
            memory_pdxvz_hxiyhz, &
            memory_pdyvx_hxiyhz, &
            memory_pdyvy_hxiyhz, &
            memory_pdyvz_hxiyhz, &
            memory_pdzvx_hxiyhz, &
            memory_pdzvy_hxiyhz, &
            memory_pdzvz_hxiyhz, &
            stressxx_ixhyhz, stressyy_ixhyhz, stresszz_ixhyhz, &
            stressxy_ixhyhz, stressxz_ixhyhz, stressyz_ixhyhz, &
            memory_pdxvx_ixhyhz, &
            memory_pdxvy_ixhyhz, &
            memory_pdxvz_ixhyhz, &
            memory_pdyvx_ixhyhz, &
            memory_pdyvy_ixhyhz, &
            memory_pdyvz_ixhyhz, &
            memory_pdzvx_ixhyhz, &
            memory_pdzvy_ixhyhz, &
            memory_pdzvz_ixhyhz, &
            vx_hxiyiz, vy_hxiyiz, vz_hxiyiz, &
            memory_pdxxx_hxiyiz, &
            memory_pdxxy_hxiyiz, &
            memory_pdxxz_hxiyiz, &
            memory_pdyxy_hxiyiz, &
            memory_pdyyy_hxiyiz, &
            memory_pdyyz_hxiyiz, &
            memory_pdzxz_hxiyiz, &
            memory_pdzyz_hxiyiz, &
            memory_pdzzz_hxiyiz, &
            vx_ixhyiz, vy_ixhyiz, vz_ixhyiz, &
            memory_pdxxx_ixhyiz, &
            memory_pdxxy_ixhyiz, &
            memory_pdxxz_ixhyiz, &
            memory_pdyxy_ixhyiz, &
            memory_pdyyy_ixhyiz, &
            memory_pdyyz_ixhyiz, &
            memory_pdzxz_ixhyiz, &
            memory_pdzyz_ixhyiz, &
            memory_pdzzz_ixhyiz, &
            vx_ixiyhz, vy_ixiyhz, vz_ixiyhz, &
            memory_pdxxx_ixiyhz, &
            memory_pdxxy_ixiyhz, &
            memory_pdxxz_ixiyhz, &
            memory_pdyxy_ixiyhz, &
            memory_pdyyy_ixiyhz, &
            memory_pdyyz_ixiyhz, &
            memory_pdzxz_ixiyhz, &
            memory_pdzyz_ixiyhz, &
            memory_pdzzz_ixiyhz, &
            vx_hxhyhz, vy_hxhyhz, vz_hxhyhz, &
            memory_pdxxx_hxhyhz, &
            memory_pdxxy_hxhyhz, &
            memory_pdxxz_hxhyhz, &
            memory_pdyxy_hxhyhz, &
            memory_pdyyy_hxhyhz, &
            memory_pdyyz_hxhyhz, &
            memory_pdzxz_hxhyhz, &
            memory_pdzyz_hxhyhz, &
            memory_pdzzz_hxhyhz

        integer :: i, j, k, l
        real :: pdxvx, pdyvx, pdzvx
        real :: pdxvy, pdyvy, pdzvy
        real :: pdxvz, pdyvz, pdzvz
        real :: pdxxx, pdyxy, pdzxz
        real :: pdxxy, pdyyy, pdzyz
        real :: pdxxz, pdyyz, pdzzz
        real :: pd1, pd2, pd3, pd4, pd5, pd6
        real :: tpaz, tpbz, tpcz
        real :: c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz
        real :: c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz
        real :: c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz
        real :: c44_ixiyiz, c45_ixiyiz, c46_ixiyiz
        real :: c55_ixiyiz, c56_ixiyiz
        real :: c66_ixiyiz
        real :: c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz
        real :: c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz
        real :: c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz
        real :: c44_hxhyiz, c45_hxhyiz, c46_hxhyiz
        real :: c55_hxhyiz, c56_hxhyiz
        real :: c66_hxhyiz
        real :: c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz
        real :: c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz
        real :: c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz
        real :: c44_hxiyhz, c45_hxiyhz, c46_hxiyhz
        real :: c55_hxiyhz, c56_hxiyhz
        real :: c66_hxiyhz
        real :: c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz
        real :: c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz
        real :: c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz
        real :: c44_ixhyhz, c45_ixhyhz, c46_ixhyhz
        real :: c55_ixhyhz, c56_ixhyhz
        real :: c66_ixhyhz
        real :: rho_hxiyiz, rho_ixhyiz, rho_ixiyhz, rho_hxhyhz
        real :: w, sx, sy
        real :: ratiox, ratioy, ratioz
        real :: dax, day, daz
        real :: a, b, ax, ay, az, bx, by, bz, kx, ky, kz

        call commute_array_group(vx_hxiyiz, fdhalf)
        call commute_array_group(vy_hxiyiz, fdhalf)
        call commute_array_group(vz_hxiyiz, fdhalf)
        call commute_array_group(vx_ixhyiz, fdhalf)
        call commute_array_group(vy_ixhyiz, fdhalf)
        call commute_array_group(vz_ixhyiz, fdhalf)
        call commute_array_group(vx_ixiyhz, fdhalf)
        call commute_array_group(vy_ixiyhz, fdhalf)
        call commute_array_group(vz_ixiyhz, fdhalf)
        call commute_array_group(vx_hxhyhz, fdhalf)
        call commute_array_group(vy_hxhyhz, fdhalf)
        call commute_array_group(vz_hxhyhz, fdhalf)

        ! Stress -- set a (i, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, &
            !$omp c11_ixiyiz, c12_ixiyiz, c13_ixiyiz, c14_ixiyiz, c15_ixiyiz, c16_ixiyiz, &
            !$omp c22_ixiyiz, c23_ixiyiz, c24_ixiyiz, c25_ixiyiz, c26_ixiyiz, &
            !$omp c33_ixiyiz, c34_ixiyiz, c35_ixiyiz, c36_ixiyiz, &
            !$omp c44_ixiyiz, c45_ixiyiz, c46_ixiyiz, &
            !$omp c55_ixiyiz, c56_ixiyiz, &
            !$omp c66_ixiyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1, ny2
                do i = nx1, nx2

                    tpcz = 1.0/zeta_ixiy(i, j)
                    tpaz = slopex_ixiy(i, j)*seta_i(k)*tpcz
                    tpbz = slopey_ixiy(i, j)*seta_i(k)*tpcz

                    c11_ixiyiz = c11(i, j, k)
                    c12_ixiyiz = c12(i, j, k)
                    c13_ixiyiz = c13(i, j, k)
                    c14_ixiyiz = c14(i, j, k)
                    c15_ixiyiz = c15(i, j, k)
                    c16_ixiyiz = c16(i, j, k)
                    c22_ixiyiz = c22(i, j, k)
                    c23_ixiyiz = c23(i, j, k)
                    c24_ixiyiz = c24(i, j, k)
                    c25_ixiyiz = c25(i, j, k)
                    c26_ixiyiz = c26(i, j, k)
                    c33_ixiyiz = c33(i, j, k)
                    c34_ixiyiz = c34(i, j, k)
                    c35_ixiyiz = c35(i, j, k)
                    c36_ixiyiz = c36(i, j, k)
                    c44_ixiyiz = c44(i, j, k)
                    c45_ixiyiz = c45(i, j, k)
                    c46_ixiyiz = c46(i, j, k)
                    c55_ixiyiz = c55(i, j, k)
                    c56_ixiyiz = c56(i, j, k)
                    c66_ixiyiz = c66(i, j, k)

                    pdxvx = pdxw_stencil(vx_hxiyiz, i, j, k)/dx
                    pdyvx = pdyw_stencil(vx_ixhyiz, i, j, k)/dy
                    pdxvy = pdxw_stencil(vy_hxiyiz, i, j, k)/dx
                    pdyvy = pdyw_stencil(vy_ixhyiz, i, j, k)/dy
                    pdxvz = pdxw_stencil(vz_hxiyiz, i, j, k)/dx
                    pdyvz = pdyw_stencil(vz_ixhyiz, i, j, k)/dy
                    if (k == 1) then
                        pdzvx = 0.0
                        pdzvy = 0.0
                        pdzvz = 0.0
                    else if (k <= fs_m) then
                        pdzvx = sum(fs_dhi(:, k)*vx_ixiyhz(i, j, 2:fs_w + 1))/dz
                        pdzvy = sum(fs_dhi(:, k)*vy_ixiyhz(i, j, 2:fs_w + 1))/dz
                        pdzvz = sum(fs_dhi(:, k)*vz_ixiyhz(i, j, 2:fs_w + 1))/dz
                    else
                        pdzvx = pdzw_stencil(vx_ixiyhz, i, j, k)/dz
                        pdzvy = pdzw_stencil(vy_ixiyhz, i, j, k)/dz
                        pdzvz = pdzw_stencil(vz_ixiyhz, i, j, k)/dz
                    end if

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 .or. j <= 0 .or. j >= ny + 1 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j, k)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j, k)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i, k)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i, j)
                        end if

                        dax = idax(i, j, k) + ratioy*iday(i, j, k) + ratioz*idaz(i, j, k)
                        a = dax/kappaxi(i, j, k)
                        b = dax/kappaxi(i, j, k) + alphaxi(i, j, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j, k)
                        damp_wavefield(memory_pdxvx_ixiyiz, pdxvx, ax, bx, kx, i, j, k)
                        damp_wavefield(memory_pdxvy_ixiyiz, pdxvy, ax, bx, kx, i, j, k)
                        damp_wavefield(memory_pdxvz_ixiyiz, pdxvz, ax, bx, kx, i, j, k)

                        day = iday(i, j, k) + ratiox*idax(i, j, k) + ratioz*idaz(i, j, k)
                        a = day/kappayi(i, j, k)
                        b = day/kappayi(i, j, k) + alphayi(i, j, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i, j, k)
                        damp_wavefield(memory_pdyvx_ixiyiz, pdyvx, ay, by, ky, i, j, k)
                        damp_wavefield(memory_pdyvy_ixiyiz, pdyvy, ay, by, ky, i, j, k)
                        damp_wavefield(memory_pdyvz_ixiyiz, pdyvz, ay, by, ky, i, j, k)

                        daz = idaz(i, j, k) + ratiox*idax(i, j, k) + ratioy*iday(i, j, k)
                        a = daz/kappazi(i, j, k)
                        b = daz/kappazi(i, j, k) + alphazi(i, j, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i, j, k)
                        damp_wavefield(memory_pdzvx_ixiyiz, pdzvx, az, bz, kz, i, j, k)
                        damp_wavefield(memory_pdzvy_ixiyiz, pdzvy, az, bz, kz, i, j, k)
                        damp_wavefield(memory_pdzvz_ixiyiz, pdzvz, az, bz, kz, i, j, k)

                    end if

                    if (k == 1 .and. c55_ixiyiz <= fs_fluid*c33_ixiyiz) then
                        ! A fluid has no stress on the surface
                        pdxvx = 0.0
                        pdxvy = 0.0
                        pdxvz = 0.0
                        pdyvx = 0.0
                        pdyvy = 0.0
                        pdyvz = 0.0
                    else if (k == 1) then
                        ! tx = ty = tz = 0 determines the vertical derivatives of the velocities
                        pdzvx = coefiix(i, j)%array(1, 1)*pdxvx &
                            + coefiix(i, j)%array(1, 2)*pdxvy &
                            + coefiix(i, j)%array(1, 3)*pdxvz &
                            + coefiiy(i, j)%array(1, 1)*pdyvx &
                            + coefiiy(i, j)%array(1, 2)*pdyvy &
                            + coefiiy(i, j)%array(1, 3)*pdyvz
                        pdzvy = coefiix(i, j)%array(2, 1)*pdxvx &
                            + coefiix(i, j)%array(2, 2)*pdxvy &
                            + coefiix(i, j)%array(2, 3)*pdxvz &
                            + coefiiy(i, j)%array(2, 1)*pdyvx &
                            + coefiiy(i, j)%array(2, 2)*pdyvy &
                            + coefiiy(i, j)%array(2, 3)*pdyvz
                        pdzvz = coefiix(i, j)%array(3, 1)*pdxvx &
                            + coefiix(i, j)%array(3, 2)*pdxvy &
                            + coefiix(i, j)%array(3, 3)*pdxvz &
                            + coefiiy(i, j)%array(3, 1)*pdyvx &
                            + coefiiy(i, j)%array(3, 2)*pdyvy &
                            + coefiiy(i, j)%array(3, 3)*pdyvz
                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_ixiyiz(i, j, k) = stressxx_ixiyiz(i, j, k) + dt*( &
                        c11_ixiyiz*pd1 &
                        + c12_ixiyiz*pd2 &
                        + c13_ixiyiz*pd3 &
                        + c14_ixiyiz*pd4 &
                        + c15_ixiyiz*pd5 &
                        + c16_ixiyiz*pd6)

                    stressyy_ixiyiz(i, j, k) = stressyy_ixiyiz(i, j, k) + dt*( &
                        c12_ixiyiz*pd1 &
                        + c22_ixiyiz*pd2 &
                        + c23_ixiyiz*pd3 &
                        + c24_ixiyiz*pd4 &
                        + c25_ixiyiz*pd5 &
                        + c26_ixiyiz*pd6)

                    stresszz_ixiyiz(i, j, k) = stresszz_ixiyiz(i, j, k) + dt*( &
                        c13_ixiyiz*pd1 &
                        + c23_ixiyiz*pd2 &
                        + c33_ixiyiz*pd3 &
                        + c34_ixiyiz*pd4 &
                        + c35_ixiyiz*pd5 &
                        + c36_ixiyiz*pd6)

                    stressyz_ixiyiz(i, j, k) = stressyz_ixiyiz(i, j, k) + dt*( &
                        c14_ixiyiz*pd1 &
                        + c24_ixiyiz*pd2 &
                        + c34_ixiyiz*pd3 &
                        + c44_ixiyiz*pd4 &
                        + c45_ixiyiz*pd5 &
                        + c46_ixiyiz*pd6)

                    stressxz_ixiyiz(i, j, k) = stressxz_ixiyiz(i, j, k) + dt*( &
                        c15_ixiyiz*pd1 &
                        + c25_ixiyiz*pd2 &
                        + c35_ixiyiz*pd3 &
                        + c45_ixiyiz*pd4 &
                        + c55_ixiyiz*pd5 &
                        + c56_ixiyiz*pd6)

                    stressxy_ixiyiz(i, j, k) = stressxy_ixiyiz(i, j, k) + dt*( &
                        c16_ixiyiz*pd1 &
                        + c26_ixiyiz*pd2 &
                        + c36_ixiyiz*pd3 &
                        + c46_ixiyiz*pd4 &
                        + c56_ixiyiz*pd5 &
                        + c66_ixiyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress -- set b (i+-1/2, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, &
            !$omp c11_hxhyiz, c12_hxhyiz, c13_hxhyiz, c14_hxhyiz, c15_hxhyiz, c16_hxhyiz, &
            !$omp c22_hxhyiz, c23_hxhyiz, c24_hxhyiz, c25_hxhyiz, c26_hxhyiz, &
            !$omp c33_hxhyiz, c34_hxhyiz, c35_hxhyiz, c36_hxhyiz, &
            !$omp c44_hxhyiz, c45_hxhyiz, c46_hxhyiz, &
            !$omp c55_hxhyiz, c56_hxhyiz, &
            !$omp c66_hxhyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    tpcz = 1.0/zeta_hxhy(i + 1, j + 1)
                    tpaz = slopex_hxhy(i + 1, j + 1)*seta_i(k)*tpcz
                    tpbz = slopey_hxhy(i + 1, j + 1)*seta_i(k)*tpcz

                    c11_hxhyiz = 0.25*sum(c11(i:i + 1, j:j + 1, k))
                    c12_hxhyiz = 0.25*sum(c12(i:i + 1, j:j + 1, k))
                    c13_hxhyiz = 0.25*sum(c13(i:i + 1, j:j + 1, k))
                    c14_hxhyiz = 0.25*sum(c14(i:i + 1, j:j + 1, k))
                    c15_hxhyiz = 0.25*sum(c15(i:i + 1, j:j + 1, k))
                    c16_hxhyiz = 0.25*sum(c16(i:i + 1, j:j + 1, k))
                    c22_hxhyiz = 0.25*sum(c22(i:i + 1, j:j + 1, k))
                    c23_hxhyiz = 0.25*sum(c23(i:i + 1, j:j + 1, k))
                    c24_hxhyiz = 0.25*sum(c24(i:i + 1, j:j + 1, k))
                    c25_hxhyiz = 0.25*sum(c25(i:i + 1, j:j + 1, k))
                    c26_hxhyiz = 0.25*sum(c26(i:i + 1, j:j + 1, k))
                    c33_hxhyiz = 0.25*sum(c33(i:i + 1, j:j + 1, k))
                    c34_hxhyiz = 0.25*sum(c34(i:i + 1, j:j + 1, k))
                    c35_hxhyiz = 0.25*sum(c35(i:i + 1, j:j + 1, k))
                    c36_hxhyiz = 0.25*sum(c36(i:i + 1, j:j + 1, k))
                    c44_hxhyiz = 0.25*sum(c44(i:i + 1, j:j + 1, k))
                    c45_hxhyiz = 0.25*sum(c45(i:i + 1, j:j + 1, k))
                    c46_hxhyiz = 0.25*sum(c46(i:i + 1, j:j + 1, k))
                    c55_hxhyiz = 0.25*sum(c55(i:i + 1, j:j + 1, k))
                    c56_hxhyiz = 0.25*sum(c56(i:i + 1, j:j + 1, k))
                    c66_hxhyiz = 0.25*sum(c66(i:i + 1, j:j + 1, k))

                    pdxvx = pdxw_stencil(vx_ixhyiz, i, j + 1, k)/dx
                    pdyvx = pdyw_stencil(vx_hxiyiz, i + 1, j, k)/dy
                    pdxvy = pdxw_stencil(vy_ixhyiz, i, j + 1, k)/dx
                    pdyvy = pdyw_stencil(vy_hxiyiz, i + 1, j, k)/dy
                    pdxvz = pdxw_stencil(vz_ixhyiz, i, j + 1, k)/dx
                    pdyvz = pdyw_stencil(vz_hxiyiz, i + 1, j, k)/dy
                    if (k == 1) then
                        pdzvx = 0.0
                        pdzvy = 0.0
                        pdzvz = 0.0
                    else if (k <= fs_m) then
                        pdzvx = sum(fs_dhi(:, k)*vx_hxhyhz(i + 1, j + 1, 2:fs_w + 1))/dz
                        pdzvy = sum(fs_dhi(:, k)*vy_hxhyhz(i + 1, j + 1, 2:fs_w + 1))/dz
                        pdzvz = sum(fs_dhi(:, k)*vz_hxhyhz(i + 1, j + 1, 2:fs_w + 1))/dz
                    else
                        pdzvx = pdzw_stencil(vx_hxhyhz, i + 1, j + 1, k)/dz
                        pdzvy = pdzw_stencil(vy_hxhyhz, i + 1, j + 1, k)/dz
                        pdzvz = pdzw_stencil(vz_hxhyhz, i + 1, j + 1, k)/dz
                    end if

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 .or. j + 1 <= 1 .or. j + 1 >= ny + 1 .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j + 1, k)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i + 1, k)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j + 1)
                        end if

                        dax = hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                        a = dax/kappaxh(i + 1, j + 1, k)
                        b = dax/kappaxh(i + 1, j + 1, k) + alphaxh(i + 1, j + 1, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvx_hxhyiz, pdxvx, ax, bx, kx, i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvy_hxhyiz, pdxvy, ax, bx, kx, i + 1, j + 1, k)
                        damp_wavefield(memory_pdxvz_hxhyiz, pdxvz, ax, bx, kx, i + 1, j + 1, k)

                        day = hday(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioz*idaz(i + 1, j + 1, k)
                        a = day/kappayh(i + 1, j + 1, k)
                        b = day/kappayh(i + 1, j + 1, k) + alphayh(i + 1, j + 1, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvx_hxhyiz, pdyvx, ay, by, ky, i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvy_hxhyiz, pdyvy, ay, by, ky, i + 1, j + 1, k)
                        damp_wavefield(memory_pdyvz_hxhyiz, pdyvz, ay, by, ky, i + 1, j + 1, k)

                        daz = idaz(i + 1, j + 1, k) + ratiox*hdax(i + 1, j + 1, k) + ratioy*hday(i + 1, j + 1, k)
                        a = daz/kappazi(i + 1, j + 1, k)
                        b = daz/kappazi(i + 1, j + 1, k) + alphazi(i + 1, j + 1, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvx_hxhyiz, pdzvx, az, bz, kz, i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvy_hxhyiz, pdzvy, az, bz, kz, i + 1, j + 1, k)
                        damp_wavefield(memory_pdzvz_hxhyiz, pdzvz, az, bz, kz, i + 1, j + 1, k)

                    end if

                    if (k == 1 .and. c55_hxhyiz <= fs_fluid*c33_hxhyiz) then
                        ! A fluid has no stress on the surface
                        pdxvx = 0.0
                        pdxvy = 0.0
                        pdxvz = 0.0
                        pdyvx = 0.0
                        pdyvy = 0.0
                        pdyvz = 0.0
                    else if (k == 1) then
                        ! tx = ty = tz = 0 determines the vertical derivatives of the velocities
                        pdzvx = coefhhx(i + 1, j + 1)%array(1, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(1, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(1, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(1, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(1, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(1, 3)*pdyvz
                        pdzvy = coefhhx(i + 1, j + 1)%array(2, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(2, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(2, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(2, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(2, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(2, 3)*pdyvz
                        pdzvz = coefhhx(i + 1, j + 1)%array(3, 1)*pdxvx &
                            + coefhhx(i + 1, j + 1)%array(3, 2)*pdxvy &
                            + coefhhx(i + 1, j + 1)%array(3, 3)*pdxvz &
                            + coefhhy(i + 1, j + 1)%array(3, 1)*pdyvx &
                            + coefhhy(i + 1, j + 1)%array(3, 2)*pdyvy &
                            + coefhhy(i + 1, j + 1)%array(3, 3)*pdyvz
                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_hxhyiz(i + 1, j + 1, k) = stressxx_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c11_hxhyiz*pd1 &
                        + c12_hxhyiz*pd2 &
                        + c13_hxhyiz*pd3 &
                        + c14_hxhyiz*pd4 &
                        + c15_hxhyiz*pd5 &
                        + c16_hxhyiz*pd6)

                    stressyy_hxhyiz(i + 1, j + 1, k) = stressyy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c12_hxhyiz*pd1 &
                        + c22_hxhyiz*pd2 &
                        + c23_hxhyiz*pd3 &
                        + c24_hxhyiz*pd4 &
                        + c25_hxhyiz*pd5 &
                        + c26_hxhyiz*pd6)

                    stresszz_hxhyiz(i + 1, j + 1, k) = stresszz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c13_hxhyiz*pd1 &
                        + c23_hxhyiz*pd2 &
                        + c33_hxhyiz*pd3 &
                        + c34_hxhyiz*pd4 &
                        + c35_hxhyiz*pd5 &
                        + c36_hxhyiz*pd6)

                    stressyz_hxhyiz(i + 1, j + 1, k) = stressyz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c14_hxhyiz*pd1 &
                        + c24_hxhyiz*pd2 &
                        + c34_hxhyiz*pd3 &
                        + c44_hxhyiz*pd4 &
                        + c45_hxhyiz*pd5 &
                        + c46_hxhyiz*pd6)

                    stressxz_hxhyiz(i + 1, j + 1, k) = stressxz_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c15_hxhyiz*pd1 &
                        + c25_hxhyiz*pd2 &
                        + c35_hxhyiz*pd3 &
                        + c45_hxhyiz*pd4 &
                        + c55_hxhyiz*pd5 &
                        + c56_hxhyiz*pd6)

                    stressxy_hxhyiz(i + 1, j + 1, k) = stressxy_hxhyiz(i + 1, j + 1, k) + dt*( &
                        c16_hxhyiz*pd1 &
                        + c26_hxhyiz*pd2 &
                        + c36_hxhyiz*pd3 &
                        + c46_hxhyiz*pd4 &
                        + c56_hxhyiz*pd5 &
                        + c66_hxhyiz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress -- set c (i+-1/2, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, &
            !$omp c11_hxiyhz, c12_hxiyhz, c13_hxiyhz, c14_hxiyhz, c15_hxiyhz, c16_hxiyhz, &
            !$omp c22_hxiyhz, c23_hxiyhz, c24_hxiyhz, c25_hxiyhz, c26_hxiyhz, &
            !$omp c33_hxiyhz, c34_hxiyhz, c35_hxiyhz, c36_hxiyhz, &
            !$omp c44_hxiyhz, c45_hxiyhz, c46_hxiyhz, &
            !$omp c55_hxiyhz, c56_hxiyhz, &
            !$omp c66_hxiyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz, l, w) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    tpcz = 1.0/zeta_hxiy(i + 1, j)
                    tpaz = slopex_hxiy(i + 1, j)*seta_h(k + 1)*tpcz
                    tpbz = slopey_hxiy(i + 1, j)*seta_h(k + 1)*tpcz

                    if (yn_layered_average) then
                        c11_hxiyhz = cij_hxiyhz(1, i + 1, j, k + 1)
                        c12_hxiyhz = cij_hxiyhz(2, i + 1, j, k + 1)
                        c13_hxiyhz = cij_hxiyhz(3, i + 1, j, k + 1)
                        c14_hxiyhz = cij_hxiyhz(4, i + 1, j, k + 1)
                        c15_hxiyhz = cij_hxiyhz(5, i + 1, j, k + 1)
                        c16_hxiyhz = cij_hxiyhz(6, i + 1, j, k + 1)
                        c22_hxiyhz = cij_hxiyhz(7, i + 1, j, k + 1)
                        c23_hxiyhz = cij_hxiyhz(8, i + 1, j, k + 1)
                        c24_hxiyhz = cij_hxiyhz(9, i + 1, j, k + 1)
                        c25_hxiyhz = cij_hxiyhz(10, i + 1, j, k + 1)
                        c26_hxiyhz = cij_hxiyhz(11, i + 1, j, k + 1)
                        c33_hxiyhz = cij_hxiyhz(12, i + 1, j, k + 1)
                        c34_hxiyhz = cij_hxiyhz(13, i + 1, j, k + 1)
                        c35_hxiyhz = cij_hxiyhz(14, i + 1, j, k + 1)
                        c36_hxiyhz = cij_hxiyhz(15, i + 1, j, k + 1)
                        c44_hxiyhz = cij_hxiyhz(16, i + 1, j, k + 1)
                        c45_hxiyhz = cij_hxiyhz(17, i + 1, j, k + 1)
                        c46_hxiyhz = cij_hxiyhz(18, i + 1, j, k + 1)
                        c55_hxiyhz = cij_hxiyhz(19, i + 1, j, k + 1)
                        c56_hxiyhz = cij_hxiyhz(20, i + 1, j, k + 1)
                        c66_hxiyhz = cij_hxiyhz(21, i + 1, j, k + 1)
                    else
                        l = jz_h(k)
                        w = wz_h(k)
                        c11_hxiyhz = average_hxiyhz(c11)
                        c12_hxiyhz = average_hxiyhz(c12)
                        c13_hxiyhz = average_hxiyhz(c13)
                        c14_hxiyhz = average_hxiyhz(c14)
                        c15_hxiyhz = average_hxiyhz(c15)
                        c16_hxiyhz = average_hxiyhz(c16)
                        c22_hxiyhz = average_hxiyhz(c22)
                        c23_hxiyhz = average_hxiyhz(c23)
                        c24_hxiyhz = average_hxiyhz(c24)
                        c25_hxiyhz = average_hxiyhz(c25)
                        c26_hxiyhz = average_hxiyhz(c26)
                        c33_hxiyhz = average_hxiyhz(c33)
                        c34_hxiyhz = average_hxiyhz(c34)
                        c35_hxiyhz = average_hxiyhz(c35)
                        c36_hxiyhz = average_hxiyhz(c36)
                        c44_hxiyhz = average_hxiyhz(c44)
                        c45_hxiyhz = average_hxiyhz(c45)
                        c46_hxiyhz = average_hxiyhz(c46)
                        c55_hxiyhz = average_hxiyhz(c55)
                        c56_hxiyhz = average_hxiyhz(c56)
                        c66_hxiyhz = average_hxiyhz(c66)
                    end if

                    ! Spatial derivatives of particle velocity components
                    pdxvx = pdxw_stencil(vx_ixiyhz, i, j, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_hxhyhz, i + 1, j, k + 1)/dy
                    pdxvy = pdxw_stencil(vy_ixiyhz, i, j, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_hxhyhz, i + 1, j, k + 1)/dy
                    pdxvz = pdxw_stencil(vz_ixiyhz, i, j, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_hxhyhz, i + 1, j, k + 1)/dy
                    if (k <= fs_m) then
                        pdzvx = sum(fs_dih(:, k)*vx_hxiyiz(i + 1, j, 1:fs_w))/dz
                        pdzvy = sum(fs_dih(:, k)*vy_hxiyiz(i + 1, j, 1:fs_w))/dz
                        pdzvz = sum(fs_dih(:, k)*vz_hxiyiz(i + 1, j, 1:fs_w))/dz
                    else
                        pdzvx = pdzw_stencil(vx_hxiyiz, i + 1, j, k)/dz
                        pdzvy = pdzw_stencil(vy_hxiyiz, i + 1, j, k)/dz
                        pdzvz = pdzw_stencil(vz_hxiyiz, i + 1, j, k)/dz
                    end if

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = dax/kappaxh(i + 1, j, k + 1)
                        b = dax/kappaxh(i + 1, j, k + 1) + alphaxh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvx_hxiyhz, pdxvx, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvy_hxiyhz, pdxvy, ax, bx, kx, i + 1, j, k + 1)
                        damp_wavefield(memory_pdxvz_hxiyhz, pdxvz, ax, bx, kx, i + 1, j, k + 1)

                        day = iday(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioz*hdaz(i + 1, j, k + 1)
                        a = day/kappayi(i + 1, j, k + 1)
                        b = day/kappayi(i + 1, j, k + 1) + alphayi(i + 1, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvx_hxiyhz, pdyvx, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvy_hxiyhz, pdyvy, ay, by, ky, i + 1, j, k + 1)
                        damp_wavefield(memory_pdyvz_hxiyhz, pdyvz, ay, by, ky, i + 1, j, k + 1)

                        daz = hdaz(i + 1, j, k + 1) + ratiox*hdax(i + 1, j, k + 1) + ratioy*iday(i + 1, j, k + 1)
                        a = daz/kappazh(i + 1, j, k + 1)
                        b = daz/kappazh(i + 1, j, k + 1) + alphazh(i + 1, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvx_hxiyhz, pdzvx, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvy_hxiyhz, pdzvy, az, bz, kz, i + 1, j, k + 1)
                        damp_wavefield(memory_pdzvz_hxiyhz, pdzvz, az, bz, kz, i + 1, j, k + 1)

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_hxiyhz(i + 1, j, k + 1) = stressxx_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c11_hxiyhz*pd1 &
                        + c12_hxiyhz*pd2 &
                        + c13_hxiyhz*pd3 &
                        + c14_hxiyhz*pd4 &
                        + c15_hxiyhz*pd5 &
                        + c16_hxiyhz*pd6)

                    stressyy_hxiyhz(i + 1, j, k + 1) = stressyy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c12_hxiyhz*pd1 &
                        + c22_hxiyhz*pd2 &
                        + c23_hxiyhz*pd3 &
                        + c24_hxiyhz*pd4 &
                        + c25_hxiyhz*pd5 &
                        + c26_hxiyhz*pd6)

                    stresszz_hxiyhz(i + 1, j, k + 1) = stresszz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c13_hxiyhz*pd1 &
                        + c23_hxiyhz*pd2 &
                        + c33_hxiyhz*pd3 &
                        + c34_hxiyhz*pd4 &
                        + c35_hxiyhz*pd5 &
                        + c36_hxiyhz*pd6)

                    stressyz_hxiyhz(i + 1, j, k + 1) = stressyz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c14_hxiyhz*pd1 &
                        + c24_hxiyhz*pd2 &
                        + c34_hxiyhz*pd3 &
                        + c44_hxiyhz*pd4 &
                        + c45_hxiyhz*pd5 &
                        + c46_hxiyhz*pd6)

                    stressxz_hxiyhz(i + 1, j, k + 1) = stressxz_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c15_hxiyhz*pd1 &
                        + c25_hxiyhz*pd2 &
                        + c35_hxiyhz*pd3 &
                        + c45_hxiyhz*pd4 &
                        + c55_hxiyhz*pd5 &
                        + c56_hxiyhz*pd6)

                    stressxy_hxiyhz(i + 1, j, k + 1) = stressxy_hxiyhz(i + 1, j, k + 1) + dt*( &
                        c16_hxiyhz*pd1 &
                        + c26_hxiyhz*pd2 &
                        + c36_hxiyhz*pd3 &
                        + c46_hxiyhz*pd4 &
                        + c56_hxiyhz*pd5 &
                        + c66_hxiyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        ! Stress -- set d (i, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxvx, pdyvx, pdzvx, pdxvy, pdyvy, pdzvy, pdxvz, pdyvz, pdzvz, &
            !$omp pd1, pd2, pd3, pd4, pd5, pd6, tpaz, tpbz, tpcz, &
            !$omp c11_ixhyhz, c12_ixhyhz, c13_ixhyhz, c14_ixhyhz, c15_ixhyhz, c16_ixhyhz, &
            !$omp c22_ixhyhz, c23_ixhyhz, c24_ixhyhz, c25_ixhyhz, c26_ixhyhz, &
            !$omp c33_ixhyhz, c34_ixhyhz, c35_ixhyhz, c36_ixhyhz, &
            !$omp c44_ixhyhz, c45_ixhyhz, c46_ixhyhz, &
            !$omp c55_ixhyhz, c56_ixhyhz, &
            !$omp c66_ixhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz, l, w) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    tpcz = 1.0/zeta_ixhy(i, j + 1)
                    tpaz = slopex_ixhy(i, j + 1)*seta_h(k + 1)*tpcz
                    tpbz = slopey_ixhy(i, j + 1)*seta_h(k + 1)*tpcz

                    if (yn_layered_average) then
                        c11_ixhyhz = cij_ixhyhz(1, i, j + 1, k + 1)
                        c12_ixhyhz = cij_ixhyhz(2, i, j + 1, k + 1)
                        c13_ixhyhz = cij_ixhyhz(3, i, j + 1, k + 1)
                        c14_ixhyhz = cij_ixhyhz(4, i, j + 1, k + 1)
                        c15_ixhyhz = cij_ixhyhz(5, i, j + 1, k + 1)
                        c16_ixhyhz = cij_ixhyhz(6, i, j + 1, k + 1)
                        c22_ixhyhz = cij_ixhyhz(7, i, j + 1, k + 1)
                        c23_ixhyhz = cij_ixhyhz(8, i, j + 1, k + 1)
                        c24_ixhyhz = cij_ixhyhz(9, i, j + 1, k + 1)
                        c25_ixhyhz = cij_ixhyhz(10, i, j + 1, k + 1)
                        c26_ixhyhz = cij_ixhyhz(11, i, j + 1, k + 1)
                        c33_ixhyhz = cij_ixhyhz(12, i, j + 1, k + 1)
                        c34_ixhyhz = cij_ixhyhz(13, i, j + 1, k + 1)
                        c35_ixhyhz = cij_ixhyhz(14, i, j + 1, k + 1)
                        c36_ixhyhz = cij_ixhyhz(15, i, j + 1, k + 1)
                        c44_ixhyhz = cij_ixhyhz(16, i, j + 1, k + 1)
                        c45_ixhyhz = cij_ixhyhz(17, i, j + 1, k + 1)
                        c46_ixhyhz = cij_ixhyhz(18, i, j + 1, k + 1)
                        c55_ixhyhz = cij_ixhyhz(19, i, j + 1, k + 1)
                        c56_ixhyhz = cij_ixhyhz(20, i, j + 1, k + 1)
                        c66_ixhyhz = cij_ixhyhz(21, i, j + 1, k + 1)
                    else
                        l = jz_h(k)
                        w = wz_h(k)
                        c11_ixhyhz = average_ixhyhz(c11)
                        c12_ixhyhz = average_ixhyhz(c12)
                        c13_ixhyhz = average_ixhyhz(c13)
                        c14_ixhyhz = average_ixhyhz(c14)
                        c15_ixhyhz = average_ixhyhz(c15)
                        c16_ixhyhz = average_ixhyhz(c16)
                        c22_ixhyhz = average_ixhyhz(c22)
                        c23_ixhyhz = average_ixhyhz(c23)
                        c24_ixhyhz = average_ixhyhz(c24)
                        c25_ixhyhz = average_ixhyhz(c25)
                        c26_ixhyhz = average_ixhyhz(c26)
                        c33_ixhyhz = average_ixhyhz(c33)
                        c34_ixhyhz = average_ixhyhz(c34)
                        c35_ixhyhz = average_ixhyhz(c35)
                        c36_ixhyhz = average_ixhyhz(c36)
                        c44_ixhyhz = average_ixhyhz(c44)
                        c45_ixhyhz = average_ixhyhz(c45)
                        c46_ixhyhz = average_ixhyhz(c46)
                        c55_ixhyhz = average_ixhyhz(c55)
                        c56_ixhyhz = average_ixhyhz(c56)
                        c66_ixhyhz = average_ixhyhz(c66)
                    end if

                    pdxvx = pdxw_stencil(vx_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvx = pdyw_stencil(vx_ixiyhz, i, j, k + 1)/dy
                    pdxvy = pdxw_stencil(vy_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvy = pdyw_stencil(vy_ixiyhz, i, j, k + 1)/dy
                    pdxvz = pdxw_stencil(vz_hxhyhz, i, j + 1, k + 1)/dx
                    pdyvz = pdyw_stencil(vz_ixiyhz, i, j, k + 1)/dy
                    if (k <= fs_m) then
                        pdzvx = sum(fs_dih(:, k)*vx_ixhyiz(i, j + 1, 1:fs_w))/dz
                        pdzvy = sum(fs_dih(:, k)*vy_ixhyiz(i, j + 1, 1:fs_w))/dz
                        pdzvz = sum(fs_dih(:, k)*vz_ixhyiz(i, j + 1, 1:fs_w))/dz
                    else
                        pdzvx = pdzw_stencil(vx_ixhyiz, i, j + 1, k)/dz
                        pdzvy = pdzw_stencil(vy_ixhyiz, i, j + 1, k)/dz
                        pdzvz = pdzw_stencil(vz_ixhyiz, i, j + 1, k)/dz
                    end if

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = dax/kappaxi(i, j + 1, k + 1)
                        b = dax/kappaxi(i, j + 1, k + 1) + alphaxi(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvx_ixhyhz, pdxvx, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvy_ixhyhz, pdxvy, ax, bx, kx, i, j + 1, k + 1)
                        damp_wavefield(memory_pdxvz_ixhyhz, pdxvz, ax, bx, kx, i, j + 1, k + 1)

                        day = hday(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioz*hdaz(i, j + 1, k + 1)
                        a = day/kappayh(i, j + 1, k + 1)
                        b = day/kappayh(i, j + 1, k + 1) + alphayh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvx_ixhyhz, pdyvx, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvy_ixhyhz, pdyvy, ay, by, ky, i, j + 1, k + 1)
                        damp_wavefield(memory_pdyvz_ixhyhz, pdyvz, ay, by, ky, i, j + 1, k + 1)

                        daz = hdaz(i, j + 1, k + 1) + ratiox*idax(i, j + 1, k + 1) + ratioy*hday(i, j + 1, k + 1)
                        a = daz/kappazh(i, j + 1, k + 1)
                        b = daz/kappazh(i, j + 1, k + 1) + alphazh(i, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvx_ixhyhz, pdzvx, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvy_ixhyhz, pdzvy, az, bz, kz, i, j + 1, k + 1)
                        damp_wavefield(memory_pdzvz_ixhyhz, pdzvz, az, bz, kz, i, j + 1, k + 1)

                    end if

                    pd1 = pdxvx + tpaz*pdzvx
                    pd2 = pdyvy + tpbz*pdzvy
                    pd3 = tpcz*pdzvz
                    pd4 = tpcz*pdzvy + pdyvz + tpbz*pdzvz
                    pd5 = tpcz*pdzvx + pdxvz + tpaz*pdzvz
                    pd6 = pdyvx + tpbz*pdzvx + pdxvy + tpaz*pdzvy

                    stressxx_ixhyhz(i, j + 1, k + 1) = stressxx_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c11_ixhyhz*pd1 &
                        + c12_ixhyhz*pd2 &
                        + c13_ixhyhz*pd3 &
                        + c14_ixhyhz*pd4 &
                        + c15_ixhyhz*pd5 &
                        + c16_ixhyhz*pd6)

                    stressyy_ixhyhz(i, j + 1, k + 1) = stressyy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c12_ixhyhz*pd1 &
                        + c22_ixhyhz*pd2 &
                        + c23_ixhyhz*pd3 &
                        + c24_ixhyhz*pd4 &
                        + c25_ixhyhz*pd5 &
                        + c26_ixhyhz*pd6)

                    stresszz_ixhyhz(i, j + 1, k + 1) = stresszz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c13_ixhyhz*pd1 &
                        + c23_ixhyhz*pd2 &
                        + c33_ixhyhz*pd3 &
                        + c34_ixhyhz*pd4 &
                        + c35_ixhyhz*pd5 &
                        + c36_ixhyhz*pd6)

                    stressyz_ixhyhz(i, j + 1, k + 1) = stressyz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c14_ixhyhz*pd1 &
                        + c24_ixhyhz*pd2 &
                        + c34_ixhyhz*pd3 &
                        + c44_ixhyhz*pd4 &
                        + c45_ixhyhz*pd5 &
                        + c46_ixhyhz*pd6)

                    stressxz_ixhyhz(i, j + 1, k + 1) = stressxz_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c15_ixhyhz*pd1 &
                        + c25_ixhyhz*pd2 &
                        + c35_ixhyhz*pd3 &
                        + c45_ixhyhz*pd4 &
                        + c55_ixhyhz*pd5 &
                        + c56_ixhyhz*pd6)

                    stressxy_ixhyhz(i, j + 1, k + 1) = stressxy_ixhyhz(i, j + 1, k + 1) + dt*( &
                        c16_ixhyhz*pd1 &
                        + c26_ixhyhz*pd2 &
                        + c36_ixhyhz*pd3 &
                        + c46_ixhyhz*pd4 &
                        + c56_ixhyhz*pd5 &
                        + c66_ixhyhz*pd6)

                end do
            end do
        end do
        !$omp end parallel do

        call commute_array_group(stressxx_ixiyiz, fdhalf)
        call commute_array_group(stressyy_ixiyiz, fdhalf)
        call commute_array_group(stresszz_ixiyiz, fdhalf)
        call commute_array_group(stressxy_ixiyiz, fdhalf)
        call commute_array_group(stressxz_ixiyiz, fdhalf)
        call commute_array_group(stressyz_ixiyiz, fdhalf)
        call commute_array_group(stressxx_hxhyiz, fdhalf)
        call commute_array_group(stressyy_hxhyiz, fdhalf)
        call commute_array_group(stresszz_hxhyiz, fdhalf)
        call commute_array_group(stressxy_hxhyiz, fdhalf)
        call commute_array_group(stressxz_hxhyiz, fdhalf)
        call commute_array_group(stressyz_hxhyiz, fdhalf)
        call commute_array_group(stressxx_hxiyhz, fdhalf)
        call commute_array_group(stressyy_hxiyhz, fdhalf)
        call commute_array_group(stresszz_hxiyhz, fdhalf)
        call commute_array_group(stressxy_hxiyhz, fdhalf)
        call commute_array_group(stressxz_hxiyhz, fdhalf)
        call commute_array_group(stressyz_hxiyhz, fdhalf)
        call commute_array_group(stressxx_ixhyhz, fdhalf)
        call commute_array_group(stressyy_ixhyhz, fdhalf)
        call commute_array_group(stresszz_ixhyhz, fdhalf)
        call commute_array_group(stressxy_ixhyhz, fdhalf)
        call commute_array_group(stressxz_ixhyhz, fdhalf)
        call commute_array_group(stressyz_ixhyhz, fdhalf)

        ! Tractions on the surfaces eta = const, also in the halo rows above and below the block
        !$omp parallel do private(i, j, k, sx, sy) collapse(3) schedule(auto)
        do k = max(1, nz1 - fdhalf), min(nz2 + fdhalf, nz + pml)
            do j = ny1, ny2
                do i = nx1, nx2

                    sx = slopex_ixiy(i, j)*seta_i(k)
                    sy = slopey_ixiy(i, j)*seta_i(k)
                    tx_ixiyiz(i, j, k) = sx*stressxx_ixiyiz(i, j, k) + sy*stressxy_ixiyiz(i, j, k) + stressxz_ixiyiz(i, j, k)
                    ty_ixiyiz(i, j, k) = sx*stressxy_ixiyiz(i, j, k) + sy*stressyy_ixiyiz(i, j, k) + stressyz_ixiyiz(i, j, k)
                    tz_ixiyiz(i, j, k) = sx*stressxz_ixiyiz(i, j, k) + sy*stressyz_ixiyiz(i, j, k) + stresszz_ixiyiz(i, j, k)

                    sx = slopex_hxhy(i, j)*seta_i(k)
                    sy = slopey_hxhy(i, j)*seta_i(k)
                    tx_hxhyiz(i, j, k) = sx*stressxx_hxhyiz(i, j, k) + sy*stressxy_hxhyiz(i, j, k) + stressxz_hxhyiz(i, j, k)
                    ty_hxhyiz(i, j, k) = sx*stressxy_hxhyiz(i, j, k) + sy*stressyy_hxhyiz(i, j, k) + stressyz_hxhyiz(i, j, k)
                    tz_hxhyiz(i, j, k) = sx*stressxz_hxhyiz(i, j, k) + sy*stressyz_hxhyiz(i, j, k) + stresszz_hxhyiz(i, j, k)

                    sx = slopex_hxiy(i, j)*seta_h(k)
                    sy = slopey_hxiy(i, j)*seta_h(k)
                    tx_hxiyhz(i, j, k) = sx*stressxx_hxiyhz(i, j, k) + sy*stressxy_hxiyhz(i, j, k) + stressxz_hxiyhz(i, j, k)
                    ty_hxiyhz(i, j, k) = sx*stressxy_hxiyhz(i, j, k) + sy*stressyy_hxiyhz(i, j, k) + stressyz_hxiyhz(i, j, k)
                    tz_hxiyhz(i, j, k) = sx*stressxz_hxiyhz(i, j, k) + sy*stressyz_hxiyhz(i, j, k) + stresszz_hxiyhz(i, j, k)

                    sx = slopex_ixhy(i, j)*seta_h(k)
                    sy = slopey_ixhy(i, j)*seta_h(k)
                    tx_ixhyhz(i, j, k) = sx*stressxx_ixhyhz(i, j, k) + sy*stressxy_ixhyhz(i, j, k) + stressxz_ixhyhz(i, j, k)
                    ty_ixhyhz(i, j, k) = sx*stressxy_ixhyhz(i, j, k) + sy*stressyy_ixhyhz(i, j, k) + stressyz_ixhyhz(i, j, k)
                    tz_ixhyhz(i, j, k) = sx*stressxz_ixhyhz(i, j, k) + sy*stressyz_ixhyhz(i, j, k) + stresszz_ixhyhz(i, j, k)

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity -- set a (i+-1/2, j, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, rho_hxiyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1, ny2
                do i = nx1 - 1, nx2 - 1

                    rho_hxiyiz = 0.5*sum(rho(i:i + 1, j, k))*zeta_hxiy(i + 1, j)

                    pdxxx = pdxzw_stencil(zeta_ixiy, stressxx_ixiyiz, i, j, k)/dx
                    pdxxy = pdxzw_stencil(zeta_ixiy, stressxy_ixiyiz, i, j, k)/dx
                    pdxxz = pdxzw_stencil(zeta_ixiy, stressxz_ixiyiz, i, j, k)/dx
                    pdyxy = pdyzw_stencil(zeta_hxhy, stressxy_hxhyiz, i + 1, j, k)/dy
                    pdyyy = pdyzw_stencil(zeta_hxhy, stressyy_hxhyiz, i + 1, j, k)/dy
                    pdyyz = pdyzw_stencil(zeta_hxhy, stressyz_hxhyiz, i + 1, j, k)/dy

                    if (k <= fs_m) then
                        pdzxz = sum(fs_thi(:, k)*tx_hxiyhz(i + 1, j, 2:fs_w + 1))/dz
                        pdzyz = sum(fs_thi(:, k)*ty_hxiyhz(i + 1, j, 2:fs_w + 1))/dz
                        pdzzz = sum(fs_thi(:, k)*tz_hxiyhz(i + 1, j, 2:fs_w + 1))/dz
                    else
                        pdzxz = pdzw_stencil(tx_hxiyhz, i + 1, j, k)/dz
                        pdzyz = pdzw_stencil(ty_hxiyhz, i + 1, j, k)/dz
                        pdzzz = pdzw_stencil(tz_hxiyhz, i + 1, j, k)/dz
                    end if

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j, k)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j, k)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i + 1, k)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j)
                        end if

                        dax = hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = dax/kappaxh(i + 1, j, k)
                        b = dax/kappaxh(i + 1, j, k) + alphaxh(i + 1, j, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j, k)
                        damp_wavefield(memory_pdxxx_hxiyiz, pdxxx, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxy_hxiyiz, pdxxy, ax, bx, kx, i + 1, j, k)
                        damp_wavefield(memory_pdxxz_hxiyiz, pdxxz, ax, bx, kx, i + 1, j, k)

                        day = iday(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioz*idaz(i + 1, j, k)
                        a = day/kappayi(i + 1, j, k)
                        b = day/kappayi(i + 1, j, k) + alphayi(i + 1, j, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i + 1, j, k)
                        damp_wavefield(memory_pdyxy_hxiyiz, pdyxy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyy_hxiyiz, pdyyy, ay, by, ky, i + 1, j, k)
                        damp_wavefield(memory_pdyyz_hxiyiz, pdyyz, ay, by, ky, i + 1, j, k)

                        daz = idaz(i + 1, j, k) + ratiox*hdax(i + 1, j, k) + ratioy*iday(i + 1, j, k)
                        a = daz/kappazi(i + 1, j, k)
                        b = daz/kappazi(i + 1, j, k) + alphazi(i + 1, j, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i + 1, j, k)
                        damp_wavefield(memory_pdzxz_hxiyiz, pdzxz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzyz_hxiyiz, pdzyz, az, bz, kz, i + 1, j, k)
                        damp_wavefield(memory_pdzzz_hxiyiz, pdzzz, az, bz, kz, i + 1, j, k)

                    end if

                    pd1 = pdxxx + pdyxy + pdzxz
                    pd2 = pdxxy + pdyyy + pdzyz
                    pd3 = pdxxz + pdyyz + pdzzz

                    vx_hxiyiz(i + 1, j, k) = vx_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd1
                    vy_hxiyiz(i + 1, j, k) = vy_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd2
                    vz_hxiyiz(i + 1, j, k) = vz_hxiyiz(i + 1, j, k) + dt/rho_hxiyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity -- set b (i, j+-1/2, k)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, rho_ixhyiz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz) collapse(3) schedule(auto)
        do k = max(1, nz1), nz2
            do j = ny1 - 1, ny2 - 1
                do i = nx1, nx2

                    rho_ixhyiz = 0.5*sum(rho(i, j:j + 1, k))*zeta_ixhy(i, j + 1)

                    pdxxx = pdxzw_stencil(zeta_hxhy, stressxx_hxhyiz, i, j + 1, k)/dx
                    pdxxy = pdxzw_stencil(zeta_hxhy, stressxy_hxhyiz, i, j + 1, k)/dx
                    pdxxz = pdxzw_stencil(zeta_hxhy, stressxz_hxhyiz, i, j + 1, k)/dx
                    pdyxy = pdyzw_stencil(zeta_ixiy, stressxy_ixiyiz, i, j, k)/dy
                    pdyyy = pdyzw_stencil(zeta_ixiy, stressyy_ixiyiz, i, j, k)/dy
                    pdyyz = pdyzw_stencil(zeta_ixiy, stressyz_ixiyiz, i, j, k)/dy

                    if (k <= fs_m) then
                        pdzxz = sum(fs_thi(:, k)*tx_ixhyhz(i, j + 1, 2:fs_w + 1))/dz
                        pdzyz = sum(fs_thi(:, k)*ty_ixhyhz(i, j + 1, 2:fs_w + 1))/dz
                        pdzzz = sum(fs_thi(:, k)*tz_ixhyhz(i, j + 1, 2:fs_w + 1))/dz
                    else
                        pdzxz = pdzw_stencil(tx_ixhyhz, i, j + 1, k)/dz
                        pdzyz = pdzw_stencil(ty_ixhyhz, i, j + 1, k)/dz
                        pdzzz = pdzw_stencil(tz_ixhyhz, i, j + 1, k)/dz
                    end if

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j + 1, k)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i, k)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i, k)
                        end if
                        if (k >= nz + 1) then
                            ratioz = dampratio_bottom(i, j + 1)
                        end if

                        dax = idax(i, j + 1, k) + ratioy*hday(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = dax/kappaxi(i, j + 1, k)
                        b = dax/kappaxi(i, j + 1, k) + alphaxi(i, j + 1, k)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j + 1, k)
                        damp_wavefield(memory_pdxxx_ixhyiz, pdxxx, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxy_ixhyiz, pdxxy, ax, bx, kx, i, j + 1, k)
                        damp_wavefield(memory_pdxxz_ixhyiz, pdxxz, ax, bx, kx, i, j + 1, k)

                        day = hday(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioz*idaz(i, j + 1, k)
                        a = day/kappayh(i, j + 1, k)
                        b = day/kappayh(i, j + 1, k) + alphayh(i, j + 1, k)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i, j + 1, k)
                        damp_wavefield(memory_pdyxy_ixhyiz, pdyxy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyy_ixhyiz, pdyyy, ay, by, ky, i, j + 1, k)
                        damp_wavefield(memory_pdyyz_ixhyiz, pdyyz, ay, by, ky, i, j + 1, k)

                        daz = idaz(i, j + 1, k) + ratiox*idax(i, j + 1, k) + ratioy*hday(i, j + 1, k)
                        a = daz/kappazi(i, j + 1, k)
                        b = daz/kappazi(i, j + 1, k) + alphazi(i, j + 1, k)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazi(i, j + 1, k)
                        damp_wavefield(memory_pdzxz_ixhyiz, pdzxz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzyz_ixhyiz, pdzyz, az, bz, kz, i, j + 1, k)
                        damp_wavefield(memory_pdzzz_ixhyiz, pdzzz, az, bz, kz, i, j + 1, k)

                    end if

                    pd1 = pdxxx + pdyxy + pdzxz
                    pd2 = pdxxy + pdyyy + pdzyz
                    pd3 = pdxxz + pdyyz + pdzzz

                    vx_ixhyiz(i, j + 1, k) = vx_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd1
                    vy_ixhyiz(i, j + 1, k) = vy_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd2
                    vz_ixhyiz(i, j + 1, k) = vz_ixhyiz(i, j + 1, k) + dt/rho_ixhyiz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity -- set c (i, j, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, rho_ixiyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz, l, w) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1, ny2
                do i = nx1, nx2

                    l = jz_h(k)
                    w = wz_h(k)
                    rho_ixiyhz = ((1.0 - w)*rho(i, j, l) + w*rho(i, j, l + 1))*zeta_ixiy(i, j)

                    pdxxx = pdxzw_stencil(zeta_hxiy, stressxx_hxiyhz, i, j, k + 1)/dx
                    pdxxy = pdxzw_stencil(zeta_hxiy, stressxy_hxiyhz, i, j, k + 1)/dx
                    pdxxz = pdxzw_stencil(zeta_hxiy, stressxz_hxiyhz, i, j, k + 1)/dx
                    pdyxy = pdyzw_stencil(zeta_ixhy, stressxy_ixhyhz, i, j, k + 1)/dy
                    pdyyy = pdyzw_stencil(zeta_ixhy, stressyy_ixhyhz, i, j, k + 1)/dy
                    pdyyz = pdyzw_stencil(zeta_ixhy, stressyz_ixhyhz, i, j, k + 1)/dy

                    if (k <= fs_m) then
                        pdzxz = sum(fs_tih(:, k)*tx_ixiyiz(i, j, 1:fs_w))/dz
                        pdzyz = sum(fs_tih(:, k)*ty_ixiyiz(i, j, 1:fs_w))/dz
                        pdzzz = sum(fs_tih(:, k)*tz_ixiyiz(i, j, 1:fs_w))/dz
                    else
                        pdzxz = pdzw_stencil(tx_ixiyiz, i, j, k)/dz
                        pdzyz = pdzw_stencil(ty_ixiyiz, i, j, k)/dz
                        pdzzz = pdzw_stencil(tz_ixiyiz, i, j, k)/dz
                    end if

                    ! MPML
                    if (i <= 0 .or. i >= nx + 1 &
                            .or. j <= 0 .or. j >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i <= 0) then
                            ratiox = dampratio_left(j, k + 1)
                        else if (i >= nx + 1) then
                            ratiox = dampratio_right(j, k + 1)
                        end if
                        if (j <= 0) then
                            ratioy = dampratio_front(i, k + 1)
                        else if (j >= ny + 1) then
                            ratioy = dampratio_back(i, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i, j)
                        end if

                        dax = idax(i, j, k + 1) + ratioy*iday(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = dax/kappaxi(i, j, k + 1)
                        b = dax/kappaxi(i, j, k + 1) + alphaxi(i, j, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxi(i, j, k + 1)
                        damp_wavefield(memory_pdxxx_ixiyhz, pdxxx, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxy_ixiyhz, pdxxy, ax, bx, kx, i, j, k + 1)
                        damp_wavefield(memory_pdxxz_ixiyhz, pdxxz, ax, bx, kx, i, j, k + 1)

                        day = iday(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioz*hdaz(i, j, k + 1)
                        a = day/kappayi(i, j, k + 1)
                        b = day/kappayi(i, j, k + 1) + alphayi(i, j, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayi(i, j, k + 1)
                        damp_wavefield(memory_pdyxy_ixiyhz, pdyxy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyy_ixiyhz, pdyyy, ay, by, ky, i, j, k + 1)
                        damp_wavefield(memory_pdyyz_ixiyhz, pdyyz, ay, by, ky, i, j, k + 1)

                        daz = hdaz(i, j, k + 1) + ratiox*idax(i, j, k + 1) + ratioy*iday(i, j, k + 1)
                        a = daz/kappazh(i, j, k + 1)
                        b = daz/kappazh(i, j, k + 1) + alphazh(i, j, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i, j, k + 1)
                        damp_wavefield(memory_pdzxz_ixiyhz, pdzxz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzyz_ixiyhz, pdzyz, az, bz, kz, i, j, k + 1)
                        damp_wavefield(memory_pdzzz_ixiyhz, pdzzz, az, bz, kz, i, j, k + 1)

                    end if

                    pd1 = pdxxx + pdyxy + pdzxz
                    pd2 = pdxxy + pdyyy + pdzyz
                    pd3 = pdxxz + pdyyz + pdzzz

                    vx_ixiyhz(i, j, k + 1) = vx_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd1
                    vy_ixiyhz(i, j, k + 1) = vy_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd2
                    vz_ixiyhz(i, j, k + 1) = vz_ixiyhz(i, j, k + 1) + dt/rho_ixiyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

        ! Particle velocity -- set d (i+-1/2, j+-1/2, k+-1/2)
        !$omp parallel do private(i, j, k, &
            !$omp pdxxx, pdyxy, pdzxz, &
            !$omp pdxxy, pdyyy, pdzyz, &
            !$omp pdxxz, pdyyz, pdzzz, &
            !$omp pd1, pd2, pd3, rho_hxhyhz, &
            !$omp ratiox, ratioy, ratioz, dax, day, daz, &
            !$omp a, b, ax, ay, az, bx, by, bz, kx, ky, kz, l, w) collapse(3) schedule(auto)
        do k = max(1, nz1 - 1), nz2 - 1
            do j = ny1 - 1, ny2 - 1
                do i = nx1 - 1, nx2 - 1

                    l = jz_h(k)
                    w = wz_h(k)
                    rho_hxhyhz = 0.25*((1.0 - w)*sum(rho(i:i + 1, j:j + 1, l)) + w*sum(rho(i:i + 1, j:j + 1, l + 1)))*zeta_hxhy(i + 1, j + 1)

                    pdxxx = pdxzw_stencil(zeta_ixhy, stressxx_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxy = pdxzw_stencil(zeta_ixhy, stressxy_ixhyhz, i, j + 1, k + 1)/dx
                    pdxxz = pdxzw_stencil(zeta_ixhy, stressxz_ixhyhz, i, j + 1, k + 1)/dx
                    pdyxy = pdyzw_stencil(zeta_hxiy, stressxy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyy = pdyzw_stencil(zeta_hxiy, stressyy_hxiyhz, i + 1, j, k + 1)/dy
                    pdyyz = pdyzw_stencil(zeta_hxiy, stressyz_hxiyhz, i + 1, j, k + 1)/dy

                    if (k <= fs_m) then
                        pdzxz = sum(fs_tih(:, k)*tx_hxhyiz(i + 1, j + 1, 1:fs_w))/dz
                        pdzyz = sum(fs_tih(:, k)*ty_hxhyiz(i + 1, j + 1, 1:fs_w))/dz
                        pdzzz = sum(fs_tih(:, k)*tz_hxhyiz(i + 1, j + 1, 1:fs_w))/dz
                    else
                        pdzxz = pdzw_stencil(tx_hxhyiz, i + 1, j + 1, k)/dz
                        pdzyz = pdzw_stencil(ty_hxhyiz, i + 1, j + 1, k)/dz
                        pdzzz = pdzw_stencil(tz_hxhyiz, i + 1, j + 1, k)/dz
                    end if

                    ! MPML
                    if (i + 1 <= 1 .or. i + 1 >= nx + 1 &
                            .or. j + 1 <= 1 .or. j + 1 >= ny + 1 &
                            .or. k + 1 >= nz + 1) then

                        ratiox = 0.0
                        ratioy = 0.0
                        ratioz = 0.0

                        if (i + 1 <= 1) then
                            ratiox = dampratio_left(j + 1, k + 1)
                        else if (i + 1 >= nx + 1) then
                            ratiox = dampratio_right(j + 1, k + 1)
                        end if
                        if (j + 1 <= 1) then
                            ratioy = dampratio_front(i + 1, k + 1)
                        else if (j + 1 >= ny + 1) then
                            ratioy = dampratio_back(i + 1, k + 1)
                        end if
                        if (k + 1 >= nz + 1) then
                            ratioz = dampratio_bottom(i + 1, j + 1)
                        end if

                        dax = hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = dax/kappaxh(i + 1, j + 1, k + 1)
                        b = dax/kappaxh(i + 1, j + 1, k + 1) + alphaxh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ax, bx)
                        kx = kappaxh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxx_hxhyhz, pdxxx, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxy_hxhyhz, pdxxy, ax, bx, kx, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdxxz_hxhyhz, pdxxz, ax, bx, kx, i + 1, j + 1, k + 1)

                        day = hday(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioz*hdaz(i + 1, j + 1, k + 1)
                        a = day/kappayh(i + 1, j + 1, k + 1)
                        b = day/kappayh(i + 1, j + 1, k + 1) + alphayh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, ay, by)
                        ky = kappayh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyxy_hxhyhz, pdyxy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyy_hxhyhz, pdyyy, ay, by, ky, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdyyz_hxhyhz, pdyyz, ay, by, ky, i + 1, j + 1, k + 1)

                        daz = hdaz(i + 1, j + 1, k + 1) + ratiox*hdax(i + 1, j + 1, k + 1) + ratioy*hday(i + 1, j + 1, k + 1)
                        a = daz/kappazh(i + 1, j + 1, k + 1)
                        b = daz/kappazh(i + 1, j + 1, k + 1) + alphazh(i + 1, j + 1, k + 1)
                        damp_coef(dt, a, b, az, bz)
                        kz = kappazh(i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzxz_hxhyhz, pdzxz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzyz_hxhyhz, pdzyz, az, bz, kz, i + 1, j + 1, k + 1)
                        damp_wavefield(memory_pdzzz_hxhyhz, pdzzz, az, bz, kz, i + 1, j + 1, k + 1)

                    end if

                    pd1 = pdxxx + pdyxy + pdzxz
                    pd2 = pdxxy + pdyyy + pdzyz
                    pd3 = pdxxz + pdyyz + pdzzz

                    vx_hxhyhz(i + 1, j + 1, k + 1) = vx_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd1
                    vy_hxhyhz(i + 1, j + 1, k + 1) = vy_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd2
                    vz_hxhyhz(i + 1, j + 1, k + 1) = vz_hxhyhz(i + 1, j + 1, k + 1) + dt/rho_hxhyhz*pd3

                end do
            end do
        end do
        !$omp end parallel do

    end subroutine update_wavefield_free_surface_energy_preserving

    !
    !> The part of a moment tensor m = (mxx, myy, mzz, myz, mxz, mxy) that the free surface admits at
    !> the surface point (i, j). On the surface row, the stress update obtains the vertical
    !> derivatives w of the particle velocities from the traction-free condition sigma . n = 0 with
    !> n = (hx, hy, 1) (the 3x3 system coefiiz = tpcz*N^T C N of compute_topography_coefs). A moment
    !> on the surface changes these derivatives such that its traction N^T m is cancelled, and the
    !> stress this produces is removed from the moment,
    !>     P(m) = m - C N (N^T C N)^(-1) N^T m,
    !> where C is the 6x6 stiffness matrix and N maps w to the strain N w. On a flat surface in an
    !> orthorhombic medium this is (mxx - c13/c33*mzz, myy - c23/c33*mzz, 0, 0, 0, mxy).
    !
    function surface_moment(i, j, m) result(p)

        integer, intent(in) :: i, j
        real, dimension(6), intent(in) :: m
        real, dimension(6) :: p

        real, dimension(6, 6) :: c
        real, dimension(6, 3) :: n
        real :: hx, hy

        c(1, :) = [c11(i, j, 1), c12(i, j, 1), c13(i, j, 1), c14(i, j, 1), c15(i, j, 1), c16(i, j, 1)]
        c(2, :) = [c12(i, j, 1), c22(i, j, 1), c23(i, j, 1), c24(i, j, 1), c25(i, j, 1), c26(i, j, 1)]
        c(3, :) = [c13(i, j, 1), c23(i, j, 1), c33(i, j, 1), c34(i, j, 1), c35(i, j, 1), c36(i, j, 1)]
        c(4, :) = [c14(i, j, 1), c24(i, j, 1), c34(i, j, 1), c44(i, j, 1), c45(i, j, 1), c46(i, j, 1)]
        c(5, :) = [c15(i, j, 1), c25(i, j, 1), c35(i, j, 1), c45(i, j, 1), c55(i, j, 1), c56(i, j, 1)]
        c(6, :) = [c16(i, j, 1), c26(i, j, 1), c36(i, j, 1), c46(i, j, 1), c56(i, j, 1), c66(i, j, 1)]

        ! Strain (xx, yy, zz, yz, xz, xy) of the vertical velocity derivatives w = (wx, wy, wz)
        hx = slopex_ixiy(i, j)
        hy = slopey_ixiy(i, j)
        n(1, :) = [hx, 0.0, 0.0]
        n(2, :) = [0.0, hy, 0.0]
        n(3, :) = [0.0, 0.0, 1.0]
        n(4, :) = [0.0, 1.0, hy]
        n(5, :) = [1.0, 0.0, hx]
        n(6, :) = [hy, hx, 0.0]

        p = m - matmul(c, matmul(n, solve(matmul(transpose(n), matmul(c, n)), matmul(transpose(n), m))))

    end function surface_moment

    !
    !> The same as surface_moment at the surface point (hx, hy) of column (i, j)
    !
    function surface_moment_hxhy(i, j, m) result(p)

        integer, intent(in) :: i, j
        real, dimension(6), intent(in) :: m
        real, dimension(6) :: p

        real, dimension(6, 6) :: c
        real, dimension(6, 3) :: n
        real :: hx, hy

        c = 0.25*(stiffness(i - 1, j - 1, 1) + stiffness(i, j - 1, 1) + stiffness(i - 1, j, 1) + stiffness(i, j, 1))

        hx = slopex_hxhy(i, j)
        hy = slopey_hxhy(i, j)
        n(1, :) = [hx, 0.0, 0.0]
        n(2, :) = [0.0, hy, 0.0]
        n(3, :) = [0.0, 0.0, 1.0]
        n(4, :) = [0.0, 1.0, hy]
        n(5, :) = [1.0, 0.0, hx]
        n(6, :) = [hy, hx, 0.0]

        p = m - matmul(c, matmul(n, solve(matmul(transpose(n), matmul(c, n)), matmul(transpose(n), m))))

    end function surface_moment_hxhy

    !
    !> Source term
    !
    !> With a free surface, every source comes with its mirror image (see add_source_value_3d). The
    !> image is 2P - S, where S is the source and P the part of it that the traction-free surface
    !> admits, so that on the surface row, where the source and its image coincide, they add up to
    !> 2P on that half cell. A force is fully admitted (image = force); for a moment tensor P is
    !> given by surface_moment.
    !
    subroutine add_source(t)

        integer, intent(in) :: t

        integer :: k, nbeg, nend
        real :: polar, azimuth, amp, f
        real :: dz0, col
        real :: rho_s(1:1)
        real, dimension(6) :: m, mi
        integer, dimension(6) :: block

        block = [nx1_interior, nx2_interior, ny1_interior, ny2_interior, nz1_interior, nz2_interior]

        do k = 1, sgmtr%ns

            associate (s => sgmtr%srcr(k))

            ! Nominal (input) grid spacing in z, and the factor that turns the cell-height scaling
            ! eta_dz_scaling = dz/eta_dz of the refined mesh into dz0/(physical cell height) in the
            ! source column (the solver maps eta to depth by z = eta*(topo + depth_max)/eta_max)
            if (yn_free_surface) then
                dz0 = dz*(topo_max + depth_max)/eta_max
                col = (topo_max + depth_max)/(topo_ixiy(s%gx, s%gy) + depth_max)
            else
                dz0 = dz
                col = 1.0
            end if

            nbeg = nint(s%t0/dt) + 1
            nend = nbeg + s%nt - 1

            if (t >= nbeg .and. t <= nend) then

                amp = s%stf(t - nbeg + 1)*s%amp*dt

                select case (s%mechanism)

                    case ('force')
                        ! Force vector, added as a force density on a cell of the nominal size dx*dy*dz0,
                        ! scaled on the refined mesh to the height of each cell, so that the total force
                        ! is stf*dx*dy*dz0 at any depth
                        polar = s%polar
                        azimuth = s%azimuth

                        rho_s = 0
                        if (is_in_block(s%gx, s%gy, s%gz)) then
                            rho_s = rho(s%gx, s%gy, s%gz)
                        end if
                        call allreduce_array_group(rho_s)
                        f = amp*col/rho_s(1)

                        call add_source_value_3d(vx_hxiyiz, s%hx, s%gy, s%gz, s%interp_hx, s%interp_iy, s%interp_iz, &
                            sin(polar)*cos(azimuth)*f, sin(polar)*cos(azimuth)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vy_hxiyiz, s%hx, s%gy, s%gz, s%interp_hx, s%interp_iy, s%interp_iz, &
                            sin(polar)*sin(azimuth)*f, sin(polar)*sin(azimuth)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vz_hxiyiz, s%hx, s%gy, s%gz, s%interp_hx, s%interp_iy, s%interp_iz, &
                            cos(polar)*f, cos(polar)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vx_ixhyiz, s%gx, s%hy, s%gz, s%interp_ix, s%interp_hy, s%interp_iz, &
                            sin(polar)*cos(azimuth)*f, sin(polar)*cos(azimuth)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vy_ixhyiz, s%gx, s%hy, s%gz, s%interp_ix, s%interp_hy, s%interp_iz, &
                            sin(polar)*sin(azimuth)*f, sin(polar)*sin(azimuth)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vz_ixhyiz, s%gx, s%hy, s%gz, s%interp_ix, s%interp_hy, s%interp_iz, &
                            cos(polar)*f, cos(polar)*f, .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(vx_ixiyhz, s%gx, s%gy, s%hz, s%interp_ix, s%interp_iy, s%interp_hz, &
                            sin(polar)*cos(azimuth)*f, sin(polar)*cos(azimuth)*f, .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(vy_ixiyhz, s%gx, s%gy, s%hz, s%interp_ix, s%interp_iy, s%interp_hz, &
                            sin(polar)*sin(azimuth)*f, sin(polar)*sin(azimuth)*f, .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(vz_ixiyhz, s%gx, s%gy, s%hz, s%interp_ix, s%interp_iy, s%interp_hz, &
                            cos(polar)*f, cos(polar)*f, .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(vx_hxhyhz, s%hx, s%hy, s%hz, s%interp_hx, s%interp_hy, s%interp_hz, &
                            sin(polar)*cos(azimuth)*f, sin(polar)*cos(azimuth)*f, .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(vy_hxhyhz, s%hx, s%hy, s%hz, s%interp_hx, s%interp_hy, s%interp_hz, &
                            sin(polar)*sin(azimuth)*f, sin(polar)*sin(azimuth)*f, .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(vz_hxhyhz, s%hx, s%hy, s%hz, s%interp_hx, s%interp_hy, s%interp_hz, &
                            cos(polar)*f, cos(polar)*f, .true., yn_free_surface, block, eta_dz_scaling_h)

                    case ('explosion', 'mt')
                        ! Moment tensor (explosion: identity) added as stress drop,
                        ! m = (mxx, myy, mzz, myz, mxz, mxy)
                        if (s%mechanism == 'explosion') then
                            m = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
                        else
                            m = [s%moment_tensor(1, 1), s%moment_tensor(2, 2), s%moment_tensor(3, 3), &
                                s%moment_tensor(2, 3), s%moment_tensor(1, 3), s%moment_tensor(1, 2)]
                        end if
                        ! Moment density on a cell of the nominal size dx*dy*dz0, scaled on the refined
                        ! mesh to the height of each cell
                        m = -amp*col/(dx*dy*dz0)*m

                        ! Image 2P - m, computed on the rank owning the surface point above the source
                        mi = 0
                        if (yn_free_surface) then
                            if (is_in_block(s%gx, s%gy, 1)) then
                                mi = 2.0*surface_moment(s%gx, s%gy, m) - m
                            end if
                            call allreduce_array_group(mi)
                        end if

                        call add_source_value_3d(stressxx_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(1), mi(1), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressyy_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(2), mi(2), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stresszz_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(3), mi(3), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressyz_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(4), mi(4), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxz_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(5), mi(5), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxy_ixiyiz, s%gx, s%gy, s%gz, s%interp_ix, s%interp_iy, s%interp_iz, &
                            m(6), mi(6), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxx_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(1), mi(1), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressyy_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(2), mi(2), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stresszz_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(3), mi(3), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressyz_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(4), mi(4), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxz_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(5), mi(5), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxy_hxhyiz, s%hx, s%hy, s%gz, s%interp_hx, s%interp_hy, s%interp_iz, &
                            m(6), mi(6), .false., yn_free_surface, block, eta_dz_scaling_i)
                        call add_source_value_3d(stressxx_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(1), mi(1), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressyy_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(2), mi(2), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stresszz_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(3), mi(3), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressyz_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(4), mi(4), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressxz_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(5), mi(5), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressxy_hxiyhz, s%hx, s%gy, s%hz, s%interp_hx, s%interp_iy, s%interp_hz, &
                            m(6), mi(6), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressxx_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(1), mi(1), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressyy_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(2), mi(2), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stresszz_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(3), mi(3), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressyz_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(4), mi(4), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressxz_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(5), mi(5), .true., yn_free_surface, block, eta_dz_scaling_h)
                        call add_source_value_3d(stressxy_ixhyhz, s%gx, s%hy, s%hz, s%interp_ix, s%interp_hy, s%interp_hz, &
                            m(6), mi(6), .true., yn_free_surface, block, eta_dz_scaling_h)

                end select

            end if

            end associate

        end do

    end subroutine add_source

    !
    !> Add source with the energy-preserving free surface
    !
    !> There is no mirror image. The source is the transpose of the receiver interpolation, divided by the
    !> mass (force) or the volume (moment) of each node, so that source and receiver can be exchanged. On the
    !> surface row, the moment is replaced by the part that the free surface admits (surface_moment).
    !
    subroutine add_source_energy_preserving(t)

        integer, intent(in) :: t

        integer :: n, nbeg, nend, i, j, k, l, irx, iry, irz
        real :: amp, a, w
        real, dimension(3) :: f
        real, dimension(6) :: m, p

        do n = 1, sgmtr%ns

            associate (s => sgmtr%srcr(n))

            nbeg = nint(s%t0/dt) + 1
            nend = nbeg + s%nt - 1

            if (t >= nbeg .and. t <= nend) then

                amp = s%stf(t - nbeg + 1)*s%amp*dt

                select case (s%mechanism)

                    case ('force')
                        ! Force vector, added as a force density on a cell of the nominal size dx*dy*dz
                        f = [sin(s%polar)*cos(s%azimuth), sin(s%polar)*sin(s%azimuth), cos(s%polar)]
                        do irz = -nkw, nkw
                            do iry = -nkw, nkw
                                do irx = -nkw, nkw
                                    i = s%hx + irx
                                    j = s%gy + iry
                                    k = s%gz + irz
                                    if (is_in_block(i, j, k)) then
                                        a = amp*s%interp_hx(irx)*s%interp_iy(iry)*s%interp_iz(irz)*eta_dz_scaling_i(k) &
                                            /(0.5*sum(rho(i - 1:i, j, k))*zeta_hxiy(i, j))
                                        vx_hxiyiz(i, j, k) = vx_hxiyiz(i, j, k) + a*f(1)
                                        vy_hxiyiz(i, j, k) = vy_hxiyiz(i, j, k) + a*f(2)
                                        vz_hxiyiz(i, j, k) = vz_hxiyiz(i, j, k) + a*f(3)
                                    end if
                                    i = s%gx + irx
                                    j = s%hy + iry
                                    k = s%gz + irz
                                    if (is_in_block(i, j, k)) then
                                        a = amp*s%interp_ix(irx)*s%interp_hy(iry)*s%interp_iz(irz)*eta_dz_scaling_i(k) &
                                            /(0.5*sum(rho(i, j - 1:j, k))*zeta_ixhy(i, j))
                                        vx_ixhyiz(i, j, k) = vx_ixhyiz(i, j, k) + a*f(1)
                                        vy_ixhyiz(i, j, k) = vy_ixhyiz(i, j, k) + a*f(2)
                                        vz_ixhyiz(i, j, k) = vz_ixhyiz(i, j, k) + a*f(3)
                                    end if
                                    i = s%gx + irx
                                    j = s%gy + iry
                                    k = s%hz + irz
                                    if (is_in_block(i, j, k)) then
                                        l = jz_h(k - 1)
                                        w = wz_h(k - 1)
                                        a = amp*s%interp_ix(irx)*s%interp_iy(iry)*s%interp_hz(irz)*eta_dz_scaling_h(k) &
                                            /(((1.0 - w)*rho(i, j, l) + w*rho(i, j, l + 1))*zeta_ixiy(i, j))
                                        vx_ixiyhz(i, j, k) = vx_ixiyhz(i, j, k) + a*f(1)
                                        vy_ixiyhz(i, j, k) = vy_ixiyhz(i, j, k) + a*f(2)
                                        vz_ixiyhz(i, j, k) = vz_ixiyhz(i, j, k) + a*f(3)
                                    end if
                                    i = s%hx + irx
                                    j = s%hy + iry
                                    k = s%hz + irz
                                    if (is_in_block(i, j, k)) then
                                        l = jz_h(k - 1)
                                        w = wz_h(k - 1)
                                        a = amp*s%interp_hx(irx)*s%interp_hy(iry)*s%interp_hz(irz)*eta_dz_scaling_h(k) &
                                            /(0.25*((1.0 - w)*sum(rho(i - 1:i, j - 1:j, l)) + w*sum(rho(i - 1:i, j - 1:j, l + 1)))*zeta_hxhy(i, j))
                                        vx_hxhyhz(i, j, k) = vx_hxhyhz(i, j, k) + a*f(1)
                                        vy_hxhyhz(i, j, k) = vy_hxhyhz(i, j, k) + a*f(2)
                                        vz_hxhyhz(i, j, k) = vz_hxhyhz(i, j, k) + a*f(3)
                                    end if
                                end do
                            end do
                        end do

                    case ('explosion', 'mt')
                        ! Moment tensor (explosion: identity) added as stress drop,
                        ! m = (mxx, myy, mzz, myz, mxz, mxy)
                        if (s%mechanism == 'explosion') then
                            m = [1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
                        else
                            m = [s%moment_tensor(1, 1), s%moment_tensor(2, 2), s%moment_tensor(3, 3), &
                                s%moment_tensor(2, 3), s%moment_tensor(1, 3), s%moment_tensor(1, 2)]
                        end if
                        ! Moment density on a cell of the nominal size dx*dy*dz
                        m = -amp/(dx*dy*dz)*m
                        do irz = -nkw, nkw
                            do iry = -nkw, nkw
                                do irx = -nkw, nkw
                                    i = s%gx + irx
                                    j = s%gy + iry
                                    k = s%gz + irz
                                    if (is_in_block(i, j, k)) then
                                        p = m
                                        if (k == 1 .and. c55(i, j, 1) <= fs_fluid*c33(i, j, 1)) then
                                            p = 0.0
                                        else if (k == 1) then
                                            p = surface_moment(i, j, m)
                                        end if
                                        a = s%interp_ix(irx)*s%interp_iy(iry)*s%interp_iz(irz)*eta_dz_scaling_i(k)/zeta_ixiy(i, j)
                                        stressxx_ixiyiz(i, j, k) = stressxx_ixiyiz(i, j, k) + a*p(1)
                                        stressyy_ixiyiz(i, j, k) = stressyy_ixiyiz(i, j, k) + a*p(2)
                                        stresszz_ixiyiz(i, j, k) = stresszz_ixiyiz(i, j, k) + a*p(3)
                                        stressyz_ixiyiz(i, j, k) = stressyz_ixiyiz(i, j, k) + a*p(4)
                                        stressxz_ixiyiz(i, j, k) = stressxz_ixiyiz(i, j, k) + a*p(5)
                                        stressxy_ixiyiz(i, j, k) = stressxy_ixiyiz(i, j, k) + a*p(6)
                                    end if
                                    i = s%hx + irx
                                    j = s%hy + iry
                                    k = s%gz + irz
                                    if (is_in_block(i, j, k)) then
                                        p = m
                                        if (k == 1 .and. sum(c55(i - 1:i, j - 1:j, 1)) <= fs_fluid*sum(c33(i - 1:i, j - 1:j, 1))) then
                                            p = 0.0
                                        else if (k == 1) then
                                            p = surface_moment_hxhy(i, j, m)
                                        end if
                                        a = s%interp_hx(irx)*s%interp_hy(iry)*s%interp_iz(irz)*eta_dz_scaling_i(k)/zeta_hxhy(i, j)
                                        stressxx_hxhyiz(i, j, k) = stressxx_hxhyiz(i, j, k) + a*p(1)
                                        stressyy_hxhyiz(i, j, k) = stressyy_hxhyiz(i, j, k) + a*p(2)
                                        stresszz_hxhyiz(i, j, k) = stresszz_hxhyiz(i, j, k) + a*p(3)
                                        stressyz_hxhyiz(i, j, k) = stressyz_hxhyiz(i, j, k) + a*p(4)
                                        stressxz_hxhyiz(i, j, k) = stressxz_hxhyiz(i, j, k) + a*p(5)
                                        stressxy_hxhyiz(i, j, k) = stressxy_hxhyiz(i, j, k) + a*p(6)
                                    end if
                                    i = s%hx + irx
                                    j = s%gy + iry
                                    k = s%hz + irz
                                    if (is_in_block(i, j, k)) then
                                        a = s%interp_hx(irx)*s%interp_iy(iry)*s%interp_hz(irz)*eta_dz_scaling_h(k)/zeta_hxiy(i, j)
                                        stressxx_hxiyhz(i, j, k) = stressxx_hxiyhz(i, j, k) + a*m(1)
                                        stressyy_hxiyhz(i, j, k) = stressyy_hxiyhz(i, j, k) + a*m(2)
                                        stresszz_hxiyhz(i, j, k) = stresszz_hxiyhz(i, j, k) + a*m(3)
                                        stressyz_hxiyhz(i, j, k) = stressyz_hxiyhz(i, j, k) + a*m(4)
                                        stressxz_hxiyhz(i, j, k) = stressxz_hxiyhz(i, j, k) + a*m(5)
                                        stressxy_hxiyhz(i, j, k) = stressxy_hxiyhz(i, j, k) + a*m(6)
                                    end if
                                    i = s%gx + irx
                                    j = s%hy + iry
                                    k = s%hz + irz
                                    if (is_in_block(i, j, k)) then
                                        a = s%interp_ix(irx)*s%interp_hy(iry)*s%interp_hz(irz)*eta_dz_scaling_h(k)/zeta_ixhy(i, j)
                                        stressxx_ixhyhz(i, j, k) = stressxx_ixhyhz(i, j, k) + a*m(1)
                                        stressyy_ixhyhz(i, j, k) = stressyy_ixhyhz(i, j, k) + a*m(2)
                                        stresszz_ixhyhz(i, j, k) = stresszz_ixhyhz(i, j, k) + a*m(3)
                                        stressyz_ixhyhz(i, j, k) = stressyz_ixhyhz(i, j, k) + a*m(4)
                                        stressxz_ixhyhz(i, j, k) = stressxz_ixhyhz(i, j, k) + a*m(5)
                                        stressxy_ixhyhz(i, j, k) = stressxy_ixhyhz(i, j, k) + a*m(6)
                                    end if
                                end do
                            end do
                        end do

                end select

            end if

            end associate

        end do

    end subroutine add_source_energy_preserving

end module
