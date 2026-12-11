!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2024  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'

!> Contains routines for Kramers-Kronig transformations
module dftbp_math_kramerskronig
  use dftbp_common_accuracy, only : dp
  use dftbp_common_constants, only : pi
  implicit none

  private
  public :: kki2r, kki2c

contains

  !> Kramers-Kronig transformation of the imaginary part of a frequency dependent quantity into its
  !! real part
  subroutine kki2r(delta, lowerLimit, im, re, eta)

    !> Grid spacing for data
    real(dp), intent(in) :: delta

    !> Lower limit for integral (i.e. lowest value grid point)
    real(dp), intent(in) :: lowerLimit

    !> Imaginary part
    real(dp), intent(in) :: im(:,:)

    !> Real part
    real(dp), intent(out) :: re(:,:)

    !> Width of broadening
    complex(dp), intent(in) :: eta

    integer :: ii, jj, n
    !! Real values of grid points
    real(dp) :: er, ei

    @:ASSERT(all(shape(re) == shape(im)))

    n = size(im, dim=2)
    re(:,:) = 0.0_dp

    !! Each iteration writes only its own column re(:,ii), so no reduction is needed. An array
    !! reduction would give every thread a private copy of the whole result, which overflows the
    !! OpenMP thread stack once there are more than a few channels.
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(jj, er, ei) SCHEDULE(RUNTIME)
    do ii = 1, n
      er = lowerLimit + real(ii-1, dp) * delta
      do jj = 1, n
        ei = lowerLimit + real(jj-1, dp) * delta
        re(:,ii) = re(:,ii) + im(:,jj) * (2.0_dp*delta/pi)*real(ei/(ei**2 - er**2 + eta), dp)
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine kki2r


  !> Spectral representation of a response function at the complex frequency omega + i eta,
  !! reconstructed from its imaginary part on the real axis,
  !!
  !!   chi(omega + i eta) = (2/pi) int domega' omega' Im chi(omega') / (omega'^2 - (omega+i eta)^2)
  !!
  !! For eta -> 0 the real part of the result is what kki2r returns. A finite eta instead gives
  !! every pole of the input spectrum a Lorentzian of half width eta, and -- which is the point --
  !! leaves a non-vanishing imaginary part at frequencies where the input spectrum is zero. A
  !! Dyson equation built on such a continuation therefore produces collective poles with a width
  !! even when they fall between the poles of the input, where a Kramers-Kronig real part paired
  !! with the bare imaginary part would leave them undamped and invisible.
  subroutine kki2c(delta, lowerLimit, im, cmplxVal, eta)

    !> Grid spacing for data
    real(dp), intent(in) :: delta

    !> Lower limit for integral (i.e. lowest value grid point)
    real(dp), intent(in) :: lowerLimit

    !> Imaginary part of the response on the real frequency axis
    real(dp), intent(in) :: im(:,:)

    !> Response continued to omega + i eta
    complex(dp), intent(out) :: cmplxVal(:,:)

    !> Lorentzian half width, i.e. the imaginary part of the frequency. Must exceed the grid
    !! spacing for the quadrature of the near-singular integrand to make sense.
    real(dp), intent(in) :: eta

    integer :: ii, jj, n
    !! Real value of the integration grid point
    real(dp) :: ei
    !! Square of the complex frequency of the current output point
    complex(dp) :: er2

    @:ASSERT(all(shape(cmplxVal) == shape(im)))
    @:ASSERT(eta > 0.0_dp)

    n = size(im, dim=2)
    cmplxVal(:,:) = (0.0_dp, 0.0_dp)

    !! As in kki2r, each iteration writes only its own column, so no array reduction is wanted
    !$OMP PARALLEL DO&
    !$OMP& DEFAULT(SHARED) PRIVATE(jj, ei, er2) SCHEDULE(RUNTIME)
    do ii = 1, n
      er2 = cmplx(lowerLimit + real(ii-1, dp) * delta, eta, dp)**2
      do jj = 1, n
        ei = lowerLimit + real(jj-1, dp) * delta
        cmplxVal(:,ii) = cmplxVal(:,ii) + im(:,jj) * (2.0_dp*delta/pi) * (ei / (ei**2 - er2))
      end do
    end do
    !$OMP END PARALLEL DO

  end subroutine kki2c

end module dftbp_math_kramerskronig
