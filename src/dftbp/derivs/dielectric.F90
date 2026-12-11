!--------------------------------------------------------------------------------------------------!
!  DFTB+: general package for performing fast atomistic simulations                                !
!  Copyright (C) 2006 - 2024  DFTB+ developers group                                               !
!                                                                                                  !
!  See the LICENSE file for terms of usage and distribution.                                       !
!--------------------------------------------------------------------------------------------------!

#:include 'common.fypp'
#:include 'error.fypp'

!> Module for evaluating dielectric functions
module dftbp_derivs_dielectric
  use dftbp_common_accuracy, only : dp, rsp
  use dftbp_common_constants, only : Hartree__eV, eV__Hartree, imag, pi, alpha_fs
  use dftbp_common_environment, only : TEnvironment
  use dftbp_common_file, only : TFileDescr, openFile, closeFile
  use dftbp_common_status, only : TStatus
  use dftbp_derivs_fillings, only : nIndependentHam, maximumFillings
  use dftbp_derivs_momentumelements, only : momentumElements
  use dftbp_dftb_densitymatrix, only : TDensityMatrix
  use dftbp_dftb_hybridxc, only : THybridXcFunc
  use dftbp_dftb_periodic, only : TAuxNeighbourList, TNeighbourList
  use dftbp_dftb_scc, only : TScc
  use dftbp_dftb_sparse2dense, only : unpackHS
  use dftbp_dftbplus_outputfiles, only : autotestTag, resultsTag
  use dftbp_io_message, only : warning
  use dftbp_io_taggedoutput, only : TTaggedWriter, tagLabels
  use dftbp_math_blasroutines, only : hemm
  use dftbp_math_counting, only : emptyStates, filledStates
  use dftbp_math_kramerskronig, only : kki2c, kki2r
  use dftbp_math_lapackroutines, only : gesv
  use dftbp_math_simplealgebra, only : determinant33
  use dftbp_math_sorting, only : merge_sort
  use dftbp_type_commontypes, only : TOrbitals, TParallelKS
  use dftbp_type_densedescr, only : TDenseDescr
  use dftbp_type_integral, only : TIntegral
  use dftbp_type_wrappedintr, only : TWrappedInt2, TWrappedReal1

  implicit none

  private
  public :: approxAtomDipole, dielectric, TDielectricSettings

  !> Input for dielectric calculations
  type :: TDielectricSettings

    !> Imaginary broadening factor for Kramer-Kronig and low frequency transition limit
    real(dp) :: eta = 1.0E-6_dp

    !> Grid spacing for the dielectric function
    real(dp) :: gridSpacing = 0.01_dp * eV__Hartree

    !> (Gaussian) broadening factor for the transitions
    real(dp) :: sigma = 0.1_dp * eV__Hartree

    !> Should atomic dipole, either approximated or calculated, be included
    logical :: isAtomicDipoleIncluded = .false.

    !> Should the susceptibility be screened by the self-consistent response of the atomic
    !! charges, i.e. should local field (RPA) effects be included
    logical :: isLocalFieldIncluded = .false.

    !> Lorentzian half width at which the local field Dyson equation is solved. The screened
    !! poles are blue shifted away from the independent particle ones and generally fall where
    !! the independent particle spectrum vanishes, so they only acquire a width -- and hence only
    !! appear in the absorptive part at all -- if the response functions entering the Dyson
    !! equation are continued to the complex frequency omega + i eta. Zero means: use Sigma.
    real(dp) :: localFieldBroadening = 0.0_dp

    !> Upper energy bound for writing the k-dependent transition table to transitions.dat. Zero or
    !! negative means write nothing (default).
    real(dp) :: transitionWindow = 0.0_dp

  end type TDielectricSettings


  !> Fractional extension of the upper end of the energy grid when local fields are included.
  !! The grid is otherwise sized from the independent particle transitions, whereas the screened
  !! poles lie above them and would fall off the top of it.
  real(dp), parameter :: localFieldEgyMargin = 0.5_dp

  !> Ordering for symmetric 3x3 matrix elements
  integer, parameter :: quadOrder(2,6) = reshape([1,1,2,1,2,2,1,3,2,3,3,3], [2,6])
  character(1) :: labels(3) = ["x","y","z"]

contains


  !> Calculate dielectric function
  subroutine dielectric(env, settings, parallelKS, eigvals, filling, eigVecsCplx, ints,&
      & neighbourList, nNeighbourSK, symNeighbourList, nNeighbourCamSym, orb, denseDesc,&
      & iSparseStart, img2CentCell, kPoint, kWeight, coord, rCellVecs, cellVec, iCellVec, latVecs,&
      & recVec2p, densityMatrix, hybridXc, sccCalc, taggedWriter, isAutotestWritten,&
      & isResultsTagWritten, dab, errStatus)

    !> Environment settings
    type(TEnvironment), intent(inout) :: env

    !> Calculations settings
    type(TDielectricSettings), intent(in) :: settings

    !> K-points and spins to process
    type(TParallelKS), intent(in) :: parallelKS

    !> Eigenvalue of each level, kpoint and spin channel
    real(dp), intent(in) :: eigvals(:,:,:)

    !> Occupations of orbitals
    real(dp), intent(in) :: filling(:,:,:)

    !> ground state complex eigenvectors
    complex(dp), intent(in), allocatable :: eigvecsCplx(:,:,:)

    !> Integral container
    type(TIntegral), intent(in) :: ints

    !> list of neighbours for each atom
    type(TNeighbourList), intent(in) :: neighbourList

    !> Number of neighbours for each of the atoms
    integer, intent(in) :: nNeighbourSK(:)

    !> List of neighbouring atoms (symmetric version)
    type(TAuxNeighbourList), intent(in), allocatable :: symNeighbourList

    !> Symmetric neighbour list version of nNeighbourCam
    integer, intent(in), allocatable :: nNeighbourCamSym(:)

    !> Atomic orbital information
    type(TOrbitals), intent(in) :: orb

    !> Dense matrix descriptor
    type(TDenseDescr), intent(in) :: denseDesc

    !> Index array for the start of atomic blocks in sparse arrays
    integer, intent(in) :: iSparseStart(:,:)

    !> map from image atoms to the original unique atom
    integer, intent(in) :: img2CentCell(:)

    !> k-points
    real(dp), intent(in) :: kPoint(:,:)

    !> Weights for k-points
    real(dp), intent(in) :: kWeight(:)

    !> Coordinates of all atoms including images
    real(dp), allocatable, intent(inout) :: coord(:,:)

    !> Vectors to units cells in absolute units
    real(dp), intent(in) :: rCellVecs(:,:)

    !> Vectors (in units of the lattice constants) to cells of the lattice
    real(dp), intent(in) :: cellVec(:,:)

    !> Index for which unit cell atoms are associated with
    integer, intent(in) :: iCellVec(:)

    !> Unit cell vectors
    real(dp), intent(in) :: latVecs(:,:)

    !> Reciprocal lattice vectors in units of 2 pi (i.e. the inverse lattice vectors)
    real(dp), intent(in) :: recVec2p(:,:)

    !> Holds real and complex delta density matrices and pointers
    type(TDensityMatrix), intent(in) :: densityMatrix

    !> Hybrid functional, if in use
    class(THybridXcFunc), allocatable, intent(inout) :: hybridXc

    !> SCC calculator, supplying the gamma kernel of the local field response
    type(TScc), intent(in), allocatable :: sccCalc

    !> Tagged writer
    type(TTaggedWriter), intent(inout) :: taggedWriter

    !> Should the autotest tag file be writted to disc?
    logical, intent(in) :: isAutotestWritten

    !> Should the results tag file be writted to disc?
    logical, intent(in) :: isResultsTagWritten

    !> On-site atomic dipole matrix elements to second order in overlap
    real(dp), allocatable, intent(in) :: dab(:,:,:,:)

    !> Status of operation
    type(TStatus), intent(out) :: errStatus

    integer :: iK, iKS, iS, nOrbs, nSpin, nKpts, nIndepHam
    integer :: iTrans, nLocCol, nLocRow, iFil, iEmp, ii, jj, kk
    real(dp) :: maxFill, cellVol, chiTmp(6)
    integer, allocatable :: nFilled(:,:), nEmpty(:,:)
    integer, allocatable :: nTrans(:), win(:)
    type(TWrappedInt2), allocatable :: getIA(:)
    type(TWrappedReal1), allocatable :: wij(:), fij(:)
    type(TFileDescr) :: fd

    real(dp) :: norm, lambda, widthOfNonZero
    integer :: nEgyPts, nNonZero
    real(dp) :: lowerEgy, upperEgy, factor

    !! Small complex broadening
    complex(dp) :: eta

    real(dp), allocatable :: imChi(:,:), reChi(:,:)
    complex(dp), allocatable :: pElement(:,:,:)

    !! Local field (self-consistent) response of the atomic charges
    logical :: isLocalField
    integer :: nAtom, nChrgChannel, iAt1, iAt2, iChannel
    real(dp) :: factorQ
    !! Atom resolved gamma kernel
    real(dp), allocatable :: gammaMat(:,:)
    !! Spectral function of the atom resolved charge response, lower triangle packed
    real(dp), allocatable :: imChrgResp(:,:)
    !! Spectral function of the atomic charge - dipole cross response
    real(dp), allocatable :: imDipResp(:,:)
    !! Spectral weights of the current transition for the two responses above
    real(dp), allocatable :: chrgTmp(:), dipTmp(:)
    !! Gaussian broadening weights of the energy grid, indexed by offset from the transition
    real(dp), allocatable :: gaussWeight(:)
    !! Overlap at the current k-point and the Mulliken transition charges built from it
    complex(dp), allocatable :: overSqr(:,:), qTrans(:,:)
    !! Transition dipole of the current transition, p / (i omega)
    complex(dp) :: dTrans(3)
    !! Lorentzian half width of the local field Dyson equation
    real(dp) :: etaLocalField
    !! chi, the charge response and the charge-dipole response continued to omega + i eta
    complex(dp), allocatable :: chiCplx(:,:), chrgRespCplx(:,:), dipRespCplx(:,:)

    if (settings%sigma < epsilon(0.0_dp)) then
      @:RAISE_ERROR(errStatus, -1, "dielectric module: Broadening sigma too small")
    end if
    if (settings%gridSpacing < epsilon(0.0_dp)) then
      @:RAISE_ERROR(errStatus, -1, "dielectric module: GridSpacing too small")
    end if
    if (settings%eta < epsilon(0.0_dp)) then
      @:RAISE_ERROR(errStatus, -1, "dielectric module: Eta value too small")
    end if

    ! Gaussian broadening parameters for imaginary part
    norm = 1.0_dp / (settings%sigma * sqrt(2.0_dp * pi))
    lambda = -0.5 / (settings%sigma * settings%sigma)
    widthOfNonZero = 3.5_dp * settings%sigma
    nNonZero = nint(widthOfNonZero / settings%gridSpacing)
    ! Kramers-Kronig
    eta = imag * settings%eta

    cellVol = abs(determinant33(latVecs))

    nAtom = size(nNeighbourSK)
    isLocalField = settings%isLocalFieldIncluded
    if (isLocalField .and. .not. allocated(sccCalc)) then
      @:RAISE_ERROR(errStatus, -1, "dielectric module: LocalField requires an SCC calculation,&
          & as it is the SCC gamma kernel that screens the response")
    end if
    etaLocalField = settings%localFieldBroadening
    if (etaLocalField <= 0.0_dp) then
      etaLocalField = settings%sigma
    end if
    if (isLocalField .and. etaLocalField < 2.0_dp * settings%gridSpacing) then
      call warning(env%stdOut, "dielectric module: LocalFieldBroadening is not much larger than&
          & GridSpacing, the screened spectrum will be poorly resolved")
    end if
    if (isLocalField .and. allocated(hybridXc)) then
      call warning(env%stdOut, [character(80) ::&
          & "The local field response contains the Hartree (gamma) channel only.",&
          & "For a range-separated functional the long-range exchange kernel is larger",&
          & "and of opposite sign, so the screening below does not merely fall short:",&
          & "it moves the absorption the wrong way. For butadiene it shifts the main",&
          & "line from 9.17 eV up to 10.56 eV, where the full kernel puts it at 6.29 eV.",&
          & "Use the Casida module for range-separated spectra."])
    end if

    nOrbs = size(filling,dim=1)
    nKpts = size(filling,dim=2)
    nSpin = size(filling,dim=3)
    nLocCol = size(eigVecsCplx, dim=1)
    nLocRow = size(eigVecsCplx, dim=2)

    nIndepHam = nIndependentHam(nSpin)
    call filledStates(nFilled, filling)
    maxFill = maximumFillings(nSpin)
    call emptyStates(nEmpty, filling, maxFill)

    ! Count total number of transitions for locally stored k-points and spins
    allocate(nTrans(parallelKS%nLocalKS), source=0)
    do iKS = 1, parallelKS%nLocalKS
      iK = parallelKS%localKS(1, iKS)
      iS = parallelKS%localKS(2, iKS)
      nTrans(iKS) = nFilled(iS, iK) * (nOrbs - nEmpty(iS, iK) + 1)
    end do

    allocate(getIA(parallelKS%nLocalKS))
    allocate(wij(parallelKS%nLocalKS))
    allocate(fij(parallelKS%nLocalKS))

    do iKS = 1, parallelKS%nLocalKS
      iK = parallelKS%localKS(1, iKS)
      iS = parallelKS%localKS(2, iKS)
      allocate(getIA(iKS)%data(nTrans(iKS), 2))
      allocate(wij(iKS)%data(nTrans(iKS)))
      allocate(fij(iKS)%data(nTrans(iKS)))
      iTrans = 0
      do iFil = 1, nFilled(iS, iK)
        lpEmpty: do iEmp = nEmpty(iS, iK), nOrbs
          if (abs(eigvals(iEmp, iK, iS) - eigvals(iFil, iK, iS)) < epsilon(0.0)) then
            write(*,*)'Skipping', iTrans+1, iK, iFil, iEmp
            cycle lpEmpty ! just in case between same state with fractional filling
          end if
          iTrans = iTrans + 1
          getIA(iKS)%data(iTrans, :) = [iFil, iEmp]
          wij(iKS)%data(iTrans) = eigvals(iEmp, iK, iS) - eigvals(iFil, iK, iS)
          fij(iKS)%data(iTrans) = filling(iFil, iK, iS) - filling(iEmp, iK, iS)
        end do lpEmpty
      end do
      nTrans(iKS) = iTrans
      allocate(win(nTrans(iKS)))
      call merge_sort(win, wij(iKS)%data(:nTrans(iKS)), 1.0E-3_dp*epsilon(0.0_rsp))
      getIA(iKS)%data(:nTrans(iKS),:) = getIA(iKS)%data(win, :)
      getIA(iKS)%data(nTrans(iKS)+1:,:) = -1
      wij(iKS)%data(:nTrans(iKS)) = wij(iKS)%data(win)
      wij(iKS)%data(nTrans(iKS)+1:) = -1.0_dp
      fij(iKS)%data(:nTrans(iKS)) = fij(iKS)%data(win)
      fij(iKS)%data(nTrans(iKS)+1:) = -1.0_dp
      deallocate(win)
    end do

    lowerEgy = huge(1.0_dp)
    upperEgy = -huge(1.0_dp)
    do iKS = 1, parallelKS%nLocalKS
      lowerEgy = min(lowerEgy, wij(iKS)%data(1) - widthOfNonZero)
      upperEgy = max(upperEgy, wij(iKS)%data(nTrans(iKS)) + widthOfNonZero)
    end do
    lowerEgy = min(0.0_dp, lowerEgy)
    if (isLocalField) then
      upperEgy = upperEgy + localFieldEgyMargin * (upperEgy - lowerEgy)
    end if
    nEgyPts = ceiling((upperEgy-lowerEgy) / settings%gridSpacing)
    nEgyPts = nEgyPts + 2 * nNonZero

  #:if WITH_SCALAPACK

    @:RAISE_ERROR(errStatus, -1, "dielectric module: Not implemented for MPI yet")

  #:endif

    call momentumElements(env, pElement, parallelKS, eigvals, eigVecsCplx, ints, nTrans, getIA,&
        & wij, neighbourList, nNeighbourSK, symNeighbourList, nNeighbourCamSym, orb, denseDesc,&
        & iSparseStart, img2CentCell, kPoint, kWeight, coord, rCellVecs, cellVec, iCellVec,&
        & latVecs, recVec2p, densityMatrix, hybridXc, dab, errStatus)
    @:PROPAGATE_ERROR(errStatus)

    if (settings%transitionWindow > 0.0_dp) then
      call writeTransitions(settings%transitionWindow, parallelKS, eigvals, kPoint, kWeight,&
          & nTrans, getIA, wij, fij, pElement)
    end if

    allocate(imChi(6, 0:nEgyPts), source = 0.0_dp)

    if (isLocalField) then
      !! The broadening weights depend only on the offset from the transition, not on which one
      allocate(gaussWeight(-nNonZero:nNonZero))
      do ii = -nNonZero, nNonZero
        gaussWeight(ii) = norm * exp(lambda * (ii * settings%gridSpacing)**2)
      end do
      if (nSpin > 1) then
        call warning(env%stdOut, "dielectric module: only the charge channel of the local field&
            & response is included, the magnetisation channel kernel is neglected")
      end if
      !! Lower triangle of the symmetric atom resolved charge response, packed by columns
      nChrgChannel = (nAtom * (nAtom + 1)) / 2
      allocate(imChrgResp(nChrgChannel, 0:nEgyPts), source=0.0_dp)
      allocate(imDipResp(3 * nAtom, 0:nEgyPts), source=0.0_dp)
      allocate(chrgTmp(nChrgChannel))
      allocate(dipTmp(3 * nAtom))
      allocate(overSqr(nOrbs, nOrbs))
      allocate(qTrans(nAtom, maxval(nTrans)))
      allocate(gammaMat(nAtom, nAtom))
      call sccCalc%getAtomicGammaMatrix(gammaMat, neighbourList%iNeighbour, img2CentCell)
      !! Only the lower triangle is returned
      do iAt1 = 1, nAtom
        do iAt2 = iAt1 + 1, nAtom
          gammaMat(iAt1, iAt2) = gammaMat(iAt2, iAt1)
        end do
      end do
    end if

    do iKS = 1, parallelKS%nLocalKS
      iK = parallelKS%localKS(1, iKS)
      iS = parallelKS%localKS(2, iKS)
      factor = pi * kweight(iK) / cellVol
      factorQ = pi * kweight(iK)

      if (isLocalField) then
        call unpackHS(overSqr, ints%overlap, kPoint(:,iK), neighbourList%iNeighbour, nNeighbourSK,&
            & iCellVec, cellVec, denseDesc%iAtomStart, iSparseStart, img2CentCell)
        call getTransitionCharges(qTrans, overSqr, eigVecsCplx(:,:,iKS), nTrans(iKS),&
            & getIA(iKS)%data, denseDesc%iAtomStart)
      end if
      lpTrans: do iTrans = 1, nTrans(iKS)
        if (wij(iKS)%data(iTrans) < epsilon(0.0)) then
          cycle lpTrans
        end if
        do kk = 1, 6
          ii = quadOrder(1, kk)
          jj = quadOrder(2, kk)
          chiTmp(kk) = real(conjg(pElement(ii, iTrans, iKS)) * pElement(jj, iTrans, iKS), dp)
        end do
        chiTmp(:) = chiTmp * factor * fij(iKS)%data(iTrans) / wij(iKS)%data(iTrans)**2
        !write(123,*)iTrans, iKS, chiTmp, wij(iKS)%data(iTrans)
        ! Convolve with broadening function
        jj = ceiling((wij(iKS)%data(iTrans) - lowerEgy) / settings%gridSpacing)
        do ii = -nNonZero, nNonZero
          imChi(:, jj+ii) = imChi(:, jj+ii) + chiTmp*norm*exp(lambda * (ii*settings%gridSpacing)**2)
        end do

        if (isLocalField) then
          ! Spectral weight of the charge response Pi_AB and of the charge-dipole cross response
          ! C_A,alpha. Both carry the same energy denominator as chi itself, so the real parts
          ! follow from the same Kramers-Kronig transform below
          dTrans(:) = pElement(:, iTrans, iKS) / (imag * wij(iKS)%data(iTrans))
          iChannel = 0
          do iAt1 = 1, nAtom
            do iAt2 = iAt1, nAtom
              iChannel = iChannel + 1
              chrgTmp(iChannel) = real(conjg(qTrans(iAt1, iTrans)) * qTrans(iAt2, iTrans), dp)
            end do
          end do
          chrgTmp(:) = chrgTmp * factorQ * fij(iKS)%data(iTrans)
          do kk = 1, 3
            dipTmp(1 + (kk-1)*nAtom : kk*nAtom) =&
                & real(conjg(qTrans(:, iTrans)) * dTrans(kk), dp)
          end do
          dipTmp(:) = dipTmp * factorQ * fij(iKS)%data(iTrans)
          do ii = -nNonZero, nNonZero
            imChrgResp(:, jj+ii) = imChrgResp(:, jj+ii) + chrgTmp * gaussWeight(ii)
            imDipResp(:, jj+ii) = imDipResp(:, jj+ii) + dipTmp * gaussWeight(ii)
          end do
        end if

      end do lpTrans

    end do

    deallocate(pElement)
    deallocate(getIA)
    deallocate(wij)
    deallocate(fij)

    allocate(reChi(6, 0:nEgyPts), source = 0.0_dp)

    if (isLocalField) then
      ! chi0, the charge response and the charge-dipole response are continued to the same
      ! complex frequency, without which the cancellation of the independent particle poles in
      ! the Dyson equation below is not exact and the screened poles carry no width
      allocate(chiCplx(6, 0:nEgyPts))
      call kki2c(settings%gridSpacing, lowerEgy, imChi, chiCplx, etaLocalField)
      allocate(chrgRespCplx(nChrgChannel, 0:nEgyPts))
      call kki2c(settings%gridSpacing, lowerEgy, imChrgResp, chrgRespCplx, etaLocalField)
      allocate(dipRespCplx(3 * nAtom, 0:nEgyPts))
      call kki2c(settings%gridSpacing, lowerEgy, imDipResp, dipRespCplx, etaLocalField)
      call screenSusceptibility(chiCplx, chrgRespCplx, dipRespCplx, gammaMat, cellVol, errStatus)
      @:PROPAGATE_ERROR(errStatus)
      reChi(:,:) = real(chiCplx, dp)
      imChi(:,:) = aimag(chiCplx)
    else
      call kki2r(settings%gridSpacing, lowerEgy, imChi, reChi, eta)
    end if

    !! Convert chi to epsilon
    !reChi(:, :) = 1.0_dp + 4.0_dp * pi * reChi
    !imChi(:, :) = 4.0_dp * pi * imChi

    call openFile(fd, "epsilon.dat", mode="w")

    do iK = 1, 2
      do kk = 1, 6
        if (iK == 1 .and. kk == 1) then
          write(fd%unit, "(A)", advance="NO")"#    omega"
          write(fd%unit, "(A)", advance="NO")"  "
        else
          write(fd%unit, "(A)", advance="NO")"    "
        end if
        if (iK == 1) then
          write(fd%unit, "(A)", advance="NO")"Re("
        else
          write(fd%unit, "(A)", advance="NO")"Im("
        end if
        ii = quadOrder(1, kk)
        jj = quadOrder(2, kk)
        write(fd%unit, "(A)", advance="NO")"eps_"//labels(ii)//labels(jj)//")"
      end do
    end do
    write(fd%unit,*)

    do ii = 1, nEgyPts
      write(fd%unit, "(F10.3, 12E14.6)")Hartree__eV * (lowerEgy + real(ii-1,dp) *&
          & settings%gridSpacing), reChi(:, ii), imChi(:, ii)
    end do
    call closeFile(fd)

    if (isAutotestWritten) then
      call openFile(fd, autotestTag, mode="a")
      call taggedWriter%write(fd%unit, tagLabels%dielectric, reChi(:,1) + imag * imChi(:,1))
      call taggedWriter%write(fd%unit, tagLabels%dielectricGrid, [lowerEgy, upperEgy,&
          & settings%gridSpacing])
      call closeFile(fd)
    end if
    if (isResultsTagWritten) then
      call openFile(fd, resultsTag, mode="a")
      call taggedWriter%write(fd%unit, tagLabels%dielectric, reChi + imag * imChi)
      call taggedWriter%write(fd%unit, tagLabels%dielectricGrid, [lowerEgy, upperEgy,&
          & settings%gridSpacing])
      call closeFile(fd)
    end if

  end subroutine dielectric


  !> Write the transition table for all k-points.
  subroutine writeTransitions(window, parallelKS, eigvals, kPoint, kWeight, nTrans, getIA, wij,&
      & fij, pElement)

    !> Transitions above this energy (Hartree) are not written
    real(dp), intent(in) :: window

    !> K-points and spins processed locally
    type(TParallelKS), intent(in) :: parallelKS

    !> Eigenvalue of each level, k-point and spin channel
    real(dp), intent(in) :: eigvals(:,:,:)

    !> K-points
    real(dp), intent(in) :: kPoint(:,:)

    !> Weights for k-points
    real(dp), intent(in) :: kWeight(:)

    !> Number of transitions per local k-point and spin
    integer, intent(in) :: nTrans(:)

    !> (filled, empty) level index of each transition
    type(TWrappedInt2), intent(in) :: getIA(:)

    !> Transition energies, ascending
    type(TWrappedReal1), intent(in) :: wij(:)

    !> Occupation differences
    type(TWrappedReal1), intent(in) :: fij(:)

    !> Momentum matrix elements
    complex(dp), intent(in) :: pElement(:,:,:)

    type(TFileDescr) :: fd
    integer :: iKS, iK, iS, iTrans, iFil, iEmp, ii

    call openFile(fd, "transitions.dat", mode="w")
    write(fd%unit, '(a)') "# Momentum matrix table."
    write(fd%unit, '(a,es12.4,a)') "# Transitions below ", window * Hartree__eV, " eV only."
    write(fd%unit, '(a)') "# Energies in eV; momentum matrix elements in atomic units."
    write(fd%unit, '(a)') "#    ik    is          k1          k2          k3   kweight&
        &       i       a             E_i             E_a            w_ia            f_ia&
        &          Re(px)          Im(px)          Re(py)          Im(py)          Re(pz)&
        &          Im(pz)"
    do iKS = 1, parallelKS%nLocalKS
      iK = parallelKS%localKS(1, iKS)
      iS = parallelKS%localKS(2, iKS)
      lpWrite: do iTrans = 1, nTrans(iKS)
        if (wij(iKS)%data(iTrans) < epsilon(0.0_dp)) then
          cycle lpWrite
        end if
        !! The list is sorted by transition energy, so the first one past the window ends it
        if (wij(iKS)%data(iTrans) > window) then
          exit lpWrite
        end if
        iFil = getIA(iKS)%data(iTrans, 1)
        iEmp = getIA(iKS)%data(iTrans, 2)
        write(fd%unit, '(2i6,3f12.8,f10.6,2i8,10es16.8)') iK, iS, kPoint(:, iK), kWeight(iK),&
            & iFil, iEmp, eigvals(iFil, iK, iS) * Hartree__eV,&
            & eigvals(iEmp, iK, iS) * Hartree__eV, wij(iKS)%data(iTrans) * Hartree__eV,&
            & fij(iKS)%data(iTrans),&
            & (real(pElement(ii, iTrans, iKS), dp), aimag(pElement(ii, iTrans, iKS)), ii = 1, 3)
      end do lpWrite
    end do
    call closeFile(fd)

  end subroutine writeTransitions


  !> Mulliken transition charges q^A_ai between the filled and empty states of a transition list
  !!
  !! The symmetric (hermitian) form is used,
  !!   q^A_ai = 1/2 sum_{mu in A} [ c*_{mu a} (S c_i)_mu + (S c_a)*_mu c_{mu i} ],
  !! which is the atom resolved monopole of the transition density. Note that these are invariant
  !! under the diagonal gauge transformation applied to the eigenvectors in the momentum matrix
  !! elements, so they may be evaluated in either convention.
  subroutine getTransitionCharges(qTrans, overSqr, eigVecs, nTrans, getIA, iAtomStart)

    !> Transition charges, (atom, transition)
    complex(dp), intent(out) :: qTrans(:,:)

    !> Lower triangle of the overlap matrix at the current k-point
    complex(dp), intent(in) :: overSqr(:,:)

    !> Eigenvectors at the current k-point and spin, (orbital, state)
    complex(dp), intent(in) :: eigVecs(:,:)

    !> Number of transitions to evaluate
    integer, intent(in) :: nTrans

    !> Filled and empty state index of each transition
    integer, intent(in) :: getIA(:,:)

    !> Offset of the first orbital of each atom in the square matrices
    integer, intent(in) :: iAtomStart(:)

    complex(dp), allocatable :: sc(:,:)
    integer :: nAtom, iTrans, iFil, iEmp, iAt, ii, jj

    nAtom = size(qTrans, dim=1)

    allocate(sc, mold=eigVecs)
    call hemm(sc, 'l', overSqr, eigVecs)

    do iTrans = 1, nTrans
      iFil = getIA(iTrans, 1)
      iEmp = getIA(iTrans, 2)
      do iAt = 1, nAtom
        ii = iAtomStart(iAt)
        jj = iAtomStart(iAt + 1) - 1
        qTrans(iAt, iTrans) = 0.5_dp&
            & * (sum(conjg(eigVecs(ii:jj, iEmp)) * sc(ii:jj, iFil))&
            & + sum(conjg(sc(ii:jj, iEmp)) * eigVecs(ii:jj, iFil)))
      end do
    end do

  end subroutine getTransitionCharges


  !> Screen the independent particle susceptibility with the self-consistent response of the
  !! atomic charges, i.e. include local field effects at the level of the SCC gamma kernel
  !!
  !! A field along beta perturbs the one electron Hamiltonian by E_beta r_beta + sum_A v_A q^A,
  !! with the induced potential v = gamma dq. The induced Mulliken charges then satisfy
  !!   (1 + Pi gamma) dq = -C E,
  !! where Pi_AB and C_A,alpha are the charge and charge-dipole responses assembled by the caller,
  !! and the dipole that the induced potential adds to the independent particle result gives
  !!   chi = chi0 - (1/V) C^T gamma (1 + Pi gamma)^-1 C.
  !! At zero frequency Pi is positive semidefinite and gamma positive definite, so that
  !! gamma (1 + Pi gamma)^-1 = (gamma^-1 + Pi)^-1 is positive definite and the correction always
  !! screens. Note also that the periodic gamma excludes the G=0 term of the Ewald sum, so this is
  !! the modified (macroscopic field free) kernel and 1 + 4 pi chi is the macroscopic dielectric
  !! function rather than its inverse.
  !!
  !! All three response functions must be supplied continued to the same complex frequency
  !! omega + i eta (see kki2c). The zero of 1 + Pi gamma, which is the screened excitation, then
  !! sits off the real axis and the resulting chi has a Lorentzian line of half width eta there.
  !! With the response functions on the real axis instead, that zero would be a genuine pole: the
  !! correction would still cancel the independent particle line, but the screened line would be
  !! undamped and would carry no absorptive weight at all.
  subroutine screenSusceptibility(chi, chrgResp, dipResp, gammaMat, cellVol, errStatus)

    !> Susceptibility at omega + i eta, screened on exit
    complex(dp), intent(inout) :: chi(:,0:)

    !> Atom resolved charge response at omega + i eta, lower triangle packed by columns
    complex(dp), intent(in) :: chrgResp(:,0:)

    !> Charge - dipole cross response at omega + i eta, (atom + nAtom * (cartesian - 1))
    complex(dp), intent(in) :: dipResp(:,0:)

    !> Atom resolved gamma kernel
    real(dp), intent(in) :: gammaMat(:,:)

    !> Volume of the unit cell
    real(dp), intent(in) :: cellVol

    !> Status of operation
    type(TStatus), intent(out) :: errStatus

    complex(dp), allocatable :: chrgMat(:,:), dipMat(:,:), dysonMat(:,:), gammaCplx(:,:)
    complex(dp), allocatable :: screened(:,:)
    complex(dp) :: chiCorr(3,3)
    integer :: nAtom, nEgyPts, iOmega, iAt1, iAt2, iChannel, ii, jj, kk

    nAtom = size(gammaMat, dim=1)
    nEgyPts = size(chi, dim=2) - 1

    allocate(chrgMat(nAtom, nAtom))
    allocate(dipMat(nAtom, 3))
    allocate(dysonMat(nAtom, nAtom))
    allocate(screened(nAtom, 3))
    allocate(gammaCplx(nAtom, nAtom))
    gammaCplx(:,:) = cmplx(gammaMat, 0.0_dp, dp)

    do iOmega = 0, nEgyPts

      iChannel = 0
      do iAt1 = 1, nAtom
        do iAt2 = iAt1, nAtom
          iChannel = iChannel + 1
          chrgMat(iAt2, iAt1) = chrgResp(iChannel, iOmega)
          chrgMat(iAt1, iAt2) = chrgMat(iAt2, iAt1)
        end do
      end do
      do kk = 1, 3
        dipMat(:, kk) = dipResp(1 + (kk-1)*nAtom : kk*nAtom, iOmega)
      end do

      dysonMat(:,:) = matmul(chrgMat, gammaCplx)
      do iAt1 = 1, nAtom
        dysonMat(iAt1, iAt1) = dysonMat(iAt1, iAt1) + 1.0_dp
      end do
      screened(:,:) = dipMat
      call gesv(dysonMat, screened, status=errStatus)
      @:PROPAGATE_ERROR(errStatus)

      chiCorr(:,:) = matmul(transpose(dipMat), matmul(gammaCplx, screened)) / cellVol
      do kk = 1, 6
        ii = quadOrder(1, kk)
        jj = quadOrder(2, kk)
        chi(kk, iOmega) = chi(kk, iOmega) - 0.5_dp * (chiCorr(ii, jj) + chiCorr(jj, ii))
      end do

    end do

  end subroutine screenSusceptibility


  !> Evaluate onsite dipole matrix elements using the approximation in the PRB of Sandu, doi:
  !! 10.1103/PhysvB.72.125105
  subroutine approxAtomDipole(over, nNeighbour, iNeighbour, iSparseStart, img2CentCell, orb,&
      & species, coord, dab)

    !> Overlap matrix
    real(dp), intent(in) :: over(:)

    !> Number of neighbours for overlap for each of the central cell atoms
    integer, intent(in) :: nNeighbour(:)

    !> Neighbour index
    integer, intent(in) :: iNeighbour(0:,:)

    !> Index array for location of atomic blocks in large sparse arrays
    integer, intent(in) :: iSparseStart(0:,:)

    !> Image atoms to their equivalent in the central cell
    integer, intent(in) :: img2CentCell(:)

    !> Atomic orbital information
    type(TOrbitals), intent(in) :: orb

    !> Species-list of atoms
    integer, intent(in) :: species(:)

    !> List of all atomic coordinates
    real(dp), intent(in) :: coord(:,:)

    !> On-site atomic dipole matrix elements to second order in overlap
    real(dp), intent(out) :: dab(:,:,:,:)

    real(dp) :: tmpS21(orb%mOrb,orb%mOrb), tmpSdotS(orb%mOrb,orb%mOrb)
    integer :: nAtom0, iAt1, iAt2, iAt2f, iNeigh
    integer :: iSp1, iSp2, nOrb1, nOrb2, iOrig, iCart

    nAtom0 = size(nNeighbour)
    @:ASSERT(all(shape(dab) == [orb%mOrb, orb%mOrb, nAtom0, 3]))
    dab(:,:,:,:) = 0.0_dp

    do iAt1 = 1, nAtom0
      iSp1 = species(iAt1)
      nOrb1 = orb%nOrbSpecies(iSp1)
      do iNeigh = 0, nNeighbour(iAt1)
        iAt2 = iNeighbour(iNeigh, iAt1)
        iAt2f = img2CentCell(iAt2)
        iSp2 = species(iAt2f)
        nOrb2 = orb%nOrbSpecies(iSp2)
        iOrig = iSparseStart(iNeigh, iAt1) + 1

        tmpS21(:nOrb2, :nOrb1) = reshape(over(iOrig:iOrig+nOrb2*nOrb1-1), [nOrb2, nOrb1])

        tmpSdotS(:nOrb1,:nOrb1) = matmul(transpose(tmpS21(:nOrb2, :nOrb1)), tmpS21(:nOrb2, :nOrb1))
        do iCart = 1, 3
          dab(:nOrb1, :nOrb1, iAt1, iCart) = dab(:nOrb1, :nOrb1, iAt1, iCart)&
              & +(coord(iCart, iAt2) - coord(iCart, iAt1)) * tmpSdotS(:nOrb1,:nOrb1)
        end do

        tmpSdotS(:nOrb2,:nOrb2) = matmul(tmpS21(:nOrb2, :nOrb1), transpose(tmpS21(:nOrb2, :nOrb1)))
        do iCart = 1, 3
          dab(:nOrb2, :nOrb2, iAt2f, iCart) = dab(:nOrb2, :nOrb2, iAt2f, iCart)&
              & +(coord(iCart, iAt1) - coord(iCart, iAt2)) * tmpSdotS(:nOrb2,:nOrb2)
        end do

      end do
    end do

    dab(:,:,:,:) = 0.25_dp * dab

  end subroutine approxAtomDipole


end module dftbp_derivs_dielectric
