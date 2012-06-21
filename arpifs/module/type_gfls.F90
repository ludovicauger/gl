MODULE TYPE_GFLS

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------
! Derived types for describing the GFL structure. The descriptors themselves
! (YGFL and YGFLC) can be found in module yom_ygfl.F90.
!-------------------------------------------------------------------------
! Modifications:
! 03/07/09 C. Fischer - add Arome/Aladin attributes
! 03/10/01 C. Moussy  - add Arome/Aladin attributes coupling
 
TYPE TYPE_GFLD
! Overall descriptor,dimensioning etc.
  INTEGER_M :: NUMFLDS          ! Number of GFL fields
  INTEGER_M :: NDERS            ! Number of horizontal derivatives fields
  INTEGER_M :: NUMSPFLDS        ! Number of spectrally represented GFL fields
  INTEGER_M :: NUMGPFLDS        ! Number of grid-point GFL fields
  INTEGER_M :: NUMFLDS9         ! Number of GFL fields in (t-dt) part
  INTEGER_M :: NUMFLDS1         ! Number of GFL fields in (t+dt) array
  INTEGER_M :: NUMSPFLDS1       ! Number of spectrally represented GFL fields (t+dt)
  INTEGER_M :: NUMFLDS5         ! Number of GFL fields (trajectory)
  INTEGER_M :: NUMFLDSSLP       ! Number of GFL fields (S.L. phys.)
  INTEGER_M :: NUMFLDS_SPL      ! Number of GFL fields (S.L. spline interpolation)
  INTEGER_M :: NDIM             ! Dimension of main array holding GFL fields(GFL)
  INTEGER_M :: NDIM0            ! Dimension of t0 part of GFL
  INTEGER_M :: NDIM9            ! Dimension of t-dt part of GFL
  INTEGER_M :: NDIM1            ! Dimension of t+dt array (GFLT1)
  INTEGER_M :: NDIM5            ! Dimension of traj. GFL array (GFL5)
  INTEGER_M :: NDIMSLP          ! Diminsion of S.L. phys. GFL array (GFLSLP)
  INTEGER_M :: NDIM_SPL         ! Dim. of arrays holding GFL fields (S.L.spline int.)

END TYPE TYPE_GFLD

TYPE TYPE_GFL_COMP ! Individual field descriptor

  CHARACTER(LEN=16) :: CNAME      ! ARPEGE field name 
  INTEGER_M :: IGRBCODE           ! GRIB code
  LOGICAL :: LADV                 ! Field advected or not
  LOGICAL :: LREQIN               ! Field required in input
  LOGICAL :: LGPINGP              ! GP field input as GP
  LOGICAL :: LGP                  ! Field exists and of grid-point type
  LOGICAL :: LSP                  ! Field exists and of spectral type
  LOGICAL :: LCDERS               ! Derivatives required (spectral only)
  LOGICAL :: LACTIVE              ! Field in use
  LOGICAL :: LT9                  ! Field in t-dt GFL
  LOGICAL :: LT1                  ! Field in t+dt GFL
  LOGICAL :: LT5                  ! Field in trajectory GFL
  LOGICAL :: LSLP                 ! Field in S.L. physics GFL
! LAM specific attributes (Arome/Aladin)
  LOGICAL :: LADJUST0             ! True if field is thermodynamically adjusted at t
                                  ! (immediatly after inverse spectral transforms)
  LOGICAL :: LADJUST1             ! True if field is thermodynamically adjusted at t+dt
                                  ! (after SL interpolations and NL residuals)
  LOGICAL :: LCOUPLING            ! True if field is coupled by Davies relaxation
  LOGICAL :: LBIPER               ! True if field must be biperiodised inside the transforms
! End LAM specific attributes (Arome/Aladin)
  CHARACTER(LEN=10) :: CSLINT     ! S.L interpolaion "type"
  INTEGER_M :: MP                 ! Basic field "pointer"
  INTEGER_M :: MPL                ! zonal derivative "pointer"
  INTEGER_M :: MPM                ! Meridional derivative "pointer"
  INTEGER_M :: MP9                ! Basic field "pointer" t-dt
  INTEGER_M :: MP1                ! Basic field "pointer" t+dt
  INTEGER_M :: MP5                ! Basic field "pointer" trajectory
  INTEGER_M :: MP5L               ! zonal derivative "pointer" trajectory
  INTEGER_M :: MP5M               ! Meridional derivative "pointer" trajectory
  INTEGER_M :: MPSLP              ! Basic field "pointer" S.L physics
  INTEGER_M :: MPSP               ! Basic field "pointer" spectral space
  INTEGER_M :: MP_SPL             ! Basic field "pointer" spline interpolation

  TYPE(TYPE_GFL_COMP),POINTER :: PREVIOUS ! Pointer to previously def. field

END TYPE TYPE_GFL_COMP

TYPE TYPE_GFL_NAML ! Individual field descriptor for namelist input

  CHARACTER(LEN=16) :: CNAME      ! ARPEGE field name 
  INTEGER_M :: IGRBCODE           ! GRIB code
  LOGICAL :: LADV                 ! Field advected or not
  LOGICAL :: LREQIN               ! Field required in input
  LOGICAL :: LGPINGP              ! GP field input as GP
  LOGICAL :: LGP                  ! Field exists and of grid-point type
  LOGICAL :: LSP                  ! Field exists and of spectral type
  LOGICAL :: LCDERS               ! Derivatives required (spectral only)
  LOGICAL :: LT9                  ! Field in t-dt GFL
  LOGICAL :: LT1                  ! Field in t+dt GFL
  LOGICAL :: LT5                  ! Field in trajectory GFL
  LOGICAL :: LSLP                 ! Field in S.L. physics GFL
  LOGICAL :: LCOUPLING            ! True if field is coupled by Davies relaxation

  CHARACTER(LEN=10) :: CSLINT     ! S.L interpolaion "type"

END TYPE TYPE_GFL_NAML


!-------------------------------------------------------------------------
END MODULE TYPE_GFLS
