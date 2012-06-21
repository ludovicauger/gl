MODULE TYPE_GFLS

USE PARKIND1  ,ONLY : JPIM    

IMPLICIT NONE
SAVE

!-------------------------------------------------------------------------
! Derived types for describing the GFL structure. The descriptors themselves
! (YGFL and YGFLC) can be found in module yom_ygfl.F90.
!-------------------------------------------------------------------------
! Modifications:
! 03/07/09 C. Fischer - add Arome/Aladin attributes
! 03/10/01 C. Moussy  - add Arome/Aladin attributes coupling
! 03/10/31 M. Tudor   - add physics tendencies for predictor-corrector
! 2004-Nov F. Vana    - update of CSLINT attribute
! 20-Feb-2005 Vivoda  - 3TL Eul PC scheme (GFLPC)
 
TYPE TYPE_GFLD
! Overall descriptor,dimensioning etc.
INTEGER(KIND=JPIM) :: NUMFLDS          ! Number of GFL fields
INTEGER(KIND=JPIM) :: NDERS            ! Number of horizontal derivatives fields
INTEGER(KIND=JPIM) :: NUMSPFLDS        ! Number of spectrally represented GFL fields
INTEGER(KIND=JPIM) :: NUMGPFLDS        ! Number of grid-point GFL fields
INTEGER(KIND=JPIM) :: NUMFLDS9         ! Number of GFL fields in (t-dt) part
INTEGER(KIND=JPIM) :: NUMFLDS1         ! Number of GFL fields in (t+dt) array
INTEGER(KIND=JPIM) :: NUMSPFLDS1       ! Number of spectrally represented GFL fields (t+dt)
INTEGER(KIND=JPIM) :: NUMFLDS5         ! Number of GFL fields (trajectory)
INTEGER(KIND=JPIM) :: NUMFLDSPHY       ! Number of GFL fields (phys.)
INTEGER(KIND=JPIM) :: NUMFLDS_SPL      ! Number of GFL fields (S.L. spline interpolation)
INTEGER(KIND=JPIM) :: NUMFLDS_SL1      ! Number of GFL fields in S.L. buffer 1
INTEGER(KIND=JPIM) :: NUMSPFLDSJB      ! Number of spectrally represented GFL fields (JB)
INTEGER(KIND=JPIM) :: NUMFLDSPC        ! Number of GFL fields (predictor/corrector)
INTEGER(KIND=JPIM) :: NDIM             ! Dimension of main array holding GFL fields(GFL)
INTEGER(KIND=JPIM) :: NUMFLDSPT        ! Number of GFL fields (phy. tend.)
INTEGER(KIND=JPIM) :: NDIM0            ! Dimension of t0 part of GFL
INTEGER(KIND=JPIM) :: NDIM9            ! Dimension of t-dt part of GFL
INTEGER(KIND=JPIM) :: NDIM1            ! Dimension of t+dt array (GFLT1)
INTEGER(KIND=JPIM) :: NDIM5            ! Dimension of traj. GFL array (GFL5)
INTEGER(KIND=JPIM) :: NDIMSLP          ! Diminsion of S.L. phys. GFL array (GFLSLP)
INTEGER(KIND=JPIM) :: NDIM_SPL         ! Dim. of arrays holding GFL fields (S.L.spline int.)
INTEGER(KIND=JPIM) :: NDIMPT           ! Dimension of phy. tend. GFL array (GFLPT)
INTEGER(KIND=JPIM) :: NDIMPC           ! Dimension of iterative scheme auxiliary array (GFLPC)

END TYPE TYPE_GFLD

TYPE TYPE_GFL_COMP ! Individual field descriptor

CHARACTER(LEN=16) :: CNAME      ! ARPEGE field name 
INTEGER(KIND=JPIM) :: IGRBCODE           ! GRIB code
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
LOGICAL :: LPHY                 ! Field in physics GFL
LOGICAL :: LGPJB                ! JB field exists and of grid-point type
LOGICAL :: LSPJB                ! JB field exists and of spectral type
LOGICAL :: LPT                  ! Field in PC phy. tend. GFL (GFLPT)
LOGICAL :: LPC                  ! Field in predictor/corrector time stepping (GFLPC)
! LAM specific attributes (Arome/Aladin)
LOGICAL :: LADJUST0             ! True if field is thermodynamically adjusted at t
                                  ! (immediatly after inverse spectral transforms)
LOGICAL :: LADJUST1             ! True if field is thermodynamically adjusted at t+dt
                                  ! (after SL interpolations and NL residuals)
LOGICAL :: LCOUPLING            ! True if field is coupled by Davies relaxation
LOGICAL :: LBIPER               ! True if field must be biperiodised inside the transforms
! End LAM specific attributes (Arome/Aladin)
CHARACTER(LEN=12) :: CSLINT     ! S.L interpolaion "type"
INTEGER(KIND=JPIM) :: MP                 ! Basic field "pointer"
INTEGER(KIND=JPIM) :: MPL                ! zonal derivative "pointer"
INTEGER(KIND=JPIM) :: MPM                ! Meridional derivative "pointer"
INTEGER(KIND=JPIM) :: MP9                ! Basic field "pointer" t-dt
INTEGER(KIND=JPIM) :: MP1                ! Basic field "pointer" t+dt
INTEGER(KIND=JPIM) :: MP5                ! Basic field "pointer" trajectory
INTEGER(KIND=JPIM) :: MP5L               ! zonal derivative "pointer" trajectory
INTEGER(KIND=JPIM) :: MP5M               ! Meridional derivative "pointer" trajectory
INTEGER(KIND=JPIM) :: MPSLP              ! Basic field "pointer" physics
INTEGER(KIND=JPIM) :: MPSP               ! Basic field "pointer" spectral space
INTEGER(KIND=JPIM) :: MPSPJB             ! Basic field "pointer" spectral space JB
INTEGER(KIND=JPIM) :: MP_SPL             ! Basic field "pointer" spline interpolation
INTEGER(KIND=JPIM) :: MP_SL1             ! Basic field "pointer" in SLBUF1
INTEGER(KIND=JPIM) :: MPPT               ! Physics tendency "pointer"
INTEGER(KIND=JPIM) :: MPPC               ! Predictor/corrector auxiliary array "pointer"

TYPE(TYPE_GFL_COMP),POINTER :: PREVIOUS ! Pointer to previously def. field

END TYPE TYPE_GFL_COMP

TYPE TYPE_GFL_NAML ! Individual field descriptor for namelist input

CHARACTER(LEN=16) :: CNAME      ! ARPEGE field name 
INTEGER(KIND=JPIM) :: IGRBCODE           ! GRIB code
LOGICAL :: LADV                 ! Field advected or not
LOGICAL :: LREQIN               ! Field required in input
LOGICAL :: LGPINGP              ! GP field input as GP
LOGICAL :: LGP                  ! Field exists and of grid-point type
LOGICAL :: LSP                  ! Field exists and of spectral type
LOGICAL :: LCDERS               ! Derivatives required (spectral only)
LOGICAL :: LT9                  ! Field in t-dt GFL
LOGICAL :: LT1                  ! Field in t+dt GFL
LOGICAL :: LT5                  ! Field in trajectory GFL
LOGICAL :: LPHY                 ! Field with physics tendencies GFL
LOGICAL :: LPT                  ! Field in PC physics tendency GFLPT
LOGICAL :: LPC                  ! Field in predictor/corrector time stepping GFLPC
LOGICAL :: LCOUPLING            ! True if field is coupled by Davies relaxation

CHARACTER(LEN=12) :: CSLINT     ! S.L interpolaion "type"

END TYPE TYPE_GFL_NAML

!-------------------------------------------------------------------------
END MODULE TYPE_GFLS
