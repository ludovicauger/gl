MODULE YOMDIM

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays

! === COLLOCATION GRID OF THE DYNAMICS ========================================

! NDGLG  : number of rows of latitudes
! NDGLL  : number of rows of latitudes for which this process is
!          performing Fourier Space calculations
! NDGNH  : number of rows in the northern hemisphere
! NDGSUR : number of additional rows at each pole for horizontal
!          interpolations.
! NDGSAG = -NDGSUR+1
! NDGSAL = Local version of NDGSAG.
! NDGSAH = 1-YRSL%NSLWIDE in DM version.
! NDGSAFPH=1-YRFP%NSLWIDE in DM version.
! NDGENG = NDGLG+NDGSUR
! NDGENL = Number of latitude rows for which this process has grid
!          point calculations to perform.
! NDGENH = NDGENL+YRSL%NSLWIDE in DM version.
! NDGENFPH=NDGENL+YRFP%NSLWIDE in DM version.
! NDGUNG : first row of the area of interest in Aladin
!        = NDGSAG in the global model
! NDGUXG : last  row of the area of interest in Aladin
!        = NDGENG in the global model
! NDGUNL : local first row in C+I zone in distributed memory Aladin
! NDGUXL : local last row in C+I zone in distributed memory Aladin
! NDLON  : length of a row of latitude near equator
! NDSUR1 : over dimensioning of NDLON for technical reasons (at least 2)
! NSTENCILWIDE : max stencil width / 2, default = 2
! NDLSUR = NDLON+NDSUR1
! NDLSM  = NDLSUR-1
! NDLUNG : first meridian of the area of interest in Aladin
!        = 1 in the global model
! NDLUXG : last  meridian of the area of interest in Aladin
!        = NDLON in the global model
! NDLUNL : local first meridian in C+I zone in distributed memory Aladin
! NDLUXL : local last meridian in C+I zone in distributed memory Aladin
! NPROMA : working dimension for grid-point computations
! NPROMA9: working dimension for grid-point computations specifically at t9
! NPROMM : working dimension for Meteo-France physics computations
! NPROMM9 : working dimension for Meteo-France physics computations specifically at t9
! NPROMNH: working dimension for arrays used only in the non hydrostatic model
! NPROMNH9: working dimension for t9 arrays used only in the non hydrostatic model
! NPROMVC: working dimension for t0 or t1 g.p. arrays used only when LVERCOR=T
! NPROMVC9: working dimension for t9 g.p. arrays used only when LVERCOR=T 
! NPROMDLW : working dimension for some g.p. arrays used only when LRWSDLW=T
! NPROMDLR : working dimension for some g.p. arrays used only when LRWSDLR=T
! NPROMDLR2: working dimension for some g.p. arrays used only when LRWSDLR2=T
! NPROMDLG : working dimension for some g.p. arrays used only when LRWSDLG=T
! NGPBLKS: number of grid point NPROMA-blocks.
! LOPTPROMA : .TRUE. NPROMA will be optimised
!           : .FALSE. NPROMA will not be optimised (forced by
!           : negative NPROMA in namelist)

INTEGER(KIND=JPIM) :: NDGLG
INTEGER(KIND=JPIM) :: NDGLL
INTEGER(KIND=JPIM) :: NDGNH
INTEGER(KIND=JPIM) :: NDGSUR
INTEGER(KIND=JPIM) :: NDGSAG
INTEGER(KIND=JPIM) :: NDGSAL
INTEGER(KIND=JPIM) :: NDGSAH
INTEGER(KIND=JPIM) :: NDGSAFPH
INTEGER(KIND=JPIM) :: NDGENG
INTEGER(KIND=JPIM) :: NDGENL
INTEGER(KIND=JPIM) :: NDGENH
INTEGER(KIND=JPIM) :: NDGENFPH
INTEGER(KIND=JPIM) :: NDGUNG
INTEGER(KIND=JPIM) :: NDGUXG
INTEGER(KIND=JPIM) :: NDGUNL
INTEGER(KIND=JPIM) :: NDGUXL
INTEGER(KIND=JPIM) :: NDLON
INTEGER(KIND=JPIM) :: NDSUR1
INTEGER(KIND=JPIM) :: NSTENCILWIDE
INTEGER(KIND=JPIM) :: NDLSUR
INTEGER(KIND=JPIM) :: NDLSM
INTEGER(KIND=JPIM) :: NDLUNG
INTEGER(KIND=JPIM) :: NDLUXG
INTEGER(KIND=JPIM), POINTER :: NDLUNL(:,:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NDLUXL(:,:) => NULL()
INTEGER(KIND=JPIM) :: NPROMA
INTEGER(KIND=JPIM) :: NPROMA9
INTEGER(KIND=JPIM) :: NPROMM
INTEGER(KIND=JPIM) :: NPROMM9
INTEGER(KIND=JPIM) :: NPROMNH
INTEGER(KIND=JPIM) :: NPROMNH9
INTEGER(KIND=JPIM) :: NPROMVC
INTEGER(KIND=JPIM) :: NPROMVC9
INTEGER(KIND=JPIM) :: NPROMDLW
INTEGER(KIND=JPIM) :: NPROMDLR
INTEGER(KIND=JPIM) :: NPROMDLR2
INTEGER(KIND=JPIM) :: NPROMDLG
INTEGER(KIND=JPIM) :: NGPBLKS
LOGICAL :: LOPTPROMA

! === SPECTRAL SPACE ==========================================================

! NSMAX  : truncation order
! NMSMAX  : truncation order in longitude
! NVARMAX: truncation order in 3d-var distributed direction
!          this is a priori longitude, so that nvarmax = nsmax in Arp/IFS
!          and nvarmax = nmsmax in Aladin
! NSEFRE : number of degrees of freedom in the spectral space
! NSPECG : number of complex spectral coefficients (global)
! NSPEC2G = 2*NSPECG
! NSPEC  : number of complex spectral coefficients (local, i.e. on this PE)
! NSPEC2 = 2*NSPEC
! NSPEC2MX : maximun NSPEC2 among all PEs
! NTCMAX : truncation order for transmission coefficients.
! NCMAX  : upper trunc. order for dilatation matrices (used in TRAGEO, fullpos)

INTEGER(KIND=JPIM) :: NSMAX
INTEGER(KIND=JPIM) :: NMSMAX
INTEGER(KIND=JPIM) :: NVARMAX
INTEGER(KIND=JPIM) :: NSEFRE
INTEGER(KIND=JPIM) :: NSPECG
INTEGER(KIND=JPIM) :: NSPEC2G
INTEGER(KIND=JPIM) :: NSPEC
INTEGER(KIND=JPIM) :: NSPEC2
INTEGER(KIND=JPIM) :: NSPEC2MX
INTEGER(KIND=JPIM) :: NTCMAX
INTEGER(KIND=JPIM) :: NCMAX

! === DISTRIBUTED MEMORY DIMENSIONS ===========================================

! NUMP  :  Number of spectral waves handled by this processor
! NUMCP :  Same as NUMP, but related to NCMAX

INTEGER(KIND=JPIM) :: NUMP
INTEGER(KIND=JPIM) :: NUMCP

!     ------------------------------------------------------------------

TYPE :: TYPE_YOMDIM 
PRIVATE
INTEGER(KIND=JPIM) :: NDGLG
INTEGER(KIND=JPIM) :: NDGLL
INTEGER(KIND=JPIM) :: NDGNH
INTEGER(KIND=JPIM) :: NDGSUR
INTEGER(KIND=JPIM) :: NDGSAG
INTEGER(KIND=JPIM) :: NDGSAL
INTEGER(KIND=JPIM) :: NDGSAH
INTEGER(KIND=JPIM) :: NDGSAFPH
INTEGER(KIND=JPIM) :: NDGENG
INTEGER(KIND=JPIM) :: NDGENL
INTEGER(KIND=JPIM) :: NDGENH
INTEGER(KIND=JPIM) :: NDGENFPH
INTEGER(KIND=JPIM) :: NDGUNG
INTEGER(KIND=JPIM) :: NDGUXG
INTEGER(KIND=JPIM) :: NDGUNL
INTEGER(KIND=JPIM) :: NDGUXL
INTEGER(KIND=JPIM) :: NDLON
INTEGER(KIND=JPIM) :: NDSUR1
INTEGER(KIND=JPIM) :: NSTENCILWIDE
INTEGER(KIND=JPIM) :: NDLSUR
INTEGER(KIND=JPIM) :: NDLSM
INTEGER(KIND=JPIM) :: NDLUNG
INTEGER(KIND=JPIM) :: NDLUXG
INTEGER(KIND=JPIM), POINTER :: NDLUNL(:,:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NDLUXL(:,:) => NULL()
INTEGER(KIND=JPIM) :: NPROMA
INTEGER(KIND=JPIM) :: NPROMM
INTEGER(KIND=JPIM) :: NPROMNH
INTEGER(KIND=JPIM) :: NPROMVC
INTEGER(KIND=JPIM) :: NPROMDLW
INTEGER(KIND=JPIM) :: NPROMDLR
INTEGER(KIND=JPIM) :: NPROMDLR2
INTEGER(KIND=JPIM) :: NPROMDLG
INTEGER(KIND=JPIM) :: NGPBLKS
LOGICAL :: LOPTPROMA

INTEGER(KIND=JPIM) :: NSMAX
INTEGER(KIND=JPIM) :: NMSMAX
INTEGER(KIND=JPIM) :: NVARMAX
INTEGER(KIND=JPIM) :: NSEFRE
INTEGER(KIND=JPIM) :: NSPECG
INTEGER(KIND=JPIM) :: NSPEC2G
INTEGER(KIND=JPIM) :: NSPEC
INTEGER(KIND=JPIM) :: NSPEC2
INTEGER(KIND=JPIM) :: NSPEC2MX
INTEGER(KIND=JPIM) :: NTCMAX
INTEGER(KIND=JPIM) :: NCMAX

INTEGER(KIND=JPIM) :: NUMP
INTEGER(KIND=JPIM) :: NUMCP
END TYPE TYPE_YOMDIM

!     ------------------------------------------------------------------

CONTAINS

SUBROUTINE SET_YOMDIM(T)
  
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YOMDIM), INTENT(IN) :: T

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  IF (LHOOK) CALL DR_HOOK('YOMDIM:SET_YOMDIM',0,ZHOOK_HANDLE)

  NDGLG         = T%NDGLG
  NDGLL         = T%NDGLL
  NDGNH         = T%NDGNH
  NDGSUR        = T%NDGSUR
  NDGSAG        = T%NDGSAG
  NDGSAL        = T%NDGSAL
  NDGSAH        = T%NDGSAH
  NDGSAFPH      = T%NDGSAFPH
  NDGENG        = T%NDGENG
  NDGENL        = T%NDGENL
  NDGENH        = T%NDGENH
  NDGENFPH      = T%NDGENFPH
  NDGUNG        = T%NDGUNG
  NDGUXG        = T%NDGUXG
  NDGUNL        = T%NDGUNL
  NDGUXL        = T%NDGUXL
  NDLON         = T%NDLON
  NDSUR1        = T%NDSUR1
  NSTENCILWIDE  = T%NSTENCILWIDE
  NDLSUR        = T%NDLSUR
  NDLSM         = T%NDLSM
  NDLUNG        = T%NDLUNG
  NDLUXG        = T%NDLUXG
  NDLUNL       => T%NDLUNL
  NDLUXL       => T%NDLUXL 
  NPROMA        = T%NPROMA
  NPROMM        = T%NPROMM
  NPROMNH       = T%NPROMNH
  NPROMVC       = T%NPROMVC
  NPROMDLW      = T%NPROMDLW
  NPROMDLR      = T%NPROMDLR
  NPROMDLR2     = T%NPROMDLR2
  NPROMDLG      = T%NPROMDLG
  NGPBLKS       = T%NGPBLKS
  LOPTPROMA     = T%LOPTPROMA

  NSMAX         = T%NSMAX
  NMSMAX        = T%NMSMAX
  NVARMAX       = T%NVARMAX
  NSEFRE        = T%NSEFRE
  NSPECG        = T%NSPECG
  NSPEC2G       = T%NSPEC2G
  NSPEC         = T%NSPEC
  NSPEC2        = T%NSPEC2
  NSPEC2MX      = T%NSPEC2MX
  NTCMAX        = T%NTCMAX
  NCMAX         = T%NCMAX

  NUMP          = T%NUMP
  NUMCP         = T%NUMCP

  IF (LHOOK) CALL DR_HOOK('YOMDIM:SET_YOMDIM',1,ZHOOK_HANDLE)

END SUBROUTINE SET_YOMDIM

!     ------------------------------------------------------------------

SUBROUTINE SAVE_YOMDIM(T)
  
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YOMDIM), INTENT(INOUT) :: T

  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  
  IF (LHOOK) CALL DR_HOOK('YOMDIM:SAVE_YOMDIM',0,ZHOOK_HANDLE)

  T%NDGLG         = NDGLG
  T%NDGLL         = NDGLL
  T%NDGNH         = NDGNH
  T%NDGSUR        = NDGSUR
  T%NDGSAG        = NDGSAG
  T%NDGSAL        = NDGSAL
  T%NDGSAH        = NDGSAH
  T%NDGSAFPH      = NDGSAFPH
  T%NDGENG        = NDGENG
  T%NDGENL        = NDGENL
  T%NDGENH        = NDGENH
  T%NDGENFPH      = NDGENFPH
  T%NDGUNG        = NDGUNG
  T%NDGUXG        = NDGUXG
  T%NDGUNL        = NDGUNL
  T%NDGUXL        = NDGUXL
  T%NDLON         = NDLON
  T%NDSUR1        = NDSUR1
  T%NSTENCILWIDE  = NSTENCILWIDE
  T%NDLSUR        = NDLSUR
  T%NDLSM         = NDLSM
  T%NDLUNG        = NDLUNG
  T%NDLUXG        = NDLUXG
  T%NDLUNL       => NDLUNL
  T%NDLUXL       => NDLUXL 
  T%NPROMA        = NPROMA
  T%NPROMM        = NPROMM
  T%NPROMNH       = NPROMNH
  T%NPROMVC       = NPROMVC
  T%NPROMDLW      = NPROMDLW
  T%NPROMDLR      = NPROMDLR
  T%NPROMDLR2     = NPROMDLR2
  T%NPROMDLG      = NPROMDLG
  T%NGPBLKS       = NGPBLKS
  T%LOPTPROMA     = LOPTPROMA

  T%NSMAX         = NSMAX
  T%NMSMAX        = NMSMAX
  T%NVARMAX       = NVARMAX
  T%NSEFRE        = NSEFRE
  T%NSPECG        = NSPECG
  T%NSPEC2G       = NSPEC2G
  T%NSPEC         = NSPEC
  T%NSPEC2        = NSPEC2
  T%NSPEC2MX      = NSPEC2MX
  T%NTCMAX        = NTCMAX
  T%NCMAX         = NCMAX

  T%NUMP          = NUMP
  T%NUMCP         = NUMCP

  IF (LHOOK) CALL DR_HOOK('YOMDIM:SAVE_YOMDIM',1,ZHOOK_HANDLE)

END SUBROUTINE SAVE_YOMDIM

END MODULE YOMDIM
