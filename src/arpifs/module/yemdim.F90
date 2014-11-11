MODULE YEMDIM

USE PARKIND1, ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays (YEMDIM)

!   NSECPLG: dimension for the Laplace operator

!*    Width of coupling/relaxation belts

!   NBZONG : half-difference between the size of C+I and C zone in meridional direction
!   NBZONL : half-difference between the size of C+I and C zone in zonal direction

!   NNOEXTZX : Number of points of the extension zone in X direction 
!               eliminated from the grid-point representation
!   NNOEXTZY : Number of rows in Y direction eliminated from 
!               the grid-point representation

!   NISNAX : zonal limit wavenumbers within the ellipse
!   NISMAX : meridional limit wavenumbers within the ellipse

!   LBIPINCI  : Boyd coupling business (...)
!   NBIPINCIX : Boyd coupling business (...)
!   NBIPINCIY : Boyd coupling business (...)

!*    Key to be moved out (in YOMOPH or so ?)

!   NEDOM  : key: options for file ALADIN :
!                        -1 --- Gridpoint file
!                         1 --- Spectral file (Aladin standard)

INTEGER(KIND=JPIM) :: NSECPLG
INTEGER(KIND=JPIM) :: NBZONG
INTEGER(KIND=JPIM) :: NBZONL
INTEGER(KIND=JPIM) :: NNOEXTZG
INTEGER(KIND=JPIM) :: NNOEXTZL
INTEGER(KIND=JPIM), POINTER :: NISMAX(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NISNAX(:) => NULL()
LOGICAL :: LBIPINCI
INTEGER(KIND=JPIM) :: NBIPINCIX
INTEGER(KIND=JPIM) :: NBIPINCIY

INTEGER(KIND=JPIM) :: NEDOM

TYPE :: TYPE_YEMDIM
PRIVATE
INTEGER(KIND=JPIM) :: NSECPLG
INTEGER(KIND=JPIM) :: NBZONG
INTEGER(KIND=JPIM) :: NBZONL
INTEGER(KIND=JPIM) :: NNOEXTZG
INTEGER(KIND=JPIM) :: NNOEXTZL
INTEGER(KIND=JPIM), POINTER :: NISMAX(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NISNAX(:) => NULL()
LOGICAL :: LBIPINCI
INTEGER(KIND=JPIM) :: NBIPINCIX
INTEGER(KIND=JPIM) :: NBIPINCIY
END TYPE TYPE_YEMDIM

CONTAINS

SUBROUTINE SET_YEMDIM(T)
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YEMDIM), INTENT(IN) :: T
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YEMDIM:SET_YEMDIM',0,ZHOOK_HANDLE)

  NSECPLG       = T%NSECPLG
  NBZONG        = T%NBZONG
  NBZONL        = T%NBZONL
  NNOEXTZG      = T%NNOEXTZG
  NNOEXTZL      = T%NNOEXTZL
  NISMAX       => T%NISMAX
  NISNAX       => T%NISNAX
  LBIPINCI      = T%LBIPINCI
  NBIPINCIX     = T%NBIPINCIX
  NBIPINCIY     = T%NBIPINCIY

  IF (LHOOK) CALL DR_HOOK('YEMDIM:SET_YEMDIM',1,ZHOOK_HANDLE)
END SUBROUTINE SET_YEMDIM

SUBROUTINE SAVE_YEMDIM(T)
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YEMDIM), INTENT(INOUT) :: T
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YEMDIM:SAVE_YEMDIM',0,ZHOOK_HANDLE)

  T%NSECPLG     = NSECPLG
  T%NBZONG      = NBZONG
  T%NBZONL      = NBZONL
  T%NNOEXTZG    = NNOEXTZG
  T%NNOEXTZL    = NNOEXTZL
  T%NISMAX     => NISMAX
  T%NISNAX     => NISNAX
  T%LBIPINCI    = LBIPINCI
  T%NBIPINCIX   = NBIPINCIX
  T%NBIPINCIY   = NBIPINCIY

  IF (LHOOK) CALL DR_HOOK('YEMDIM:SAVE_YEMDIM',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_YEMDIM

!     ------------------------------------------------------------------
END MODULE YEMDIM
