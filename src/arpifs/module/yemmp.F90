MODULE YEMMP

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

!  ---------------------------------------------------------------------
!  C. Fischer : 99-06-11

!* store extra setup to perform distributed work along the efficient
!* wavenumber kstar in aladin 3d-var 

!  NEPROCN: number of the processor which possesses global kstar
!  NUEMP  : number of kstars treated in this processor
!  MYENS  : array containing those kstars (in 0:nsmax) treated in this proc
!  NUEMPP : array containing the number of kstars treated proc by proc
!  NEALLNS: array containing in a row the values of kstars proc by proc
!  NEPTRNS: pointer into neallns

INTEGER(KIND=JPIM), POINTER :: NEPROCN(:) => NULL()
INTEGER(KIND=JPIM) :: NUEMP
INTEGER(KIND=JPIM), POINTER :: MYENS(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NUEMPP(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NEALLNS(:) => NULL()
INTEGER(KIND=JPIM), POINTER :: NEPTRNS(:) => NULL()

TYPE :: TYPE_YEMMP
PRIVATE
  INTEGER(KIND=JPIM), POINTER :: NEPROCN(:) => NULL()
  INTEGER(KIND=JPIM) :: NUEMP
  INTEGER(KIND=JPIM), POINTER :: MYENS(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: NUEMPP(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: NEALLNS(:) => NULL()
  INTEGER(KIND=JPIM), POINTER :: NEPTRNS(:) => NULL()
END TYPE TYPE_YEMMP

CONTAINS

SUBROUTINE SET_YEMMP(T)
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YEMMP), INTENT(IN) :: T
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YEMMP:SET_YEMMP',0,ZHOOK_HANDLE)

  NEPROCN      => T%NEPROCN
  NUEMP         = T%NUEMP
  MYENS        => T%MYENS
  NUEMPP       => T%NUEMPP
  NEALLNS      => T%NEALLNS
  NEPTRNS      => T%NEPTRNS

  IF (LHOOK) CALL DR_HOOK('YEMMP:SET_YEMMP',1,ZHOOK_HANDLE)
END SUBROUTINE SET_YEMMP

SUBROUTINE SAVE_YEMMP(T)
  USE PARKIND1  ,ONLY : JPRB
  USE YOMHOOK,   ONLY : LHOOK, DR_HOOK
  IMPLICIT NONE

  TYPE(TYPE_YEMMP), INTENT(INOUT) :: T
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('YEMMP:SAVE_YEMMP',0,ZHOOK_HANDLE)

  T%NEPROCN      => NEPROCN
  T%NUEMP         = NUEMP
  T%MYENS        => MYENS
  T%NUEMPP       => NUEMPP
  T%NEALLNS      => NEALLNS
  T%NEPTRNS      => NEPTRNS

  IF (LHOOK) CALL DR_HOOK('YEMMP:SAVE_YEMMP',1,ZHOOK_HANDLE)
END SUBROUTINE SAVE_YEMMP

!  ---------------------------------------------------------------------
END MODULE YEMMP
