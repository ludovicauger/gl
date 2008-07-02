MODULE YOMINTGT

USE PARKIND1  ,ONLY : JPIM , JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
SAVE

CONTAINS

REAL FUNCTION INTGTRAP(PABSX,PORDY,KNUM)

!    PURPOSE
!    -------
!     The purpose of this funtion is to compute an integration of
!     a tabulated function by a trapezoidal rule (unequally spaced)

!**  METHOD
!    ------

!    EXTERNAL
!    --------
!      NONE

!    IMPLICIT ARGUMENTS
!    ------------------
!      None

!    REFERENCE
!    ---------
      

!    AUTHOR
!    ------
!      Eric Wattrelot * CNRM/GMAP/OBS *

!    MODIFICATIONS
!    -------------
!      Original     28/09/06



INTEGER(KIND=JPIM), INTENT(IN)       :: KNUM 
REAL(KIND=JPRB), INTENT(IN)          :: PABSX(KNUM), PORDY(KNUM) 

INTEGER(KIND=JPIM)        :: JJ ! Loop index
REAL(KIND=JPRB)           :: ZINTGTRAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('INTGTRAP',0,ZHOOK_HANDLE)

ZINTGTRAP = 0.0_JPRB
DO JJ = 1 , KNUM-1
   ZINTGTRAP = ZINTGTRAP + (PABSX(JJ+1)-PABSX(JJ))*(PORDY(JJ+1)+PORDY(JJ))
ENDDO

INTGTRAP = 0.5_JPRB * ZINTGTRAP

IF (LHOOK) CALL DR_HOOK('INTGTRAP',1,ZHOOK_HANDLE)

END FUNCTION  INTGTRAP

END MODULE YOMINTGT
