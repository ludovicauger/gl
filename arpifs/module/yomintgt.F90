!########################
   MODULE YOMINTGT
!########################

USE PARKIND1, ONLY :JPIM , JPRB

IMPLICIT NONE
SAVE

CONTAINS

!     ##################################
!      FUNCTION INTGTRAP(PABSX,PORDY,KNUM)
      REAL FUNCTION INTGTRAP(PABSX,PORDY,KNUM)
!     ##################################

!!
!!
!!
!!    PURPOSE
!!    -------
!         The purpose of this funtion is to compute an integration of
!     a tabulated function by a trapezoidal rule (unequally spaced)

!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!      NONE
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      None
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!      Eric Wattrelot * CNRM/GMAP/OBS *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     28/09/06

!*       0. DECLARATIONS
!           ------------
!*       0.1 declarations of arguments 

INTEGER(KIND=JPIM), INTENT(IN)       :: KNUM 
REAL(KIND=JPRB), INTENT(IN)          :: PABSX(KNUM), PORDY(KNUM) 

!*       0.2 declarations of local variables

INTEGER(KIND=JPIM)        :: JJ ! Loop index
REAL(KIND=JPRB)           :: ZINTGTRAP

ZINTGTRAP = 0.0_JPRB
DO JJ = 1 , KNUM-1
   ZINTGTRAP = ZINTGTRAP + (PABSX(JJ+1)-PABSX(JJ))*(PORDY(JJ+1)+PORDY(JJ))
ENDDO

INTGTRAP = 0.5_JPRB * ZINTGTRAP

END FUNCTION  INTGTRAP

END MODULE YOMINTGT
