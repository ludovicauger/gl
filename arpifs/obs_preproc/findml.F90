SUBROUTINE FINDML(PCMPPP,KMODLE,PDIFF)

!**** SUBROUTINE FINDML - FIND CLOSEST QUASI MODEL PRESSURE LEVEL

!          LARS ISAKSEN    ECMWF          15/AUG/2000
!         (BASED ON FINDL BY HEIKKI JARVINEN)

!*    PURPOSE
!     -------

!        FIND CLOSEST PRESSURE LEVEL BASED ON STANDARD ATMOSPHERE FOR 
!        MODEL LEVELS OVER FLAT TERRAIN. THIS WILL APPROXIMATELY THIN
!        THE DATA TO MAXIMUM ONE OBSERVATION PER MODEL LEVEL BELOW 50 hPA

!**   INTERFACE
!     ---------

!     ***CALL FINDML(PCMPPP,KMODLE,PDIFF)
!     WHERE PCMPPP = GIVEN PRESSURE OF OBSERVATION (IN PASCALS)
!           KMODLE = INDEX OF CLOSEST MODEL PRESSURE LEVEL
!           PDIFF  = DISTANCE TO THIS STD- LEVEL (IN PASCALS)

!        FINDML IS CALLED BY SUBROUTINE LEVEL

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMSTA   , ONLY : STPRE

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMPPP 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KMODLE 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFF 
INTEGER(KIND=JPIM) :: J

REAL(KIND=JPRB) :: ZDIFF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!     ------------------------------------------------------------------

!        2.       FIND CLOSEST QUASI MODEL LEVEL AND DISTANCE TO IT
!                 -------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FINDML',0,ZHOOK_HANDLE)
KMODLE = 1
PDIFF  = ABS(PCMPPP - STPRE(1))
DO J = 2, NFLEVG
  ZDIFF = ABS(PCMPPP - STPRE(J))
  IF(ZDIFF <= PDIFF) THEN
    PDIFF  = ZDIFF
    KMODLE = J
  ENDIF
ENDDO
!*
!     ------------------------------------------------------------------

!        3.       RETURN
!                 ------
IF (LHOOK) CALL DR_HOOK('FINDML',1,ZHOOK_HANDLE)
END SUBROUTINE FINDML

