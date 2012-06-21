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


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMSTA   , ONLY : STPRE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KMODLE

!     DUMMY REAL SCALARS
REAL_B :: PCMPPP
REAL_B :: PDIFF


!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: ZDIFF


!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------
!*
!     ------------------------------------------------------------------

!        2.       FIND CLOSEST QUASI MODEL LEVEL AND DISTANCE TO IT
!                 -------------------------------------------------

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
RETURN
END SUBROUTINE FINDML


