SUBROUTINE THIBOX(PLAT,PLON,PBSIZE,KBOX)

!**** SUBROUTINE THIBOX - BOX INDEX FOR SATELLITE DATA THINNING

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        THINNIG THE SATELLITE DATA REQUIRES A GEOGRAPHICALLY FIXED
!     NET OF BOXES. INDEX OF SUCH A BOX IS CALCULATED HERE.

!**   INTERFACE
!     ---------

!     ***CALL THIBOX(PLAT,PLON,PBSIZE,KBOX)
!     WHERE PLAT   = LATITUDE OF OBSERVATION IN RADIANS
!           PLON   = LONGITUDE OF OBSERVATION IN RADIANS
!           PBSIZE = BOX SIZE IN DEGREES
!           KBOX   = BOX INDEX

!        THIBOX IS CALLED BY SUBROUTINE THINN

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Erik Andersson, Mats Hamrud 06/10/97  - Baah.

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMANCS  , ONLY : RADIANS  ,RDEGREES

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBOX

!     DUMMY REAL SCALARS
REAL_B :: PBSIZE
REAL_B :: PLAT
REAL_B :: PLON


!     LOCAL INTEGER SCALARS
INTEGER_M :: IXC, IYC

!     LOCAL REAL SCALARS
REAL_B :: ZLAT, ZLON


!*
!     ------------------------------------------------------------------

!        1.       THINNING BOX INDEX
!                 ------------------

ZLAT = PLAT*RDEGREES
ZLON = PLON*RDEGREES
IF(ZLON > 180._JPRB) THEN
  ZLON=ZLON-360._JPRB
ENDIF
IYC  = INT(ZLAT/PBSIZE)
IXC  = MAX(INT(360._JPRB*COS(IYC*PBSIZE*RADIANS)/PBSIZE),1)
KBOX = (IYC+500)*1000 + INT(ZLON*IXC/360._JPRB) + 500

!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
RETURN
END SUBROUTINE THIBOX
