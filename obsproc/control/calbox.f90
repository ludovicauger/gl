SUBROUTINE CALBOX(PLAT,PLON,KBOX)

!**** SUBROUTNE CALBOX - MODEL BOX CALCULATION

!        D. VASILJEVIC     ECMWF     09/05/1985

!**   PURPOSE
!     -------

!        MODEL BOX CALCULATION FOR EACH OBSERVATION

!**   INTERFACE
!     ---------

!        CALL CALBOX(PLAT,PLON,KBOX)
!     WHERE PLAT  = OBSERVATION LATITUDE
!           PLON  = OBSERVATION LONGITUDE
!           KBOX  = MODEL BOX

!        CALBOX IS CALLED BY SUBROUTINE REATOV

!**   METHOD
!     ------

!        HAVING MODEL RESOLUTION DEFINED AND KNOWN OBSERVATION CO-
!     -ORDINATES, CORRESPONDING MODEL BOX IS FOUND.  MODEL BOX NUMBER
!     CONTAINS TWO INFORMATIONS:
!           MODELBOX  =  MODELROW*1000 + (MODEL BOX AT THAT ROW)
!     CALCULATED MODEL BOX IS THEN REPLACED INTO THE AOF REPORT IN
!     PLACE OF ANAL. BOX NUMBER.

!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMOCMA  , ONLY : NLATM
USE YOMMDL   , ONLY : NLON     ,ALAT     ,WLONM    ,ELONM
USE YOMNUMC  , ONLY : EPSMAC

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBOX

!     DUMMY REAL SCALARS
REAL_B :: PLAT
REAL_B :: PLON


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBOX, IROW, JSEAR

!     LOCAL REAL SCALARS
REAL_B :: ZDIST, ZLAT, ZLON, ZRESOL, ZSUM



!-----------------------------------------------------------------------


!        1.       MODEL ROW AND BOX CALCULATION
!                 -----------------------------


!*          1.1   OBSERVATION COORDINATES

IF(PLON > 180._JPRB)     THEN
  PLON = PLON - 360._JPRB
ENDIF

ZLAT=MIN(90._JPRB, MAX(-90._JPRB,PLAT))
ZLON=MIN(180._JPRB, MAX(-180._JPRB,PLON))

IF(ZLON < _ZERO_)     THEN
  ZLON=ZLON+360._JPRB
ENDIF
ZLON         =  ZLON + EPSMAC

!*          1.2   MODEL ROW

ZDIST    =     ALAT  (1) - ZLAT
ZSUM     =     _ZERO_
DO JSEAR  =     1   ,   NLATM+1
  IROW     =    JSEAR
!     ZRESOL   =    (ELONM (JSEAR) - WLONM (JSEAR)) /
!    &              FLOAT(NLON  (JSEAR)-1)
  ZRESOL   =    (ELONM (JSEAR+1) - WLONM (JSEAR+1)) /&
   &REAL(NLON  (JSEAR+1)-1,JPRB)
  IBOX     =    INT(ZLON  /ZRESOL *(_ONE_+EPSMAC) ) + 1
  ZSUM     =   ZSUM + (ALAT  (JSEAR)-ALAT  (JSEAR+1))
  IF(ZDIST  < ZSUM  )                               GO TO 130
ENDDO

!*          1.3   FORM MODEL BOX NUMBER

130 CONTINUE
KBOX     =     IROW*1000 + IBOX

!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE CALBOX


