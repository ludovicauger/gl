SUBROUTINE MODRL(KCURRPO,KCURLPO,PFAC)

!**** *VMODRL* - MODIFY REJECTION LIMIT FOR QUALITY CONTROL

!          HEIKKI JARVINEN      ECMWF       15/SEP/1995
!          DRASKO VASILJEVIC    ECMWF       21/10/1999

!*    PURPOSE
!     -------

!        MODIFY DATUM REJECTION LIMIT FOR QUALITY CONTROL

!*    INTERFACE
!     ---------

!*       CALL MODRL(KCURRPO,KCURLPO,PFAC)
!     WHERE KCURRPO = CURRENT REPORT POINTER
!           KCURLPO = CURRENT LEVEL POINTER
!           PFAC    = MODIFICATION FACTOR

!       MODRL IS CALLED FROM

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!*    MODIFICATIONS
!     -------------
!        H. Jarvinen 12 Dec 1996 : A modified subroutine call
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMTVRAD , ONLY : MNDZL    ,MDZLNH   ,MDZLNL
USE YOMCMHDR , ONLY : NRETTBP  ,NRETTOC  ,NARETBP  ,NARETOC
USE YOMDB    , ONLY : MOBHDR   ,ROBODY   ,MOBODY   ,&
               &      MDBOCH   ,MDBPPP   ,MDBPRL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURRPO, KCURLPO

!     DUMMY REAL SCALARS
REAL_B :: PFAC



REAL_B :: ZFAC(15)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAREA, ICMOCH, INDZL, ISOBT, JL

!     LOCAL REAL SCALARS
REAL_B :: ZBOTDZ, ZPRES, ZRLPR, ZTOPDZ


#include "fcobs.h"

!*    ------------------------------------------------------------------

!*       1.       INITIALIZE
!                 ----------

!*          1.0   INITIALIZE AND SETUP FACTORS

PFAC     = _ONE_

ZFAC( 1) = 0.7_JPRB
ZFAC( 2) = 0.9_JPRB
ZFAC( 3) = _ONE_
ZFAC( 4) = _ONE_
ZFAC( 5) = _ONE_
ZFAC( 6) = 0.6_JPRB
ZFAC( 7) = 0.2_JPRB

ZFAC( 8) = _ONE_
ZFAC( 9) = _ONE_
ZFAC(10) = _ONE_
ZFAC(11) = _ONE_
ZFAC(12) = _ONE_
ZFAC(13) = _ONE_
ZFAC(14) = _ONE_
ZFAC(15) = _ONE_

!*          1.1   AREA AND SUB-TYPE

ICMOCH = MOBHDR(KCURRPO,MDBOCH)
IAREA  = IBITS(ICMOCH,NARETBP,NARETOC)
ISOBT  = IBITS(ICMOCH,NRETTBP,NRETTOC)

!*          1.2   PRESSURE AND REFERENCE LEVEL PRESSURE

ZPRES = ROBODY(KCURLPO,MDBPPP)
ZRLPR = ROBODY(KCURLPO,MDBPRL)

!*          1.3   NUMBER OF DZ LAYERS

INDZL = MNDZL(ISOBT,IAREA)

!*          1.4   FIND PRESSURE BOUNDS

DO JL = 1,INDZL
  ZTOPDZ = REAL(MDZLNH(JL,ISOBT,IAREA),JPRB)
  ZBOTDZ = REAL(MDZLNL(JL,ISOBT,IAREA),JPRB)
  IF(ZTOPDZ == ZPRES .AND. ZBOTDZ == ZRLPR) THEN
    PFAC = ZFAC(JL)
    GOTO 2
  ENDIF
ENDDO

!*    ------------------------------------------------------------------

!*       2.       RETURN
!                 ------

2 CONTINUE
RETURN
END SUBROUTINE MODRL



