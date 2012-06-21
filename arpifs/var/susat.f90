SUBROUTINE SUSAT


!**** *SUSAT*   - INITIALIZE COMMON YOESAT

!     PURPOSE.
!     --------
!           INITIALIZE YOESAT, THE COMMON THAT CONTROLS THE
!           SIMULATION OF SATELLITE RADIANCES

!**   INTERFACE.
!     ----------
!        *CALL* *SUSAT

!        EXPLICIT ARGUMENTS :
!        --------------------
!            NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMON YOESAT

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE
!     "IN CORE MODEL"

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-12-15
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCST   , ONLY : RPI
USE YOESAT   , ONLY : NGEO     ,RGALT    ,RGNAD    ,RGNOR    ,&
            &RGSOU    ,RGWST    ,RGEAS    ,LGEOSE   ,LGEOSW   ,&
            &LGMS     ,LINDSA   ,LMTO


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: ISATEL, JSATEL

!     LOCAL REAL SCALARS
REAL_B :: ZDEGRAD


!*CALL COMDOC
!----------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


ISATEL=5
DO JSATEL = 1 , ISATEL
  RGALT(JSATEL) = _ZERO_
  RGNAD(JSATEL) = _ZERO_
  RGNOR(JSATEL) = _ZERO_
  RGSOU(JSATEL) = _ZERO_
  RGWST(JSATEL) = _ZERO_
  RGEAS(JSATEL) = _ZERO_
ENDDO

IF (NGEO /= 0) THEN

!      ----------------------------------------------------------------

!*       2.    MODIFY DEFAULT VALUES FOR THE VARIOUS GEO.SATELLITES
!              ----------------------------------------------------


  ISATEL = 0
  ZDEGRAD = RPI / 180._JPRB

  WRITE(UNIT=NULOUT,FMT='('' COMMON YOESAT '')')
  WRITE(UNIT=NULOUT,FMT='('' NGEO  = '',I1 )') NGEO
!      ----------------------------------------------------------------

!*       2.1   GOES EAST SATELLITE
!              -------------------


  IF (LGEOSE) THEN
    ISATEL = ISATEL + 1
    RGALT(ISATEL) = _ZERO_
    RGALT(ISATEL) = 35793000._JPRB
    RGNAD(ISATEL) = 285._JPRB * ZDEGRAD
    RGNOR(ISATEL) = +70._JPRB * ZDEGRAD
    RGSOU(ISATEL) = -70._JPRB * ZDEGRAD
    RGWST(ISATEL) = RGNAD(ISATEL) -70._JPRB * ZDEGRAD
    RGEAS(ISATEL) = RGNAD(ISATEL) +70._JPRB * ZDEGRAD
    WRITE(UNIT=NULOUT,FMT='('' LGOESE = '',L5 &
     &,'' ALTITUDE  ='',F10.0 &
     &,'' LONG.NADIR='',F9.6 &
     &,'' LIMFOV N. ='',F9.6 &
     &,'' S. ='',F9.6 &
     &,'' W. ='',F9.6 &
     &,'' E. ='',F9.6 &
     &)')&
     &LGEOSE,RGALT(ISATEL),RGNAD(ISATEL)&
     &,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
  ENDIF

!      ----------------------------------------------------------------

!*       2.2   GOES WEST SATELLITE
!              -------------------


  IF (LGEOSW) THEN
    ISATEL = ISATEL + 1
    RGALT(ISATEL) = _ZERO_
    RGALT(ISATEL) = 35793000._JPRB
    RGNAD(ISATEL) = 225._JPRB * ZDEGRAD
    RGNOR(ISATEL) = +70._JPRB * ZDEGRAD
    RGSOU(ISATEL) = -70._JPRB * ZDEGRAD
    RGWST(ISATEL) = RGNAD(ISATEL) -70._JPRB * ZDEGRAD
    RGEAS(ISATEL) = RGNAD(ISATEL) +70._JPRB * ZDEGRAD
    WRITE(UNIT=NULOUT,FMT='('' LGEOSW = '',L5 &
     &,'' ALTITUDE  ='',F10.0 &
     &,'' LONG.NADIR='',F9.6 &
     &,'' LIMFOV N. ='',F9.6 &
     &,'' S. ='',F9.6 &
     &,'' W. ='',F9.6 &
     &,'' E. ='',F9.6 &
     &)')&
     &LGEOSW,RGALT(ISATEL),RGNAD(ISATEL)&
     &,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
  ENDIF

!      ----------------------------------------------------------------

!*       2.3   G.M.S. SATELLITE
!              ----------------


  IF (LGMS) THEN
    ISATEL = ISATEL + 1
    RGALT(ISATEL) = _ZERO_
    RGALT(ISATEL) = 35793000._JPRB
    RGNAD(ISATEL) = 140._JPRB * ZDEGRAD
    RGNOR(ISATEL) = +70._JPRB * ZDEGRAD
    RGSOU(ISATEL) = -70._JPRB * ZDEGRAD
    RGWST(ISATEL) = RGNAD(ISATEL) -70._JPRB * ZDEGRAD
    RGEAS(ISATEL) = RGNAD(ISATEL) +70._JPRB * ZDEGRAD
    WRITE(UNIT=NULOUT,FMT='('' LGMS   = '',L5 &
     &,'' ALTITUDE  ='',F10.0 &
     &,'' LONG.NADIR='',F9.6 &
     &,'' LIMFOV N. ='',F9.6 &
     &,'' S. ='',F9.6 &
     &,'' W. ='',F9.6 &
     &,'' E. ='',F9.6 &
     &)')&
     &LGMS,RGALT(ISATEL),RGNAD(ISATEL)&
     &,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
  ENDIF

!      ----------------------------------------------------------------

!*       2.4   INDSAT SATELLITE
!              ----------------


  IF (LINDSA) THEN
    ISATEL = ISATEL + 1
    RGALT(ISATEL) = _ZERO_
    RGALT(ISATEL) = 35793000._JPRB
! ????      RGNAD(ISATEL) = 70. * ZDEGRAD
    RGNAD(ISATEL) = _ZERO_
    RGNOR(ISATEL) = +70._JPRB * ZDEGRAD
    RGSOU(ISATEL) = -70._JPRB * ZDEGRAD
    RGWST(ISATEL) = _ZERO_
    RGEAS(ISATEL) = _ZERO_
    WRITE(UNIT=NULOUT,FMT='('' LINDSA = '',L5 &
     &,'' ALTITUDE  ='',F10.0 &
     &,'' LONG.NADIR='',F9.6 &
     &,'' LIMFOV N. ='',F9.6 &
     &,'' S. ='',F9.6 &
     &,'' W. ='',F9.6 &
     &,'' E. ='',F9.6 &
     &)')&
     &LINDSA,RGALT(ISATEL),RGNAD(ISATEL)&
     &,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
  ENDIF

!      ----------------------------------------------------------------

!*       2.5   METEOSAT SATELLITE
!              ------------------


  IF (LMTO) THEN
    ISATEL = ISATEL + 1
    RGALT(ISATEL) = 35793000._JPRB
    RGNAD(ISATEL) = _ZERO_ * ZDEGRAD
    RGNOR(ISATEL) = +70._JPRB * ZDEGRAD
    RGSOU(ISATEL) = -70._JPRB * ZDEGRAD
    RGWST(ISATEL) = _TWO_ * RPI - 70._JPRB * ZDEGRAD
    RGEAS(ISATEL) = +70._JPRB * ZDEGRAD
    WRITE(UNIT=NULOUT,FMT='('' LMTO   = '',L5 &
     &,'' ALTITUDE  ='',F10.0 &
     &,'' LONG.NADIR='',F9.6 &
     &,'' LIMFOV N. ='',F9.6 &
     &,'' S. ='',F9.6 &
     &,'' W. ='',F9.6 &
     &,'' E. ='',F9.6 &
     &)')&
     &LMTO,RGALT(ISATEL),RGNAD(ISATEL)&
     &,RGNOR(ISATEL),RGSOU(ISATEL),RGWST(ISATEL),RGEAS(ISATEL)
  ENDIF

ENDIF

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE SUSAT
