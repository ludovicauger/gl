SUBROUTINE SUCOSJB

!**** *SUCOSJB*- Routine to initialize cost function common - YOMCOSJB
!*               First Guess constraint

!     Purpose.
!     --------
!           Initialize YOMCOSJB
!**   Interface.
!     ----------
!        *CALL* *SUCOSJB

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJB

!     Method.
!     -------
!        See documentation
!        RINCLJB(JVAR)  is used to control the contributions to 
!                       FJBCOST(JVAR,1:NUMP)

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Bill Heckley   *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-03-16
!        L.Isaksen: 94-04-04  Simplified, and adapted for Message Passing
!        E.Holm   : 97-12-15  Ozone included
!        E.Andersson98-07-11  TOVS control variable
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NF3D     ,NFD2D
USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,&
            &NGSTTPNT ,NGSQQPNT ,NGSO3PNT ,NGSPSPNT
USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
USE YOMCVA   , ONLY : NVATOVV
USE YOMVAR   , ONLY : LTOVSCV


IMPLICIT NONE

INTEGER_M :: J
!      -----------------------------------------------------------

!*       1.    RESET COST FUNCTION to 0.
!              -------------------------

FJBCOST(:,:)=_ZERO_

!      -----------------------------------------------------------

!*       2.    EXCLUDE ALL FIELDS FROM THE MINIMIZATION
!              ----------------------------------------

!     2.2 SPECTRAL SPACE

RINCLJB(:)=_ZERO_

!      -----------------------------------------------------------

!*       4.    Modify default settings for constraints in spectral space
!              ---------------------------------------------------------

!     4.1   VORTICITY
IF(NGMCOS(NGSJGPNT,NGSVRPNT) == 2) THEN
  RINCLJB(1)=_ONE_
ENDIF

!     4.2   DIVERGENCE
IF(NGMCOS(NGSJGPNT,NGSDVPNT) == 2) THEN
  RINCLJB(2)=_ONE_
ENDIF

!     4.3   TEMPERATURE
IF(NGMCOS(NGSJGPNT,NGSTTPNT) == 2) THEN
  RINCLJB(3)=_ONE_
ENDIF

!     4.4   SPECIFIC HUMIDITY
IF(NGMCOS(NGSJGPNT,NGSQQPNT) == 2) THEN
  RINCLJB(4)=_ONE_
ENDIF

!     4.5   OZONE
IF(NGMCOS(NGSJGPNT,NGSO3PNT) == 2) THEN
  RINCLJB(5)=_ONE_
ENDIF

!     4.6   SURFACE PRESSURE
IF(NGMCOS(NGSJGPNT,NGSPSPNT) == 2) THEN
  RINCLJB(NF3D+1)=_ONE_
ENDIF

!     4.7   TOVS CONTROL VARIABLE
IF(LTOVSCV) THEN
  DO J=1,NVATOVV
    RINCLJB(NF3D+NFD2D+J)=_ONE_
  ENDDO
ENDIF

!      -----------------------------------------------------------

RETURN
END SUBROUTINE SUCOSJB
