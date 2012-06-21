SUBROUTINE SUJC

!**** *SUJC*   - Routine to initialize cost function common - YOMCOSJC
!*               weak constraint

!     Purpose.
!     --------
!           Initialize YOMCOSJC
!**   Interface.
!     ----------
!        *CALL* *SUJC

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJC

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 91-02-15
!        L. Isaksen : 96-04-04  Adapted for Message Passing
!        E. Holm    : 97-12-15  Ozone included
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NF3D     ,NFD2D    ,NUMP
USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,&
            &NGSTTPNT ,NGSQQPNT ,NGSO3PNT ,NGSPSPNT
USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC


IMPLICIT NONE

!      -----------------------------------------------------------

!*       1.    RESET COST FUNCTION to 0.
!              -------------------------

FJCCOST(:,:)=_ZERO_

!      -----------------------------------------------------------

!*       2.    CONTROL OF THE COST FUNCTION
!              ----------------------------

RINCLJC(:)=_ZERO_

!      -----------------------------------------------------------

!*       3.    Modify default settings for constraints.
!        ----------------------------------------------

!*    3.1   VORTICITY

IF(NGMCOS(NGSJGPNT,NGSVRPNT) == 2) THEN
  RINCLJC(1)=_ONE_
ENDIF

!*    3.2   DIVERGENCE

IF(NGMCOS(NGSJGPNT,NGSDVPNT) == 2) THEN
  RINCLJC(2)=_ONE_
ENDIF

!*    3.3   TEMPERATURE

IF(NGMCOS(NGSJGPNT,NGSTTPNT) == 2) THEN
  RINCLJC(3)=_ONE_
ENDIF

!*    3.4   SPECIFIC HUMIDITY

IF(NGMCOS(NGSJGPNT,NGSQQPNT) == 2) THEN
  RINCLJC(4)=_ZERO_
ENDIF

!*    3.5   OZONE

IF(NGMCOS(NGSJGPNT,NGSO3PNT) == 2) THEN
  RINCLJC(5)=_ZERO_
ENDIF

!*    3.6   SURFACE PRESSURE

IF(NGMCOS(NGSJGPNT,NGSPSPNT) == 2) THEN
  RINCLJC(NF3D+1)=_ONE_
ENDIF

!      -----------------------------------------------------------

RETURN
END SUBROUTINE SUJC
