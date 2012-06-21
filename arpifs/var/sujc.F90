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

USE YOMDIM   , ONLY : NF3D     ,NFD2D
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

RINCLJC(1)=1._JPRB

!*    3.2   DIVERGENCE


RINCLJC(2)=1._JPRB

!*    3.3   TEMPERATURE

RINCLJC(3)=1._JPRB


!*    3.6   SURFACE PRESSURE

RINCLJC(NF3D+1)=_ONE_

!      -----------------------------------------------------------

RETURN
END SUBROUTINE SUJC
