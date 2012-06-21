SUBROUTINE SUJR

!**** *SUJR* - Routine to initialize cost function common - YOMCOSJR

!     Purpose.
!     --------
!           Initialize YOMCOSJR

!**   Interface.
!     ----------

!        *CALL* *SUJR

!        Explicit arguments :
!        --------------------
!           NONE

!        Implicit arguments :
!        --------------------
!        COMMON YOMCOSJR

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

!        DRASKO VASILJEVIC *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-11-15
!        Modified by F.Rabier and J.N Thepaut : 91-01-15
!        Modified by L.Isaksen : 96-04-04  Adapted for Message Passing
!        Modified by E.Holm    : 97-12-03  Ozone included
!        Modified by L.Dragulanescu: 97-05-24 ALADIN 3DVAR
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YEMCOSJR , ONLY : FUVB
USE YOMMP    , ONLY : NPSP
USE YOMDIM   , ONLY : LSPO3


IMPLICIT NONE

!      -----------------------------------------------------------

!*       1.    RESET REFERENCE COST FUNCTION TO 0.
!              -----------------------------------

FSPALT(:,:,:)=_ZERO_
IF (NPSP == 1) FSPSUR(:,:)=_ZERO_

IF (LELAM) FUVB(:,:,:)=_ZERO_

!      -----------------------------------------------------------

!*       2.    CONTROL OF COST-FUNCTION.
!              -------------------------

!*          2.35  U AND V

FALTSEL(:,1:2)=_ONE_

!*          2.37  T

FALTSEL(:,3)=_ONE_

!*          2.38  Q

FALTSEL(:,4)=_ONE_

!*          2.39  O3

IF (LSPO3) FALTSEL(:,5)=_ONE_

!*          2.40 Mean wind in case of ALADIN

IF (LELAM) FUVB(2,:,:)=_ONE_

!*          2.41  PS

IF (NPSP == 1) FSURSEL(:)=_ONE_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUJR


