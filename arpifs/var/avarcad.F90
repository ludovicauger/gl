SUBROUTINE AVARCAD(KEVENT)

!**** *AVARCAD*  - adds the gradient to SPA arrays.                

!     Purpose.
!     --------
!     variational assimilation of corrections

!**   Interface.
!     ----------
!        *CALL* *AVARCAD


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation
!     Externals.
!     ----------

!     Reference.
!     ----------
!        Symposium II Project

!     Author.
!     -------
!        Radmila Brozkova  *RC LACE*

!     Modifications.
!     --------------
!        Original : 01-06-26
!     ------------------------------------------------------------------

#include "tsmbkind.h"
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NFLSUR   ,LSPO3   ,NFD2D   ,NS3D, NFLEVL,&
                      NUMP     ,NSMAX
USE YOMSP    , ONLY : SPVOR   ,SPDIV   , SPT      ,SPQ, SPSP
USE YOMMP    , ONLY : NPSP   
USE YOMJR    , ONLY : AGRASP, AGRAVOR, AGRADIV, AGRAT    ,AGRAQ

IMPLICIT NONE

INTEGER_M :: KEVENT
!     ------------------------------------------------------------------

!*       1.    Add  the gradient
!              ------------------
SPVOR(:,:) = SPVOR(:,:) + AGRAVOR(:,:,KEVENT)
SPDIV(:,:) = SPDIV(:,:) + AGRADIV(:,:,KEVENT)
SPT  (:,:) = SPT(:,:)   + AGRAT(:,:,KEVENT)
SPQ  (:,:) = SPQ(:,:)   + AGRAQ(:,:,KEVENT)

IF(NPSP == 1) THEN
  SPSP(:) = SPSP(:) + AGRASP(:,KEVENT)
ENDIF
RETURN
END SUBROUTINE AVARCAD
