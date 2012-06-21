SUBROUTINE GATHERCOSTO(PFJO,PFJOS,PFJOG,PFJOSG)

!**** *GATHERCOSTO*  - Gather Jo function contributions

!     Purpose.
!     --------
!           Build up global reproducible and diagnostic Jo cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOSTO(..)

!        Explicit arguments :
!        --------------------
!        PFJO    : Local diagnostic Jo (FJO)
!        PFJOS   : Local reproducible Jo cost function (FJOS)
!        PFJOG   : Global diagnostic Jo (FJO)
!        PFJOSG  : Global reproducible Jo cost function (FJOS)

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud ECMWF

!     Modifications.
!     --------------
!        Original  : 96-04-04
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NACTIM   ,NOBTOTM
USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NCOSTLAG ,MYSENDG  ,MYRECVG
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP ,NSTAGLOBS
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLTOBOFF


IMPLICIT NONE

REAL_B,INTENT(IN)  :: PFJO  (:,:,:,:,:)
REAL_B,INTENT(IN)  :: PFJOS (:)
REAL_B,INTENT(OUT) :: PFJOG (:,:,:,:,:)
REAL_B,INTENT(OUT) :: PFJOSG(:)

END SUBROUTINE GATHERCOSTO
