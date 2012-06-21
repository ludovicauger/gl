SUBROUTINE GATHERCOSTO(PFJOS,PFJOSG)

!**** *GATHERCOSTO*  - Gather Jo function contributions

!     Purpose.
!     --------
!           Build up global reproducible and diagnostic Jo cost function arrays

!**   Interface.
!     ----------
!        *CALL* *GATHERCOSTO(..)

!        Explicit arguments :
!        --------------------
!        PFJOS   : Local reproducible Jo cost function (FJOS)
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
!     D. Dent      : 00-09-01 MPE to MPL conversion
!     E. Andersson : 00-11-14 Changes to Jo-table
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NACTIM   ,NOBTOTM  ,JPXVAR
USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSENDG  ,MYRECVG
USE YOMMPI   , ONLY : MREALT
USE YOMTAG   , ONLY : MTAGCOST
USE YOMGLOBS , ONLY : NOBTOTP  ,NTSLTOBP ,NSTAGLOBS
USE YOMECTAB , ONLY : NTSLTOB  ,NTSLTOBOFF
USE MPL_MODULE
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ
USE YOMCMA   , ONLY : NMXOTP

IMPLICIT NONE

REAL_B,INTENT(IN)  :: PFJOS (:)
REAL_B,INTENT(OUT) :: PFJOSG(:)

END SUBROUTINE GATHERCOSTO
