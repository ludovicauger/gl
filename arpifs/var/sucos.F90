SUBROUTINE SUCOS

!**** *SUCOS*   - Routine to initialize cost functions

!     Purpose.
!     --------
!           Initialize cost functions (jc, jg, jo and ref. j)
!**   Interface.
!     ----------
!        *CALL* *SUCOS

!     Externals.
!     ----------
!        SUJC - INITIALISE JC
!        SUJG - INITIALISE JG
!        SUJO - INITIALISE JO
!        SUJR - INITIALISE JR
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified by D. Vasiljevic : 90-11-15
!        Modified by W. Heckley    : 91-09-17
!        Modified by L. Labbe      : 93-04-15 - Jref for S.W.
!        Modified by L. Isaksen    : 96-04-04 - SUCOSJG --> SUCOSJB
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LSIMOB
USE YOMVRTL  , ONLY : LTLINT
USE YOMCOSJB , ONLY : FJBCOST
USE YOMCOSJO , ONLY : JOT      ,FJOS
USE YOMCMA   , ONLY : NMXOTP
USE MODEL_ERROR, ONLY: FJQCOST
USE YOMVAR   , ONLY : LAVARC

IMPLICIT NONE
INTEGER_M JOTP,JCTP

!      -----------------------------------------------------------

!*       1.    SETUP OF JC
IF(NCONF/100 == 1) CALL SUJC

!*       2.    SETUP OF JB
FJBCOST=_ZERO_

!*       3.    SETUP OF JO
IF(.NOT.LSIMOB) THEN
  FJOS(:) = _ZERO_

  DO JOTP=1,NMXOTP
    DO JCTP=1,JOT(JOTP)%size
      JOT(JOTP)%jost(JCTP)%cost(:)=_ZERO_
      JOT(JOTP)%jost(JCTP)%count(:)=0
      JOT(JOTP)%jost(JCTP)%obserr(:)=_ZERO_
      JOT(JOTP)%jost(JCTP)%bgerr(:)=_ZERO_
    ENDDO
  ENDDO

ENDIF

!*       4.    SETUP OF SPECTRAL OBS J
IF(LSIMOB.OR.LAVARC)THEN
  CALL SUJR
ENDIF

!*       5.    SETUP OF JQ
FJQCOST=_ZERO_

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUCOS
