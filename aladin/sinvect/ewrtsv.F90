SUBROUTINE EWRTSV (PVEIG,KDIM,KEIG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE SUB_SCAAS
USE YOMCAIN  , ONLY : CAIN
#ifdef DOC

!**** *EWRTSV*


!     Purpose.
!     --------
!           Write a SV file in FAld format.

!**   Interface.
!     ----------
!        *CALL* *EWRTSV*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ???

!     Author.
!     -------
!        Claude Fischer :                   *Meteo France / CNRM GMAP*
!         after routine WRTSV (CY18T3)

!     Modifications.
!     --------------
!        Original   : 98-05-13
!        Modified 02-03-13 by C. Fischer: merge ecain* into cain*
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------
INTEGER_M :: KDIM,KEIG
REAL_B :: PVEIG(KDIM)
REAL_B :: ZNORM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTWGRA


!     ------------------------------------------------------------------


WRITE(NULOUT,'('' >> Sub EWRTSV <<'')')
WRITE(NULOUT,*) "EWRTSV : ecriture en fic ALADIN"
call SCAAS(KDIM,PVEIG,PVEIG,ZNORM)
write(nulout,*) "EWRTSV : norme initiale = ",znorm
call CAIN(PVEIG)
LTWLCZ=.TRUE.
LLTWGRA=LTWGRA
LTWGRA=.FALSE.
NSIM4D=KEIG
call STEPO("A00000000")
LTWLCZ=.FALSE.
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE EWRTSV
