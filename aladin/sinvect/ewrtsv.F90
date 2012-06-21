SUBROUTINE EWRTSV (PVEIG,KEIG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE YOMCAIN  , ONLY : CAIN
USE CONTROL_VECTORS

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
!        Modified 03-04-07 by C. Fischer: adapt to control_vector
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------
INTEGER_M :: KEIG
TYPE(control_vector) :: PVEIG
REAL_B :: ZNORM
INTEGER_M :: idum

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLTWGRA


!     ------------------------------------------------------------------

idum=-999
WRITE(NULOUT,'('' >> Sub EWRTSV <<'')')
WRITE(NULOUT,*) "EWRTSV : ecriture en fic ALADIN"
call SCAAS(idum,PVEIG,PVEIG,ZNORM)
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
