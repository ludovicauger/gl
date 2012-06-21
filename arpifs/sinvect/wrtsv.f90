SUBROUTINE WRTSV (PVEIG,KDIM,KEIG)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ
USE SUB_SCAAS
USE YOMCAIN  , ONLY : CAIN

#ifdef DOC

!**** *WRTSV*


!     Purpose.
!     --------
!           Write a SV file in FA format.

!**   Interface.
!     ----------
!        *CALL* *WRTSV*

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
!        Thierry Bergot :                   *Meteo France / CNRM GMME*

!     Modifications.
!     --------------
!        Original   : 98-02    
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     ------------------------------------------------------------------
REAL_B :: PVEIG(KDIM)
REAL_B :: ZNORM
INTEGER_M :: KDIM,KEIG

!     LOCAL LOGICAL SCALARS
LOGICAL :: LTWGRA


!     ------------------------------------------------------------------


WRITE(NULOUT,'('' >> Sub WRTSV <<'')')
WRITE(NULOUT,*) "wrtsv : ecriture en fic ARPEGE"
call SCAAS(KDIM,PVEIG,PVEIG,ZNORM)
write(nulout,*) "wrtsv : norme initiale = ",znorm
call CAIN(PVEIG)
LTWLCZ=.TRUE.
LTWGRA=.FALSE.
NSIM4D=KEIG
call STEPO("A00000000")
LTWLCZ=.FALSE.
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE WRTSV
