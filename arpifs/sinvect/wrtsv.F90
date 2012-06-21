SUBROUTINE WRTSV(PVEIG,KEIG)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE YOMCAIN  , ONLY : CAIN
USE CONTROL_VECTORS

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

INTEGER_M :: KEIG
TYPE(control_vector) :: PVEIG
REAL_B :: ZNORM
INTEGER_M :: idum

!     ------------------------------------------------------------------

idum=-999
WRITE(NULOUT,'('' >> Sub WRTSV <<'')')
WRITE(NULOUT,*) "wrtsv : ecriture en fic ARPEGE"
call SCAAS(idum,PVEIG,PVEIG,ZNORM)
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
