SUBROUTINE ECRPNEBH(KUL,CDNOMA,PNEBH,KLONLOC,KLON,KNEBH)
! --------------------------------------------------------------
! **** *ECRPNEBH* WRITE ON FILE THE KNEBH PSEUDO-HISTORICAL VALUES.
! --------------------------------------------------------------
! SUJET:
! ------
! ARGUMENTS EXPLICITES:
! ---------------------
! ARGUMENTS IMPLICITES:
! ---------------------
! METHODE:
! --------
! EXTERNES:
! ---------
! AUTEUR:   95-03, J.M. PIRIOU.
! -------
! MODIFICATIONS:
! --------------------------------------------------------------
! EN ENTREE:
! EN SORTIE:
! --------------------------------------------------------------
#include "tsmbkind.h"
!
IMPLICIT NONE
INTEGER_M :: KUL,KLONLOC,KLON,KNEBH,JNEBH
CHARACTER*(*) CDNOMA
REAL_B :: PNEBH(KLON,KNEBH)
REAL_B :: ZNEBH(KNEBH)
DO JNEBH=1,KNEBH
   ZNEBH(JNEBH)=PNEBH(KLONLOC,JNEBH)
ENDDO
CALL LFAECRR(KUL,CDNOMA,ZNEBH,KNEBH)
END
