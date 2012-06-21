SUBROUTINE ECR1D(KUL,CDNOMA,PTAB,KLONLOC,KLON)
! --------------------------------------------------------------
! **** *ECR1D* WRITE ON FILE A 2D FIELD (E.G. SURFACE TEMPERATURE).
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
!
#include "tsmbkind.h"
IMPLICIT NONE
INTEGER_M :: KUL,KLONLOC,KLON
CHARACTER*(*) CDNOMA
REAL_B :: PTAB(KLON)
! ON ECRIT LE REEL SUR LE FICHIER LFA.
CALL LFAECRR(KUL,CDNOMA,PTAB(KLONLOC),1)
END
