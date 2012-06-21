SUBROUTINE ECR2DV(KUL,CDNOMA,PTAB,KLONLOC,KLON,KLEV)
! --------------------------------------------------------------
! **** *ECR2DV* WRITE ON FILE A 3D FIELD (E.G. FULL-LEVEL GEOPOTENTIEL).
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
INTEGER_M :: KUL,KLONLOC,KLON,KLEV,JLEV
CHARACTER*(*) CDNOMA
REAL_B :: PTAB(KLON,KLEV)
REAL_B :: ZVERT(KLEV)
! ON RECOPIE LE TABLEAU 2D D'ENTREE SUR UN TABLEAU 1D.
DO JLEV=1,KLEV
   ZVERT(JLEV)=PTAB(KLONLOC,JLEV)
ENDDO
!
! ON ECRIT LE TABLEAU 1D SUR LE FICHIER LFA.
CALL LFAECRR(KUL,CDNOMA,ZVERT,KLEV)
END
