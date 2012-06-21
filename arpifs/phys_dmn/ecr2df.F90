SUBROUTINE ECR2DF(KUL,CDNOMA,PTAB,KLONLOC,KLON,KLEV)
! --------------------------------------------------------------
! **** *ECR2D* WRITE ON FILE A 3D FIELD (E.G. HALF-LEVEL GEOPOTENTIEL).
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
INTEGER_M :: KUL,KLONLOC,KLON,KLEV,JLEV,KDIM
CHARACTER*(*) CDNOMA
REAL_B :: PTAB(KLON,0:KLEV)
REAL_B :: ZVERT(KLEV+1)
! ON RECOPIE LE TABLEAU 2D D'ENTREE SUR UN TABLEAU 1D.
DO JLEV=0,KLEV
   ZVERT(JLEV+1)=PTAB(KLONLOC,JLEV)
ENDDO
!
! ON ECRIT LE TABLEAU 1D SUR LE FICHIER LFA.
KDIM=KLEV+1
CALL LFAECRR(KUL,CDNOMA,ZVERT,KDIM)
END
