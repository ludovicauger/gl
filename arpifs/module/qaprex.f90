MODULE QAPREX


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****-----------------------------------------------------------------------
!**** CD QAPREX : CONTIENT LES PREDICTEURS POUR CHAQUE ANALYSE
!****    ------
!**** Auteurs :     P.MOLL 05/92, V.CASSE 03/93, 08/94
!****-----------------------------------------------------------------------
!** JPNPRE nombre maximum de predicteurs
!** JPCHEK nombre de classes de parametres a controler (ZUV, T, Hu, Dz, SST, SN)
!** JPANAL  nombre d'analyses (PS, UV, TT, HU, T2, H2, V10, SN, SST)
!** NJPP relie les JPCHEK analyses au 1er modele statistique JPP.. correspondant
!** NPREK donne les predicteurs utilisables pour les JPCHEK analyses
!** NBPREK nombre de ces predicteurs
!** NPREA donne les predicteurs utilisables pour les JPANAL analyses
!** NBPREA nombre de ces predicteurs
!****-----------------------------------------------------------------------
INTEGER_M, PARAMETER :: JPNPRE=15
INTEGER_M, PARAMETER :: JPCHEK=6
INTEGER_M, PARAMETER :: JPANAL=9

INTEGER_M :: NJPP(JPCHEK)
INTEGER_M :: NPREK(JPNPRE,JPCHEK)
INTEGER_M :: NBPREK(JPCHEK)
INTEGER_M :: NPREA(JPNPRE,JPANAL)
INTEGER_M :: NBPREA(JPANAL)
INTEGER_M :: NKZV
INTEGER_M :: NKTT
INTEGER_M :: NKHU
INTEGER_M :: NKDZ
INTEGER_M :: NKST
INTEGER_M :: NKSN
INTEGER_M :: NAPS
INTEGER_M :: NATT
INTEGER_M :: NAUV
INTEGER_M :: NAHU
INTEGER_M :: NAT2
INTEGER_M :: NAH2
INTEGER_M :: NAV1
INTEGER_M :: NASN
INTEGER_M :: NAST
!****-----------------------------------------------------------------------
END MODULE QAPREX
