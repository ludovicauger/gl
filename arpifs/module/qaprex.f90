      MODULE QAPREX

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
      INTEGER, PARAMETER :: JPNPRE=15 
      INTEGER, PARAMETER :: JPCHEK=6 
      INTEGER, PARAMETER :: JPANAL=9 

      INTEGER NJPP(JPCHEK) 
      INTEGER NPREK(JPNPRE,JPCHEK) 
      INTEGER NBPREK(JPCHEK) 
      INTEGER NPREA(JPNPRE,JPANAL) 
      INTEGER NBPREA(JPANAL) 
      INTEGER NKZV 
      INTEGER NKTT 
      INTEGER NKHU 
      INTEGER NKDZ 
      INTEGER NKST 
      INTEGER NKSN 
      INTEGER NAPS 
      INTEGER NATT 
      INTEGER NAUV 
      INTEGER NAHU 
      INTEGER NAT2 
      INTEGER NAH2 
      INTEGER NAV1 
      INTEGER NASN 
      INTEGER NAST 
!****-----------------------------------------------------------------------
      END MODULE QAPREX
