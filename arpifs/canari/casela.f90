SUBROUTINE CASELA ( KTASK, LDFLAI,KNLX,  KNM,   PCORMIN,&
                    &PLAT,  PLON,  PRESS, PSIG,  KNBPV,  KIV,&
                    &KASELS,KOSELS,PDSELS,KNSELS,&
                    &PDXMB, KNIN,  KNOUT)
!****----------------------------------------------------------------------
!**** DK CASELA : Selection statistique
!****    ------
!**** Auteurs : MCP 08/90, VC 03/92
!****-------------------------------------------------------------------
!*** But : Selection statistique pour un ensemble de predictants des
!*** ---   "meilleurs" predicteurs autour d'un point pour un ou plusieurs
!***       niveaux pression et constitution du second membre du systeme lineaire
!***
!*** Arguments d'entree :
!*** ------------------
!***   KTASK  : numero de la tache executant CASELA
!***   LDFLAI : tableau indiquant les variables de la table NVX a analyser
!***   KNLX   : nombre de mots de LDFLAI egaux a .TRUE.
!***   KNM    : tableau du nombre maximum de predicteurs par predictants
!***   PCORMIN: correlation minimale pour retenir un predicteur
!***   PLAT   : latitude du point d'analyse en radians
!***   PLON   : longitude du point d'analyse en radians
!***   PRESS  : tableau des pressions de chaque niveau en Pascals
!***   PSIG   : tableau des ecart-types d'erreur du guess pour chaque predictant
!***   KNBPV  : nombre de niveau pression a traiter
!***   KASELS : tableau des adresses des predicteurs
!***   KOSELS : tableau des adresses des observations contenant les predicteurs
!***   PDSELS : tableau des distances du point d'analyse aux predicteurs
!***   KNSELS : tableau du nombre de predicteurs par type
!***   KNIN   : > somme des KNSELS; sert a dimensionner ZCOVAR et ZCOREL
!***
!*** Arguments de sortie :
!*** -------------------
!***   KASELS, KOSELS, PDSELS, KNSELS reordonnes
!***   KNOUT : somme des KNSELS en sortie, nombre de predicteurs retenus
!***           dimension utile de PDXMB
!***   PDXMB : matrice des "covariances normees" entre les erreurs des
!***           predicteurs et celles des predictants
!***           C'EST LE 2eme MEMBRE DU SYSTEME LINEAIRE
!***
!*** Sous-programme amont : CANADA
!*** --------------------
!***
!*** Sous-programmes aval : CACOVA - CAMERA
!*** --------------------
!***
!*** COMMON utilises : QAPABL  dimensions des tableaux du coeur de l'analyse
!*** ---------------   QAPAVU  dimensions des tables NVX et NVY
!***
!*** Algorithme
!*** ----------
!***   CASELA sert a gerer l'interface entre CANADA et CACOVA/CAMERA, en effet
!***   tant que la selection statistique n'a pas ete faite (CAMERA), le nombre
!***   de predicteurs est limite pour chacun des JPNVY (common QAPAVU) types a
!***   JPKZMA (common QAPABL), alors que la taille maximale du systeme lineaire
!***   est somme des KMN() * KNBPV < JPNPM (common QAPABL).
!***   Ceci fait que le tableau PDXMB est dimensionne (JPNPM,KNLX,KNBPV*2),alors
!***   que les tableaux locaux ZCOVAR et ZCOREL sont declares (KNIN,KNLX,KNBPV).
!***--------------------------------------------------------------------


#include "tsmbkind.h"

USE QAPABL   , ONLY : JPNPM    ,JPKZMA
USE QAPAVU   , ONLY : JPNVX    ,JPNVY



IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KIV
INTEGER_M :: KNBPV
INTEGER_M :: KNIN
INTEGER_M :: KNLX
INTEGER_M :: KNOUT
INTEGER_M :: KTASK

!     DUMMY REAL SCALARS
REAL_B :: PCORMIN
REAL_B :: PLAT
REAL_B :: PLON

LOGICAL LDFLAI(0:JPNVX)
INTEGER_M :: KNM(KNLX)
REAL_B ::    PRESS(KNBPV), PSIG(JPNVX,KNBPV)
INTEGER_M :: KASELS(JPNVY,JPKZMA),KOSELS(JPNVY,JPKZMA), KNSELS(JPNVY)
REAL_B ::    PDSELS(JPNVY,JPKZMA), PDXMB(JPNPM,KNLX,KNBPV*2)

REAL_B ::    ZCOVAR(KNIN,KNLX,KNBPV), ZCOREL(KNIN,KNLX,KNBPV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JV, JX, JY


!**---------------------------------------------------------------------
!**  - 1 - CALCUL DES COVARIANCES/CORRELATIONS ENTRE LES ERREURS DES
!**        PREDICTEURS PRESELECTIONNES ET CELLES DES PREDICTANTS.
!**        ---------------------------------------------------------
!**

CALL CACOVA( KTASK  , LDFLAI , KNLX   , PLAT   , PLON   , PRESS  ,&
             &PSIG   , KNBPV  , KIV    , KASELS , KOSELS , PDSELS ,&
             &KNSELS , KNIN   , ZCOVAR , ZCOREL)

!**---------------------------------------------------------------------
!**  - 2 - SELECTION DES "MEILLEURS" PREDICTEURS.
!**        -------------------------------------
!**

CALL CAMERA ( KASELS, KOSELS, PDSELS, KNSELS, ZCOVAR, ZCOREL,&
              &PCORMIN, KNM,   KNIN,   KNLX,   KNBPV,  KNOUT)

!**---------------------------------------------------------------------
!**  - 3 - RECUPERATION DU SECOND MEMBRE DU SYSTEME LINEAIRE
!**        ET DES CORRELATIONS.
!**        -------------------------------------------------


DO JV = 1 , KNBPV
  DO JX = 1 , KNLX
    DO JY = 1 , KNOUT
      PDXMB(JY,JX,JV) = ZCOVAR(JY,JX,JV)
      PDXMB(JY,JX,JV+KNBPV) = ZCOREL(JY,JX,JV)
    ENDDO
  ENDDO
ENDDO

!**---------------------------------------------------------------------
RETURN
END SUBROUTINE CASELA
