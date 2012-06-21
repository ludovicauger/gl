      SUBROUTINE CABINE (PHI,PHU,PRESF,KLA,KLO)
!****------------------------------------------------------------------------
!**** DK CABINE : INTERPOLATION VERTICALE DES ECART-TYPES D'ERREUR DE
!****    ------    PREVISION CLIMATOLOGIQUES.
!****
!**** Auteur : JH 09/90, FT 06/94 (SST)
!****------------------------------------------------------------------------

!  BUT : INTERPOLER LES ECART-TYPES D'ERREUR DE PREVISION CLIMATOLOGIQUES
!  ---   POUR LA VERTICALE (KLA,KLO) A PARTIR DES VERTICALES CLIMATOLOGIQUES
!        SUR NIVEAUX PRESSION POUR PHI ET HU (RESPECTIVEMENT GEOPOTENTIEL ET
!        HUMIDITE).
!        INITIALISATION EGALEMENT DES ECART-TYPES D'ERREUR DE PREVISION POUR
!        LE CHAMP DE SST (PAS D'INTERPOLATION VERTICALE !).
!        LA METHODE UTILISEE EST L'INTERPOLATION LINEAIRE EN PRESSION
!         (...BOF... PB  03/12/90).

!  ROUTINE APPELANTE :     *CABANE*  et  *CAISSE*
!  -----------------

!  SOUS-PROGRAMMES APPELES :   aucun
!  -----------------------

!  ARGUMENTS D'ENTREE :
!  ------------------
!     Explicite : - PHI   : ecart-type du geopotentiel sur les JPNVS niveaux
!                           donnes par XPPRS (common QACOSS),
!                 - PHU   : ecart-type de l'humidite sur les JPNVS niveaux
!                           donnes par XPPRS (common QACOSS),
!                 - PRESF : pressions des NFLEV niveaux a interpoler,
!                 - KLA   : indice en latitude de la verticale,
!                 - KLO   : indice en longitude de la verticale.

!     Implicite :  YOMDIM QAPASS QACOSS

!  ARGUMENTS DE SORTIE :
!  -------------------
!     Explicite : aucun

!     Implicite : - QASSET : tableaux EPHI et EHU, et ESST.
!                 - QAGPSF : tableaux RSGPHI et RSGHUM, et RSGSST.
!****----------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEV
      USE QAPASS   , ONLY : JPNVS
      USE QASSET   , ONLY : EPHI     ,EHU      ,ESST
      USE QALORI   , ONLY : QCAGUE
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI   ,RSGSST
      USE QACOSS   , ONLY : XPPRS

      IMPLICIT LOGICAL(L)


      DIMENSION PHI(JPNVS), PHU(JPNVS)
      DIMENSION PRESF(NFLEV)

!**------------------------------------------------------------------------
!**   1.    Interpolation verticale des ecart-types de PHI et HU.
!**         ----------------------------------------------------
!**

      ILEV=JPNVS
      DO JN = NFLEV , 1 , -1
 120    CONTINUE
        IF (PRESF(JN).GT.XPPRS(ILEV).OR.ILEV.EQ.1) THEN
          IF (PRESF(JN).LT.XPPRS(JPNVS).AND.PRESF(JN).GT.XPPRS(1))  THEN
            ZCOEF=(PRESF(JN)-XPPRS(ILEV))/(XPPRS(ILEV+1)-XPPRS(ILEV))
            EPHI(KLO,JN,KLA)=PHI(ILEV)+ZCOEF*(PHI(ILEV+1)-PHI(ILEV))
            EHU(KLO,JN,KLA)=PHU(ILEV)+ZCOEF*(PHU(ILEV+1)-PHU(ILEV))
          ELSE
!           Blindage sur niveaux JN hors (1,JPNVS) :
            EPHI(KLO,JN,KLA)=PHI(ILEV)
            EHU (KLO,JN,KLA)=PHU(ILEV)
          ENDIF
          EPHI(KLO,JN,KLA)=EPHI(KLO,JN,KLA)*SQRT(QCAGUE(1,KLO,KLA))
          EHU (KLO,JN,KLA)=EHU (KLO,JN,KLA)*SQRT(QCAGUE(1,KLO,KLA))
          RSGPHI(KLO,KLA,JN)=EPHI(KLO,JN,KLA)
          RSGHUM(KLO,KLA,JN)=EHU (KLO,JN,KLA)
        ELSE
!  Recherche du niveau de pression immediatement superieur a JN
          ILEV=ILEV-1
          GOTO 120
        ENDIF
      ENDDO

!**------------------------------------------------------------------------
!**   2.    Alimentation des ecart-types de SST.
!**         -----------------------------------
!**

      ESST(KLO,KLA)=0.8
      RSGSST(KLO,KLA)=ESST(KLO,KLA)

!**------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CABINE
