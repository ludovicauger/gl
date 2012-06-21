!#####################################################################
!
!  Objet : utilitaires et modules arpeges
!
!  Modules :
!      EXTR_POSRES         12/97
!      GETPREF (arpege)    12/97
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


      SUBROUTINE EXTR_POSRES(KNBRES,PREF_ARCH,PREF_NEW,KPOSRES,KEXIST)

!=====================================================================
!  Objet : Recherche position du reseau a archiver dans le fichier
!              Archive initial
!
!  Arguments =
!     Entree  : KNBRES = nb de messages tovs en archive
!               PREF_ARCH = references des reseaux archives
!               PREF_NEW = reference du reseau a archiver
!     Sortie  : KPOSRES = position 
!               KEXIST = 0:remplacement    1:ajout
!=====================================================================

      USE EXTR_MODULE
      USE YOMEXTR
!include "yomextr.h"

      INTEGER, INTENT(IN) :: KNBRES
      TYPE(REF_TOVS), INTENT(IN) :: PREF_NEW, PREF_ARCH(NBRESM)
      INTEGER, INTENT(OUT) :: KEXIST

      IDH=PREF_NEW%NDATE*100+PREF_NEW%NHEUR
      IDHDEB=PREF_ARCH(1)%NDATE*100+PREF_ARCH(1)%NHEUR
      IDHFIN=PREF_ARCH(KNBRES)%NDATE*100+PREF_ARCH(KNBRES)%NHEUR

! test ecriture en fin de fichier
      IF(IDH > IDHFIN) THEN
          KPOSRES=KNBRES+1
          KEXIST=1
          RETURN
      ENDIF
      IF(IDH == IDHFIN) THEN
          KPOSRES=KNBRES
          KEXIST=0
          RETURN
      ENDIF
! test ecriture en debut
      IF(IDH < IDHDEB) THEN
          KPOSRES=1
          KEXIST=1
          RETURN
      ENDIF

! recherche dans le fichier

      DO JR=1,KNBRES-1
        IDD1=PREF_ARCH(JR)%NDATE*100+PREF_ARCH(JR)%NHEUR
        IDD2=PREF_ARCH(JR+1)%NDATE*100+PREF_ARCH(JR+1)%NHEUR
        IF((IDH < IDD1).OR.(IDH >= IDD2)) CYCLE
        IF(IDH == IDD1) THEN
            KPOSRES=JR
            KEXIST=0
            RETURN
        ELSE
            KPOSRES=JR+1
            KEXIST=1
        ENDIF
      ENDDO

      RETURN

      END SUBROUTINE EXTR_POSRES

!=====================================================================

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

      SUBROUTINE EXTR_CALPRED(PMODEL,PTPRED)

!=====================================================================
!  Objet : calcul des predicteurs a partir du profile modele
!         - epaisseur 1000/300 hpa, 200/50hPa, Ts modele
!           model total column water vapour
!
! niveaux de pression : cf extr_init.f
!     .1, .2, .5, 1., 1.5, 2., 3., 4., 5., 7., 10., 15., 20., 25., 30.,
!    50., 60., 70., 85., 100., 115., 135., 150., 200., 250., 300., 350.,
!    400., 430., 475., 500., 570., 620., 670., 700., 780., 850., 920.,
!    950., 1000.

!  Arguments =
!     Entree  : PMODEL = profiles modeles
!     Sortie  : PTPRED = predicteurs 
!               KCRD = 0:remplacement    1:ajout
!=====================================================================

      USE EXTR_MODULE
      USE YOMEXTR
!include "yomextr.h"

      TYPE(VAL_MODELE), INTENT(IN) :: PMODEL
      REAL, INTENT(OUT) :: PTPRED(NBPRED)

      REAL ZTTV(NBNIMOD), ZTHU(NBNIMOD)
      PTPRED(:)=0.

! definition des constantes
      ZCT1 = 287.0597*.5/9.80665
      ZCT2 = 100.*.5/9.80665

!  Calcul des Tv
      ZTHU(1:NBNIMOD-NBNIHU) = 0.
      ZTHU(NBNIMOD-NBNIHU+1:NBNIMOD) = PMODEL%HU(1:NBNIHU)
      ZTTV = PMODEL%T / (1. - .6*ZTHU)

!  Calcul des predicteurs
      PTPRED(1) = 
     &   ZCT1 * SUM((ZTTV(27:40) + ZTTV(26:39))*QTDLOGP(26:39))
      PTPRED(2) = 
     &   ZCT1 * SUM((ZTTV(17:24) + ZTTV(16:23))*QTDLOGP(16:23))
      PTPRED(3) = PMODEL%TS
      PTPRED(4) = 
     &   ZCT2 * SUM((ZTHU(2:40) + ZTHU(1:39))*QTDP(1:39))
      RETURN

      END SUBROUTINE EXTR_CALPRED

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
