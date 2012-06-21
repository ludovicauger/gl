      SUBROUTINE CAVTAX(KPROMA,KNBPT,KTASK,PUT,PVT,PTT,PSFLN,
     &                  PGNORDL,PGNORDM,PGM,PGELAT,PGELAM,PRCORI,
     &                  PCAGUE,PESIG,PSGPHI,PCAPER)
!****-------------------------------------------------------------------
!****   CAVTAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE TEMPERATURE et VENT
!****   ------
!****  Auteurs :    C.BLONDIN 03/90, P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS:  IN       KPROMA : surdimensionnement horizontal
!***  ---------   IN       KNBPT  : nombre reel de points traites
!***              IN       KTASK  : numero de la tache (multitasking)
!***              IN/OUT   PUT, PVT, PTT :
!***              IN       PSFLN :
!***              IN       PGNORDL, PGNORDM, PGM, PGELAT, PGELAM, PRCORI :
!***              IN       PESIG, PCAGUE :
!***              OUT      PSGPHI, PCAPER : diagnostics

!     COMMONS: - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!     -------             PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------
!****--------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE QAPAVU   , ONLY : JPPXT    ,JPPXU    ,JPPXV
      USE YOMPM3A  , ONLY : NKVERT
      USE YOMPM3B  , ONLY : NVERT
      USE YOMCST   , ONLY : ROMEGA   ,RD
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NATT     ,NAUV
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QACOST   , ONLY : QPOHZ    ,QRNU
      USE QACTEX   , ONLY : LAEKAL
      USE QACTAN   , ONLY : NCANLI   ,NCANLS

      IMPLICIT LOGICAL (L)

      REAL PTT(KPROMA,NFLEVG), PUT(KPROMA,NFLEVG), PVT(KPROMA,NFLEVG)
      REAL PSFLN(KNBPT,NFLEVG), PSGPHI(NFLEVG,KNBPT)
      REAL PGNORDL(KNBPT), PGNORDM(KNBPT), PGM(KNBPT), PRCORI(KNBPT)
      REAL PGELAT(KNBPT), PGELAM(KNBPT), PCAGUE(2,KNBPT)
      REAL PESIG(2*NFLEVG+1,KNBPT),PCAPER(3,NKVERT,KNBPT)

!     INM    : NOMBRE DE PREDICTEURS PAR TYPE DE PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR VERTICALES D'ANALYSE.

      INTEGER INM(3), INBPR(KNBPT*NFLEVG), INXI(3), INLXI

!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

      REAL ZSIGPS(KNBPT*3*NFLEVG)
      REAL ZRESIA(KNBPT*3*NFLEVG), ZSIGA(KNBPT*3*NFLEVG)
      REAL ZPRESF(KNBPT*NFLEVG)
      REAL ZGNORDL(KNBPT), ZGNORDM(KNBPT)

#include "qavari.h"

!**----------------------------------------------------------------------
!**       1. Initialisations.
!**          ---------------

      RCATSL(:,:,KTASK) = 0.
      RCARES(:,:,KTASK) = 0.
      RCASIG(:,:,KTASK) = 1.

      ILEVI = NCANLI - 1
      INBPV = NCANLS-ILEVI

      ZGNORDM(:) = PGNORDM(:)/PGM(:)
      ZGNORDL(:) = PGNORDL(:)/PGM(:)

!**---------------------------------------------------------------------
!**       2. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------

! TUV ordre fixe desormais !
      DO JLEV = 1 , INBPV
        DO JROF = 1 , KNBPT
          ZPRESF(JROF+KNBPT*(JLEV-1))=
     &           PSFLN(JROF,ILEVI+JLEV)
          ZSIGPS(JROF+KNBPT*3*(JLEV-1))=
     &           PESIG(ILEVI+JLEV,JROF)/RD
          ZSIGPS(JROF+KNBPT+KNBPT*3*(JLEV-1))=
     &           PESIG(ILEVI+JLEV,JROF)/MAX(ROMEGA,ABS(PRCORI(JROF)))
          ZSIGPS(JROF+KNBPT*2+KNBPT*3*(JLEV-1))=
     &           PESIG(ILEVI+JLEV,JROF)/MAX(ROMEGA,ABS(PRCORI(JROF)))
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des parametres.
!**          -----------------------------

      IQUOI = -2
      IANTY = 0

      INLXI = 3
      INXI(1) = JPPXT
      INXI(2) = JPPXU
      INXI(3) = JPPXV

      ZDELPI = 3000.
      ZCORMIN = 0.10

      INM(1) = MINMA(NATT)
      INM(2) = MINMA(NAUV)
      INM(3) = MINMA(NAUV)

!**---------------------------------------------------------------------
!**       4. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, QDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, PCAGUE, PGELAT, PGELAM,
     &            ZPRESF(1), KNBPT, INBPV,
     &            INXI(1), INLXI, NPREA(1,NATT), NBPREA(NATT), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       5. Calcul des champs analyses.
!**          --------------------------

      DO JLEV = 1 , INBPV
        DO JROF = 1 , KNBPT
          PTT(JROF,ILEVI+JLEV) = PTT(JROF,ILEVI+JLEV)
     &                         + ZRESIA(JROF+        KNBPT*3*(JLEV-1))
          PUT(JROF,ILEVI+JLEV) = PUT(JROF,ILEVI+JLEV)
     &         + ZGNORDM(JROF) * ZRESIA(JROF+KNBPT  +KNBPT*3*(JLEV-1))
     &         + ZGNORDL(JROF) * ZRESIA(JROF+KNBPT*2+KNBPT*3*(JLEV-1))
          PVT(JROF,ILEVI+JLEV) = PVT(JROF,ILEVI+JLEV)
     &         - ZGNORDL(JROF) * ZRESIA(JROF+KNBPT  +KNBPT*3*(JLEV-1))
     &         + ZGNORDM(JROF) * ZRESIA(JROF+KNBPT*2+KNBPT*3*(JLEV-1))
          RCATSL(JROF,ILEVI+JLEV,KTASK) =
     &                      REAL(INBPR(JROF+KNBPT*(JLEV-1)))
          RCARES(JROF,ILEVI+JLEV,KTASK) = ZRESIA(JROF+KNBPT*3*(JLEV-1))
          RCASIG(JROF,ILEVI+JLEV,KTASK) =
     &    ZSIGA (JROF+KNBPT*3*(JLEV-1)) / ZSIGPS(JROF+KNBPT*3*(JLEV-1))
          PSGPHI(ILEVI+JLEV,JROF) = SQRT( 0.5 * (
     &                      ZSIGA(JROF+KNBPT  +KNBPT*3*(JLEV-1))**2
     &                    + ZSIGA(JROF+KNBPT*2+KNBPT*3*(JLEV-1))**2 ) )
          ZCORI = MAX(ROMEGA,ABS(PRCORI(JROF)))
          PSGPHI(ILEVI+JLEV,JROF) =
     &          FSIGPSI(PSGPHI(ILEVI+JLEV,JROF)*ZCORI,
     &            QPOHZ(ILEVI+JLEV,KTASK)**2, QRNU(ILEVI+JLEV,KTASK)**2)
        ENDDO
      ENDDO

      IF (LAEKAL) THEN       
        DO JLEV = 1 , INBPV
          DO JVERT = 1 , NKVERT
            IF (NVERT(JVERT).EQ.ILEVI+JLEV) THEN
              DO JROF = 1 , KNBPT
                PCAPER(1,JVERT,JROF)=
     &                  ZSIGA(JROF+        KNBPT*3*(JLEV-1))
                PCAPER(2,JVERT,JROF)=
     &                  ZSIGA(JROF+KNBPT  +KNBPT*3*(JLEV-1))
                PCAPER(3,JVERT,JROF)=
     &                  ZSIGA(JROF+KNBPT*2+KNBPT*3*(JLEV-1))
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF   

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAVTAX
