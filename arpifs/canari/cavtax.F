      SUBROUTINE CAVTAX(KGL, KPROMA, PUT, PVT, PTT, PSFLN, KTASK)
!****-------------------------------------------------------------------
!**** DK CAVTAX : ROUTINE GERANT L'EXECUTION DE L'ANALYSE DE TEMPERATURE et VENT
!****    ------
!****  Auteurs :    C.BLONDIN 03/90, P.MOLL 05/92, VC 03/93,08/94
!****-------------------------------------------------------------------
!***  ROUTINES APPELANTES: - CAPOTX -
!***  -------------------
!***  ARGUMENTS : IN        KGL    : INDICE DE LATITUDE
!***  ---------   IN        KPROMA :
!***              IN/OUT    PUT    :
!***              IN/OUT    PVT    :
!***              IN/OUT    PTT    :
!***              IN        PSFLN  :
!***              IN        KTASK  : NUMERO DE LA TACHE (MULTITASKING).

!     COMMONS:
!     -------  - QACTAN - DEFINITIONS RELATIVES AU DOMAINE D'ANALYSE.
!              - QADOCK - CONTIENT LA TABLE DE CONTINGENCE
!                         PREDICTEURS/PREDICTANTS ET DES CONTRAINTES
!                         POUR LA SELECTION DES OBSERVATIONS.
!              - QAPAVU - DIMENSIONS ET INDICE RELATIFS A *QAVARA*.
!              - QASSET - TABLEAUX D'ECARTS-TYPES DE PHI ET HU.
!              - QAGPSF - CHAMPS d'ECARTS-TYPES.
!              - QADIAG - CHAMPS POINTS DE GRILLE SPECIAUX DE L'ANALYSE.
!              - YOMCST - CONSTANTES FONDAMENTALES D'ARPEGE.
!              - YOMDIM - DIMENSION DES TABLEAUX DE TRAVAIL.
!              - YOMGC  - PARAMETRES DE LA GRILLE DE CALCUL.
!              - YOMGEM - DEFINIT LA GEOMETRIE DU MODELE.

!     EXTERNES: - CANEVA - ROUTINE EFFECTUANT L'ANALYSE.
!     --------

!     METHODE: - DEBUTE LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!              - INITIALISE LES STATISTIQUES DE L'EBAUCHE.
!              - INITIALISE LES PARAMETRES LIES AUX OBSERVATIONS.
!              - LANCE UNE ANALYSE PAR INTERPOLATION OPTIMALE.
!              - CALCULE LES CHAMPS ANALYSES.
!              - FINIT LA BOUCLE DE BALAYAGE EN PSEUDO-LATITUDE.
!****--------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDLON    ,NFLEV
      USE QAPAVU   , ONLY : JPPXT    ,JPPXU    ,JPPXV
      USE YOMGC    , ONLY : RCORI    ,GELAM    ,GELAT    ,GM       ,
     &            GNORDL   ,GNORDM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
      USE YOMPM3A  , ONLY : NKVERT
      USE YOMPM3B  , ONLY : NVERT
      USE YOMSC2   , ONLY : NSTABUF
      USE YOMCST   , ONLY : ROMEGA   ,RD
      USE QACTAN   , ONLY : NCANLI   ,NCANLS   ,NCALOW   ,NCALOE
      USE QAPREX   , ONLY : NPREA    ,NBPREA   ,NATT     ,NAUV
      USE QADOCK   , ONLY : QDSTVA   ,MINMA
      USE QALORI   , ONLY : QCAGUE
      USE QASSET   , ONLY : EPHI
      USE QAGPSF   , ONLY : RCAPER   ,RSGPHI
      USE QADIAG   , ONLY : RCATSL   ,RCARES   ,RCASIG
      USE QACOST   , ONLY : QPOHZ    ,QRNU
      USE QACTEX   , ONLY : LAEKAL

      IMPLICIT LOGICAL (L)


      REAL PTT(KPROMA,NFLEV), PUT(KPROMA,NFLEV), PVT(KPROMA,NFLEV)
      REAL PSFLN(KPROMA,NFLEV)

!     INM    : NOMBRE DE PREDICTEURS PAR TYPE DE PREDICTANT.
!     INBPR  : NOMBRE DE PREDICTEURS PAR VERTICALES D'ANALYSE.

      INTEGER INM(3), INBPR(NDLON*NFLEV), INXI(3), INLXI

!     ZETIRE : FONCTION DE STRETCHING POUR LES STATS HORIZONTALES
!     ZSIGPS : EN GENERAL, ECART TYPES D'ERREUR DE L'EBAUCHE
!     ZRESIA : RESIDUS ANALYSES.
!     ZSIGA  : ECART TYPES D'ERREUR D'ANALYSE.

      REAL ZGNORDM(NDLON), ZGNORDL(NDLON), ZETIRE(2,NDLON)
      REAL ZSIGPS(NDLON*3*NFLEV)
      REAL ZRESIA(NDLON*3*NFLEV), ZSIGA(NDLON*3*NFLEV)
      REAL ZPRESF(NDLON*NFLEV)

#include "qavari.h"

!**----------------------------------------------------------------------
!**       1. Debut de la boucle de balayage en pseudo-latitude.
!**          -------------------------------------------------
!**

      DO JLEV = 1 , NFLEV
        DO JLON = 1 , NLOEN(KGL)
          RCATSL(JLON,JLEV,KTASK) = 0.
          RCARES(JLON,JLEV,KTASK) = 0.
          RCASIG(JLON,JLEV,KTASK) = 1.
        ENDDO
      ENDDO

      ILEVI = NCANLI - 1
      INBPV = NCANLS-ILEVI

      ILONW = MIN(NCALOW,NLOEN(KGL)) - 1
      INBPH = MIN(NCALOE,NLOEN(KGL)) - ILONW
      INEWST = NSTABUF(KGL)+ILONW

!**---------------------------------------------------------------------
!**       2. Initialisation des coordonnees des points d'analyse.
!**          ---------------------------------------------------
!**

      DO JLON = 1 , INBPH
        IOFF = ILONW+JLON+NSTAGP(KGL)
        ZGNORDM(JLON) = GNORDM(IOFF)/GM(IOFF)
        ZGNORDL(JLON) = GNORDL(IOFF)/GM(IOFF)
        ZETIRE(1,JLON) = QCAGUE(1,ILONW+JLON,KGL)
        ZETIRE(2,JLON) = QCAGUE(2,ILONW+JLON,KGL)
      ENDDO

!**---------------------------------------------------------------------
!**       3. Initialisation des statistiques de l'ebauche.
!**          --------------------------------------------
!**

! TUV ordre fixe desormais !
      DO JLEV = 1 , INBPV
        DO JLON = 1 , INBPH
          IOFF=ILONW+JLON+NSTAGP(KGL)
          ZPRESF(JLON+        INBPH * (JLEV-1))=
     &                   PSFLN(INEWST+JLON,ILEVI+JLEV)
          ZSIGPS(JLON+        INBPH*3*(JLEV-1))=
     &                   EPHI(ILONW+JLON,ILEVI+JLEV,KGL)/RD
          ZSIGPS(JLON+INBPH  +INBPH*3*(JLEV-1))=
     &                   EPHI(ILONW+JLON,ILEVI+JLEV,KGL)
     &                  /MAX(ROMEGA,ABS(RCORI(IOFF)))
          ZSIGPS(JLON+INBPH*2+INBPH*3*(JLEV-1))=
     &                   EPHI(ILONW+JLON,ILEVI+JLEV,KGL)
     &                  /MAX(ROMEGA,ABS(RCORI(IOFF)))
        ENDDO
      ENDDO

!**---------------------------------------------------------------------
!**       4. Initialisation des parametres.
!**          -----------------------------
!**

      IQUOI = -2
      IANTY = 0

      INLXI = 3
      INXI(1) = JPPXT
      INXI(2) = JPPXU
      INXI(3) = JPPXV

      ZDELPI = 3000.
      ZCORMIN = 0.10
! Le travail a ete effectue par *CARTOI* appele par *CAQARI*.
      INM(1) = MINMA(NATT)
      INM(2) = MINMA(NAUV)
      INM(3) = MINMA(NAUV)

!**---------------------------------------------------------------------
!**       5. Lancement de l'analyse par interpolation optimale.
!**          -------------------------------------------------
!**

      CALL CANEVA(IQUOI, IANTY, KTASK,
     &            Zxxx, QDSTVA(1), ZDELPI, Ixx, Ixx,
     &            ZCORMIN, ZETIRE(1,1),
     &            GELAT(ILONW+1+NSTAGP(KGL)),
     &            GELAM(ILONW+1+NSTAGP(KGL)),
     &            ZPRESF(1), INBPH, INBPV,
     &            INXI(1), INLXI, NPREA(1,NATT), NBPREA(NATT), INM(1),
     &            ZSIGPS(1), ZRESIA(1), ZSIGA(1), INBPR(1))

!**---------------------------------------------------------------------
!**       6. Calcul des champs analyses.
!**          --------------------------
!**

      DO JLEV = 1 , INBPV
        DO JLON = 1 , INBPH
          PTT(INEWST+JLON,ILEVI+JLEV) = PTT(INEWST+JLON,ILEVI+JLEV)
     &                          + ZRESIA(JLON+        INBPH*3*(JLEV-1))
          PUT(INEWST+JLON,ILEVI+JLEV) = PUT(INEWST+JLON,ILEVI+JLEV)
     &          + ZGNORDM(JLON) * ZRESIA(JLON+INBPH  +INBPH*3*(JLEV-1))
     &          + ZGNORDL(JLON) * ZRESIA(JLON+INBPH*2+INBPH*3*(JLEV-1))
          PVT(INEWST+JLON,ILEVI+JLEV) = PVT(INEWST+JLON,ILEVI+JLEV)
     &          - ZGNORDL(JLON) * ZRESIA(JLON+INBPH  +INBPH*3*(JLEV-1))
     &          + ZGNORDM(JLON) * ZRESIA(JLON+INBPH*2+INBPH*3*(JLEV-1))
          RCATSL(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &                                REAL(INBPR(JLON+INBPH*(JLEV-1)))
          RCARES(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &                                ZRESIA(JLON+INBPH*3*(JLEV-1))
          RCASIG(ILONW+JLON,ILEVI+JLEV,KTASK) =
     &    ZSIGA (JLON+INBPH*3*(JLEV-1)) / ZSIGPS(JLON+INBPH*3*(JLEV-1))
          RSGPHI(ILONW+JLON,KGL,ILEVI+JLEV) = SQRT( 0.5 * (
     &                      ZSIGA(JLON+INBPH  +INBPH*3*(JLEV-1))**2
     &                    + ZSIGA(JLON+INBPH*2+INBPH*3*(JLEV-1))**2 ) )
          ZCORI = MAX(ROMEGA,ABS(RCORI(ILONW+JLON+NSTAGP(KGL))))
          RSGPHI(ILONW+JLON,KGL,ILEVI+JLEV) =
     &          FSIGPSI(RSGPHI(ILONW+JLON,KGL,ILEVI+JLEV)*ZCORI,
     &            QPOHZ(ILEVI+JLEV,KTASK)**2, QRNU(ILEVI+JLEV,KTASK)**2)
        ENDDO
      ENDDO

      IF (LAEKAL) THEN       
        DO JLEV = 1 , INBPV
          DO JVERT = 1 , NKVERT
            IF (NVERT(JVERT).EQ.ILEVI+JLEV) THEN
              DO JLON = 1 , INBPH
                RCAPER(1,ILONW+JLON,KGL,JVERT)=
     &           ZSIGA(JLON+ INBPH*3*(JLEV-1))
                RCAPER(2,ILONW+JLON,KGL,JVERT)=
     &           ZSIGA(JLON+INBPH+ INBPH*3*(JLEV-1))
                RCAPER(3,ILONW+JLON,KGL,JVERT)=
     &           ZSIGA(JLON+INBPH*2 + INBPH*3*(JLEV-1))
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDIF   

!**---------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAVTAX
