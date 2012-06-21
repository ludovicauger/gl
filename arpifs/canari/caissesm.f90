      SUBROUTINE CAISSESM (KGUESS)
!****------------------------------------------------------------------------
!****   CAISSESM : INITIALISATION ECART-TYPES PHI ET HU PAR DES STATISTIQUES
!****   --------   SAUVEGARDEES.
!****
!****    Auteurs :    P. MOLL  10/09/92     F. TAILLEFER  13/11/92
!****------------------------------------------------------------------------
!  BUT : INITIALISATION DES VARIANCES DE PHI ET HU DANS LE CAS D'UN DEMARRAGE
!  ---   A PARTIR D'UN GUESS PREVI.
!        ON LIT LES VALEURS DES ECART-TYPES D'ERREUR D'ANALYSE SUR LE FICHIER
!        "STATISTIQUES ASSIMILEES"; PUIS ON EN DEDUIT LA VALEUR DES ECART-
!        TYPES D'ERREUR DU GUESS.

!  ROUTINE APPELANTE :    *CALIFE*
!  -----------------

!  SOUS-PROGRAMME APPELE :  FACILE
!  ---------------------    CAPDGU CAINSU
!                           GPPRE  SPEREESM REESPESM SPREORD
!                           ETIBIHI EBECHFI

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite : - KGUESS : numero du guess choisi.
!     Implicite :  YOMDIM YOMCT0 YOMGEM
!                  QACOST QASSET QAGPSF

!  ARGUMENT DE SORTIE :
!  ------------------
!     Explicite : aucun
!     Implicite : - QASSET : tableau ESIG
!                 - QAGPSF : tableaux RSGPHI et RSGHUM.

!  MODIFICATIONS :
!  -------------
!     26/10/93  P. MOLL
!     12/10/95  F. TAILLEFER
!     95-12-22  M. Hamrud       Change of ZEPHI layout
!     96-12-20  M. Hamrud       Bug in Aladin call to EBECHFI
!     97-12-15  D. Giard        Call to espereesm
!     98-02-13  R. El Khatib    SPREORD
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - removal of LRPOLE in YOMCT0.
!      - removal of code under LRPOLE.
!      - removal of 'LLP' or '.FALSE.' in 'CALL SPEREESM'.
!****------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,
     &            NFLEV    ,NFLSUR   ,NSMAX    ,NSEFRE   ,NSPEC2   ,
     &            NMSMAX
      USE YOMLUN   , ONLY : NULOUT   ,NULASE
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMGC    , ONLY : GELAT
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YEMLAP   , ONLY : NCPLM    ,NESM0
      USE QALORI   , ONLY : RCAPRP   ,NCAMNS   ,NCAPLS
      USE QACTAN   , ONLY : NCANLI   ,NCANLS
      USE QACOST   , ONLY : QPOVZ
      USE QASSET   , ONLY : ESIG
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

      IMPLICIT LOGICAL (L)

      REAL ZEPHI(NBDYSZ,NFLEV), ZEHU (NBDYSZ,NFLEV)
      REAL ZAEPHI(NBDYSZ,NFLEV)
      REAL ZFPHI(NSPEC2), ZFHU(NSPEC2)
      REAL ZIPHI(NFLSUR,NSEFRE), ZIHU(NFLSUR,NSEFRE)
      REAL ZSPHI(NFLSUR,NSPEC2), ZSHU(NFLSUR,NSPEC2)
      REAL ZBID (NDLON,NDGL,NFLEV)
      REAL ZPRESH(0:NFLEV),ZPRESF(NFLEV),ZPOIDS(NFLEV),ZSTR(2)

      INTEGER ITOT(12,NFLEV),ITOTL(12),ITOTV(NFLEV)
      INTEGER ICPH(12,NFLEV),ICPHL(12),ICPHV(NFLEV)
      INTEGER ICPB(12,NFLEV),ICPBL(12),ICPBV(NFLEV)
      CHARACTER *1 CLVAR(10)

      REAL ZZEPHI(0:NDLSM,NFLEV,NDGSA:NDGEN)

#include "qastat.h"

!**--------------------------------------------------------------------------
!**   0.    Initialisation provisoire pour le domaine d'impression
!**         (en attendant la refonte de CAPDGU selon le masque d'analyse).
!**         -------------------------------------------------------------

      ICALOW=NDLUN
      ICALOE=NDLUX
      IF ( .NOT.LELAM ) THEN
        ICAGLN = 1
        ICAGLS = NDGL
      ELSE
        ICAGLN = NDGUN
        ICAGLS = NDGUX
      ENDIF

!**--------------------------------------------------------------------------
!**   1.    Initialisation des champs d'ecart-types d'erreur d'analyse.
!**         ----------------------------------------------------------

!*    1.1.  Lecture du fichier des ecart-types (spectral depuis 10/95 - FT - )

      WRITE(NULOUT,'(/,'' --> lecture ecart-types d erreur d '',
     &              ''analyse du reseau precedent '')')

!  Initialisation des differents tableaux
      ZEPHI(:,:) = 0.
      ZEHU (:,:) = 0.
      ZSPHI(:,:) = 0.
      ZSHU (:,:) = 0.
      ZFPHI(:)   = 0.
      ZFHU (:)   = 0.
      ZIPHI(:,:) = 0.
      ZIHU (:,:) = 0.

      DO JN = 1 , NFLEV
        CALL FACILE(IREP,NULASE,'S',JN,'ETAPHI',ZFPHI,.TRUE.)
        CALL FACILE(IREP,NULASE,'S',JN,'ETAHU',ZFHU,.TRUE.)
        IF ( LELAM ) THEN
          DO JNSP = 1 , NSPEC2
            ZSPHI(JN,JNSP)=ZFPHI(JNSP)
            ZSHU(JN,JNSP)=ZFHU(JNSP)
          ENDDO
        ELSE
          DO JNSP = 1 , NSEFRE
            ZIPHI(JN,JNSP)=ZFPHI(JNSP)
            ZIHU(JN,JNSP)=ZFHU(JNSP)
          ENDDO
        ENDIF
      ENDDO

!*    1.2.  Passage en points de grille

      IF ( .NOT. LELAM ) THEN
        CALL SPREORD(NFLEV,ZIPHI,ZSPHI,.TRUE.)
        CALL SPREORD(NFLEV,ZIHU,ZSHU,.TRUE.)
        CALL SPEREESM(NFLSUR,NFLEV,ZSPHI,ZEPHI)
        CALL SPEREESM(NFLSUR,NFLEV,ZSHU,ZEHU)
      ELSE
        CALL ESPEREESM(NFLSUR,NFLEV,ZSPHI,ZEPHI)
        CALL ESPEREESM(NFLSUR,NFLEV,ZSHU,ZEHU)
      ENDIF

!**--------------------------------------------------------------------------
!**   2.    Calcul des champs d'ecart-types d'erreur du guess.
!**         -------------------------------------------------

      WRITE(NULOUT,'(/,'' --> calcul ecart-types d erreur du guess'')')

      NFLEV2=2*NFLEV
      ESIG(1:NFLEV,:)=ESIG(1:NFLEV,:)*3.
      ESIG(NFLEV+1:NFLEV2,:)=ESIG(NFLEV+1:NFLEV2,:)*1.2

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=ZEPHI(JLON+NSTAGP(JLA),JN)
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='A'
      CLVAR(8)='N'
      CLVAR(9)='A'
      CLVAR(10)='L'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=ESIG(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='C'
      CLVAR(8)='L'
      CLVAR(9)='I'
      CLVAR(10)='M'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      ZALPHA=1.-REAL(KGUESS)*.05
      Z1MALP=1.-ZALPHA
      DO JN = 1 , NFLEV
        ILEVHU=NFLEV+JN
        DO JPG = 1 , NBDYSZ
          RSGPHI(JN,JPG)=ESIG(JN,JPG)
          RSGHUM(JN,JPG)=ESIG(ILEVHU,JPG)
          ZEPHI(JPG,JN)=MIN(ZEPHI(JPG,JN),ESIG(JN,JPG))
          ESIG(JN,JPG)=
     &        SQRT ( MAX ( Z1MALP*ESIG(JN,JPG)**2+ZALPHA*
     &        ZEPHI(JPG,JN)**2 , 0.09*ESIG(JN,JPG)**2 ) )
!         ESIG(ILEVHU,JPG)=
!    s        SQRT ( MAX ( Z1MALP*ESIG(ILEVHU,JPG)**2+ZALPHA*
!    s        ZEHU(JPG,JN)**2 , 0.01*ESIG(ILEVHU,JPG)**2 ) )
          ESIG(ILEVHU,JPG)=MAX ( Z1MALP*ESIG(ILEVHU,JPG)+
     &        ZALPHA*ZEHU(JPG,JN) , ESIG(ILEVHU,JPG)*0.2 )
          RSGPHI(JN,JPG)=ESIG(JN,JPG)/RSGPHI(JN,JPG)
!         RSGHUM(JN,JPG)=ESIG(ILEVHU,JPG)/RSGHUM(JN,JPG)
        ENDDO
      ENDDO

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=ESIG(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='G'
      CLVAR(8)='U'
      CLVAR(9)='E'
      CLVAR(10)='S'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=RSGPHI(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='G'
      CLVAR(8)='U'
      CLVAR(9)='E'
      CLVAR(10)='S'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=RSGHUM(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)='G'
      CLVAR(7)=' '
      CLVAR(8)='H'
      CLVAR(9)='U'
      CLVAR(10)='M'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**--------------------------------------------------------------------------
!**   3.    Quelques petits diagnostics sur SIGMA P.
!**         ---------------------------------------

      ITOTT      = 0
      ICPHT      = 0
      ICPBT      = 0
      ITOT (:,:) = 0
      ITOTL(:)   = 0
      ITOTV(:)   = 0
      ICPH (:,:) = 0
      ICPHL(:)   = 0
      ICPHV(:)   = 0
      ICPB (:,:) = 0
      ICPBL(:)   = 0
      ICPBV(:)   = 0

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          IILA=(12*(JLA-1))/NDGL+1
          DO JLON = 1 , NLOEN(JLA)
            ITOT(IILA,JN)=ITOT(IILA,JN)+1
            IF (RSGPHI(JN,JLON+NSTAGP(JLA)).GT.0.40) 
     &           ICPH(IILA,JN)=ICPH(IILA,JN)+1
            IF (RSGPHI(JN,JLON+NSTAGP(JLA)).LT.0.25)
     &           ICPB(IILA,JN)=ICPB(IILA,JN)+1
          ENDDO
        ENDDO
      ENDDO

      DO JN = 1 , NFLEV
        DO JLA = 1 , 12
          ITOTL(JLA)=ITOTL(JLA)+ITOT(JLA,JN)
          ITOTV(JN)=ITOTV(JN)+ITOT(JLA,JN)
          ITOTT=ITOTT+ITOT(JLA,JN)
          ICPHL(JLA)=ICPHL(JLA)+ICPH(JLA,JN)
          ICPHV(JN)=ICPHV(JN)+ICPH(JLA,JN)
          ICPHT=ICPHT+ICPH(JLA,JN)
          ICPBL(JLA)=ICPBL(JLA)+ICPB(JLA,JN)
          ICPBV(JN)=ICPBV(JN)+ICPB(JLA,JN)
          ICPBT=ICPBT+ICPB(JLA,JN)
        ENDDO
      ENDDO

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) '    TOTAL  TOTAL '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,3001) (JLA,JLA=1,12)
      DO JN = 1 , NFLEV
        WRITE(NULOUT,3004) JN,(ITOT(JLA,JN),JLA=1,12),ITOTV(JN)
      ENDDO
      WRITE(NULOUT,3005) 'TOT',(ITOTL(JLA),JLA=1,12),ITOTT
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' TOTAUX HAUTS POUR SIGMA P '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,3001) (JLA,JLA=1,12)
      DO JN = 1 , NFLEV
        WRITE(NULOUT,3004) JN,(ICPH(JLA,JN),JLA=1,12),ICPHV(JN)
      ENDDO
      WRITE(NULOUT,3005) 'TOT',(ICPHL(JLA),JLA=1,12),ICPHT
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' POURCENTAGES HAUTS POUR SIGMA P '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,3001) (JLA,JLA=1,12)
      DO JN = 1 , NFLEV
        WRITE(NULOUT,3002) JN,(100.*REAL(ICPH(JLA,JN))/
     &                     REAL(ITOT(JLA,JN)),JLA=1,12),
     &                     100.*REAL(ICPHV(JN))/REAL(ITOTV(JN))
      ENDDO
      WRITE(NULOUT,3003) 'TOT',(100.*REAL(ICPHL(JLA))/
     &                   REAL(ITOTL(JLA)),JLA=1,12),
     &                   100.*REAL(ICPHT)/REAL(ITOTT)

      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' TOTAUX BAS POUR SIGMA P '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,3001) (JLA,JLA=1,12)
      DO JN = 1 , NFLEV
        WRITE(NULOUT,3004) JN,(ICPB(JLA,JN),JLA=1,12),ICPBV(JN)
      ENDDO
      WRITE(NULOUT,3005) 'TOT',(ICPBL(JLA),JLA=1,12),ICPBT
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,*) ' POURCENTAGES BAS POUR SIGMA P '
      WRITE(NULOUT,*) ' '
      WRITE(NULOUT,3001) (JLA,JLA=1,12)
      DO JN = 1 , NFLEV
        WRITE(NULOUT,3002) JN,(100.*REAL(ICPB(JLA,JN))/
     &                     REAL(ITOT(JLA,JN)),JLA=1,12),
     &                     100.*REAL(ICPBV(JN))/REAL(ITOTV(JN))
      ENDDO
      WRITE(NULOUT,3003) 'TOT',(100.*REAL(ICPBL(JLA))/
     &                   REAL(ITOTL(JLA)),JLA=1,12),
     &                   100.*REAL(ICPBT)/REAL(ITOTT)
      WRITE(NULOUT,*) ' '

 3001 FORMAT(7X,12(I2,3X))
 3002 FORMAT(1X,I2,2X,12(F4.1,1X),F4.1)
 3003 FORMAT(1X,A3,1X,12(F4.1,1X),F4.1)
 3004 FORMAT(1X,I2,2X,12(I4,1X),I4)
 3005 FORMAT(1X,A3,1X,12(I4,1X),I4)

      IF ( LELAM ) THEN
!******  doubly-periodicisation of sigma phi file

        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              ZZEPHI(JLON,JN,JLA)=ESIG(JN,JLON+NSTAGP(JLA))
            ENDDO
          ENDDO
        ENDDO

        CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,NFLEV,NDLUX,NDGUX,0,
     &               NDLSM,NDGSA,NDGEN,ZZEPHI,.TRUE.,.TRUE.,NULOUT)

        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              ESIG(JN,JLON+NSTAGP(JLA))=ZZEPHI(JLON,JN,JLA)
              ZAEPHI(JLON+NSTAGP(JLA),JN) = ZZEPHI(JLON,JN,JLA)
            ENDDO
          ENDDO
        ENDDO

      ENDIF

      RSGPHI(:,:)=ESIG(1:NFLEV,:)

!**--------------------------------------------------------------------------
!**   4.    Quelques petits lissages sur SIGMA P.
!**         ------------------------------------

!**** LISSAGE SUR L'HORIZONTALE
!        - passage espace points de grille --> espace spectral
!        - application fonction filtre pour tronquer le spectre
!        - passage espace spectral --> espace points de grille

      IF ( .NOT.LELAM ) THEN

        DO JN = 1 , NFLEV
          DO JPG = 1 , NBDYSZ
            ZEPHI(JPG,JN)=RSGPHI(JN,JPG)
          ENDDO
        ENDDO

        CALL REESPESM(NFLSUR,NFLEV,ZSPHI,ZEPHI)

        ZCST = -8.*LOG(0.1)
        ZB   = -0.5*ZCST/(NSMAX*NSMAX)
        DO JJN = 0 , NSMAX
          ZFONC = EXP(ZB*JJN*JJN)
          DO JJM = 0 , JJN
            IND = NASM0(JJM)+(JJN-JJM)*2
            DO JN = 1 , NFLEV
              ZSPHI(JN,IND) = ZSPHI(JN,IND)*ZFONC
              ZSPHI(JN,IND+1) = ZSPHI(JN,IND+1)*ZFONC
            ENDDO
          ENDDO
        ENDDO

        CALL SPEREESM(NFLSUR,NFLEV,ZSPHI,ZEPHI)

        DO JN = 1 , NFLEV
          DO JPG = 1 , NBDYSZ
            ESIG(JN,JPG)=ZEPHI(JPG,JN)
          ENDDO
        ENDDO

      ELSE

        CALL EREESPESM(NFLSUR,NFLEV,ZIPHI,ZAEPHI)

        ZRBELL = -2.*LOG(0.1)
        DO JM = 0 , NMSMAX
          DO JN = 0 , NCPLM(JM)-1
            ZARG = (REAL(JN)/REAL(NSMAX))**2 +
     &             (REAL(JM)/REAL(NMSMAX))**2
            ZTLUM = EXP(-ZRBELL*ZARG)
            ISTART = NESM0(JM)+4*JN
            IEND   = ISTART + 3
            DO JIND = ISTART , IEND
              DO JLEV = 1 , NFLEV
                ZIPHI(JLEV,JIND) = ZIPHI(JLEV,JIND)*ZTLUM
              ENDDO
            ENDDO
          ENDDO
        ENDDO

        CALL ESPEREESM(NFLSUR,NFLEV,ZIPHI,ZAEPHI)

        DO JN = 1 , NFLEV
          DO JPG = 1 , NBDYSZ
            ESIG(JN,JPG)  = ZAEPHI(JPG,JN)
            ZEPHI(JPG,JN) = ZAEPHI(JPG,JN)
          ENDDO
        ENDDO

      ENDIF

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=ESIG(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='G'
      CLVAR(8)='U'
      CLVAR(9)='E'
      CLVAR(10)='2'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**** LISSAGE SUR LA VERTICALE

      CALL TSKVAL(ITASK,IGPTSK)
      ZSTR(:)=1.
      DO JLA = 1 , NDGL
        DO JLON = 1 , NLOEN(JLA)

          ZLAT=GELAT(JLON+NSTAGP(JLA))
          ZPRESH(NFLEV)=101325.
          CALL GPPRE(1,1,1,NFLEV,VAH,VBH,ZPRESH,ZPRESF)

          DO JLEV=1,NFLEV
            ZPRESF(JLEV) = LOG( ZPRESF(JLEV) )
          ENDDO

          CALL CAINSU(ZLAT,ZPRESF,ZSTR,NFLEV,IGPTSK)

          INDPG=JLON+NSTAGP(JLA)

          DO JLEV = 1 , NFLEV

            ILVMNS=MAX(1,JLEV-NCAMNS)
            ILVPLS=MIN(NFLEV,JLEV+NCAPLS)

            ZPOIDS(:)=0.

            ZKZ1=QPOVZ(JLEV,IGPTSK)
            DO JJL = ILVMNS , ILVPLS
              IF (JJL.EQ.JLEV) CYCLE
              ZKZ=(QPOVZ(JJL,IGPTSK)+ZKZ1)*.5
              ZPOIDS(JJL)=RCAPRP*FV(ZPRESF(JLEV),ZPRESF(JJL),ZKZ)
            ENDDO
            ZPOIDS(JLEV)=1.

            ZPOTOT=0.
            DO JJL = ILVMNS , ILVPLS
              ZPOTOT=ZPOTOT+ZPOIDS(JJL)
            ENDDO

            ESIG(JLEV,INDPG)=0.
            DO JJL = ILVMNS , ILVPLS
              ESIG(JLEV,INDPG)=ESIG(JLEV,INDPG)+
     &                         ZEPHI(INDPG,JJL)*ZPOIDS(JJL)/ZPOTOT
            ENDDO

          ENDDO

        ENDDO
      ENDDO

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=ESIG(JN,JLON+NSTAGP(JLA))
          ENDDO
        ENDDO
      ENDDO

      CLVAR(1)='S'
      CLVAR(2)='I'
      CLVAR(3)='G'
      CLVAR(4)='M'
      CLVAR(5)='A'
      CLVAR(6)=' '
      CLVAR(7)='G'
      CLVAR(8)='U'
      CLVAR(9)='E'
      CLVAR(10)='F'

      LL=.FALSE.
      CALL CAPDGU(NDLON,NDGL,NFLEV,
     &            ICALOW,ICAGLN,NCANLI,
     &            ICALOE,ICAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**--------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAISSESM
