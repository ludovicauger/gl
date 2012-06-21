      SUBROUTINE CAISSE (KGUESS)
!****------------------------------------------------------------------------
!****  DK CAISSE : INITIALISATION ECART-TYPES PHI ET HU PAR DES STATISTIQUES
!****     ------    SAUVEGARDEES.
!****
!****  Auteurs :    P. MOLL  10/09/92     F. TAILLEFER  13/11/92
!****            re-P. MOLL  26/10/93  re-F. TAILLEFER  12/10/95
!***   Modified : 95-12-22 M.Hamrud    Change of ZEPHI layout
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
!     Implicite : - QASSET : tableaux EPHI et EHU.
!                 - QAGPSF : tableaux RSGPHI et RSGHUM.
!****------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSM    ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX    ,
     &            NFLEV    ,NFLSUR   ,NSMAX    ,NSEFRE   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NULASE
      USE YOMCT0   , ONLY : LRPOLE   ,LELAM
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NBDYSZ
      USE YOMGC    , ONLY : GELAT
      USE YOMLAP   , ONLY : NASM0
      USE QALORI   , ONLY : RCAPRP   ,NCAMNS   ,NCAPLS
      USE QACTAN   , ONLY : NCANLI   ,NCANLS   ,NCAGLN   ,NCAGLS   ,
     &            NCALOW   ,NCALOE
      USE QACOST   , ONLY : QPOVZ
      USE QASSET   , ONLY : EPHI     ,EHU
      USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

      IMPLICIT LOGICAL (L)


      REAL ZEPHI(NBDYSZ,NFLEV)
      REAL ZEHU (NBDYSZ,NFLEV)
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
!**   1.    Initialisation des champs d'ecart-types d'erreur d'analyse.
!**         ----------------------------------------------------------
!**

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

        DO JNSP = 1 , NSEFRE
          ZIPHI(JN,JNSP)=ZFPHI(JNSP)
          ZIHU(JN,JNSP)=ZFHU(JNSP)
        ENDDO

      ENDDO

!*    1.2.  Passage en points de grille

      IF ( LRPOLE ) THEN
        LLP=.TRUE.
      ELSE
        LLP=.FALSE.
      ENDIF
      IF ( .NOT. LELAM ) THEN
        CALL SPREORD(NFLEV,ZIPHI,ZSPHI)
        CALL SPREORD(NFLEV,ZIHU,ZSHU)
        CALL SPEREESM(NFLSUR,NFLEV,ZSPHI,ZEPHI,LLP)
        CALL SPEREESM(NFLSUR,NFLEV,ZSHU,ZEHU,LLP)
      ELSE
        LGLOBAL=.FALSE.
        CALL ESPEREE(NFLSUR,NFLEV,ZSPHI,ZEPHI,LGLOBAL)
        CALL ESPEREE(NFLSUR,NFLEV,ZSHU,ZEHU,LGLOBAL)
      ENDIF

!**--------------------------------------------------------------------------
!**   2.    Calcul des champs d'ecart-types d'erreur du guess.
!**         -------------------------------------------------
!**

      WRITE(NULOUT,'(/,'' --> calcul ecart-types d erreur du guess'')')

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            EPHI(JLON,JN,JLA)=EPHI(JLON,JN,JLA)*3.
            EHU (JLON,JN,JLA)=EHU (JLON,JN,JLA)*1.2
          ENDDO
        ENDDO
      ENDDO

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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      ZALPHA=1.-REAL(KGUESS)*.05
      Z1MALP=1.-ZALPHA
      DO JN = 1 , NFLEV
        DO JLA = MAX(1,NDGUN) , MIN(NDGL,NDGUX)
          DO JLON = MAX(1,NDLUN) , MIN(NLOEN(JLA),NDLUX)
            RSGPHI(JLON,JLA,JN) = EPHI(JLON,JN,JLA)
            RSGHUM(JLON,JLA,JN) = EHU(JLON,JN,JLA)
            ZEPHI(JLON+NSTAGP(JLA),JN)  =
     &          MIN(ZEPHI(JLON+NSTAGP(JLA),JN),EPHI(JLON,JN,JLA))
            EPHI(JLON,JN,JLA) =
     &          SQRT(MAX(Z1MALP*EPHI(JLON,JN,JLA)**2+ZALPHA*
     &          ZEPHI(JLON+NSTAGP(JLA),JN)**2,
     &          0.09*EPHI(JLON,JN,JLA)**2))
!           EHU (JLON,JN,JLA) =
!    s          SQRT(MAX(Z1MALP*EHU(JLON,JN,JLA)**2+ZALPHA*
!    s          ZEHU(JLON+NSTAGP(JLA),JN)**2,0.01*EHU(JLON,JN,JLA)**2))
            EHU (JLON,JN,JLA) = MAX(Z1MALP*EHU(JLON,JN,JLA)+
     &          ZALPHA*ZEHU(JLON+NSTAGP(JLA),JN),EHU(JLON,JN,JLA)*0.2)
            RSGPHI(JLON,JLA,JN) = EPHI(JLON,JN,JLA)/RSGPHI(JLON,JLA,JN)
!           RSGHUM(JLON,JLA,JN) = EHU(JLON,JN,JLA)/RSGHUM(JLON,JLA,JN)
          ENDDO
        ENDDO
      ENDDO

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=RSGPHI(JLON,JLA,JN)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=RSGHUM(JLON,JLA,JN)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**--------------------------------------------------------------------------
!**   3.    Quelques petits diagnostics sur SIGMA P.
!**         ---------------------------------------
!**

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
            IF (RSGPHI(JLON,JLA,JN).GT.0.40) 
     &         ICPH(IILA,JN)=ICPH(IILA,JN)+1
            IF (RSGPHI(JLON,JLA,JN).LT.0.25)
     &         ICPB(IILA,JN)=ICPB(IILA,JN)+1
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
              ZZEPHI(JLON,JN,JLA)=EPHI(JLON,JN,JLA)
            ENDDO
          ENDDO
        ENDDO

        CALL ETIBIHI(NDLUN,NDLON,NDGUN,NDGL,NFLEV,NDLUX,NDGUX,0,
     &   NDLSM,NDGSA,NDGEN,ZZEPHI,.TRUE.,.TRUE.,NULOUT)

        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              EPHI(JLON,JN,JLA) = ZZEPHI(JLON,JN,JLA)
            ENDDO
          ENDDO
        ENDDO

      ENDIF

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            RSGPHI(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
          ENDDO
        ENDDO
      ENDDO

!**--------------------------------------------------------------------------
!**   4.    Quelques petits lissages sur SIGMA P.
!**         ------------------------------------
!**

!**** LISSAGE SUR L'HORIZONTALE

      IF ( .NOT.LELAM ) THEN

        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              ZEPHI(JLON+NSTAGP(JLA),JN)=EPHI(JLON,JN,JLA)
            ENDDO
          ENDDO
        ENDDO

        CALL REESPESM(NFLSUR,NFLEV,ZSPHI,ZEPHI)

        ZCST = -8.*LOG(0.1)
        ZB   = -0.5*ZCST/(NSMAX*NSMAX)
        DO JN = 1 , NFLEV
          DO JJN = 1 , NSMAX
            DO JJM = 0 , JJN
              IND = NASM0(JJM)+(JJN-JJM)*2
              ZSPHI(JN,IND) = ZSPHI(JN,IND)*EXP(ZB*JJN*JJN)
              ZSPHI(JN,IND+1) = ZSPHI(JN,IND+1)*EXP(ZB*JJN*JJN)
            ENDDO
          ENDDO
        ENDDO

        CALL SPEREESM(NFLSUR,NFLEV,ZSPHI,ZEPHI,.FALSE.)

        DO JN = 1 , NFLEV
          DO JLA = 1 , NDGL
            DO JLON = 1 , NLOEN(JLA)
              EPHI(JLON,JN,JLA)=ZEPHI(JLON+NSTAGP(JLA),JN)
            ENDDO
          ENDDO
        ENDDO

      ELSE

!**** LISSAGE SUR L'HORIZONTALE POUR ALADIN

        CALL EBECHFI(ZZEPHI,ZEPHI)

      ENDIF

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**** LISSAGE SUR LA VERTICALE

      CALL TSKVAL(ITASK,IGPTSK)
      DO JLA = 1 , NDGL
        DO JLON = 1 , NLOEN(JLA)

          ZLAT=GELAT(JLON+NSTAGP(JLA))
          ZSTR(1)=1.
          ZSTR(2)=1.
          ZPRESH(NFLEV)=101325.
          CALL GPPRE(1,1,1,NFLEV,VAH,VBH,ZPRESH,ZPRESF)

          DO JLEV=1,NFLEV
            ZPRESF(JLEV) = LOG( ZPRESF(JLEV) )
          ENDDO

          CALL CAINSU(ZLAT,ZPRESF,ZSTR,NFLEV,IGPTSK)

          DO JLEV = 1 , NFLEV

            ILVMNS=MAX(1,JLEV-NCAMNS)
            ILVPLS=MIN(NFLEV,JLEV+NCAPLS)

            DO JJL = 1 , NFLEV
              ZPOIDS(JJL)=0.
            ENDDO

            ZKZ1=QPOVZ(JLEV,IGPTSK)
            DO JJL = ILVMNS , ILVPLS
              IF (JJL.EQ.JLEV) GOTO 413
              ZKZ=(QPOVZ(JJL,IGPTSK)+ZKZ1)*.5
              ZPOIDS(JJL)=RCAPRP*FV(ZPRESF(JLEV),ZPRESF(JJL),ZKZ)
  413         continue
            ENDDO
            ZPOIDS(JLEV)=1.

            ZPOTOT=0.
            DO JJL = ILVMNS , ILVPLS
              ZPOTOT=ZPOTOT+ZPOIDS(JJL)
            ENDDO

            EPHI(JLON,JLEV,JLA)=0.
            DO JJL = ILVMNS , ILVPLS
              EPHI(JLON,JLEV,JLA)=EPHI(JLON,JLEV,JLA)+
     &                   ZEPHI(JLON+NSTAGP(JLA),JJL)*ZPOIDS(JJL)/ZPOTOT
            ENDDO

          ENDDO

        ENDDO
      ENDDO

      DO JN = 1 , NFLEV
        DO JLA = 1 , NDGL
          DO JLON = 1 , NLOEN(JLA)
            ZBID(JLON,JLA,JN)=EPHI(JLON,JN,JLA)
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
     &            NCALOW,NCAGLN,NCANLI,
     &            NCALOE,NCAGLS,NCANLS,
     &            NULOUT,CLVAR,ZBID,LL)

!**--------------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAISSE
