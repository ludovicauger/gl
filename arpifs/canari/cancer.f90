      SUBROUTINE CANCER
!-----------------------------------------------------------------------
!  DK CANCER : Verification des residus et ecriture des flags
!  ---------
!  auteur        :  P. Moll 06/91
!  modifications :  VC 07/93, Ph.C 11/93, VC 04/94, Ph.C 03/96
!-----------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP
      USE PARCMA   , ONLY : JPMXVAR
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCT0   , ONLY : LELAM    ,LMESSP   ,NPROC
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMANCS  , ONLY : RMDI
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMBFL   ,
     &            NCMBRIL  ,NCMOTP   ,NCMNLV   ,NCMLAT   ,NCMALT   ,
     &            NCMTLA   ,NCMSTD
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMPPP   ,NCMPRL   ,
     &            NCMFOE   ,NCMFGE   ,NCMFGC1  ,NCMRBPIO ,NCMRBOE
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMCOCTP , ONLY : NSYNOP
      USE YOMLUN   , ONLY : NULOUT
      USE QALBAR   , ONLY : LRESCPL  ,NRESECR
      USE QALORI   , ONLY : QCAOBS
      USE QACOST   , ONLY : QPOVZ
      USE QAMCOK   , ONLY : RCOEFK
      USE QAKEKI   , ONLY : NCQFCO   ,NCQFPC   ,NCQFPI   ,NCQFIN   ,
     &            NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,NCLNIN
      USE QAVARA   , ONLY : NVXINV   ,NVMXINV
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT LOGICAL(L)

      INTEGER INBCLL(JPMXVAR,JPNOTP,0:25), ICUMCL(JPMXVAR,JPNOTP,0:22)
      INTEGER INBCLG(JPMXVAR,JPNOTP,0:25)
      INTEGER ITOT (JPMXVAR,JPNOTP), IREJL(JPMXVAR,JPNOTP,0:1)
      INTEGER IREJG(JPMXVAR,JPNOTP,0:1)
      REAL    ZSTRET(2)
      REAL    ZMREL (JPMXVAR,JPNOTP,2), ZMREG (JPMXVAR,JPNOTP,2)
      LOGICAL LLTYP(JPNOTP)
      CHARACTER*32 CLNOM(JPMXVAR)
      INTEGER , DIMENSION(:,:), ALLOCATABLE :: ICODW

#include "fcobs.h"
#include "qastat.h"
#include "qabitu.h"

!-----------------------------------------------------------------------
! - 1 - Initialisations diverses.
!       ------------------------

      CLNOM = ' NON REPERTORIE                 '

      CLNOM(1)=  ' VENT U                         '
      CLNOM(2)=  ' VENT V                         '
      CLNOM(3)=  ' GEOPOTENTIEL                   '
      CLNOM(4)=  ' EPAISSEUR                      '
      CLNOM(5)=  ' HUMIDITE RELATIVE (NIVEAU)     '
      CLNOM(7)=  ' HUMIDITE RELATIVE A 2M         '
      CLNOM(8)=  ' TEMPERATURE                    '
      CLNOM(10)= ' TEMPERATURE A 2M               '
      CLNOM(12)= ' TEMPERATURE DE SURFACE         '
      CLNOM(34)= ' TAUX DE PRECIPITATIONS         '
      CLNOM(46)= ' QUANTITE DE NEIGE              '
      CLNOM(51)= ' RADIANCE BRUTE                 '
      CLNOM(52)= ' FRACTION NUAGEUSE              '
      CLNOM(53)= ' SCATTEROMETRE                  '
      CLNOM(56)= ' VENT U A 10M                   '
      CLNOM(57)= ' VENT V A 10M                   '
      CLNOM(58)= ' HUMIDITE RELATIVE DE COUCHE    '

      ITOT (:,:)    = 0
      IREJL (:,:,:) = 0
      ZMREL (:,:,:) = 0.
      INBCLL(:,:,:) = 0
      INBCLG(:,:,:) = 0

      ZPRB     = RMDI
      ILEN     = 1
      ILENF    = 4
      IWAG     = 0
      LLTYP(:) = .FALSE.

! On n'est pas en multi-taches, donc ITASK doit valoir 1.
      ITASK = 1

!  dimensionnement de ICODW
      IXNLV = 1
      DO JO=1,NOBTOT
        IADO  = MOBPNT(JO)
        INLV  = INTREA(ROBSAR(IADO+NCMNLV))
        IXNLV = MAX( INLV , IXNLV )
      ENDDO

      ALLOCATE (ICODW(NOBTOT,IXNLV))
      ICODW(:,:) = 0

!-----------------------------------------------------------------------
!  - 2 - Verification des residus par rapport a sigma.
!        --------------------------------------------

!  - 2.1 -  Boucle sur les obs.

      DO JOBS = 1 , NOBTOT

        IADO = MOBPNT(JOBS)
        IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) CYCLE

!  retrait du halo nec dans le cas distribue
        IF ( LMESSP.AND.(NPROC.GT.1) ) THEN
          ISTD = INTREA(ROBSAR(IADO+NCMSTD))
          IHALO = KBITLU(ISTD,9,1)
          IF (IHALO.EQ.1) CYCLE
        ENDIF

        IRLN      = INTREA(ROBSAR(IADO+NCMRLN))
        ITY       = INTREA(ROBSAR(IADO+NCMOTP))
        ILFW      = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW     = INTREA(ROBSAR(IADO+NCMBRIL))
        ICMHLN    = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN    = INTREA(ROBSAR(IADO+NCMBLN))
        ZALT      = ROBSAR(IADO+NCMALT)
        ZLAT      = ROBSAR(IADO+NCMLAT)
        ZSTRET(1) = QCAOBS(1,JOBS)
        ZSTRET(2) = QCAOBS(2,JOBS)
        INOW      = 0

!  - 2.2 -  Boucle sur les wagons

        DO JW = IADO+ICMHLN , IADO+IRLN-1 , ICMBLN

          IWAG  = IWAG + 1
          INOW  = INOW + 1
          ZSIGG = ROBSAR(JW+NCMFGE)
          ZPRH  = ROBSAR(JW+NCMPPP)
          ZPRM  = ZPRH

!  recuperation du residu (NCMOMF ou NCMOMN)
!  -----------------------------------------
          ZRES  = ROBSAR(JW+NRESECR)
          IVNM  = INTREA(ROBSAR(JW+NCMVNM))
          INM   = NVMXINV(IVNM)
          IF ( INM.LT.0 .OR. INM.GT.JPMXVAR ) CALL ABOR1('CANCER')
          INMS  = NVXINV(IVNM)
          IBAD  = 0
          IF (IVNM.EQ.NVNUMB( 1).OR.IVNM.EQ.NVNUMB( 2).OR.
     &     IVNM.EQ.NVNUMB(56).OR.IVNM.EQ.NVNUMB(57)) ICODW(JOBS,INOW)=1

!  elimination des parametres visiblement mauvais
!  ----------------------------------------------
          IF (ITY.EQ.NSYNOP .AND. ZALT.GT.8807.) IBAD = 1
          IF (ABS(ZRES).GE.99999.) IBAD = 1

!  traitement d'une donnee de couche
!  ---------------------------------
          IF ( IVNM.EQ.NVNUMB(4) .OR. IVNM.EQ.NVNUMB(58) ) THEN

            IF ( IVNM.EQ.NVNUMB(4) ) THEN
              ZPRB = EXP( ROBSAR(JW+NCMPRL) )
              ZPRM = LOG( (ZPRB+ZPRH)*0.5 )
            ELSEIF ( IVNM.EQ.NVNUMB(58) ) THEN
              ZPRB = ROBSAR(JW+NCMPRL)
              ZPRM = ROBSAR(JW+ILFW+ILRIW+NCMRBPIO)
            ENDIF

            CALL CAINSU(ZLAT,ZPRM,ZSTRET,1,ITASK)
            ZKZ = QPOVZ(1,ITASK)

!  couche trop petite
            IF ( ABS(ZPRH-ZPRB).LE.1. ) THEN
              IBAD = 1
            ELSE
              ZCORVE = 1./(1.+ZKZ*LOG(ZPRB/ZPRH)**2)

              IF ( IVNM.EQ.NVNUMB(4) ) THEN
                ZSIGG = SQRT(ROBSAR(JW+NCMFGE)**2 +
     &           ROBSAR(JW+ILFW+ILRIW+NCMRBOE)**2 -
     &           2.*ROBSAR(JW+NCMFGE)*
     &           ROBSAR(JW+ILFW+ILRIW+NCMRBOE)*ZCORVE)
              ELSEIF ( IVNM.EQ.NVNUMB(58) ) THEN
                IF ( LRESCPL ) THEN                                   
                  ROBSAR(JW+NCMFGE) = 0.5 *
     &             SQRT(ROBSAR(JW+NCMFGE)**2 +
     &             ROBSAR(JW+ILFW+ILRIW+NCMRBOE)**2 +
     &             2.*ROBSAR(JW+NCMFGE)*
     &             ROBSAR(JW+ILFW+ILRIW+NCMRBOE)*ZCORVE)
                  ZSIGG = ROBSAR(JW+NCMFGE)
                ENDIF
              ENDIF
            ENDIF

          ENDIF

!  recherche des parametres sur liste noire
!  ----------------------------------------
          IFLG = INTREA(ROBSAR(JW+NCMFLG))
          IFLGLNB = KBITLU(IFLG,NCLNIN,ILEN)

!  repartition des observations par classe
!  ---------------------------------------
          IF ( IBAD.EQ.0 ) THEN
            ZSIGO = ROBSAR(JW+NCMFOE)
            ZDEN2 = ZSIGO**2 + ZSIGG**2
            ZRG = ABS(ZRES) / SQRT(ZDEN2)
            IF ( IFLGLNB.EQ.1 ) THEN
              IRG = 25
            ELSE
              IRG = MIN(22,INT(5.*ZRG))
              ZMREL(INM,ITY,1) = ZMREL(INM,ITY,1) + ZRES
              ZMREL(INM,ITY,2) = ZMREL(INM,ITY,2) + ZRES**2
            ENDIF
          ELSE
            ZRG = 0.
            IRG = 23 + IFLGLNB
          ENDIF

          INBCLL(INM,ITY,IRG) = INBCLL(INM,ITY,IRG) + 1

          IF ( ZRG.GE.RCOEFK(ITY,INMS) )
     &     IREJL(INM,ITY,IFLGLNB) = IREJL(INM,ITY,IFLGLNB)+1

!  ecriture des flags de rejet
!  ---------------------------
          IF ( LRESCPL ) THEN
            IFLAG = 0
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFCO)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPC)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPI)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFIN)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQECO)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEPC)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEPI)
            IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEIN)

            IF ( IBAD.NE.0 ) THEN
              IBPCEBA = NCQEIN
              IBPFINA = NCQFIN
            ELSEIF ( ZRG.GE.RCOEFK(ITY,INMS) ) THEN
              IBPCEBA = NCQEPI
              IBPFINA = NCQFPI
            ELSEIF ( ZRG.GE.0.7*RCOEFK(ITY,INMS) ) THEN
              IBPCEBA = NCQEPC
              IBPFINA = NCQFCO
            ELSE
              IBPCEBA = NCQECO
              IBPFINA = NCQFCO
            ENDIF

            IF ( IFLGLNB.EQ.1 ) IBPFINA = NCQFIN

            IFLAG = 1
            IFLG  = KBIT1OU0(IFLG,IFLAG,IBPCEBA)
            IFLG  = KBIT1OU0(IFLG,IFLAG,IBPFINA)

            ROBSAR(JW+NCMFLG)  = REAINT(IFLG)
            ROBSAR(JW+NCMFGC1) = ZRG
          ENDIF

        ENDDO

      ENDDO

!  calcul de divers totaux pour impression
!  ---------------------------------------

      IDIM=JPMXVAR*JPNOTP*26
      CALL CASND1(INBCLL,INBCLG,IDIM,10)
      IDIM=JPMXVAR*JPNOTP*2
      CALL CASNDR1(ZMREL,ZMREG,IDIM,11)

      DO JTY = 1 , JPNOTP
        DO JNM = 1 , JPMXVAR
          DO JJ = 0 , 22
            ITOT(JNM,JTY) = ITOT(JNM,JTY) + INBCLG(JNM,JTY,JJ)
            ICUMCL(JNM,JTY,JJ) = ITOT(JNM,JTY)
          ENDDO
          IF (ITOT(JNM,JTY).NE.0) LLTYP(JTY) = .TRUE.
        ENDDO
      ENDDO

      IF ( .NOT.LRESCPL ) GOTO 400

!-----------------------------------------------------------------------
! - 3 - Rejet des vents dont une composante a ete rejetee.
!       -------------------------------------------------

      DO JOBS = 1 , NOBTOT
        IADO   = MOBPNT(JOBS)
        IF ( LELAM .AND. ROBSAR(IADO+NCMTLA).EQ.RMDI ) CYCLE

!  Retrait du halo nec dans le cas distribue
        IF ( LMESSP.AND.(NPROC.GT.1) ) THEN
          ISTD = INTREA(ROBSAR(IADO+NCMSTD))
          IHALO = KBITLU(ISTD,9,1)
          IF (IHALO.EQ.1) CYCLE
        ENDIF

        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        ITY    = INTREA(ROBSAR(IADO+NCMOTP))
        INLV   = INTREA(ROBSAR(IADO+NCMNLV))

        DO JW = 1 , INLV-1
          IF ( ICODW(JOBS,JW).EQ.0 ) CYCLE
          IADW  = IADO + ICMHLN + (JW-1)*ICMBLN            
          IFLG  = INTREA(ROBSAR(IADW+NCMFLG))
          ICQF  = KBITLU(IFLG,1,ILENF)
          ZPRES = ROBSAR(IADW+NCMPPP)

          DO JWB = JW+1 , INLV
            IF ( ICODW(JOBS,JWB).EQ.0 ) CYCLE
            IADWB  = IADO + ICMHLN + (JWB-1)*ICMBLN            
            ZPRESB = ROBSAR(IADWB+NCMPPP)

            IF ( ZPRES.EQ.ZPRESB ) THEN
              IVNMB = INTREA(ROBSAR(IADWB+NCMVNM))
              IFLGB = INTREA(ROBSAR(IADWB+NCMFLG))
              ICQFB = KBITLU(IFLG,1,ILENF)
              IF ( ICQF.EQ.ICQFB ) THEN
                CYCLE
              ELSE IF ( ICQF.GT.ICQFB ) THEN
                IFLGLU = IFLG
                IFLGEC = IFLGB
                IADWEC = IADWB
                IVNMEC = IVNMB
              ELSE IF ( ICQF.LT.ICQFB ) THEN
                IFLGLU = IFLGB
                IFLGEC = IFLG
                IADWEC = IADW
                IVNMEC = IVNM
              ENDIF
              ICQF1O = KBITLU(IFLGEC,1,ILEN)
              ICQF2O = KBITLU(IFLGEC,2,ILEN)
              ICQF1  = KBITLU(IFLGLU,1,ILEN)
              ICQF2  = KBITLU(IFLGLU,2,ILEN)
              ICQF3  = KBITLU(IFLGLU,3,ILEN)
              ICQF4  = KBITLU(IFLGLU,4,ILEN)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF1,1)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF2,2)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF3,3)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF4,4)
              ROBSAR(IADWEC+NCMFLG) = REAINT(IFLGEC)
              IF ( ICQF1O+ICQF2O.EQ.0 ) THEN
                IFLGLNB = KBITLU(IFLGB,NCLNIN,ILEN)
                INMB    = NVMXINV(IVNMEC)
                IREJL(INMB,ITY,IFLGLNB) = IREJL(INMB,ITY,IFLGLNB) + 1
              ENDIF
            ENDIF
          ENDDO

        ENDDO

      ENDDO

!-----------------------------------------------------------------------
!  - 4 - Impression des diagnostics.
!        --------------------------

  400 CONTINUE

      IDIM=JPMXVAR*JPNOTP*2
      CALL CASND1(IREJL,IREJG,IDIM,12)

      IF (MYPROC.EQ.1) THEN

        WRITE (NULOUT,411) IWAG

        DO JTY = 1 , JPNOTP
          IF ( .NOT.LLTYP(JTY) ) CYCLE
          WRITE (NULOUT,412) JTY

          DO JNM = 1 , JPMXVAR
            IF ( ITOT(JNM,JTY ).EQ.0) CYCLE
            WRITE (NULOUT,'(A32,/)') CLNOM(JNM)
            WRITE (NULOUT,421) (REAL(J)/100., J=20,440,20)
            WRITE (NULOUT,420) (INBCLG(JNM,JTY,JJ), JJ=0,21)
            WRITE (NULOUT,421) (100.*REAL(INBCLG(JNM,JTY,JJ))/
     &           MAX(1.,REAL(ICUMCL(JNM,JTY,22))), JJ=0,21)
            WRITE (NULOUT,421) (100.*REAL(ICUMCL(JNM,JTY,JJ))/
     &           MAX(1.,REAL(ICUMCL(JNM,JTY,22))), JJ=0,21)
            WRITE (NULOUT,413)
            ILN = REAL(INBCLG(JNM,JTY,25))+REAL(INBCLG(JNM,JTY,24))
            WRITE (NULOUT,419) ' WAGONS REJETES : ', IREJG(JNM,JTY,0),
     &         ' (',100.*REAL(IREJG(JNM,JTY,0))/REAL(ITOT(JNM,JTY)),
     &         '% )  plus',INBCLG(JNM,JTY,23),' ELIMINES (',100.*
     &         REAL(INBCLG(JNM,JTY,23))/REAL(ITOT(JNM,JTY)),
     &         '% )   -  LISTE NOIRE ( ',ILN,' ) : ',INBCLG(JNM,JTY,24),
     &         ' ELIMINES  et  ',IREJG(JNM,JTY,1),' REJETES (',100.*
     &         REAL(IREJG(JNM,JTY,1))/MAX(1.,REAL(ILN)),'% )'
            WRITE (NULOUT,413)
          ENDDO

        ENDDO

!  Impressions de resultats statistiques supplementaires
!  -----------------------------------------------------

        ZEPS = 0.000001
        WRITE (NULOUT,414)

        DO JTY = 1 , JPNOTP
          IF (.NOT.LLTYP(JTY)) CYCLE
          WRITE (NULOUT,412) JTY

          DO JNM = 1 , JPMXVAR
            IF ( ITOT(JNM,JTY) .LE. 0 ) CYCLE
            WRITE (NULOUT,417) CLNOM(JNM), 'OBS-MOD = ',
     &           ZMREG(JNM,JTY,1)/ITOT(JNM,JTY), ' SIGMA = ',
     &           SQRT(ABS(ZMREG(JNM,JTY,2)/ITOT(JNM,JTY)+ZEPS-
     &           (ZMREG(JNM,JTY,1)/ITOT(JNM,JTY))**2)),
     &           ' (',ITOT(JNM,JTY), ')'
          ENDDO

        ENDDO

        WRITE (NULOUT,416)
        call flush(nulout)

      ENDIF

      DEALLOCATE(ICODW)

!  formats
!  -------
 411  FORMAT(/,'   ******************************************',/,
     &         '   * Impression des diagnostics des residus *',/,
     &         '   ******************************************',//,
     &         ' nombre total de wagons : ',I8,/)
 412  FORMAT(/,12X,'Type d''observations numero ',I2,/)
 413  FORMAT(1X)
 414  FORMAT(/,' Statistiques supplementaires ',/,1X,28('-'))
 416  FORMAT(/' Fin de l''impression des statistiques supplementaires',
     &       ' de CANCER ',/,1X,62('-'),//)
 417  FORMAT(2X,A32,A11,F8.3,A9,F8.3,A2,I5.5,A1)
 419  FORMAT(1X,A,I4,A,F5.1,A,I4,A,F5.1,A,I4,A,I4,A,I4,A,F5.1,A)
 420  FORMAT(22(1X,I5))
 421  FORMAT(22(1X,F5.1))

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CANCER
