SUBROUTINE CANCER(YDGOM5,YDODB)
!-----------------------------------------------------------------------
!   CANCER : Verification des residus et ecriture des flags
!   ------
!-----------------------------------------------------------------------
!  auteur        :  P. Moll 06/91

!  modifications :
!   MS 03/01  adds LVERAL
!   FT 03/02  debug rejet 2e composante vent
!   M. Hamrud    01-Oct-2003 CY28 Cleaning
!   F. Taillefer 05-01-2012  use new QACOST type structure
!   J.Hague      21-Mar-2011 YGOM Derived type added
!   C. Soci      28-Feb-2012 Orog+lsm to be used for Mesan corr fct
!   A.Geer        27-Jul-2012 New GOMs
!   D.Puech     03/2019  Cleaning and new odb calls
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARDIMO  , ONLY : JPNOTP
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : LELAM
USE YOMANCS  , ONLY : RMDI
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSYRCD   ,NRADOH
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMMP0   , ONLY : MYPROC
USE YOMCST   , ONLY : RG
USE QALBAR   , ONLY : LRESCPL  ,NRESECR
USE QALORI   , ONLY : RCALPH, RC2M1, RC2P1, ZUS2C
USE QACOST   , ONLY : TYPE_QACOST
USE QACOBS   , ONLY : OROLIM   ,ORODIF
USE QAMCOK   , ONLY : RCOEFK
USE QAKEKI   , ONLY : NFLFINAL, NFLFG, NFLBLACK
USE QAVARA   , ONLY : NVXINV  
USE QACTEX   , ONLY : LVERAL
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE GOM_MOD, ONLY : GID
USE QAIMPO   , ONLY : CLNOM
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

IMPLICIT NONE

TYPE(CLASS_SUPERGOM), INTENT(IN) :: YDGOM5
CLASS(DBASE),        INTENT(INOUT) :: YDODB   ! Observation database object
TYPE(IFS_DBASE_VIEW)      :: ROBHDR, ROBODY
TYPE(LL)              :: WHERE_CONDS

INTEGER(KIND=JPIM) :: INBCLL(NVNUMAX,JPNOTP,0:25), INBCLG(NVNUMAX,JPNOTP,0:25) 
INTEGER(KIND=JPIM) :: ICUMCL(NVNUMAX,JPNOTP,0:22), ITOT(NVNUMAX,JPNOTP)
INTEGER(KIND=JPIM) :: IREJL(NVNUMAX,JPNOTP,0:1), IREJG(NVNUMAX,JPNOTP,0:1)
INTEGER(KIND=JPIM) :: IOROL(2), IOROG(2)
REAL(KIND=JPRB) :: ZSTRET(2), ZRMU, ZMUDEN, ZGM
REAL(KIND=JPRB) :: ZMREL(NVNUMAX,JPNOTP,2), ZMREG(NVNUMAX,JPNOTP,2)
LOGICAL :: LLTYP(JPNOTP), LLALT, LLORO, LLAND, LLGOT_OROG, LLGOT_LSM

INTEGER(KIND=JPIM) :: IADWEC, IBAD, IBPCEBA, IRET, IRETB, ITY, &
 & IPOSM, IBPFINA, ICQF(4), ICQF1O, ICQF2O, IIDIM, &
 & IFL, IFLG, IFLGB, IFLGEC, IFLGLNB, IFLGLU, &
 & ILN, INMS, IOT, IRG, &
 & IVNM, IVNMEC
INTEGER(KIND=JPIM) :: JOBS, JBODY, JJ, JNM, JTY, JJB(2), IND

TYPE(TYPE_QACOST)  :: YLCOST
CHARACTER(LEN=200) :: CL_FMT

REAL(KIND=JPRB) :: ZALT, ZCORVE, ZDEN2, ZEPS, ZKZ, ZLAT, ZPRB, &
 & ZPRH, ZPRM(1), ZRES, ZRG, ZSIGG, ZSIGO, ZALTDIF, ZOROG(1), ZLSM(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "qastat.func.h"
#include "qabitu.func.h"

#include "abortdb.intfb.h"
#include "cainsu.intfb.h"
#include "casnd1.intfb.h"
#include "casndr1.intfb.h"

!-----------------------------------------------------------------------
! - 1 - Initialisations diverses.
!       ------------------------

IF (LHOOK) CALL DR_HOOK('CANCER',0,ZHOOK_HANDLE)

ITOT (:,:)    = 0
IREJL (:,:,:) = 0
ZMREL (:,:,:) = 0.0_JPRB
INBCLL(:,:,:) = 0
INBCLG(:,:,:) = 0

IOROL (:) = 0
IOROG (:) = 0

LLTYP(:) = .FALSE.

IRET = YDODB%SELECT('cancer_robhdr',  ROBHDR,  PARAMS_LL=WHERE_CONDS)
IRETB = YDODB%SELECT('cancer_robody',  ROBODY,  PARAMS_LL=WHERE_CONDS)
CALL ROBHDR%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_COL_POINTERS()
CALL ROBODY%SETUP_REPORT_INDICES()

IF (IRET /= NOBTOT) THEN ! A REVOIR
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',NOBTOT,', but got =',IRET
  CALL ABORTDB('CANCER', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!-----------------------------------------------------------------------
!  - 2 - Verification des residus par rapport a sigma.
!        --------------------------------------------

!  - 2.1 -  Boucle sur les obs.
! AJGDB: this should ideally be a loop over observation sets just like in taskob and hop, in which the observation
! information is passed in using the gom_plus structure. Use of the supergom method SINGLE_MODEL_PROFILE_1D
! is not encouraged and should ideally be removed.
DO JOBS = 1 , NOBTOT

  IF ( LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI ) CYCLE

  ITY       = ROBHDR%HDR%OBSTYPE(JOBS)
  ZALT      = ROBHDR%HDR%STALT(JOBS)
  ZLAT      = ROBHDR%HDR%LAT(JOBS)
  ZGM = 3.5_JPRB
  IF ( .NOT. LELAM ) THEN
    ZRMU   = SIN(ROBHDR%HDR%TRLAT(JOBS))
    ZMUDEN = RC2P1 + ZRMU * RC2M1
    ZGM    = ZMUDEN * ZUS2C
  ENDIF
  ZSTRET(2) = EXP( RCALPH * (1.0_JPRB/ZGM - ZGM) )
  ZSTRET(1) = ZSTRET(2)**2
  IOT       = ROBHDR%HDR%CODETYPE(JOBS)
  IPOSM     = ROBHDR%INDEX%MAPOMM(JOBS)
  LLGOT_OROG = YDGOM5%SINGLE_MODEL_PROFILE_1D(IPOSM, GID%OROG, ZOROG(:))
  IF (ZALT /= RMDI) THEN
    ZALTDIF = ABS(ZALT-ZOROG(1)/RG)
  ELSE
    ZALTDIF = 0.0_JPRB
  ENDIF
  ROBHDR%MODSURF%OROGRAPHY(JOBS) = ZOROG(1)/RG

  LLGOT_LSM = YDGOM5%SINGLE_MODEL_PROFILE_1D(IPOSM, GID%VF_LSM, ZLSM(:))
  ROBHDR%MODSURF%LSM(JOBS) = ZLSM(1)

  LLAND= ((ITY==NSYNOP).AND.(ANY(IOT==(/NSRSCD,NATSCD,NSYRCD,NRADOH/))))

!  elimination des SYNOP trop eleves
  LLALT=(LLAND .AND. ZALT > OROLIM )
  IF (LLALT) IOROL(1)=IOROL(1)+1

!  elimination des SYNOP si (relief modele-altitude obs) > ORODIF
  LLORO=(LLAND .AND. ZALTDIF > ORODIF )
  IF (LLORO) IOROL(2)=IOROL(2)+1

!  - 2.2 -  Boucle sur les wagons

  DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)

    ZSIGG = ROBODY%ERRSTAT%FG_ERROR(JBODY)
    ZPRH  = ROBODY%BODY%VERTCO_REFERENCE_1(JBODY)
    ZPRM(1) = ZPRH

!  recuperation du residu (MDBOMF ou MDBOMN)
!  -----------------------------------------
<<<<<<< HEAD
    ZRES  = ROBODY(IBODY,IRESECR)
    IVNM  = ROBODY(IBODY,MDBVNM)
    INM   = NVMXINV(IVNM)
    IF ( INM < 0.OR. INM > JPMXVAR ) CALL ABOR1('CANCER')
    IF ( INM == 0 ) CYCLE
=======
    IF (NRESECR == 1) THEN
      ZRES  = ROBODY%BODY%FG_DEPAR(JBODY)
    ELSE
      ZRES  = ROBODY%BODY%AN_DEPAR(JBODY)
    ENDIF
    IVNM  = ROBODY%BODY%VARNO(JBODY)
>>>>>>> mf-CY46T1_bf.02
    INMS  = NVXINV(IVNM)
    IBAD  = 0

!  elimination des parametres visiblement mauvais
!  ----------------------------------------------
    IF (ITY == NSYNOP .AND. ZALT > 8807._JPRB) IBAD = 1
    IF (ABS(ZRES) >= 99999._JPRB) IBAD = 1

!  traitement d'une donnee de couche
!  ---------------------------------
    IF ( IVNM == VARNO%DZ .OR. IVNM == VARNO%RHLAY ) THEN

      IF ( IVNM == VARNO%DZ ) THEN
        ZPRB = EXP( ROBODY%BODY%VERTCO_REFERENCE_2(JBODY) )
        ZPRM(1) = LOG( (ZPRB+ZPRH)*0.5_JPRB )
      ELSEIF ( IVNM == VARNO%RHLAY ) THEN
        ZPRB = ROBODY%BODY%VERTCO_REFERENCE_2(JBODY)
        ZPRM(1) = ROBODY%BODY%MF_LOG_P(JBODY)
! else ???
      ENDIF

      CALL CAINSU(ZLAT,ZPRM,ZSTRET,1,YLCOST)
      ZKZ = YLCOST%PPOVZ(1)

!  couche trop petite
      IF ( ABS(ZPRH-ZPRB) <= 1.0_JPRB ) THEN
        IBAD = 1
      ELSE
        ZCORVE = 1.0_JPRB/(1.0_JPRB+ZKZ*LOG(ZPRB/ZPRH)**2)

        IF ( IVNM == VARNO%DZ ) THEN
          ZSIGG = SQRT(ROBODY%ERRSTAT%FG_ERROR(JBODY)**2 + &
           & ROBODY%BODY%MF_STDDEV(JBODY)**2 - &
           & 2.0_JPRB*ROBODY%ERRSTAT%FG_ERROR(JBODY)* &
           & ROBODY%BODY%MF_STDDEV(JBODY)*ZCORVE)  
        ELSEIF ( IVNM == VARNO%RHLAY ) THEN
          IF ( LRESCPL ) THEN
            ROBODY%ERRSTAT%FG_ERROR(JBODY) = 0.5_JPRB *&
             & SQRT(ROBODY%ERRSTAT%FG_ERROR(JBODY)**2 + &
             & ROBODY%BODY%MF_STDDEV(JBODY)**2 + &
             & 2.0_JPRB*ROBODY%ERRSTAT%FG_ERROR(JBODY)* &
             & ROBODY%BODY%MF_STDDEV(JBODY)*ZCORVE)  
            ZSIGG = ROBODY%ERRSTAT%FG_ERROR(JBODY)
          ENDIF
        ENDIF
      ENDIF

    ENDIF

!  recherche des parametres sur liste noire
!  ----------------------------------------
    IFLG = ROBODY%BODY%DATUM_ANFLAG(JBODY)
    IFLGLNB = KBITLU(IFLG,NFLBLACK+4,1)

!  elimination des parametres des SYNOP trop eleves
!  ------------------------------------------------
    IF (LLALT) THEN
      IFLG = KBIT1OU0(IFLG,1,NFLBLACK+4)
    ENDIF

!  elimination des parametres des SYNOP pour lesquels
!  relief modele-altitude obs est superieure a ORODIF
!  --------------------------------------------------
    IF (LLORO) IBAD = 1

!  repartition des observations par classe
!  ---------------------------------------
    IF ( IBAD == 0 ) THEN
      ZSIGO = ROBODY%ERRSTAT%FINAL_OBS_ERROR(JBODY)
      ZDEN2 = ZSIGO**2 + ZSIGG**2
      ZRG = ABS(ZRES) / SQRT(ZDEN2)
      IF ( IFLGLNB == 1 ) THEN
        IRG = 25
      ELSE
        IRG = MIN(22,INT(5._JPRB*ZRG))
        ZMREL(IVNM,ITY,1) = ZMREL(IVNM,ITY,1) + ZRES
        ZMREL(IVNM,ITY,2) = ZMREL(IVNM,ITY,2) + ZRES**2
      ENDIF
    ELSE
      ZRG = 0.0_JPRB
      IRG = 23 + IFLGLNB
    ENDIF

    IF ( IBAD == 0 .AND. IFLGLNB == 0 .AND. IRG < 0 ) THEN
      write(0,*) '  cas obs residu indetermine --> a ne pas utiliser '
      ZRG=0.0_JPRB
      IBAD=1
      IRG=24
      IFLGLNB=1
<<<<<<< HEAD
      IFLG = KBIT1OU0(IFLG,IFLGLNB,NCLNIN)
    ENDIF

    INBCLL(INM,ITY(JOBS),IRG) = INBCLL(INM,ITY(JOBS),IRG) + 1
=======
      IFLG = KBIT1OU0(IFLG,IFLGLNB,NFLBLACK+4)
    ENDIF

    INBCLL(IVNM,ITY,IRG) = INBCLL(IVNM,ITY,IRG) + 1
>>>>>>> mf-CY46T1_bf.02

    IF ( ZRG >= RCOEFK(ITY,INMS) ) &
     & IREJL(IVNM,ITY,IFLGLNB) = IREJL(IVNM,ITY,IFLGLNB)+1  
    IVNM  = ROBODY%BODY%VARNO(JBODY)

!  ecriture des flags de rejet
!  ---------------------------
    IF ( LRESCPL .AND. .NOT. LVERAL ) THEN
      DO IFL=1, 4
         IFLG  = KBIT1OU0(IFLG,0,NFLFINAL+IFL) ! // remise à zero bit 1 à 8
         IFLG  = KBIT1OU0(IFLG,0,NFLFG+IFL)
      ENDDO

      IF ( IBAD /= 0 ) THEN
        IBPCEBA = NFLFG+4 ! fg incorrect
        IBPFINA = NFLFINAL+4 ! final incorrect
      ELSEIF ( ZRG >= RCOEFK(ITY,INMS) ) THEN
        IBPCEBA = NFLFG+3 ! fg  partiellement incorrect
        IBPFINA = NFLFINAL+3 ! final partiellement incorrect
      ELSEIF ( ZRG >= 0.7_JPRB*RCOEFK(ITY,INMS) ) THEN
        IBPCEBA = NFLFG+2 ! fg partiellement correct
        IBPFINA = NFLFINAL+1 ! final correct
      ELSE
        IBPCEBA = NFLFG+1 ! fg correct
        IBPFINA = NFLFINAL+1 ! final correct
      ENDIF

      IF ( IFLGLNB == 1 ) IBPFINA = NFLFINAL+4 ! final incorrect

      IFLG  = KBIT1OU0(IFLG,1,IBPCEBA)
      IFLG  = KBIT1OU0(IFLG,1,IBPFINA)

      ROBODY%BODY%DATUM_ANFLAG(JBODY)  = IFLG
      ROBODY%BODY%QC_A(JBODY) = ZRG
      ROBODY%BODY%QC_PGE(JBODY) = ZRG
    ENDIF

  ENDDO

ENDDO

!  calcul de divers totaux pour impression
!  ---------------------------------------

IIDIM=NVNUMAX*JPNOTP*26
CALL CASND1(INBCLL,INBCLG,IIDIM,10)
IIDIM=NVNUMAX*JPNOTP*2
CALL CASNDR1(ZMREL,ZMREG,IIDIM,11)

CALL CASND1(IOROL,IOROG,2,12)

DO JTY = 1 , JPNOTP
  DO JNM = 1 , NVNUMAX
    DO JJ = 0 , 22
      ITOT(JNM,JTY) = ITOT(JNM,JTY) + INBCLG(JNM,JTY,JJ)
      ICUMCL(JNM,JTY,JJ) = ITOT(JNM,JTY)
    ENDDO
    IF (ITOT(JNM,JTY) /= 0) LLTYP(JTY) = .TRUE.
  ENDDO
ENDDO


!-----------------------------------------------------------------------
! - 3 - Rejet des vents dont une composante a ete rejetee.
!       -------------------------------------------------


IF (LRESCPL .OR. LVERAL) THEN     
  DO JOBS = 1 , NOBTOT
    IF ( LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI ) CYCLE

    JJB=0
    ITY = ROBHDR%HDR%OBSTYPE(JOBS)
    DO JBODY = ROBODY%REPORT_START_ROW(JOBS),ROBODY%REPORT_END_ROW(JOBS)
      IF (ANY(ROBODY%BODY%VARNO(JBODY) == (/VARNO%U,VARNO%V,VARNO%U10M,VARNO%V10M/))) THEN
        IF (JJB(1) == 0) THEN
          JJB(1) = JBODY
          IFLG  = ROBODY%BODY%DATUM_ANFLAG(JJB(1))
          ICQF(1) = KBITLU(IFLG,NFLFINAL+1,4)
        ELSE
          JJB(2) = JBODY
          IFLGB = ROBODY%BODY%DATUM_ANFLAG(JJB(2))
          IF (IFLG /= IFLGB) THEN
            ICQF(2) = KBITLU(IFLGB,NFLFINAL+1,4)
            IND = 1
            IF ( ICQF(1) < ICQF(2) ) IND=2
            IFLGLU = ROBODY%BODY%DATUM_ANFLAG(JJB(IND))
            IADWEC = JJB(MOD(IND,2)+1)
            IFLGEC = ROBODY%BODY%DATUM_ANFLAG(IADWEC)
            IVNMEC = ROBODY%BODY%VARNO(IADWEC)
            ICQF1O = KBITLU(IFLGEC,NFLFINAL+1,1)
            ICQF2O = KBITLU(IFLGEC,NFLFINAL+2,1)
            DO JJ=1,4
              ICQF(JJ) = KBITLU(IFLGLU,NFLFINAL+JJ,1)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF(JJ),JJ)
            ENDDO
            ROBODY%BODY%DATUM_ANFLAG(IADWEC) = IFLGEC
            IF ( ICQF1O+ICQF2O == 0 ) THEN
              IFLGLNB = KBITLU(IFLGB,NFLBLACK+4,1)
              IREJL(IVNMEC,ITY,IFLGLNB) = IREJL(IVNMEC,ITY,IFLGLNB) + 1
            ENDIF
            CYCLE
          ENDIF ! flags differents
        ENDIF 
      ENDIF ! vents
    ENDDO ! body
  ENDDO ! hdr
ENDIF

!-----------------------------------------------------------------------
!  - 4 - Impression des diagnostics.
!        --------------------------

IIDIM=NVNUMAX*JPNOTP*2
CALL CASND1(IREJL,IREJG,IIDIM,13)

IF (MYPROC == 1) THEN

<<<<<<< HEAD
  WRITE (NULOUT,411) IWAG,MYPROC
=======
  CL_FMT="(/,'   ******************************************',/,&
           & '   * Impression des diagnostics des residus *',/,&
           & '   ******************************************',//,&
           & ' nombre total de wagons : ',I8,/)"
  WRITE (NULOUT,CL_FMT) IRETB
>>>>>>> mf-CY46T1_bf.02

  DO JTY = 1 , JPNOTP
    IF ( .NOT.LLTYP(JTY) ) CYCLE
    WRITE (NULOUT,"(/,12X,'Type d''observations numero ',I2,/)") JTY

    DO JNM = 1 , NVNUMAX
      IF ( ITOT(JNM,JTY ) == 0) CYCLE
      WRITE (NULOUT,'(A32,/)') CLNOM(JNM)
      WRITE (NULOUT,"(22(1X,F5.1))") (REAL(JJ,JPRB)*0.01_JPRB, JJ=20,440,20)
      WRITE (NULOUT,"(22(1X,I5))") (INBCLG(JNM,JTY,JJ), JJ=0,21)
      WRITE (NULOUT,"(22(1X,F5.1))") (100._JPRB*REAL(INBCLG(JNM,JTY,JJ),JPRB)/&
       & MAX(1.0_JPRB,REAL(ICUMCL(JNM,JTY,22),JPRB)), JJ=0,21)  
      WRITE (NULOUT,"(22(1X,F5.1))") (100._JPRB*REAL(ICUMCL(JNM,JTY,JJ),JPRB)/&
       & MAX(1.0_JPRB,REAL(ICUMCL(JNM,JTY,22),JPRB)), JJ=0,21)  
      WRITE (NULOUT,"(1X)")
      ILN = REAL(INBCLG(JNM,JTY,25),JPRB)+REAL(INBCLG(JNM,JTY,24),JPRB)
      WRITE (NULOUT,"(1X,A,I4,A,F5.1,A,I4,A,F5.1,A,I4,A,I4,A,I4,A,F5.1,A)") &
       & ' wagons rejetes : ', IREJG(JNM,JTY,0),&
       & ' (',100._JPRB*REAL(IREJG(JNM,JTY,0),JPRB)/REAL(ITOT(JNM,JTY),JPRB),&
       & '% )  plus',INBCLG(JNM,JTY,23),' elimines (',100._JPRB*&
       & REAL(INBCLG(JNM,JTY,23),JPRB)/REAL(ITOT(JNM,JTY),JPRB),&
       & '% )   -  liste noire ( ',ILN,' ) : ',INBCLG(JNM,JTY,24),&
       & ' elimines  et  ',IREJG(JNM,JTY,1),' rejetes (',100._JPRB*&
       & REAL(IREJG(JNM,JTY,1),JPRB)/MAX(1.0_JPRB,REAL(ILN,JPRB)),'% )'  
      WRITE (NULOUT,"(1X)")
    ENDDO

  ENDDO

!  Impressions de resultats statistiques supplementaires
!  -----------------------------------------------------

  CL_FMT="(/,' Elimination des SYNOP sur relief:',/,&
    & '    altitude station trop haute: ',I5,/,&
    & '    relief modele trop eloigne:  ',I5,/,1X)"
  WRITE (NULOUT,CL_FMT) IOROG(1),IOROG(2)
  ZEPS = 0.000001_JPRB
  WRITE (NULOUT,"(/,' Statistiques supplementaires ',/,1X,28('-'))")

  DO JTY = 1 , JPNOTP
    IF (.NOT.LLTYP(JTY)) CYCLE
    WRITE (NULOUT,"(/,12X,'Type d''observations numero ',I2,/)") JTY

    DO JNM = 1 , NVNUMAX
      IF ( ITOT(JNM,JTY)  <=  0 ) CYCLE
      WRITE (NULOUT,"(2X,A32,A11,F8.3,A9,F8.3,A2,I5.5,A1)") CLNOM(JNM), 'OBS-MOD = ',&
       & ZMREG(JNM,JTY,1)/ITOT(JNM,JTY), ' SIGMA = ',&
       & SQRT(ABS(ZMREG(JNM,JTY,2)/ITOT(JNM,JTY)+ZEPS-&
       & (ZMREG(JNM,JTY,1)/ITOT(JNM,JTY))**2)),&
       & ' (',ITOT(JNM,JTY), ')'  
    ENDDO

  ENDDO

  WRITE (NULOUT,"(/' Fin de l''impression des statistiques supplementaires',&
    & ' de CANCER ',/,1X,62('-'),//)")

ENDIF ! myproc==1

!-----------------------------------------------------------------------
!  - 5 - Mise a jour ODB.
!        ---------------

<<<<<<< HEAD
CALL PUTDB('CANCER', 0, IRET, INFO, 0, ZINFO, 0)

!-----------------------------------------------------------------------
!  - 6 - Formats.
!        -------

411 FORMAT(/,'   ******************************************',/,&
 & '   * Impression des diagnostics des residus *',/,&
 & '   ******************************************',//,&
 & ' nombre total de wagons : ',I8,' MYPROC = ',I3/)  
412 FORMAT(/,12X,'Type d''observations numero ',I2,/)
413 FORMAT(1X)
414 FORMAT(/,' Elimination des SYNOP sur relief:',/,&
 & '    altitude station trop haute: ',I5,/,&
 & '    relief modele trop eloigne:  ',I5,/,1X)  
415 FORMAT(/,' Statistiques supplementaires ',/,1X,28('-'))
416 FORMAT(/' Fin de l''impression des statistiques supplementaires',&
 & ' de CANCER ',/,1X,62('-'),//)  
417 FORMAT(2X,A32,A11,F8.3,A9,F8.3,A2,I5.5,A1)
419 FORMAT(1X,A,I4,A,F5.1,A,I4,A,F5.1,A,I4,A,I4,A,I4,A,F5.1,A)
420 FORMAT(22(1X,I5))
421 FORMAT(22(1X,F5.1))
=======
IRET = YDODB%PUT(ROBHDR)
IRETB = YDODB%PUT(ROBODY)
>>>>>>> mf-CY46T1_bf.02

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANCER',1,ZHOOK_HANDLE)

END SUBROUTINE CANCER
