SUBROUTINE CANCER(ROBHDR,ROBODY,YDGOM5)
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
!   F.Suzat       5 -Apr-2018 Report 43t2bf + QAVARA replaced by map_varno_to_nvar
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARDIMO  , ONLY : JPNOTP
USE PARCMA   , ONLY : JPMXVAR
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : LELAM
USE YOMANCS  , ONLY : RMDI
USE YOMDB
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSYRCD   ,NRADOH
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMMP0   , ONLY : MYPROC
USE YOMCST   , ONLY : RG
USE QALBAR   , ONLY : LRESCPL  ,NRESECR
USE QALORI   , ONLY : QCAOBS
USE QACOST   , ONLY : TYPE_QACOST
USE QACOBS   , ONLY : OROLIM   ,ORODIF
USE QAMCOK   , ONLY : RCOEFK
USE QAKEKI   , ONLY : NCQFCO   ,NCQFPC   ,NCQFPI   ,NCQFIN   ,&
 & NCQECO   ,NCQEPC   ,NCQEPI   ,NCQEIN   ,NCLNIN
USE QAVARA   , ONLY : NVXINV,NVMXINV
USE QACTEX   , ONLY : LVERAL
USE VARNO_MODULE, ONLY : VARNO
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE GOM_MOD, ONLY : GID
USE IFS_DBASE_VIEW_MOD     , ONLY : IFS_DBASE_VIEW

IMPLICIT NONE

TYPE(CLASS_SUPERGOM), INTENT(IN) :: YDGOM5
TYPE(IFS_DBASE_VIEW)     , INTENT(INOUT) :: ROBHDR,ROBODY

INTEGER(KIND=JPIM) :: INBCLL(JPMXVAR,JPNOTP,0:25), ICUMCL(JPMXVAR,JPNOTP,0:22)
INTEGER(KIND=JPIM) :: INBCLG(JPMXVAR,JPNOTP,0:25)
INTEGER(KIND=JPIM) :: ITOT(JPMXVAR,JPNOTP), IREJL(JPMXVAR,JPNOTP,0:1)
INTEGER(KIND=JPIM) :: IREJG(JPMXVAR,JPNOTP,0:1), IOROL(2), IOROG(2)
INTEGER(KIND=JPIM) :: INLV(NOBTOT),ITY(NOBTOT)
REAL(KIND=JPRB) :: ZSTRET(2)
REAL(KIND=JPRB) :: ZMREL(JPMXVAR,JPNOTP,2), ZMREG(JPMXVAR,JPNOTP,2)
LOGICAL :: LLTYP(JPNOTP), LLALT, LLORO, LLAND, LLGOT_OROG, LLGOT_LSM
CHARACTER (LEN = 32) :: CLNOM(JPMXVAR)
INTEGER(KIND=JPIM) , DIMENSION(:,:), ALLOCATABLE :: ICODW

INTEGER(KIND=JPIM) :: IADW, IADWB, IADWEC, IBAD, IBODY, INBODY, IBPCEBA, IRET, INFO(1), &
 & IPOSM, IBPFINA, ICQF, ICQF1, ICQF1O, &
 & ICQF2, ICQF2O, ICQF3, ICQF4, ICQFB, IDIM, &
 & IFLAG, IFLG, IFLGB, IFLGEC, IFLGLNB, IFLGLU, &
 & ILEN, ILENF, ILN, INM, INMB, INMS, INOW, IOT, IRG, ITASK, &
 & IVNM, IVNMB, IVNMEC, IWAG, IXNLV, IRESECR, &
 & JJ, JNM, JOBS, JTY, JW, JWB

TYPE(TYPE_QACOST)  :: YLCOST

REAL(KIND=JPRB) :: ZALT, ZCORVE, ZDEN2, ZEPS, ZKZ, ZLAT, ZPRB, ZPRES, &
 & ZPRESB, ZPRH, ZPRM(1), ZRES, ZRG, ZSIGG, ZSIGO, ZALTDIF, ZOROG(1), ZLSM(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER(LEN=10) :: CLV
#include "qastat.func.h"
#include "qabitu.func.h"
#include "abortdb.intfb.h"
#include "getdb.intfb.h"
#include "putdb.intfb.h"

#include "abor1.intfb.h"
#include "cainsu.intfb.h"
#include "casnd1.intfb.h"
#include "casndr1.intfb.h"
#include "map_varno_to_nvar.intfb.h"

!-----------------------------------------------------------------------
! - 1 - Initialisations diverses.
!       ------------------------

IF (LHOOK) CALL DR_HOOK('CANCER',0,ZHOOK_HANDLE)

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
ZMREL (:,:,:) = 0.0_JPRB
INBCLL(:,:,:) = 0
INBCLG(:,:,:) = 0

IOROL (:) = 0
IOROG (:) = 0

ZPRB     = RMDI
ILEN     = 1
ILENF    = 4
IWAG     = 0
LLTYP(:) = .FALSE.

! on n'est pas en multi-taches, donc ITASK doit valoir 1.
ITASK = 1

CALL GETDB('CANCER', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)

IF (IRET /= NOBTOT) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',NOBTOT,', but got =',IRET
  CALL ABORTDB('CANCER', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF


! dimensionnement de ICODW
DO JOBS = 1 , NOBTOT
  INLV(JOBS) = ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)
  ITY(JOBS) = ROBHDR%HDR%OBSTYPE(JOBS)
ENDDO
IXNLV = MAXVAL(INLV(1:NOBTOT))

ALLOCATE (ICODW(NOBTOT,IXNLV))
ICODW(:,:) = 0

!-----------------------------------------------------------------------
!  - 2 - Verification des residus par rapport a sigma.
!        --------------------------------------------

!  - 2.1 -  Boucle sur les obs.
! AJGDB: this should ideally be a loop over observation sets just like in taskob and hop, in which the observation
! information is passed in using the gom_plus structure. Use of the supergom method SINGLE_MODEL_PROFILE_1D
! is not encouraged and should ideally be removed.
DO JOBS = 1 , NOBTOT

  IF ( LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI ) CYCLE

  ZALT      = ROBHDR%HDR%STALT(JOBS)
  ZLAT      = ROBHDR%HDR%LAT(JOBS)
  ZSTRET(1) = QCAOBS(1,JOBS)
  ZSTRET(2) = QCAOBS(2,JOBS)
  IOT       = ROBHDR%HDR%CODETYPE(JOBS)
  INOW      = 0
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

  LLAND= ITY(JOBS)==NSYNOP .AND. (IOT==NSRSCD.OR.IOT==NATSCD.OR.IOT==NSYRCD.OR.IOT==NRADOH)

!  elimination des SYNOP trop eleves
  IF (LLAND .AND. ZALT > OROLIM ) THEN
    LLALT=.TRUE.
    IOROL(1)=IOROL(1)+1
  ELSE
    LLALT=.FALSE.
  ENDIF

!  elimination des SYNOP si (relief modele-altitude obs) > ORODIF
  IF (LLAND .AND. ZALTDIF > ORODIF ) THEN
    LLORO=.TRUE.
    IOROL(2)=IOROL(2)+1
  ELSE
    LLORO=.FALSE.
  ENDIF

!  - 2.2 -  Boucle sur les wagons

  INBODY = ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)
  DO JW = 1 , INBODY

    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JW-1)
    IWAG  = IWAG + 1
    INOW  = INOW + 1
    ZSIGG = ROBODY%ERRSTAT%FG_ERROR(IBODY)
    ZPRH  = ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
    ZPRM(1) = ZPRH

!  recuperation du residu (ROBODY%FG_DEPAR_AT_BODY ou ROBODY%AN_DEPAR_AT_BODY)
!  -----------------------------------------
!FLO MOVED FOR NEW ODB INTERFACE COMPATIBILITY
	IF (NRESECR == 1) THEN
      ZRES  = ROBODY%BODY%FG_DEPAR(IBODY)
	ELSE
      ZRES  = ROBODY%BODY%AN_DEPAR(IBODY)
	ENDIF

    
    IVNM  = ROBODY%BODY%VARNO(IBODY)

!FLOTODO
    CALL MAP_VARNO_TO_NVAR(IVNM,CLV,INMS,INM)    
    IF ( INM < 0.OR. INM > JPMXVAR ) CALL ABOR1('CANCER')
    INMS  = NVXINV(IVNM)
    IBAD  = 0
    IF (IVNM == VARNO%U.OR.IVNM == VARNO%V.OR.&
     & IVNM == VARNO%U10M.OR.IVNM == VARNO%V10M) ICODW(JOBS,INOW)=1  

!  elimination des parametres visiblement mauvais
!  ----------------------------------------------
    IF (ITY(JOBS) == NSYNOP .AND. ZALT > 8807._JPRB) IBAD = 1
    IF (ABS(ZRES) >= 99999._JPRB) IBAD = 1

!  traitement d'une donnee de couche
!  ---------------------------------
    IF ( IVNM == VARNO%DZ .OR. IVNM == VARNO%RHLAY ) THEN

      IF ( IVNM == VARNO%DZ ) THEN
        ZPRB = EXP( ROBODY%BODY%VERTCO_REFERENCE_2(IBODY) )
        ZPRM(1) = LOG( (ZPRB+ZPRH)*0.5_JPRB )
      ELSEIF ( IVNM == VARNO%RHLAY ) THEN
        ZPRB = ROBODY%BODY%VERTCO_REFERENCE_2(IBODY)
        ZPRM(1) = ROBODY%BODY%MF_LOG_P(IBODY)
      ENDIF

      CALL CAINSU(ZLAT,ZPRM,ZSTRET,1,YLCOST)
      ZKZ = YLCOST%PPOVZ(1)

!  couche trop petite
      IF ( ABS(ZPRH-ZPRB) <= 1.0_JPRB ) THEN
        IBAD = 1
      ELSE
        ZCORVE = 1.0_JPRB/(1.0_JPRB+ZKZ*LOG(ZPRB/ZPRH)**2)

        IF ( IVNM == VARNO%DZ ) THEN
          ZSIGG = SQRT(ROBODY%ERRSTAT%FG_ERROR(IBODY)**2 + &
           & ROBODY%BODY%MF_STDDEV(IBODY)**2 - &
           & 2.0_JPRB*ROBODY%ERRSTAT%FG_ERROR(IBODY)* &
           & ROBODY%BODY%MF_STDDEV(IBODY)*ZCORVE)  
        ELSEIF ( IVNM == VARNO%RHLAY ) THEN
          IF ( LRESCPL ) THEN
            ROBODY%ERRSTAT%FG_ERROR(IBODY) = 0.5_JPRB *&
             & SQRT(ROBODY%ERRSTAT%FG_ERROR(IBODY)**2 + &
             & ROBODY%BODY%MF_STDDEV(IBODY)**2 + &
             & 2.0_JPRB*ROBODY%ERRSTAT%FG_ERROR(IBODY)* &
             & ROBODY%BODY%MF_STDDEV(IBODY)*ZCORVE)  
            ZSIGG = ROBODY%ERRSTAT%FG_ERROR(IBODY)
          ENDIF
        ENDIF
      ENDIF

    ENDIF

!  recherche des parametres sur liste noire
!  ----------------------------------------
    IFLG = ROBODY%BODY%DATUM_ANFLAG(IBODY) 
    IFLGLNB = KBITLU(IFLG,NCLNIN,ILEN)

!  elimination des parametres des SYNOP trop eleves
!  ------------------------------------------------
    IF (LLALT) THEN
      IFLGLNB = 1
      IFLG = KBIT1OU0(IFLG,IFLGLNB,NCLNIN)
    ENDIF

!  elimination des parametres des SYNOP pour lesquels
!  relief modele-altitude obs est superieure a ORODIF
!  --------------------------------------------------
    IF (LLORO) IBAD = 1

!  repartition des observations par classe
!  ---------------------------------------
    IF ( IBAD == 0 ) THEN
      ZSIGO = ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)
      ZDEN2 = ZSIGO**2 + ZSIGG**2
      ZRG = ABS(ZRES) / SQRT(ZDEN2)
      IF ( IFLGLNB == 1 ) THEN
        IRG = 25
      ELSE
        IRG = MIN(22,INT(5._JPRB*ZRG))
        ZMREL(INM,ITY(JOBS),1) = ZMREL(INM,ITY(JOBS),1) + ZRES
        ZMREL(INM,ITY(JOBS),2) = ZMREL(INM,ITY(JOBS),2) + ZRES**2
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
      IFLG = KBIT1OU0(IFLG,IFLGLNB,NCLNIN)
    ENDIF

    INBCLL(INM,ITY(JOBS),IRG) = INBCLL(INM,ITY(JOBS),IRG) + 1

    IF ( ZRG >= RCOEFK(ITY(JOBS),INMS) )&
     & IREJL(INM,ITY(JOBS),IFLGLNB) = IREJL(INM,ITY(JOBS),IFLGLNB)+1  

!  ecriture des flags de rejet
!  ---------------------------
    IF ( LRESCPL .AND. .NOT. LVERAL ) THEN
      IFLAG = 0
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFCO)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPC)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFPI)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFIN)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQECO)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEPC)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEPI)
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQEIN)

      IF ( IBAD /= 0 ) THEN
        IBPCEBA = NCQEIN
        IBPFINA = NCQFIN
      ELSEIF ( ZRG >= RCOEFK(ITY(JOBS),INMS) ) THEN
        IBPCEBA = NCQEPI
        IBPFINA = NCQFPI
      ELSEIF ( ZRG >= 0.7_JPRB*RCOEFK(ITY(JOBS),INMS) ) THEN
        IBPCEBA = NCQEPC
        IBPFINA = NCQFCO
      ELSE
        IBPCEBA = NCQECO
        IBPFINA = NCQFCO
      ENDIF

      IF ( IFLGLNB == 1 ) IBPFINA = NCQFIN

      IFLAG = 1
      IFLG  = KBIT1OU0(IFLG,IFLAG,IBPCEBA)
      IFLG  = KBIT1OU0(IFLG,IFLAG,IBPFINA)

      ROBODY%BODY%DATUM_ANFLAG(IBODY)   = IFLG
      ROBODY%BODY%QC_A(IBODY) = ZRG
      ROBODY%BODY%QC_PGE(IBODY) = ZRG
    ENDIF

  ENDDO

ENDDO

!  calcul de divers totaux pour impression
!  ---------------------------------------

IDIM=JPMXVAR*JPNOTP*26
CALL CASND1(INBCLL,INBCLG,IDIM,10)
IDIM=JPMXVAR*JPNOTP*2
CALL CASNDR1(ZMREL,ZMREG,IDIM,11)

CALL CASND1(IOROL,IOROG,2,12)

DO JTY = 1 , JPNOTP
  DO JNM = 1 , JPMXVAR
    DO JJ = 0 , 22
      ITOT(JNM,JTY) = ITOT(JNM,JTY) + INBCLG(JNM,JTY,JJ)
      ICUMCL(JNM,JTY,JJ) = ITOT(JNM,JTY)
    ENDDO
    IF (ITOT(JNM,JTY) /= 0) LLTYP(JTY) = .TRUE.
  ENDDO
ENDDO

IF ( .NOT.LRESCPL .AND. .NOT. LVERAL ) GOTO 400

!-----------------------------------------------------------------------
! - 3 - Rejet des vents dont une composante a ete rejetee.
!       -------------------------------------------------

DO JOBS = 1 , NOBTOT
  IF ( LELAM .AND. ROBHDR%HDR%TRLAT(JOBS) == RMDI ) CYCLE

  DO JW = 1 , INLV(JOBS)-1
    IF ( ICODW(JOBS,JW) == 0 ) CYCLE
    IADW  = ROBODY%REPORT_START_ROW(JOBS)+(JW-1)
    IFLG  = ROBODY%BODY%DATUM_ANFLAG(IADW)
    ICQF  = KBITLU(IFLG,1,ILENF)
    ZPRES = ROBODY%BODY%VERTCO_REFERENCE_1(IADW)

    DO JWB = JW+1 , INLV(JOBS)
      IF ( ICODW(JOBS,JWB) == 0 ) CYCLE
      IADWB  = ROBODY%REPORT_START_ROW(JOBS)+(JWB-1)
      ZPRESB = ROBODY%BODY%VERTCO_REFERENCE_1(IADWB)

      IF ( ZPRES == ZPRESB ) THEN
        IVNMB = ROBODY%BODY%VARNO(IADWB)
        IFLGB = ROBODY%BODY%DATUM_ANFLAG(IADWB)
        ICQFB = KBITLU(IFLGB,1,ILENF)
        IF ( ICQF == ICQFB ) THEN
          CYCLE
        ELSEIF ( ICQF > ICQFB ) THEN
          IFLGLU = IFLG
          IFLGEC = IFLGB
          IADWEC = IADWB
          IVNMEC = IVNMB
        ELSEIF ( ICQF < ICQFB ) THEN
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
        ROBODY%BODY%DATUM_ANFLAG(IADWEC) = IFLGEC
        IF ( ICQF1O+ICQF2O == 0 ) THEN
          IFLGLNB = KBITLU(IFLGB,NCLNIN,ILEN)
!FLO          INMB    = NVMXINV(IVNMEC)
          CALL MAP_VARNO_TO_NVAR(IVNMEC,CLV,INMB,INM)
          IREJL(INMB,ITY(JOBS),IFLGLNB) = IREJL(INMB,ITY(JOBS),IFLGLNB) + 1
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
CALL CASND1(IREJL,IREJG,IDIM,13)

IF (MYPROC == 1) THEN

  WRITE (NULOUT,411) IWAG,MYPROC

  DO JTY = 1 , JPNOTP
    IF ( .NOT.LLTYP(JTY) ) CYCLE
    WRITE (NULOUT,412) JTY

    DO JNM = 1 , JPMXVAR
      IF ( ITOT(JNM,JTY ) == 0) CYCLE
      WRITE (NULOUT,'(A32,/)') CLNOM(JNM)
      WRITE (NULOUT,421) (REAL(JJ,JPRB)*0.01_JPRB, JJ=20,440,20)
      WRITE (NULOUT,420) (INBCLG(JNM,JTY,JJ), JJ=0,21)
      WRITE (NULOUT,421) (100._JPRB*REAL(INBCLG(JNM,JTY,JJ),JPRB)/&
       & MAX(1.0_JPRB,REAL(ICUMCL(JNM,JTY,22),JPRB)), JJ=0,21)  
      WRITE (NULOUT,421) (100._JPRB*REAL(ICUMCL(JNM,JTY,JJ),JPRB)/&
       & MAX(1.0_JPRB,REAL(ICUMCL(JNM,JTY,22),JPRB)), JJ=0,21)  
      WRITE (NULOUT,413)
      ILN = REAL(INBCLG(JNM,JTY,25),JPRB)+REAL(INBCLG(JNM,JTY,24),JPRB)
      WRITE (NULOUT,419) ' WAGONS REJETES : ', IREJG(JNM,JTY,0),&
       & ' (',100._JPRB*REAL(IREJG(JNM,JTY,0),JPRB)/REAL(ITOT(JNM,JTY),JPRB),&
       & '% )  plus',INBCLG(JNM,JTY,23),' ELIMINES (',100._JPRB*&
       & REAL(INBCLG(JNM,JTY,23),JPRB)/REAL(ITOT(JNM,JTY),JPRB),&
       & '% )   -  LISTE NOIRE ( ',ILN,' ) : ',INBCLG(JNM,JTY,24),&
       & ' ELIMINES  et  ',IREJG(JNM,JTY,1),' REJETES (',100._JPRB*&
       & REAL(IREJG(JNM,JTY,1),JPRB)/MAX(1.0_JPRB,REAL(ILN,JPRB)),'% )'  
      WRITE (NULOUT,413)
    ENDDO

  ENDDO

!  Impressions de resultats statistiques supplementaires
!  -----------------------------------------------------

  WRITE (NULOUT,414) IOROG(1),IOROG(2)
  ZEPS = 0.000001_JPRB
  WRITE (NULOUT,415)

  DO JTY = 1 , JPNOTP
    IF (.NOT.LLTYP(JTY)) CYCLE
    WRITE (NULOUT,412) JTY

    DO JNM = 1 , JPMXVAR
      IF ( ITOT(JNM,JTY)  <=  0 ) CYCLE
      WRITE (NULOUT,417) CLNOM(JNM), 'OBS-MOD = ',&
       & ZMREG(JNM,JTY,1)/ITOT(JNM,JTY), ' SIGMA = ',&
       & SQRT(ABS(ZMREG(JNM,JTY,2)/ITOT(JNM,JTY)+ZEPS-&
       & (ZMREG(JNM,JTY,1)/ITOT(JNM,JTY))**2)),&
       & ' (',ITOT(JNM,JTY), ')'  
    ENDDO

  ENDDO

  WRITE (NULOUT,416)

ENDIF

DEALLOCATE(ICODW)

!-----------------------------------------------------------------------
!  - 5 - Mise a jour ODB.
!        ---------------

CALL PUTDB('CANCER', 0, IRET, INFO, 0)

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

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANCER',1,ZHOOK_HANDLE)


END SUBROUTINE CANCER
