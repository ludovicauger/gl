SUBROUTINE CANCER(YDGOM5)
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
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE PARDIMO  , ONLY : JPNOTP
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
USE QAVARA   , ONLY : NVXINV  
USE QACTEX   , ONLY : LVERAL
USE VARNO_MODULE, ONLY : VARNO, NVNUMAX
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE GOM_MOD, ONLY : GID
USE QAIMPO   , ONLY : CLNOM

IMPLICIT NONE

TYPE(CLASS_SUPERGOM), INTENT(IN) :: YDGOM5

INTEGER(KIND=JPIM) :: INBCLL(NVNUMAX,JPNOTP,0:25), INBCLG(NVNUMAX,JPNOTP,0:25) 
INTEGER(KIND=JPIM) :: ICUMCL(NVNUMAX,JPNOTP,0:22), ITOT(NVNUMAX,JPNOTP)
INTEGER(KIND=JPIM) :: IREJL(NVNUMAX,JPNOTP,0:1), IREJG(NVNUMAX,JPNOTP,0:1)
INTEGER(KIND=JPIM) :: IOROL(2), IOROG(2)
REAL(KIND=JPRB) :: ZSTRET(2)
REAL(KIND=JPRB) :: ZMREL(NVNUMAX,JPNOTP,2), ZMREG(NVNUMAX,JPNOTP,2)
LOGICAL :: LLTYP(JPNOTP), LLALT, LLORO, LLAND, LLGOT_OROG, LLGOT_LSM

INTEGER(KIND=JPIM) :: IADWEC, IBAD, IBPCEBA, IRET, INFO(1), ITY, &
 & IPOSM, IBPFINA, ICQF(4), ICQF1O, ICQF2O, IIDIM, &
 & IFLAG, IFLG, IFLGB, IFLGEC, IFLGLNB, IFLGLU, &
 & ILEN, ILENF, ILN, INMS, IOT, IRG, &
 & IVNM, IVNMEC
INTEGER(KIND=JPIM) :: JOBS, JBODY, JJ, JNM, JTY, JJB(2), IND

TYPE(TYPE_QACOST)  :: YLCOST
CHARACTER(LEN=200) :: CL_FMT

REAL(KIND=JPRB) :: ZALT, ZCORVE, ZDEN2, ZEPS, ZKZ, ZLAT, ZPRB, &
 & ZPRH, ZPRM(1), ZRES, ZRG, ZSIGG, ZSIGO, ZALTDIF, ZOROG(1), ZLSM(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "qastat.func.h"
#include "qabitu.func.h"

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"
#include "cainsu.intfb.h"
#include "casnd1.intfb.h"
#include "casndr1.intfb.h"

#include "openmp_obs.h"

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

ILEN     = 1
ILENF    = 4
LLTYP(:) = .FALSE.

CALL GETDB('CANCER', 0, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)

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

  IF ( LELAM .AND. ROBHDR(JOBS,MDBTLA) == RMDI ) CYCLE

  ITY       = ROBHDR(JOBS,MDBOTP)
  ZALT      = ROBHDR(JOBS,MDBALT)
  ZLAT      = ROBHDR(JOBS,MDBLAT)
  ZSTRET(1) = QCAOBS(1,JOBS)
  ZSTRET(2) = QCAOBS(2,JOBS)
  IOT       = ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  IPOSM     = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
  LLGOT_OROG = YDGOM5%SINGLE_MODEL_PROFILE_1D(IPOSM, GID%OROG, ZOROG(:))
  IF (ZALT /= RMDI) THEN
    ZALTDIF = ABS(ZALT-ZOROG(1)/RG)
  ELSE
    ZALTDIF = 0.0_JPRB
  ENDIF
  ROBHDR(JOBS,MDB_OROGRAPHY) = ZOROG(1)/RG

  LLGOT_LSM = YDGOM5%SINGLE_MODEL_PROFILE_1D(IPOSM, GID%VF_LSM, ZLSM(:))
  ROBHDR(JOBS,MDB_LSM) = ZLSM(1)

  LLAND= ((ITY==NSYNOP).AND.(ANY(IOT==(/NSRSCD,NATSCD,NSYRCD,NRADOH/))))

!  elimination des SYNOP trop eleves
  LLALT=(LLAND .AND. ZALT > OROLIM )
  IF (LLALT) IOROL(1)=IOROL(1)+1

!  elimination des SYNOP si (relief modele-altitude obs) > ORODIF
  LLORO=(LLAND .AND. ZALTDIF > ORODIF )
  if (LLORO) IOROL(2)=IOROL(2)+1

!  - 2.2 -  Boucle sur les wagons

  DO JBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1

    ZSIGG = ROBODY(JBODY,MDBFGE)
    ZPRH  = ROBODY(JBODY,MDBPPP)
    ZPRM(1) = ZPRH

!  recuperation du residu (MDBOMF ou MDBOMN)
!  -----------------------------------------
    IF (NRESECR == 1) THEN
      ZRES  = ROBODY(JBODY,MDBOMF)
    ELSE
      ZRES  = ROBODY(JBODY,MDBOMN)
    ENDIF
    IVNM  = ROBODY(JBODY,MDBVNM)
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
        ZPRB = EXP( ROBODY(JBODY,MDBPRL) )
        ZPRM(1) = LOG( (ZPRB+ZPRH)*0.5_JPRB )
      ELSEIF ( IVNM == VARNO%RHLAY ) THEN
        ZPRB = ROBODY(JBODY,MDBPRL)
        ZPRM(1) = ROBODY(JBODY,MDBRBPIO)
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
          ZSIGG = SQRT(ROBODY(JBODY,MDBFGE)**2 + &
           & ROBODY(JBODY,MDBRBOE)**2 - &
           & 2.0_JPRB*ROBODY(JBODY,MDBFGE)* &
           & ROBODY(JBODY,MDBRBOE)*ZCORVE)  
        ELSEIF ( IVNM == VARNO%RHLAY ) THEN
          IF ( LRESCPL ) THEN
            ROBODY(JBODY,MDBFGE) = 0.5_JPRB *&
             & SQRT(ROBODY(JBODY,MDBFGE)**2 + &
             & ROBODY(JBODY,MDBRBOE)**2 + &
             & 2.0_JPRB*ROBODY(JBODY,MDBFGE)* &
             & ROBODY(JBODY,MDBRBOE)*ZCORVE)  
            ZSIGG = ROBODY(JBODY,MDBFGE)
          ENDIF
        ENDIF
      ENDIF

    ENDIF

!  recherche des parametres sur liste noire
!  ----------------------------------------
    IFLG = ROBODY(JBODY,MDBFLG)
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
      ZSIGO = ROBODY(JBODY,MDBFOE)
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
      IFLG = KBIT1OU0(IFLG,IFLGLNB,NCLNIN)
    ENDIF

    INBCLL(IVNM,ITY,IRG) = INBCLL(IVNM,ITY,IRG) + 1

    IF ( ZRG >= RCOEFK(ITY,INMS) ) &
     & IREJL(IVNM,ITY,IFLGLNB) = IREJL(IVNM,ITY,IFLGLNB)+1  
    IVNM  = ROBODY(JBODY,MDBVNM)

!  ecriture des flags de rejet
!  ---------------------------
    IF ( LRESCPL .AND. .NOT. LVERAL ) THEN
      IFLAG = 0
      IFLG  = KBIT1OU0(IFLG,IFLAG,NCQFCO) ! // remise à zero bit 1 à 8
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
      ELSEIF ( ZRG >= RCOEFK(ITY,INMS) ) THEN
        IBPCEBA = NCQEPI
        IBPFINA = NCQFPI
      ELSEIF ( ZRG >= 0.7_JPRB*RCOEFK(ITY,INMS) ) THEN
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

      ROBODY(JBODY,MDBFLG)  = IFLG
      ROBODY(JBODY,MDB_QC_A) = ZRG
      ROBODY(JBODY,MDB_QC_PGE) = ZRG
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
    IF ( LELAM .AND. ROBHDR(JOBS,MDBTLA) == RMDI ) CYCLE

    JJB=0
    ITY = ROBHDR(JOBS,MDBOTP)
    DO JBODY = MLNKH2B(JOBS), MLNKH2B(JOBS+1)-1
      IF (ANY(ROBODY(JBODY,MDBVNM) == (/VARNO%U,VARNO%V,VARNO%U10M,VARNO%V10M/))) THEN
        IF (JJB(1) == 0) THEN
          JJB(1) = JBODY
          IFLG  = ROBODY(JJB(1),MDBFLG)
          ICQF(1) = KBITLU(IFLG,1,ILENF)
        ELSE
          JJB(2) = JBODY
          IFLGB = ROBODY(JJB(2),MDBFLG)
          IF (IFLG /= IFLGB) THEN
            ICQF(2) = KBITLU(IFLGB,1,ILENF)
            IND = 1
            IF ( ICQF(1) < ICQF(2) ) IND=2
            IFLGLU = ROBODY(JJB(IND),MDBFLG)
            IADWEC = JJB(MOD(IND,2)+1)
            IFLGEC = ROBODY(IADWEC,MDBFLG)
            IVNMEC = ROBODY(IADWEC,MDBVNM)
            ICQF1O = KBITLU(IFLGEC,1,ILEN)
            ICQF2O = KBITLU(IFLGEC,2,ILEN)
            DO JJ=1,4
              ICQF(JJ) = KBITLU(IFLGLU,JJ,ILEN)
              IFLGEC = KBIT1OU0(IFLGEC,ICQF(JJ),JJ)
            ENDDO
            ROBODY(IADWEC,MDBFLG) = IFLGEC
            IF ( ICQF1O+ICQF2O == 0 ) THEN
              IFLGLNB = KBITLU(IFLGB,NCLNIN,ILEN)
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

  CL_FMT="(/,'   ******************************************',/,&
    & '   * Impression des diagnostics des residus *',/,&
    & '   ******************************************',//,&
    & ' nombre total de wagons : ',I8,/)"
  WRITE (NULOUT,CL_FMT) size(ROBODY,dim=1)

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

CALL PUTDB('CANCER', 0, IRET, INFO, 0)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANCER',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CANCER
