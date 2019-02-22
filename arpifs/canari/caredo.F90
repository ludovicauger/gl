SUBROUTINE CAREDO

!**** SUBROUTINE CAREDO - FIND REDUNDANT DRIBU REPORTS

!          FRANCOISE TAILLEFER   METEO-FRANCE    30/07/2009

!*    PURPOSE
!     -------
!        FIND REDUNDANT DRIBU REPORTS (SEVERAL IDENTICAL OBS IN THE SAME TIMESLOT).
!        CODE MAINLY FROM THE ROUTINE REDGL.

!**   INTERFACE
!     ---------
!        CALL CAREDO
!        CAREDO IS CALLED BY SUBROUTINE CAMELO IN CASE OF ECMA ODB

!*    METHOD
!     ------
!        REDUNDANT REPORTS ARE SEARCHED AMONG ALL THE DRIBUs.
!        THE WORK IS DONE BY PROCESSOR 1, IT TAKES INTO MEMORY ALL
!        THE OBSERVATIONS FROM THE ODB.
!        ONLY THE REPORT CLOSEST TO THE ANALYSIS TIME IS RETAINED
!        AND THE REST ARE REDUNDANT, THEY ARE BLACKLISTED.

!*    EXTERNALS
!     ---------
!        REFTIM  - GET REFERENCE TIME

!**   MODIFICATIONS
!     -------------
!        F. Taillefer : 03/2014  add redundant NATSCD search
!        K. Yessad (July 2014): Move some variables.
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBA   , ONLY : MNBOTPG
USE YOMCOCTP , ONLY : NDRIBU   ,NSYNOP   ,NATSCD
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANA   , ONLY : NANDAT   ,NANTIM
USE YOMANCS  , ONLY : RDEGREES
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC
USE YOMDB
USE ECSORT_MIX , ONLY : KEYSORT
USE QAKEKI   , ONLY : NCLNIN
USE QABOIT   , ONLY : MNBOBO   ,MPROBO 

!-----------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),ALLOCATABLE :: ZGLSEA(:,:), ZSYGLSCD(:,:), ZGLSCD(:,:)

CHARACTER (LEN=8) ::  CLRFID, CLSTID
CHARACTER (LEN=5) ::  CLOBTYP
LOGICAL :: LLEXIT_INNER_LOOP

INTEGER(KIND=JPIM),ALLOCATABLE :: JSTA(:), JEND(:)

INTEGER(KIND=JPIM) :: IAN, ICU, IOBS, IRET, ISIZE, INFO(1), &
 & IEND, INSQ, IOBDAT, IOBETM, IOBTYP, IPR1, IPR2, IOBCOD, &
 & IREFPO, IRF, IRFDAT, IRFETM, IRFONM, IRFOTP, ISTA, JW, INGLSCD, &
 & JOBS, JREF, JSEQ, IGLSEA, INGLSEA, IBODY, INBODY, IFLG, IF1, IGLSCD

INTEGER(KIND=JPIM) :: I_MKEY(2)
INTEGER(KIND=JPIM) :: IBOX, ITYPO 

REAL(KIND=JPRB) :: Z_ST, Z_ST_JOBS, ZOBLAT, ZOBLON, ZRFLAT, ZRFLON, ZS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abor1.intfb.h"
#include "reftim.intfb.h"

#include "qabitu.func.h"

#include "openmp_obs.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAREDO',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------
!        1.       INITIALIZE
!                 ----------

CALL REFTIM(NANDAT,NANTIM,IAN)

IF1=1

!  - 1.1 -  chargement en memoire de toutes les observations

WRITE(NULOUT,'(/,'' CAREDO --> chargement global des observations '',/)')

CALL GETDB('CAREDO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)

!  - 1.2 -  recherche du nombre de DRIBUs

IGLSEA = MNBOTPG(NDRIBU)
WRITE(NULOUT,'('' *** NO. OF DRIBU REPORTS:'',I10)') IGLSEA

!  - 1.3 -  recherche du nombre de SYNOP

IGLSCD = MNBOTPG(NSYNOP)

IF (IGLSEA == 0 .AND. IGLSCD == 0) THEN
  WRITE(NULOUT,'(''     NO DRIBU and NO SYNOP : EXIT FROM CAREDO '')')
  CALL PUTDB('CAREDO',0,IRET,INFO,0)
  IF (LHOOK) CALL DR_HOOK('CAREDO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!-----------------------------------------------------------------------
!        2.       ALLOCATE AND PRESET GLOBAL ARRAYS
!                 ---------------------------------

INGLSEA = IGLSEA
INGLSCD = IGLSCD

ALLOCATE(ZGLSEA(3,INGLSEA))
ZGLSEA(:,:) = 0.0_JPRB
ALLOCATE(ZSYGLSCD(3,INGLSCD))
ZSYGLSCD(:,:)=0.0_JPRB

!-----------------------------------------------------------------------
!        3.       FILL GLOBAL ARRAYS
!                 ------------------

IGLSEA = 0
IGLSCD = 0

!           3.1   LOOP OVER OBSERVATIONS

OBS_LOOP2: DO JOBS = 1,NOBTOTG

  IOBTYP = ROBHDR(JOBS,MDBOTP)

  IF (IOBTYP == NSYNOP) THEN
    IOBCOD = ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
    IF (IOBCOD == NATSCD) THEN
      IGLSCD = IGLSCD + 1
      ZSYGLSCD(1,IGLSCD) = JOBS
      ZSYGLSCD(2,IGLSCD) = ROBHDR(JOBS,MDBSID)
      ZSYGLSCD(3,IGLSCD) = ROBHDR(JOBS,MDBONM)
    ENDIF
  ELSEIF (IOBTYP == NDRIBU) THEN
    IGLSEA = IGLSEA + 1
    ZGLSEA(1,IGLSEA) = JOBS
    ZGLSEA(2,IGLSEA) = ROBHDR(JOBS,MDBSID)
    ZGLSEA(3,IGLSEA) = ROBHDR(JOBS,MDBONM)
  ENDIF

ENDDO OBS_LOOP2

!           3.2   CROSS CHECK

IF (IGLSEA /= INGLSEA) THEN
  WRITE(NULOUT,'('' *** ERROR IN CAREDO : '')')
  WRITE(NULOUT,'(''     IGLSEA = '',I10)') IGLSEA
  WRITE(NULOUT,'(''     INGLSEA= '',I10)') INGLSEA
  CALL ABOR1('CAREDO : ERROR 1')
ENDIF

INGLSCD = IGLSCD
WRITE(NULOUT,'('' *** NO. OF NATSCD REPORTS:'',I10)') INGLSCD

IF (INGLSCD /= 0) THEN
  ALLOCATE(ZGLSCD(3,INGLSCD))
  ZGLSCD(1,:)=ZSYGLSCD(1,1:INGLSCD)
  ZGLSCD(2,:)=ZSYGLSCD(2,1:INGLSCD)
  ZGLSCD(3,:)=ZSYGLSCD(3,1:INGLSCD)
ENDIF
DEALLOCATE(ZSYGLSCD)

!-----------------------------------------------------------------------
!   WORK on the DRIBUs
!-----------------------------------------------------------------------
IF (INGLSEA == 0) GOTO 100

CLOBTYP = 'DRIBU'

ZS=0.3_JPRB

ALLOCATE(JSTA(INGLSEA))
ALLOCATE(JEND(INGLSEA))

LLEXIT_INNER_LOOP = .FALSE.

!-----------------------------------------------------------------------
!        4.       SORT
!                 ----

I_MKEY(1) = 2
I_MKEY(2) = 3
ISIZE = INGLSEA

CALL KEYSORT(IRET, ZGLSEA, ISIZE, MULTIKEY=I_MKEY, TRANSPOSED=.TRUE.)

!     ------------------------------------------------------------------
!        5.       INITIALISE SEARCH
!                 -----------------

INSQ = 0
ISTA = 1
IEND = 1
IOBS = ZGLSEA(1,1)
Z_ST = ROBHDR(IOBS,MDBSID)

!           5.1   LOOP OVER THE GLOBAL "DRIBU" ARRAY
!                 - THESE ARE SORTED WITH STATION ID IN A UNIQUE WAY

DO JOBS = 2,INGLSEA
  IOBS = ZGLSEA(1,JOBS)

!           5.2   SEARCH FOR A SEQUENCE OF MORE THAN 2 SAME STATION IDS
!                 AND COMPOSE THE INITIAL ENTRIES FOR DISTRIBUTION

  Z_ST_JOBS = ROBHDR(IOBS,MDBSID)
  IF (Z_ST_JOBS == Z_ST) THEN
    IEND = JOBS
  ELSE
    IF (IEND > ISTA) THEN
      INSQ = INSQ + 1
      JSTA(INSQ) = ISTA
      JEND(INSQ) = IEND
    ENDIF
    Z_ST = ROBHDR(IOBS,MDBSID)
    ISTA = JOBS
    IEND = JOBS
  ENDIF
ENDDO
IF (IEND > ISTA) THEN
  INSQ = INSQ + 1
  JSTA(INSQ) = ISTA
  JEND(INSQ) = IEND
ENDIF

!-----------------------------------------------------------------------
!        6.       STUDY THE GLOBAL TIME-LOCATION ARRAY
!                 ------------------------------------

!           6.1   START THE LOOP OVER THE SEQUENCES

SEQUENCE_LOOP: DO JSEQ = 1,INSQ

!           6.2   START THE OUTER LOOP

  OUTER_LOOP: DO JREF = JSTA(JSEQ),JEND(JSEQ)-1
    IREFPO = ZGLSEA(1,JREF)

    ZRFLAT = ROBHDR(IREFPO,MDBLAT)
    ZRFLON = ROBHDR(IREFPO,MDBLON)
    IRFOTP = ROBHDR(IREFPO,MDBOTP)
    IRFDAT = ROBHDR(IREFPO,MDBDAT)
    IRFETM = ROBHDR(IREFPO,MDBETM)
    IRFONM = ROBHDR(IREFPO,MDBONM)
    CLRFID = TRANSFER(ROBHDR(IREFPO,MDBSID), CLRFID)

    CALL REFTIM(IRFDAT,IRFETM,IRF)

!           6.3   START THE INNER LOOP

    INNER_LOOP: DO JOBS = JREF+1,JEND(JSEQ)
      IOBS = ZGLSEA(1,JOBS)

!           6.4   COLLECT AND TEST HEADER INFORMATION

!*             6.4.1   OBSERVATION TYPE (TRIVIAL)

      IOBTYP = ROBHDR(IOBS,MDBOTP)
      IF(IRFOTP /= IOBTYP) CYCLE INNER_LOOP

!*             6.4.2   STATION ID

      CLSTID = TRANSFER(ROBHDR(IOBS,MDBSID), CLSTID)
      IF(CLRFID /= CLSTID) CYCLE INNER_LOOP

!*             6.4.3   DISTANCE BETWEEN REPORTS

      ZOBLAT = ROBHDR(IOBS,MDBLAT)
      ZOBLON = ROBHDR(IOBS,MDBLON)
      IF ((ABS(ZOBLAT-ZRFLAT)+ABS(ZOBLON-ZRFLON))*RDEGREES > ZS) CYCLE INNER_LOOP

!*             6.4.4   DATE/TIME

      IOBDAT = ROBHDR(IOBS,MDBDAT)
      IOBETM = ROBHDR(IOBS,MDBETM)
      CALL REFTIM(IOBDAT,IOBETM,ICU)

      IPR1 = ABS(IRF-IAN)
      IPR2 = ABS(ICU-IAN)

!           6.5   REJECT THE ONE WITH LOWER PRIORITY --> BLACKLIST ALL THE OBS PARAMETERS

      IF (IPR1 < IPR2) THEN
        INBODY = MLNKH2B(IOBS+1)-MLNKH2B(IOBS)
        DO JW = 1,INBODY
          IBODY = MLNKH2B(IOBS)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IOBS,MDBRBLE)=1.0_JPRB
      ELSE
        INBODY = MLNKH2B(IREFPO+1)-MLNKH2B(IREFPO)
        DO JW = 1,INBODY
          IBODY = MLNKH2B(IREFPO)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IREFPO,MDBRBLE)=1.0_JPRB
        LLEXIT_INNER_LOOP = .TRUE.
      ENDIF

!           6.6   PRINT WHILE TESTING

      IF (NPRINTLEV >= 1) WRITE(NULOUT,'('' REDUNDANT '',A5,'' ID '',A8,'' AT '',&
       & 2(F7.2,1X),'' AN-TIME '',I8,1X,I6,''   REF DATA '',&
       & I4,''   OBS DATA '',I4)')&
       & CLOBTYP,CLSTID,ZOBLAT*RDEGREES,ZOBLON*RDEGREES,&
       & NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)

      IF (LLEXIT_INNER_LOOP) THEN
        LLEXIT_INNER_LOOP = .FALSE.
        EXIT INNER_LOOP
      ENDIF

!-----------------------------------------------------------------------
!        8.       CLOSE THE LOOPS
!                 ---------------

    ENDDO INNER_LOOP

  ENDDO OUTER_LOOP

ENDDO SEQUENCE_LOOP

!-----------------------------------------------------------------------
!        9.       DEALOC
!                 ------

DEALLOCATE(JSTA)
DEALLOCATE(JEND)
DEALLOCATE(ZGLSEA)

!-----------------------------------------------------------------------
100 CONTINUE
!-----------------------------------------------------------------------
!   WORK on the NATSCDs
!-----------------------------------------------------------------------
IF (INGLSCD == 0) GOTO 200

CLOBTYP = 'NTSCD'

ZS=0.00001_JPRB

ALLOCATE(JSTA(INGLSCD))
ALLOCATE(JEND(INGLSCD))

LLEXIT_INNER_LOOP = .FALSE.

!        4.       SORT
!                 ----

I_MKEY(1) = 2
I_MKEY(2) = 3
ISIZE = INGLSCD

CALL KEYSORT(IRET, ZGLSCD, ISIZE, MULTIKEY=I_MKEY, TRANSPOSED=.TRUE.)

!     ------------------------------------------------------------------
!        5.       INITIALISE SEARCH
!                 -----------------

INSQ = 0
ISTA = 1
IEND = 1
IOBS = ZGLSCD(1,1)
Z_ST = ROBHDR(IOBS,MDBSID)

!           5.1   LOOP OVER THE GLOBAL "DRIBU" ARRAY
!                 - THESE ARE SORTED WITH STATION ID IN A UNIQUE WAY

DO JOBS = 2,INGLSCD
  IOBS = ZGLSCD(1,JOBS)

!           5.2   SEARCH FOR A SEQUENCE OF MORE THAN 2 SAME STATION IDS
!                 AND COMPOSE THE INITIAL ENTRIES FOR DISTRIBUTION

  Z_ST_JOBS = ROBHDR(IOBS,MDBSID)
  IF (Z_ST_JOBS == Z_ST) THEN
    IEND = JOBS
  ELSE
    IF (IEND > ISTA) THEN
      INSQ = INSQ + 1
      JSTA(INSQ) = ISTA
      JEND(INSQ) = IEND
    ENDIF
    Z_ST = ROBHDR(IOBS,MDBSID)
    ISTA = JOBS
    IEND = JOBS
  ENDIF
ENDDO

IF (IEND > ISTA) THEN
  INSQ = INSQ + 1
  JSTA(INSQ) = ISTA
  JEND(INSQ) = IEND
ENDIF

!-----------------------------------------------------------------------
!        6.       STUDY THE GLOBAL TIME-LOCATION ARRAY
!                 ------------------------------------

!           6.1   START THE LOOP OVER THE SEQUENCES

SEQUENCE_LOOP_SCD: DO JSEQ = 1,INSQ

!           6.2   START THE OUTER LOOP

  OUTER_LOOP_SCD: DO JREF = JSTA(JSEQ),JEND(JSEQ)-1
    IREFPO = ZGLSCD(1,JREF)

    ZRFLAT = ROBHDR(IREFPO,MDBLAT)
    ZRFLON = ROBHDR(IREFPO,MDBLON)
    IRFOTP = ROBHDR(IREFPO,MDBOTP)
    IRFDAT = ROBHDR(IREFPO,MDBDAT)
    IRFETM = ROBHDR(IREFPO,MDBETM)
    IRFONM = ROBHDR(IREFPO,MDBONM)
    CLRFID = TRANSFER(ROBHDR(IREFPO,MDBSID), CLRFID)

    CALL REFTIM(IRFDAT,IRFETM,IRF)

!           6.3   START THE INNER LOOP

    INNER_LOOP_SCD: DO JOBS = JREF+1,JEND(JSEQ)
      IOBS = ZGLSCD(1,JOBS)

!           6.4   COLLECT AND TEST HEADER INFORMATION

!*             6.4.1   OBSERVATION TYPE (TRIVIAL)

      IOBTYP = ROBHDR(IOBS,MDBOTP)
      IF(IRFOTP /= IOBTYP) CYCLE INNER_LOOP_SCD

!*             6.4.2   STATION ID

      CLSTID = TRANSFER(ROBHDR(IOBS,MDBSID), CLSTID)
      IF(CLRFID /= CLSTID) CYCLE INNER_LOOP_SCD

!*             6.4.3   DISTANCE BETWEEN REPORTS

      ZOBLAT = ROBHDR(IOBS,MDBLAT)
      ZOBLON = ROBHDR(IOBS,MDBLON)
      IF ((ABS(ZOBLAT-ZRFLAT)+ABS(ZOBLON-ZRFLON))*RDEGREES > ZS) CYCLE INNER_LOOP_SCD

!*             6.4.4   DATE/TIME

      IOBDAT = ROBHDR(IOBS,MDBDAT)
      IOBETM = ROBHDR(IOBS,MDBETM)
      CALL REFTIM(IOBDAT,IOBETM,ICU)

      IPR1 = ABS(IRF-IAN)
      IPR2 = ABS(ICU-IAN)

!           6.5   REJECT THE ONE WITH LOWER PRIORITY --> BLACKLIST ALL THE OBS PARAMETERS

      IF (IPR1 < IPR2) THEN
        INBODY = MLNKH2B(IOBS+1)-MLNKH2B(IOBS)
        DO JW = 1,INBODY
          IBODY = MLNKH2B(IOBS)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IOBS,MDBRBLE)=1.0_JPRB
      ELSE
        INBODY = MLNKH2B(IREFPO+1)-MLNKH2B(IREFPO)
        DO JW = 1,INBODY
          IBODY = MLNKH2B(IREFPO)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IREFPO,MDBRBLE)=1.0_JPRB
        LLEXIT_INNER_LOOP = .TRUE.
      ENDIF

!           6.6   PRINT WHILE TESTING

      IF (NPRINTLEV >= 1) WRITE(NULOUT,'('' REDUNDANT '',A5,'' ID '',A8,'' AT '',&
       & 2(F7.2,1X),'' AN-TIME '',I8,1X,I6,''   REF DATA '',&
       & I4,''   OBS DATA '',I4)')&
       & CLOBTYP,CLSTID,ZOBLAT*RDEGREES,ZOBLON*RDEGREES,&
       & NANDAT,NANTIM,(IRF-IAN),(ICU-IAN)

      IF (LLEXIT_INNER_LOOP) THEN
        LLEXIT_INNER_LOOP = .FALSE.
        EXIT INNER_LOOP_SCD
      ENDIF

!-----------------------------------------------------------------------
!        8.       CLOSE THE LOOPS
!                 ---------------

    ENDDO INNER_LOOP_SCD

  ENDDO OUTER_LOOP_SCD

ENDDO SEQUENCE_LOOP_SCD

!-----------------------------------------------------------------------
!        9.       DEALOC
!                 ------

DEALLOCATE(JSTA)
DEALLOCATE(JEND)
DEALLOCATE(ZGLSCD)

!-----------------------------------------------------------------------
200 CONTINUE

!-----------------------------------------------------------------------
!        10.      UPDATING THE ODB
!                 ----------------

CALL PUTDB('CAREDO',0,IRET,INFO,0)

!-----------------------------------------------------------------------
CALL GETDB('CAREDO2',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
DO JOBS = 1,NOBTOTG
   IBOX=ROBHDR(JOBS,MDBBOX)
   ITYPO=ROBHDR(JOBS,MDBOTP)
   IF (MNBOBO(IBOX,ITYPO) == 0) MPROBO(IBOX,ITYPO)=JOBS
   MNBOBO(IBOX,ITYPO)=MNBOBO(IBOX,ITYPO)+1
ENDDO
IBOX=MAXVAL(MNBOBO)
IF (IBOX > 4000 .AND. MYPROC==1) THEN
   WRITE(NULERR,*) ' ** WARNING : CAREDO --> TOO MUCH OBSERVATIONS BY BOX ** '
   WRITE(NULERR,*) ' **    SOME PROBLEMS MIGHT OCCUR IN CASGRA ! ** '
ENDIF
CALL PUTDB('CAREDO2',0,IRET,INFO,0)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAREDO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CAREDO
