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
!     THE WORK IS DONE BY PROCESSOR 1, IT TAKES INTO MEMORY ALL
!     THE OBSERVATIONS FROM THE ODB.
!     ONLY THE REPORT CLOSEST TO THE ANALYSIS TIME IS RETAINED
!     AND THE REST ARE REDUNDANT, THEY ARE BLACKLISTED.

!*    EXTERNALS
!     ---------

!        REFTIM  - GET REFERENCE TIME

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMOBA   , ONLY : MNBOTPG
USE YOMCOCTP , ONLY : NDRIBU
USE YOMDIMO  , ONLY : NOBTOTG
USE YOMLUN   , ONLY : NULOUT   ,NULERR
USE YOMANA   , ONLY : NANDAT   ,NANTIM
USE YOMANCS  , ONLY : RDEGREES
USE YOMCT0   , ONLY : NPRINTLEV
USE YOMDB
USE ECSORT_MIX , ONLY : KEYSORT
USE QAKEKI   , ONLY : NCLNIN

IMPLICIT NONE

REAL(KIND=JPRB),ALLOCATABLE :: ZGLSEA(:,:)

CHARACTER (LEN=8) ::  CLRFID, CLSTID
CHARACTER (LEN=5) ::  CLOBTYP
LOGICAL :: LLEXIT_INNER_LOOP

INTEGER(KIND=JPIM),ALLOCATABLE :: JSTA(:), JEND(:)

INTEGER(KIND=JPIM) :: IAN, ICU, IOBS, IRET, ISIZE, INFO(1), &
 & IEND, INSQ, IOBDAT, IOBETM, IOBTYP, IPR1, IPR2, &
 & IREFPO, IRF, IRFDAT, IRFETM, IRFONM, IRFOTP, ISTA, JW, &
 & JOBS, JREF, JSEQ, IGLSEA, INGLSEA, IBODY, INBODY, IFLG, IF1

INTEGER(KIND=JPIM) :: I_MKEY(2)

REAL(KIND=JPRB) :: Z_ST, Z_ST_JOBS, ZOBLAT, ZOBLON, ZRFLAT, ZRFLON, ZS
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZINFO(1)

#include "getdb.h"
#include "putdb.h"

#include "abor1.intfb.h"
#include "reftim.intfb.h"

#include "qabitu.func.h"

#include "openmp_obs.h"

!-----------------------------------------------------------------------
!        1.       INITIALIZE
!                 ----------

IF (LHOOK) CALL DR_HOOK('CAREDO',0,ZHOOK_HANDLE)

LLEXIT_INNER_LOOP = .FALSE.

CALL REFTIM(NANDAT,NANTIM,IAN)

IF1=1
CLOBTYP = 'DRIBU'

ZS=0.3_JPRB

!  - 1.1 -  chargement en memoire de toutes les observations

WRITE(NULOUT,'(/,'' CAREDO --> chargement global des observations '',/)')

CALL GETDB('CAREDO',0,IRET,INFO,0,ZINFO,0,-1,-1,-1,-1,-1,-1)

IF (IRET /= NOBTOTG) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',NOBTOTG,', but got =',IRET
  CALL ABOR1('CAREDO : INCONSISTENCIES FROM GETDB')
ENDIF

!  - 1.2 -  recherche du nombre de DRIBUs

IGLSEA = MNBOTPG(NDRIBU)
WRITE(NULOUT,'('' *** NO. OF DRIBU REPORTS:'',I10)') IGLSEA
IF (IGLSEA == 0) THEN
  WRITE(NULOUT,'(''     NO DRIBU : EXIT FROM CAREDO '')')
  CALL PUTDB('CAREDO',0,IRET,INFO,0,ZINFO,0)
  IF (LHOOK) CALL DR_HOOK('CAREDO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!-----------------------------------------------------------------------
!        2.       ALLOCATE AND PRESET GLOBAL ARRAYS
!                 ---------------------------------

INGLSEA = IGLSEA

ALLOCATE(JSTA(INGLSEA))
ALLOCATE(JEND(INGLSEA))

ALLOCATE(ZGLSEA(3,INGLSEA))
ZGLSEA(:,:) = 0.0_JPRB

!-----------------------------------------------------------------------
!        3.       FILL GLOBAL ARRAYS
!                 ------------------

IGLSEA = 0

!           3.1   LOOP OVER OBSERVATIONS

OBS_LOOP2: DO JOBS = 1 , NOBTOTG
  IOBTYP = ROBHDR(JOBS,MDBOTP)
  IF(IOBTYP /= NDRIBU) CYCLE OBS_LOOP2
  IGLSEA = IGLSEA + 1

  ZGLSEA(1,IGLSEA) = JOBS
  ZGLSEA(2,IGLSEA) = ROBHDR(JOBS,MDBSID)
  ZGLSEA(3,IGLSEA) = ROBHDR(JOBS,MDBONM)

ENDDO OBS_LOOP2

!           3.2   CROSS CHECK

IF (IGLSEA /= INGLSEA) THEN
  WRITE(NULOUT,'('' *** ERROR IN CAREDO : '')')
  WRITE(NULOUT,'(''     IGLSEA = '',I10)') IGLSEA
  WRITE(NULOUT,'(''     INGLSEA= '',I10)') INGLSEA
  CALL ABOR1('CAREDO : ERROR 1')
ENDIF

!-----------------------------------------------------------------------
!        4.       SORT
!                 ----

I_MKEY(1) = 2
I_MKEY(2) = 3
ISIZE = INGLSEA

CALL KEYSORT(IRET, ZGLSEA, ISIZE, multikey=I_MKEY, transposed=.TRUE.)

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

DO JOBS = 2 , INGLSEA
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

SEQUENCE_LOOP: DO JSEQ = 1 , INSQ

!           6.2   START THE OUTER LOOP

  OUTER_LOOP: DO JREF = JSTA(JSEQ) , JEND(JSEQ)-1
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

    INNER_LOOP: DO JOBS = JREF+1 , JEND(JSEQ)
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
        DO JW = 1 , INBODY
          IBODY = MLNKH2B(IOBS)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IOBS,MDBRBLE)=1._JPRB
      ELSE
        INBODY = MLNKH2B(IREFPO+1)-MLNKH2B(IREFPO)
        DO JW = 1 , INBODY
          IBODY = MLNKH2B(IREFPO)+(JW-1)
          IFLG = ROBODY(IBODY,MDBFLG)
          IFLG = KBIT1OU0(IFLG,IF1,NCLNIN)
          ROBODY(IBODY,MDBFLG) = IFLG
        ENDDO
        ROBHDR(IREFPO,MDBRBLE)=1._JPRB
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
!        10.      UPDATING THE ODB
!                 ----------------

CALL PUTDB('CAREDO',0,IRET,INFO,0,ZINFO,0)

!-----------------------------------------------------------------------
!        11.      RETURN
!                 ------

IF (LHOOK) CALL DR_HOOK('CAREDO',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE CAREDO
