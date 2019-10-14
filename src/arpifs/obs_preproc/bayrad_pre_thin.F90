SUBROUTINE BAYRAD_PRE_THIN(KLEN,KBOXNO,PBOXSZ,KSENSOR_RQ)  

!**** SUBROUTINE BAYRAD_PRE_THIN - HORIZONTAL THINNING OF RETRIEVED OBS (BAYRAD)


!**   INTERFACE
!     ---------


!     WHERE KLEN       = Length of observation array
!           KBOXNO     = BOX NO.
!           PBOXSZ     = BoxSize for thinning (in degrees)
!           KSENSOR_RQ = Process like which sensor   (-1 means ANY)

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMANA   , ONLY : NANDAT, NANTIM
USE YOMANCS  , ONLY : RMDI, RDEGREES
USE YOMCT0   , ONLY : LALLOPR
USE SATS_MIX , ONLY : BAYRAD_TABLE
USE YOMNMEV  , ONLY : NR1EVENT

USE YOMDB
USE YOMOBS
IMPLICIT NONE

!     DUMMY VARIABLES
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBOXNO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBOXSZ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR_RQ 
!     LOCAL VARIABLES
REAL(KIND=JPRB)   , ALLOCATABLE :: ZKEY(:,:)
INTEGER(KIND=JPIM), PARAMETER   :: ICOLUMNS=4,IBX=2,ITM=3,ISQ=4,IJO=1
INTEGER(KIND=JPIM) :: ITIME_DIFF, ISENSOR, IVARNO, ISAZA, ICHAN, IQITYP, &
 & IANRTM, IOBS, ILSQ, ITOS, IOBSTYPE, ILEN, IACTIVE, ICOUNT, IPROD, ICDTYPE, IOBRTM
INTEGER(KIND=JPIM) :: IRSTA(KLEN,4),IBOX(KLEN),ITIME_UNITS(KLEN),INADA,ICV(KLEN)
INTEGER(KIND=JPIM) :: JBODY,JOBS,JACTIVE
INTEGER(KIND=JPIM) :: IDBDAT, IDBETM
REAL(KIND=JPRB)    :: ZTIME_UNIT
REAL(KIND=JPRB)    :: ZWINTB,ZOBS,ZNOCLR
CHARACTER(LEN=8) :: ICL_CDSENSOR
CHARACTER(LEN=3) :: ICLREO3

LOGICAL, DIMENSION(KLEN) :: LL_ACTIVE,LL_TYPE
LOGICAL :: LLBGDEP,LLNUMUSED
LOGICAL :: LL_ICLD, LL_SATOB, LL_GPSRO
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gersta_v.intfb.h"
#include "ngenada.intfb.h"
#include "thibox.intfb.h"
#include "fcobs.func.h"
#include "openmp_obs.h"
!*
!     ------------------------------------------------------------------



!        0.       INITIALIZE
!                 ----------
!*
!           1.1   LOCAL VARIABLES
IF (LHOOK) CALL DR_HOOK('BAYRAD_PRE_THIN',0,ZHOOK_HANDLE)
IF(KBOXNO /= 1 .AND.&
   & KBOXNO /= 2 .AND.&
   & KBOXNO /= 3       ) THEN  
  WRITE(NULERR,'(''BAD THINNING BOX NO. IN PRE_THINNER '',I10)') KBOXNO
  CALL ABOR1('PRE_THINNER: BAD THINNING MODE')
ENDIF

!           1.1   LOCAL VARIABLES

LL_ICLD=.TRUE.
ILEN= KLEN
ZTIME_UNIT=20._JPRB                 ! In minutes


!     ------------------------------------------------------------------

!        1.       LOOP OBSERVATIONS
!                 -----------------

!           1.1   INDICATE WHICH JOBS ARE THE REQUESTED TYPE OF DATA


DO JOBS = 1,ILEN
  IOBSTYPE = ROBHDR(JOBS,MDBOTP)
  ISENSOR  = ROBHDR(JOBS,MDBSSIA)
  
  LL_TYPE(JOBS) = (IOBSTYPE == 7).AND.(ROBHDR(JOBS,MDB_NUMLEV_AT_HDR) >= 1)
  
  
ENDDO

ICOUNT=COUNT(LL_TYPE(1:ILEN))

IF(ICOUNT == 0)  GO TO 8

!           1.2   THINNING BOX INDEX
 CALL THIBOX(ROBHDR(1:ILEN,MDBLAT),ROBHDR(1:ILEN,MDBLON),PBOXSZ,IBOX,LL_TYPE)

!*          1.3   VARIOUS UN_VECTORIZABLE STUFF

LL_ACTIVE(:)=.FALSE.
 CALL GERSTA_V(ROBHDR(1:ILEN,MDBRST),ICV,IRSTA)


OBS_LOOP1: DO JOBS = 1,ILEN

  IF(.NOT.LL_TYPE(JOBS)) THEN
    CYCLE OBS_LOOP1
  ENDIF

!*          1.3.1 STATUS

  IF(IRSTA(JOBS,2) == 1 .OR. IRSTA(JOBS,3) == 1 .OR. IRSTA(JOBS,4) == 1) THEN
    CYCLE OBS_LOOP1
  ENDIF

  CALL NGENADA(JOBS,INADA)
  IF(INADA == 0) THEN
    CYCLE OBS_LOOP1
  ENDIF

  LL_ACTIVE(JOBS)=.TRUE.


ENDDO OBS_LOOP1

ICOUNT=COUNT(LL_ACTIVE(1:ILEN))

IF(ICOUNT == 0)  GO TO 8

!     ------------------------------------------------------------------

!        2.       ALLOCATE AND PRESET SORTING ARRAYS
!                 ----------------------------------

!           2.1   ALLOCATE KEY, SORTING INDEX AND POINTER/SORT ARRAY

ALLOCATE(ZKEY(ICOUNT+MOD(ICOUNT+1,2),ICOLUMNS))



ZKEY(:,:) = 0.0_JPRB

!     ------------------------------------------------------------------

!        3.       FILL SORT ARRAY
!                 ---------------

!           3.1   LOOP OVER OBSERVATIONS

IACTIVE = 0
DO JOBS = 1, ILEN
  IF(LL_ACTIVE(JOBS)) THEN
    IACTIVE = IACTIVE + 1
    IF(KBOXNO == 1 ) ROBHDR(JOBS,MDB_THINNINGKEY_AT_HDR(1:JP_NUMTHBOX)) = RMDI
    ZKEY(IACTIVE,IJO) = JOBS
    ZKEY(IACTIVE,ISQ) = ROBHDR(JOBS,MDBONM)
  ENDIF
ENDDO

!           3.2   CROSS CHECK COUNTS

IF(IACTIVE /= ICOUNT) THEN
  WRITE(NULERR,'('' *** ERROR IN BAYRAD_PRE_THIN (1): '')')
  WRITE(NULERR,'(''     IACTIVE,ICOUNT = '',2I10)') IACTIVE,ICOUNT
  CALL ABOR1('BAYRAD_PRE_THIN: IACTIVE /= ICOUNT')
ENDIF

!*
!     ------------------------------------------------------------------

!        5.       PREPARE FOR SORT of OBSERVATIONS
!                 --------------------------------


  DO JACTIVE = 1,ICOUNT
    IOBS = ZKEY(JACTIVE,IJO)

!*          5.2.6 SORTING KEYS

    ZKEY(JACTIVE,IBX) = IBOX(IOBS)
    
  ENDDO


!     ------------------------------------------------------------------

!*       6.       STORE SORT KEY INTO ODB
!                 -----------------------

!*          6.1      LOOP OVER ALL ACTIVE OBSERVATIONS

DO JACTIVE = 1,ICOUNT
  IOBS = ZKEY(JACTIVE,IJO)
  
!*          6.2  STORE BOX KEY

  IF(KBOXNO >= 1 .AND. KBOXNO <= JP_NUMTHBOX) THEN
    ROBHDR(IOBS,MDB_THINNINGKEY_AT_HDR(KBOXNO)) = ZKEY(JACTIVE,IBX)
  ENDIF
  
ENDDO

!     ------------------------------------------------------------------

!        7.       RELEASE WORK SPACE
!                 ------------------

DEALLOCATE(ZKEY)

IF(LALLOPR) WRITE(NULOUT,9991) 'ZKEY     '

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

!     ------------------------------------------------------------------

!        8.       RETURN
!                 ------
8 CONTINUE
IF (LHOOK) CALL DR_HOOK('BAYRAD_PRE_THIN',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE BAYRAD_PRE_THIN


