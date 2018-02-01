SUBROUTINE UPDATE_OBSDB(YDODB,YDGEOMETRY,KLOG_IO, DBNAME_IN, DBNAME_OUT, LDTRANSFORM,&
 & FORCE_WRITABLE, FORCE_SWAPOUT,&
 & KANDAT, KANTIM, KNMXUPD, KNUMTSL, LDFEEDBACK, LIFS) 

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  , ONLY : JPIM     ,JPRD
USE YOMHOOK   , ONLY : LHOOK,   DR_HOOK

USE PARCMA    , ONLY : JPMXOTP, JPMXUP
USE YOMCT0    , ONLY : LECMWF 
USE YOMDB
USE ODB_MODULE
USE YOMCMDDR
USE YOMCOCTP
USE ODBUTIL   , ONLY : ODB_GETVAL
USE YOMCMA    , ONLY : NRESUPD
USE DBASE_MOD , ONLY : DBASE

IMPLICIT NONE

#include "append_num.h"
#include "uniquenumdb.h"

#include "getactivedb.func.h"

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"
#include "getatdb.intfb.h"
#include "putatdb.intfb.h"
#include "reprod_seqno.intfb.h"
#include "setactivedb.intfb.h"
#include "grid_nearest.intfb.h"
#include "distribute_odb.intfb.h"
#include "dotransf.intfb.h"
#include "unique_reportno.intfb.h"
#include "update_ddr_odb.intfb.h"

CLASS(DBASE),       INTENT(INOUT) :: YDODB
TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY
CHARACTER(LEN=*),   INTENT(IN)    :: DBNAME_IN, DBNAME_OUT
LOGICAL,            INTENT(OUT)   :: LDTRANSFORM
INTEGER(KIND=JPIM), INTENT(INOUT) :: KANDAT, KANTIM, KNUMTSL
INTEGER(KIND=JPIM), INTENT(IN)    :: KLOG_IO, KNMXUPD
LOGICAL,            INTENT(IN)    :: FORCE_WRITABLE, FORCE_SWAPOUT, LDFEEDBACK, LIFS

INTEGER(KIND=JPIM), PARAMETER   :: IMULT = 100
INTEGER(KIND=JPIM)              :: IRET, IVERSION, I, J, IROWS, ICOLS, RC, ITYPE 
INTEGER(KIND=JPIM)              :: ISTART_POOL, IEND_POOL
INTEGER(KIND=JPIM)              :: LEN_PRED, LEN_SLEV, LEN_MLEV, LEN_BODY
INTEGER(KIND=JPIM)              :: INFO(4)
LOGICAL                         :: LLSIMULATED_PRESENT, LLTRANSFORM
LOGICAL                         :: LLECMA_UPDATE_CASE, LLDDR_INIT, LLMAKE_TSLOTINDEX
LOGICAL                         :: LLHAS_ERRSTAT, LL_ONEGO
INTEGER(KIND=JPIM)              :: IBUFRTYPE, ISUBTYPE, IOBSTYPE, ICODETYPE
INTEGER(KIND=JPIM)              :: ILAST_BUFRTYPE, ILAST_SUBTYPE, ILAST_OBSTYPE, ILAST_CODETYPE
INTEGER(KIND=JPIM)              :: ISEQNO_OFFSET, IMXUPD
INTEGER(KIND=JPIM)              :: ISTYPE, ILAST_STYPE ! station_type@hdr
INTEGER(KIND=JPIM), ALLOCATABLE :: MYPOOLS(:)
INTEGER(KIND=JPIM)              :: IHANDLE, NMYPOOLS, JPOOL, IPOOLNO, JUP, MAXPOOLNO
INTEGER(KIND=JPIM)              :: ITSL, JTSL, ILEN, IOFFSET
INTEGER(KIND=JPIM)              :: NROWS, NCOLS
INTEGER(KIND=JPIM)              :: IMXUPD_DB
INTEGER(KIND=JPIM)              :: JOBS, ICHECKSUM, JB1, JB2, IWINDOW_OFFSET, IWINDOW_LENGTH_4D
INTEGER(KIND=JPIM)              :: ISIMULOBS
INTEGER(KIND=JPIM), PARAMETER   :: IREPROD_DEFAULT = 4 ! used to be 2, and before that 0
INTEGER(KIND=JPIM)              :: IREPROD
CHARACTER(LEN=64)               :: CLTBLNAME
CHARACTER(LEN=8)                :: CLENV
INTEGER(KIND=JPIM)              :: INSERT,INVAR,INVAL,INBIT
INTEGER(KIND=JPIM), ALLOCATABLE :: JOFF(:), JOFFTSL(:), JTSLCNT(:), JCOUNT(:)
INTEGER(KIND=JPIM)              :: INUMTSL, IOFF, ITID, IOUT_OF_RANGE, ICNT, ISUM
REAL(KIND=JPRD)                 :: ZHOOK_HANDLE
INSERT(INVAR,INVAL,INBIT) = IOR(INVAR,ISHFT(INVAL,INBIT))

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',0,ZHOOK_HANDLE)

IHANDLE = GETACTIVEDB()

IWINDOW_OFFSET = 0; ! no subwindows by default
LDTRANSFORM = .FALSE.
LLECMA_UPDATE_CASE =&
& (DBNAME_IN == 'ECMA' .OR. DBNAME_IN == 'ECMASCR') .AND. (DBNAME_IN == DBNAME_OUT)
LLSIMULATED_PRESENT = .FALSE.

IF (LECMWF) THEN   ! no bufr table at meteo-france
  CALL UTIL_CGETENV('SIMULOBS',' ',CLENV,ILEN)
  IF (CLENV /= ' ') READ(CLENV,*) ISIMULOBS
  LLSIMULATED_PRESENT = (ISIMULOBS == 1)

  IF (LLSIMULATED_PRESENT) THEN
    IF (ODBMP_MYPROC == 1) WRITE(0,*)'***UPDATE_OBSDB: Simulated data has been detected'
  ENDIF
ELSE   
  LDTRANSFORM = .FALSE.
  IF (LHOOK.AND..NOT.LLECMA_UPDATE_CASE) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)
  IF(.NOT.LLECMA_UPDATE_CASE) RETURN   ! eclatement  ecmascr -> ecma
ENDIF

!== Pool information

NMYPOOLS = ODB_POOLINFO(IHANDLE)
ALLOCATE(MYPOOLS(NMYPOOLS))
NMYPOOLS = ODB_POOLINFO(IHANDLE, MYPOOLS)
IF (NMYPOOLS > 0) THEN
  MAXPOOLNO = MAXVAL(MYPOOLS)
ELSE
  MAXPOOLNO = 0
ENDIF
ISEQNO_OFFSET = LOG10(DBLE(MAX(1,MAXPOOLNO))) + 1
ISEQNO_OFFSET = 10**ISEQNO_OFFSET

!== BUFR-data is indeed present; now update & fill some tables


! Triggers (lat,lon) degrees=>radians & right shift of STATID & ident@hdr initialization
IF (LECMWF) LDTRANSFORM = .TRUE.   

!== Update @hdr (all pools of 'dbname_out')

IMXUPD = KNMXUPD
IMXUPD_DB = ODB_GETVAL(IHANDLE, '$nmxupd') ! This is the *TRUE* '$NMXUPD' as defined in data layout

IF (ODBMP_MYPROC == 1) WRITE(0,*)'*** No. of reserved updates = ',IMXUPD,', $NMXUPD=',IMXUPD_DB

CALL UTIL_IGETENV('ODB_REPRODUCIBLE_SEQNO', IREPROD_DEFAULT, IREPROD)
IF (ODBMP_MYPROC == 1) WRITE(0,*)'*** Assuming ODB_REPRODUCIBLE_SEQNO=',IREPROD

IF (LECMWF .AND. ANY(IREPROD == (/4, 5/))) THEN
  LL_ONEGO = .FALSE.
  ISTART_POOL = 1
  IEND_POOL   = NMYPOOLS
ELSE
  LL_ONEGO = .TRUE.
  ISTART_POOL = -1
  IEND_POOL   = -1
ENDIF

! ECMWF --> creation of INDEX table for each local pool
IF (LECMWF) THEN
  DO JPOOL=1,NMYPOOLS
    IPOOLNO = MYPOOLS(JPOOL)

    IRET = 0
    IVERSION = 0
    CALL GETDB('SIZE_HDR', IVERSION, IRET, INFO, 0, MDIDB, MDIDB, IPOOLNO, MDIDB, MDIDB, MDIDB) 

    IROWS = IRET
    CALL PUTDB('SIZE_HDR', IVERSION, IRET, INFO, 0)
!
! How many rows in index table for this pool? --> same than in hdr table
! create table @index to be able to set distribtype = 1 for SSMI RAIN
!-- Index (initial & unsorted) --
    IRET = ODB_REMOVE(IHANDLE, '@index', POOLNO=IPOOLNO)
    INFO(1) = IROWS  
    INFO(2) = IPOOLNO
    INFO(3) = -1  ! means we do not want to sort data by tslot_at_index
    INFO(4) = 1  ! means we want to set links
    CALL GETATDB('@INDEX', -1, INFO, 2)
    DO J=1,IROWS
      ROBHDR(J,MDB_PROCID_AT_INDEX) = IPOOLNO
      ROBHDR(J,MDB_ABNOB_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MDB_MAPOMM_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MDB_MAPTOVSCV_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MLNK_INDEX2HDR(1)) = 0  ! initialise offset to 0; will be rest in putatdb
      ROBHDR(J,MLNK_INDEX2HDR(2)) = 1
    ENDDO
    CALL PUTATDB('@INDEX', -1, INFO, 4)
  END DO
  INFO(3) = 0
END IF

!*AF Compute distance to the grid point
   IF (LIFS) CALL GRID_NEAREST(YDGEOMETRY,LDTRANSFORM)  !*AF no need to run grid_nearest if not called from IFS (we don't know the model grid)
!
!************

DO JPOOL=ISTART_POOL,IEND_POOL
  IF (LL_ONEGO) THEN
    IPOOLNO = -1
  ELSE
    IPOOLNO = MYPOOLS(JPOOL)
  ENDIF

!*AF move definition of LLtransform here
!== Check if @DESC table has > 0 length 
!   => disable (lat,lon) & statid transformations, since they were already done for 
! this pool in the prev. run

  IRET = ODB_GETSIZE(IHANDLE, '@desc', NROWS, NCOLS, POOLNO=IPOOLNO)
  LLTRANSFORM = .FALSE.
  IF (LECMWF) THEN
    IF (NROWS > 0) THEN
      WRITE(0,*)'***Warning in UPDATE_OBSDB: (lat,lon) & statid transformations already performed for pool=',IPOOLNO
      LLTRANSFORM = .FALSE.
    ELSE
      LLTRANSFORM = .TRUE.
    ENDIF
  ENDIF
!*AF END
!*AF Add transformation in degrees here as well as definition of satellite_identifier (from statid)
!*AF was in shuffle_rest before (called in update_ddr_odb)
 IF (LDTRANSFORM) CALL DOTRANSF(.TRUE., IPOOLNO)



  IRET = 0
  IVERSION = 1
  CALL GETDB('UPDATE_HDR', IVERSION, IRET, INFO, 0, MDIDB, MDIDB, IPOOLNO, MDIDB, MDIDB, MDIDB) 

  IROWS = IRET
  IF (IROWS <= 0) GOTO 100

  DO J=1,IROWS
    ROBHDR(J, MLNK_HDR2ERRSTAT(1)) = ROBHDR(J, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(J, MLNK_HDR2ERRSTAT(2)) = ROBHDR(J, MLNK_HDR2BODY(2)) ! length
  ENDDO

  DO JUP=1,IMXUPD
    DO J=1,IROWS
      ROBHDR(J, MLNK_HDR2UPDATE(1,JUP)) = ROBHDR(J, MLNK_HDR2BODY(1)) ! offset
      ROBHDR(J, MLNK_HDR2UPDATE(2,JUP)) = ROBHDR(J, MLNK_HDR2BODY(2)) ! length
    ENDDO
  ENDDO

  DO JUP=IMXUPD+1,IMXUPD_DB
    DO J=1,IROWS
      ROBHDR(J, MLNK_HDR2UPDATE(1,JUP)) = ROBHDR(J, MLNK_HDR2BODY(1)) ! offset ; for now
      ROBHDR(J, MLNK_HDR2UPDATE(2,JUP)) = ROBHDR(J, MLNK_HDR2BODY(2)) ! length ; for now
    ENDDO
  ENDDO

100 CONTINUE

  IRET = IROWS
  CALL PUTDB('UPDATE_HDR', IVERSION, IRET, INFO, 0)
ENDDO
!*AF
!************ Should redistribute data on model grid here
!             before creating other tables
IF (LECMWF .AND. FORCE_WRITABLE .AND. LIFS) THEN
    CALL DISTRIBUTE_ODB(KLOG_IO, DBNAME_IN, FORCE_WRITABLE,&
                      & FORCE_SWAPOUT, KANDAT, KANTIM, IMXUPD, -1, -1, KNUMTSL)
END IF
!*AF END

!== Update checksum@hdr using ifsaux/support/crc32.c (i.e. Unix cksum)
!   to get much more unique sequence numbers for the same data
!   even if we vary number of PEs. This is now new way to calculate the checksum.
!
!   The whole thing is done only if the environment variable below is set to 4 i.e.:
!
!     export ODB_REPRODUCIBLE_SEQNO=4 
!
CALL UTIL_CGETENV('WINDOW_LENGTH_4D',' ',CLENV,ILEN)
!write(0,*) 'WINDOW_LENGTH_4D = ', CLENV
IF (CLENV == ' ' .OR.  CLENV == '0') THEN
  IWINDOW_OFFSET = 0;
ELSE
  IF (CLENV /= ' ') READ(CLENV,*) IWINDOW_LENGTH_4D
  IWINDOW_OFFSET = 0
  CALL UTIL_CGETENV('SUBTRAJ',' ',CLENV,ILEN)
!write(0,*) 'SUBTRAJ = ', CLENV
  IF (CLENV /= ' ') THEN
    READ(CLENV,*) IWINDOW_OFFSET
    IF (IWINDOW_OFFSET> 0) IWINDOW_OFFSET = (IWINDOW_OFFSET -1) * IWINDOW_LENGTH_4D
  END IF
END IF

!YT write(0,*) 'iwindow_offset = ', iwindow_offset

IF (.NOT.LL_ONEGO) THEN
  DO JPOOL=1,NMYPOOLS
    IPOOLNO = MYPOOLS(JPOOL)

    IRET = 0
    IVERSION = 3
    CALL GETDB('UPDATE_HDR', IVERSION, IRET, INFO, 0, MDIDB, MDIDB, IPOOLNO, MDIDB, MDIDB, MDIDB) 


    IROWS = IRET

    IF (IROWS > 0) THEN
      DO JOBS=1,IROWS
        JB1 = MLNKH2B(JOBS)
        JB2 = MLNKH2B(JOBS+1) - 1
        ICHECKSUM = 0
        ILEN = ODB_SIZEOF_REAL8 * 1
        CALL CRC32(ROBHDR(JOBS,MDBALT),ILEN,ICHECKSUM)       ! Let starting point for cksum be stalt@hdr; why not?
        ILEN = ODB_SIZEOF_REAL8 * (JB2 - JB1 + 1)
        IF (ILEN > 0) THEN
          CALL CRC32(ROBODY(JB1:JB2,MDBPPP),ILEN,ICHECKSUM)  ! Generate near-unique key over press@body
          CALL CRC32(ROBODY(JB1:JB2,MDBVAR),ILEN,ICHECKSUM)  ! .. and continue over obsvalue@body
          IF (IREPROD == 5) THEN
            CALL CRC32(ROBODY(JB1:JB2,MDBVNM),ILEN,ICHECKSUM)  ! .. and continue over varno@body
            CALL CRC32(ROBODY(JB1:JB2,MDBOER),ILEN,ICHECKSUM)  ! .. and continue over obs_error@errstat
          ENDIF
        ENDIF
        ROBHDR(JOBS,MDB_CHECKSUM_AT_HDR) = ICHECKSUM ! This goes back to dada-baas and we use it next with reprod_seqno_4.sql
        ROBHDR(JOBS, MDB_WINDOW_OFFSET)   =  IWINDOW_OFFSET ! set window offset to its right value
      ENDDO
    ENDIF

    CALL PUTDB('UPDATE_HDR', IVERSION, IRET, INFO, 0)
  ENDDO
ENDIF

!== Update the rest (foreach pool of 'dbname_out' at a time)

DO JPOOL=1,NMYPOOLS
  IPOOLNO = MYPOOLS(JPOOL)

!   Fill @errstat, if not available
!== Fill @update_* -tables

  RC = ODB_GETSIZE(IHANDLE, '@errstat', IROWS, ICOLS, POOLNO=IPOOLNO)
  LLHAS_ERRSTAT = (IROWS > 0)
  
  RC = ODB_GETSIZE(IHANDLE, '@body', IROWS, ICOLS, POOLNO=IPOOLNO)

  IF (.NOT.LLHAS_ERRSTAT) THEN
    RC = ODB_REMOVE(IHANDLE, '@errstat', POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    CALL GETATDB('@ERRSTAT', -1, INFO, 2)
    CALL PUTATDB('@ERRSTAT', -1, INFO, 2)
!!    rc = ODB_swapout(ihandle, '@errstat', poolno=ipoolno, save=.TRUE.)
    RC = ODB_PACK(IHANDLE, '@errstat', POOLNO=IPOOLNO)
  ENDIF
  

  
  IF (.NOT.LDFEEDBACK) THEN
   DO JUP=1,IMXUPD
    CALL APPEND_NUM(CLTBLNAME, '@update_', JUP)
    RC = ODB_REMOVE(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    CALL GETATDB('@UPDATE', JUP, INFO, 2)
    CALL PUTATDB('@UPDATE', JUP, INFO, 2)
!!    rc = ODB_swapout(ihandle, CLtblname, poolno=ipoolno, save=.TRUE.)
    RC = ODB_PACK(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
   ENDDO
  ENDIF

  DO JUP=IMXUPD+1,IMXUPD_DB
    CALL APPEND_NUM(CLTBLNAME, '@update_', JUP)
    RC = ODB_REMOVE(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    CALL GETATDB('@UPDATE', JUP, INFO, 2)
    CALL PUTATDB('@UPDATE', JUP, INFO, 2)
!!    rc = ODB_swapout(ihandle, CLtblname, poolno=ipoolno, save=.TRUE.)
    RC = ODB_PACK(IHANDLE, CLTBLNAME, POOLNO=IPOOLNO)
  ENDDO

!== Check if @DESC table has > 0 length 
!   => disable (lat,lon) & statid transformations, since they were already done for this pool in the prev. run

  IRET = ODB_GETSIZE(IHANDLE, '@desc', NROWS, NCOLS, POOLNO=IPOOLNO)
  LLTRANSFORM = .FALSE.
  IF (LECMWF) THEN
    IF (NROWS > 0) THEN
      WRITE(0,*)'***Warning in UPDATE_OBSDB: (lat,lon) & statid transformations already performed for pool=',IPOOLNO
      LLTRANSFORM = .FALSE.
    ELSE
      LLTRANSFORM = .TRUE.
    ENDIF
  ENDIF

!== Fill/pass to DB: INDEX, TIMESLOT_INDEX, DESC
!== ... and pass timeslot info to the @index-table
!== ... and massage (lat,lon), statid right justify etc., if LLtransform is .TRUE.

  LLDDR_INIT = .TRUE.
  LLMAKE_TSLOTINDEX = .TRUE.
  CALL UPDATE_DDR_ODB(KLOG_IO, DBNAME_IN, DBNAME_OUT,&
   & KANDAT, KANTIM, IPOOLNO, IMXUPD,&
   & LLTRANSFORM, LLDDR_INIT, LLMAKE_TSLOTINDEX) 

!== check integrity of (some) @LINKs
!!  CALL check_linksdb(ihandle, ipoolno, imxupd)

!== Flush to disk the recent updates
!!  CALL storedb(ipoolno)

!!  if (LLECMA_update_case) then
!!    !== We can release some memory now, since all necessary info has already been updated
!!    CALL SWAPOUTDB('*', ipoolno, .FALSE.)
!!  endif

ENDDO

DEALLOCATE(MYPOOLS)


IF (LLECMA_UPDATE_CASE) LDTRANSFORM = .FALSE.
!== Make reproducible sequence number ?

IF (LLECMA_UPDATE_CASE) THEN
  CALL SETACTIVEDB(DBNAME_OUT)


  ISEQNO_OFFSET = 0
  IF (KNUMTSL < 0) THEN ! All timeslots in one go
    CALL REPROD_SEQNO(YDODB, DBNAME_OUT, -1, -1, -1, ISEQNO_OFFSET) ! Global access to @hdr-data
  ELSE IF (KNUMTSL > 0) THEN
    ALLOCATE(JOFF(KNUMTSL),JOFFTSL(KNUMTSL),JTSLCNT(KNUMTSL),JCOUNT(KNUMTSL))
    JOFF(:) = 0
    JOFFTSL(:) = 0
    JTSLCNT(:) = 0
    JCOUNT(:) = 0

    !-- Get global no. of spots per timeslot ordered w.r.t. largest timeslot first
    !   Zero-length timeslots in range [1..knumtsl] not present 
    !   ==> inumtsl, rather than knumtsl, is the effective no. of timeslots
    CALL GETDB('OBSCOUNT',2,IRET,INFO,0, -1, -1, -1, -1, -1, -1)
    INUMTSL = IRET
    IF (INUMTSL < 0 .OR. INUMTSL > KNUMTSL) THEN
      WRITE(0,*) '***Error in UPDATE_OBSDB: inumtsl > knumtsl ; inumtsl, knumtsl =',INUMTSL, KNUMTSL
      CALL ABORTDB('UPDATE_OBSDB',"Invalid IRET from GETDB('OBSCOUNT',2,...)",IOBSTYPE)
    ENDIF
    IOUT_OF_RANGE = 0
    DO JTSL=1,INUMTSL
      ITSL = ROBSU(JTSL,MDB_TIMESLOT_AT_TIMESLOT_INDEX)
      JOFFTSL(JTSL) = ITSL
      IF (ITSL >= 1 .AND. ITSL <= KNUMTSL) THEN
        ISUM = ROBSU(JTSL,2) ! column#2 == sum(index.len) ; presently no MDB-ptr available
        JCOUNT(ITSL) = ISUM
        JTSLCNT(ITSL) = JTSLCNT(ITSL) + 1
      ELSE
        WRITE(0,*)"***Error in UPDATE_OBSDB[GETDB('OBSCOUNT',2,...)]: timeslot#",ITSL," out of range"
        IOUT_OF_RANGE = IOUT_OF_RANGE + 1
      ENDIF
    ENDDO
    IF (IOUT_OF_RANGE > 0) THEN
      CALL ABORTDB('UPDATE_OBSDB',"One or more timeslots out of range from GETDB('OBSCOUNT',2,...)",&
           & IOUT_OF_RANGE)
    ENDIF
    IF (ANY(JTSLCNT(:) > 1)) THEN
      ICNT = COUNT(JTSLCNT(:) > 1)
      CALL ABORTDB('UPDATE_OBSDB',"One or more timeslots provided twice from GETDB('OBSCOUNT',2,...)",&
           & ICNT)
    ENDIF
    CALL PUTDB('OBSCOUNT',2,IRET,INFO,0)

    IF (INUMTSL > 0) THEN
      JOFF(1) = 0
      DO ITSL=2,KNUMTSL ! Here: knumtsl, not inumtsl !!
        JOFF(ITSL) = JOFF(ITSL-1) + JCOUNT(ITSL-1)
      ENDDO
      IF (ODBMP_MYPROC == 1) THEN
        WRITE(0,*)"*** UPDATE_OBSDB: Before OpenMP'ed REPROD_SEQNO : knumtsl, inumtsl =",INUMTSL, KNUMTSL
        WRITE(0,*)"Rank, timeslot#, count, seqno-offset follows [also the processing order]: "
        DO JTSL=1,INUMTSL
          ITSL = JOFFTSL(JTSL)
          WRITE(0,*) JTSL, ITSL, JCOUNT(ITSL), JOFF(ITSL)
        ENDDO
      ENDIF ! if (ODBMP_myproc == 1) then ...

!!$OMP PARALLEL PRIVATE(jtsl,itsl,ioff,itid,isum)
      ITID = OML_MY_THREAD()
!!$OMP DO SCHEDULE(STATIC,1)
      DO JTSL=1,INUMTSL ! The largest (in terms of spots) timeslot first -- due to obscount_2.sql
        ITSL = JOFFTSL(JTSL)
        ISUM = JCOUNT(ITSL)
        IOFF = JOFF(ITSL)
        IF (ODBMP_MYPROC == 1) WRITE(0,*) ITID,': jtsl, itsl, isum, ioff > ',JTSL, ITSL, ISUM, IOFF
        CALL REPROD_SEQNO(YDODB, DBNAME_OUT, ITSL, KNUMTSL, ISUM, IOFF) ! Global access to @hdr-data
        IF (ODBMP_MYPROC == 1) WRITE(0,*) ITID,': jtsl, itsl, isum, ioff < ',JTSL, ITSL, ISUM, IOFF
      ENDDO
!!$OMP END DO
!!$OMP END PARALLEL
    ENDIF ! if (inumtsl > 0) then ...

    DEALLOCATE(JOFF,JOFFTSL,JTSLCNT,JCOUNT)
  ENDIF

  CALL UNIQUE_REPORTNO(YDODB, DBNAME_OUT)

ENDIF

IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE UPDATE_OBSDB
