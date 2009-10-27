SUBROUTINE update_obsdb(klog_io, dbname_in, dbname_out, LDtransform, &
 & KANDAT, KANTIM, knmxupd, kpools, knumtsl, LDfeedback) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCMA   , ONLY : JPMXOTP, JPMXUP
USE yomct0b, only : LECMWF 
USE yomdb
USE odb_module
USE YOMCMDDR
USE YOMCOCTP
USE odbutil, only : ODB_getval
USE yomcma, only : NRESUPD

implicit none
INTERFACE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
#include "append_num.h"
#include "getatdb.h"
#include "putatdb.h"
#include "reprod_seqno.h"
#include "uniquenumdb.h"
#include "map_ssmi_rain.h"
#include "setactivedb.h"
END INTERFACE

character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER(KIND=JPIM), intent(in) :: klog_io, KANDAT, KANTIM, knmxupd, kpools, knumtsl
logical, intent(in)  :: LDfeedback

INTEGER(KIND=JPIM), parameter :: imult = 100
INTEGER(KIND=JPIM) :: iret, iversion, i, j, irows, icols, rc, itype, irows_reo3
INTEGER(KIND=JPIM) :: istart_pool, iend_pool
INTEGER(KIND=JPIM) :: len_pred, len_slev, len_mlev, len_body
INTEGER(KIND=JPIM) :: info(3)
REAL(KIND=JPRB) :: zinfo(0)
logical :: LLbufrdata_present, LLECMA_update_case, LLddr_init, LLmake_tslotindex
logical :: LLtransform, LLhas_errstat, LLsimulated_present, LL_onego,LLhas_reo3_body,LLhas_reo3
logical :: LLhas_atovs_body, llatovs
INTEGER(KIND=JPIM) :: ibufrtype, isubtype, iobstype, icodetype, iseqno_offset, imxupd
INTEGER(KIND=JPIM) :: ilast_bufrtype, ilast_subtype, ilast_obstype, ilast_codetype
INTEGER(KIND=JPIM) :: istype, ilast_stype ! station_type@hdr
INTEGER(KIND=JPIM), allocatable :: mypools(:)
INTEGER(KIND=JPIM) :: ihandle, nmypools, jpool, ipoolno, jup, maxpoolno, itsl, jtsl, ilen, ioffset
INTEGER(KIND=JPIM) :: nrows, ncols
INTEGER(KIND=JPIM) :: imxupd_db
INTEGER(KIND=JPIM) :: jobs, ichecksum, jb1, jb2
INTEGER(KIND=JPIM), parameter :: ireprod_default = 4 ! used to be 2, and before that 0
INTEGER(KIND=JPIM) :: ireprod
character(len=64) :: CLtblname
character(len=1) :: CLENV
INTEGER(KIND=JPIM) :: INSERT,INVAR,INVAL,INBIT
INTEGER(KIND=JPIM), allocatable :: joff(:), jofftsl(:), jtslcnt(:), jcount(:)
INTEGER(KIND=JPIM) :: inumtsl, ioff, itid, iout_of_range, icnt, isum
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INSERT(INVAR,INVAL,INBIT) = IOR(INVAR,ISHFT(INVAL,INBIT))

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',0,ZHOOK_HANDLE)

ihandle = getactivedb()

LDtransform = .FALSE.
LLECMA_update_case = &
& (dbname_in == 'ECMA' .or. dbname_in == 'ECMASCR') .and. (dbname_in == dbname_out)
LLsimulated_present = .FALSE.

if (LECMWF) then   ! no bufr table at meteo-france
  call util_cgetenv('SIMULOBS',' ',CLENV,ilen)
  LLsimulated_present = (CLENV == '1')

  if (.not.LLsimulated_present) then
    iret = 0
    iversion = 0
    CALL GETDB('BUFRDATA_PRESENCE', iversion, iret, info, 0, ZINFO, 0, &
     & MDIDB, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

    LLbufrdata_present = .FALSE.
    if (iret > 0) then
      ! Check if the first bufr.len@hdr in any pool is greater than zero ==> BUFR-present
      LLbufrdata_present = (maxval(ROBSU(1:iret,MLNK_HDR2BUFR(2))) > 0)
    endif

    CALL PUTDB('BUFRDATA_PRESENCE', iversion, iret, info, 0, ZINFO, 0)

    if (.not. LLbufrdata_present) then
      if (ODBMP_myproc == 1) write(0,*)'***Warning in UPDATE_OBSDB: BUFR-data not present'
      LDtransform = .FALSE.
      IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)
      return
    else
      if (ODBMP_myproc == 1) write(0,*)'***UPDATE_OBSDB: BUFR-data is indeed present'
    endif
  else
    if (ODBMP_myproc == 1) write(0,*)'***UPDATE_OBSDB: Simulated data has been detected'
  endif
else   
  LDtransform = .FALSE.
  IF (LHOOK.and..not.LLECMA_update_case) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)
  if(.not.LLECMA_update_case) return   ! eclatement  ecmascr -> ecma
endif

!== Pool information

nmypools = ODB_poolinfo(ihandle)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(ihandle, mypools)
if (nmypools > 0) then
  maxpoolno = maxval(mypools)
else
  maxpoolno = 0
endif
iseqno_offset = log10(dble(max(1,maxpoolno))) + 1
iseqno_offset = 10**iseqno_offset

!== BUFR-data is indeed present; now update & fill some tables

!== Massage SSM/I rain data, (bufrtype,subtype,sensor) = (12,127,6) appropriately
if (LECMWF) CALL map_ssmi_rain(klog_io,ihandle,nmypools,mypools)

! Triggers (lat,lon) degrees=>radians & right shift of STATID & ident@hdr initialization
if (LECMWF) LDtransform = .TRUE.   

!== Update @hdr (all pools of 'dbname_out')

imxupd = knmxupd
imxupd_db = ODB_getval(ihandle, '$nmxupd') ! This is the *TRUE* '$NMXUPD' as defined in data layout

if (ODBMP_myproc == 1) write(0,*)'*** No. of reserved updates = ',imxupd,', $NMXUPD=',imxupd_db

call util_igetenv('ODB_REPRODUCIBLE_SEQNO', ireprod_default, ireprod)
if (ODBMP_myproc == 1) write(0,*)'*** Assuming ODB_REPRODUCIBLE_SEQNO=',ireprod

if (LECMWF .and. ireprod == 4) then
  LL_onego = .FALSE.
  istart_pool = 1
  iend_pool   = nmypools
else
  LL_onego = .TRUE.
  istart_pool = -1
  iend_pool   = -1
endif

do jpool=istart_pool,iend_pool
  if (LL_onego) then
    ipoolno = -1
  else
    ipoolno = mypools(jpool)
  endif

  iret = 0
  iversion = 1
  CALL GETDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0, &
            & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 

  irows = iret
  if (irows <= 0) goto 100

  if (LECMWF) then   ! no change at meteo-france
    do j=1,irows
      if (.not.LLsimulated_present) then ! Simulated obs may define these already; do not zero
        ROBHDR(J, MDB_CODETYPE_AT_HDR) = 0
        ROBHDR(J, MDB_INSTTYPE_AT_HDR) = 0
!!!        ROBHDR(J, MDB_RETRTYPE_AT_HDR) = 0 (Changes for GPSRO - Sean Healy 17-03-2006)
!!!                                            needed for Aeolus too - M Rohn 17-03-2006 
        ROBHDR(J, MDB_AREATYPE_AT_HDR) = 0
      endif
      !! Do NOT alter seqno@hdr since it is dealth with later on
      !! otherwise with low number of PEs (and lots of obs) may cause
      !! flp.exception to occur in ODB_put() when a large [j * iseqno_offset + ipoolno]
      !! real*8 is passed back to integer*4 (Happened to me on 27-Sep-2005/SS!!)
      !!ROBHDR(j, MDBONM) = j * iseqno_offset + ipoolno ! Non-reproducible 'seqno@hdr'
    enddo
  endif

  do j=1,irows
    ROBHDR(j, MLNK_HDR2ERRSTAT(1)) = ROBHDR(j, MLNK_HDR2BODY(1)) ! offset
    ROBHDR(j, MLNK_HDR2ERRSTAT(2)) = ROBHDR(j, MLNK_HDR2BODY(2)) ! length
  enddo

  do jup=1,imxupd
    do j=1,irows
      ROBHDR(j, MLNK_HDR2UPDATE(1,jup)) = ROBHDR(j, MLNK_HDR2BODY(1)) ! offset
      ROBHDR(j, MLNK_HDR2UPDATE(2,jup)) = ROBHDR(j, MLNK_HDR2BODY(2)) ! length
    enddo
  enddo

  do jup=imxupd+1,imxupd_db
    do j=1,irows
      ROBHDR(j, MLNK_HDR2UPDATE(1,jup)) = ROBHDR(j, MLNK_HDR2BODY(1)) ! offset ; for now
      ROBHDR(j, MLNK_HDR2UPDATE(2,jup)) = ROBHDR(j, MLNK_HDR2BODY(2)) ! length ; for now
    enddo
  enddo

  if (LECMWF) then   
    ilast_bufrtype = -1
    ilast_subtype = -1
    ilast_obstype = -1
    ilast_codetype = -1
    ilast_stype = -1
    do j=1,irows
      ibufrtype = ROBHDR(j, MDB_BUFRTYPE_AT_HDR)
      isubtype  = ROBHDR(j, MDB_SUBTYPE_AT_HDR)
      istype    = ROBHDR(j, MDB_STATION_TYPE_AT_HDR)
      if (ibufrtype /= 0 .or. isubtype /= 0 .or. istype /= 0) then
        if (ilast_bufrtype /= ibufrtype .OR. &
          & ilast_subtype  /= isubtype  .OR. &
          & ilast_stype    /= istype) then 
           CALL buf2cmat4odb(ibufrtype, isubtype, istype, iobstype, icodetype)
           ilast_bufrtype = ibufrtype
           ilast_subtype = isubtype
           ilast_obstype = iobstype
           ilast_codetype = icodetype
           ilast_stype = istype
        endif
      else ! Normally you end up here with simulated observations only
        iobstype = ROBHDR(j, MDBOTP)
        icodetype = ROBHDR(J, MDB_CODETYPE_AT_HDR)
      endif
      if ( iobstype < 1 .or. iobstype > JPMXOTP ) then
        write(0,*)'UPDATE_OBSDB: Invalid iobstype=',iobstype,' found in row#',j
        CALL abortdb('UPDATE_OBSDB','Invalid iobstype',iobstype)
      endif
      ROBHDR(j, MDBOTP) = iobstype
      ROBHDR(J, MDB_CODETYPE_AT_HDR) = icodetype
      ROBHDR(J, MDB_INSTTYPE_AT_HDR) = 0   
      IF (      (icodetype /= 250) &        ! We now use this for GPSRO so don't zero it. 
          .and. (icodetype /= NDWLPCD)  &   ! Aeolus too ...  MR  (17-03-2006)
         ) THEN                             ! SBH (17-03-2006)
        ROBHDR(J, MDB_RETRTYPE_AT_HDR) = 0
      ENDIF
      ROBHDR(J, MDB_AREATYPE_AT_HDR) = 0
    enddo
  endif

100 continue

  iret = irows
  CALL PUTDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0)
enddo

!== Update checksum@hdr using ifsaux/support/crc32.c (i.e. Unix cksum)
!   to get much more unique sequence numbers for the same data
!   even if we vary number of PEs. This is now new way to calculate the checksum.
!
!   The whole thing is done only if the environment variable below is set to 4 i.e.:
!
!     export ODB_REPRODUCIBLE_SEQNO=4 
!

if (.not.LL_onego) then
  do jpool=1,nmypools
    ipoolno = mypools(jpool)

    iret = 0
    iversion = 3
    CALL GETDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0, &
         & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 

    irows = iret

    if (irows > 0) then
      do jobs=1,irows
        jb1 = MLNKH2B(jobs)
        jb2 = MLNKH2B(jobs+1) - 1
        ichecksum = 0
        ilen = ODB_SIZEOF_REAL8 * 1
        call crc32(ROBHDR(jobs,MDBALT),ilen,ichecksum)       ! Let starting point for cksum be stalt@hdr; why not?
        ilen = ODB_SIZEOF_REAL8 * (jb2 - jb1 + 1)
        if (ilen > 0) then
          call crc32(ROBODY(jb1:jb2,MDBPPP),ilen,ichecksum)  ! Generate near-unique key over press@body
          call crc32(ROBODY(jb1:jb2,MDBVAR),ilen,ichecksum)  ! .. and continue over obsvalue@body
        endif
        ROBHDR(jobs,MDB_CHECKSUM_AT_HDR) = ichecksum ! This goes back to dada-baas and we use it next with reprod_seqno_4.sql
      enddo
    endif

    CALL PUTDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0)
  enddo
endif

!== Update the rest (foreach pool of 'dbname_out' at a time)

do jpool=1,nmypools
  ipoolno = mypools(jpool)

!   Fill @errstat, if not available
!== Fill @update_* -tables
!   Fill @reo3_body, if not available

  rc = ODB_getsize(ihandle, '@errstat', irows, icols, poolno=ipoolno)
  LLhas_errstat = (irows > 0)
  
  rc = ODB_getsize(ihandle, '@reo3_body', irows, icols, poolno=ipoolno)
  LLhas_reo3_body = (irows > 0)
  
  rc = ODB_getsize(ihandle, '@reo3', irows, icols, poolno=ipoolno)
  LLhas_reo3 = (irows > 0)
  irows_reo3=irows

  rc = ODB_getsize(ihandle, '@body', irows, icols, poolno=ipoolno)

  if (.not.LLhas_errstat) then
    rc = ODB_remove(ihandle, '@errstat', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@ERRSTAT', -1, INFO, 2)
    CALL PUTATDB('@ERRSTAT', -1, INFO, 2)
!!    rc = ODB_swapout(ihandle, '@errstat', poolno=ipoolno, save=.TRUE.)
    rc = ODB_pack(ihandle, '@errstat', poolno=ipoolno)
  endif
  

  if (.not.LLhas_reo3_body .and. LLhas_reo3) then
    rc = ODB_remove(ihandle, '@reo3_body', poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@REO3_BODY', -1, INFO, 2)
    CALL PUTATDB('@REO3_BODY', -1, INFO, 2)
!!    rc = ODB_swapout(ihandle, '@reo3_body', poolno=ipoolno, save=.TRUE.)
    rc = ODB_pack(ihandle, '@reo3_body', poolno=ipoolno)
    iret = 0
    iversion = 0
    CALL GETDB('FIXREO3LEN', iversion, iret, info, 0, ZINFO, 0, &
            & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 
    ioffset=0
    DO j=1,irows_reo3
     ilen=SATHDR(j,MLNK_HDR2BODY(2))
     SATHDR(j,MLNK_REO32REO3_BODY(1)) = ioffset ! reo3_body.offset
     SATHDR(j,MLNK_REO32REO3_BODY(2)) = ilen   ! reo3_body.len
     ioffset=ioffset+ilen
    ENDDO
    
    CALL PUTDB('FIXREO3LEN', iversion, iret, info, 0, ZINFO, 0)
  endif


  if (.not.LDfeedback) then
   do jup=1,imxupd
    CALL append_num(CLtblname, '@update_', jup)
    rc = ODB_remove(ihandle, CLtblname, poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@UPDATE', jup, INFO, 2)
    CALL PUTATDB('@UPDATE', jup, INFO, 2)
!!    rc = ODB_swapout(ihandle, CLtblname, poolno=ipoolno, save=.TRUE.)
    rc = ODB_pack(ihandle, CLtblname, poolno=ipoolno)
   enddo
  endif

  do jup=imxupd+1,imxupd_db
    CALL append_num(CLtblname, '@update_', jup)
    rc = ODB_remove(ihandle, CLtblname, poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@UPDATE', jup, INFO, 2)
    CALL PUTATDB('@UPDATE', jup, INFO, 2)
!!    rc = ODB_swapout(ihandle, CLtblname, poolno=ipoolno, save=.TRUE.)
    rc = ODB_pack(ihandle, CLtblname, poolno=ipoolno)
  enddo

!== Fill in @atovs-dependent tables and update their LINKs

  rc = ODB_getsize(ihandle, '@atovs', irows, icols, poolno=ipoolno)
  llatovs = irows>0

  rc = ODB_remove(ihandle, '@atovs_pred', poolno=ipoolno)
  INFO(1) = irows
  INFO(2) = ipoolno
  itype = NGTHRB*IMULT + NSATEM
  INFO(3) = itype
  CALL GETATDB('@SATPRED', -1, INFO, 3)
  if (irows > 0) SATPRED(1:irows,1:) = -abs(MDIDB)
  CALL PUTATDB('@SATPRED', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@atovs_pred', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@atovs_pred', poolno=ipoolno)

  len_pred =  1 ! Length per @atovs-spot
  len_slev = -1 ! N/A
  len_mlev = -1 ! N/A
  len_body = -1 ! N/A
  CALL update_links('atovs', ipoolno, len_pred, len_slev, len_mlev, len_body)
!!  rc = ODB_swapout(ihandle, '@atovs', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@atovs', poolno=ipoolno)

!   Fill @atovs_body, if not available
  if ( llatovs ) then
    rc = ODB_getsize(ihandle, '@atovs_body', irows, icols, poolno=ipoolno)
    LLhas_atovs_body = (irows > 0)  
    rc = ODB_getsize(ihandle, '@body', irows, icols, poolno=ipoolno)

    if (.not.LLhas_atovs_body) then
      rc = ODB_remove(ihandle, '@atovs_body', poolno=ipoolno)
      INFO(1) = irows
      INFO(2) = ipoolno
      itype = NGTHRB*IMULT + NSATEM
      INFO(3) = itype
      CALL GETATDB('@SATBODY', -1, INFO, 3)
      if (irows > 0) SATBODY(1:irows,1:) = -abs(MDIDB)
      CALL PUTATDB('@SATBODY', -1, INFO, 3)
      rc = ODB_pack(ihandle, '@atovs_body', poolno=ipoolno)

      !-- Update/create @LINK between atovs -> atovs_body
      iversion = 4
      CALL GETDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0, &
         & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 
      irows = iret
      do jobs=1,irows
        ROBHDR(jobs,MLNK_ATOVS2ATOVS_BODY(1)) = ROBHDR(jobs,MLNK_HDR2BODY(1)) ! Fill atovs_body.offset@atovs
        ROBHDR(jobs,MLNK_ATOVS2ATOVS_BODY(2)) = ROBHDR(jobs,MLNK_HDR2BODY(2)) ! Fill atovs_body.len@atovs
      enddo
      CALL PUTDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0)
    endif
  endif ! if ( llatovs ) then ...

!== Check if @DESC table has > 0 length 
!   => disable (lat,lon) & statid transformations, since they were already done for this pool in the prev. run

  iret = ODB_getsize(ihandle, '@desc', nrows, ncols, poolno=ipoolno)
  LLtransform = .FALSE.
  if (LECMWF) then
    if (nrows > 0) then
      write(0,*)'***Warning in UPDATE_OBSDB: (lat,lon) & statid transformations already performed for pool=',ipoolno
      LLtransform = .FALSE.
    else
      LLtransform = .TRUE.
    endif
  endif

!== Fill/pass to DB: INDEX, TIMESLOT_INDEX, DDRS & DESC
!== ... and pass timeslot info to the @index-table
!== ... and massage (lat,lon), statid right justify etc., if LLtransform is .TRUE.

  LLddr_init = .TRUE.
  LLmake_tslotindex = .TRUE.
  CALL update_ddr_odb(klog_io, dbname_in, dbname_out, &
   & kandat, kantim, ipoolno, imxupd, &
   & LLtransform, LLddr_init, LLmake_tslotindex) 

!== check integrity of (some) @LINKs
  CALL check_linksdb(ihandle, ipoolno, imxupd)

!== Flush to disk the recent updates
!!  CALL storedb(ipoolno)

!!  if (LLECMA_update_case) then
!!    !== We can release some memory now, since all necessary info has already been updated
!!    CALL SWAPOUTDB('*', ipoolno, .FALSE.)
!!  endif

enddo

deallocate(mypools)

if (LLECMA_update_case) LDtransform = .FALSE.

!== Make reproducible sequence number ?
if (LLECMA_update_case) then
  CALL setactivedb(dbname_out)

  iseqno_offset = 0
  if (knumtsl < 0) then ! All timeslots in one go
    CALL reprod_seqno(dbname_out, -1, -1, -1, iseqno_offset) ! Global access to @hdr-data
  else if (knumtsl > 0) then
    allocate(joff(knumtsl),jofftsl(knumtsl),jtslcnt(knumtsl),jcount(knumtsl))
    joff(:) = 0
    jofftsl(:) = 0
    jtslcnt(:) = 0
    jcount(:) = 0

    !-- Get global no. of spots per timeslot ordered w.r.t. largest timeslot first
    !   Zero-length timeslots in range [1..knumtsl] not present 
    !   ==> inumtsl, rather than knumtsl, is the effective no. of timeslots
    CALL GETDB('OBSCOUNT',2,IRET,INFO,0,ZINFO,0, &
       & -1, -1, -1, -1, -1, -1)
    inumtsl = IRET
    if (inumtsl < 0 .or. inumtsl > knumtsl) then
      write(0,*) '***Error in UPDATE_OBSDB: inumtsl > knumtsl ; inumtsl, knumtsl =',inumtsl, knumtsl
      CALL abortdb('UPDATE_OBSDB',"Invalid IRET from GETDB('OBSCOUNT',2,...)",iobstype)
    endif
    iout_of_range = 0
    do jtsl=1,inumtsl
      itsl = ROBSU(jtsl,MDB_TIMESLOT_AT_TIMESLOT_INDEX)
      jofftsl(jtsl) = itsl
      if (itsl >= 1 .and. itsl <= knumtsl) then
        isum = ROBSU(jtsl,2) ! column#2 == sum(index.len) ; presently no MDB-ptr available
        jcount(itsl) = isum
        jtslcnt(itsl) = jtslcnt(itsl) + 1
      else
        write(0,*)"***Error in UPDATE_OBSDB[GETDB('OBSCOUNT',2,...)]: timeslot#",itsl," out of range"
        iout_of_range = iout_of_range + 1
      endif
    enddo
    if (iout_of_range > 0) then
      CALL ABORTDB('UPDATE_OBSDB',"One or more timeslots out of range from GETDB('OBSCOUNT',2,...)",&
           & iout_of_range)
    endif
    if (ANY(jtslcnt(:) > 1)) then
      icnt = count(jtslcnt(:) > 1)
      CALL ABORTDB('UPDATE_OBSDB',"One or more timeslots provided twice from GETDB('OBSCOUNT',2,...)",&
           & icnt)
    endif
    CALL PUTDB('OBSCOUNT',2,IRET,INFO,0,ZINFO,0)

    if (inumtsl > 0) then
      joff(1) = 0
      do itsl=2,knumtsl ! Here: knumtsl, not inumtsl !!
        joff(itsl) = joff(itsl-1) + jcount(itsl-1)
      enddo
      if (ODBMP_myproc == 1) then
        write(0,*)"*** UPDATE_OBSDB: Before OpenMP'ed REPROD_SEQNO : knumtsl, inumtsl =",inumtsl, knumtsl
        write(0,*)"Rank, timeslot#, count, seqno-offset follows [also the processing order]: "
        do jtsl=1,inumtsl
          itsl = jofftsl(jtsl)
          write(0,*) jtsl, itsl, jcount(itsl), joff(itsl)
        enddo
      endif ! if (ODBMP_myproc == 1) then ...

!!$OMP PARALLEL PRIVATE(jtsl,itsl,ioff,itid,isum)
      itid = OML_MY_THREAD()
!!$OMP DO SCHEDULE(STATIC,1)
      do jtsl=1,inumtsl ! The largest (in terms of spots) timeslot first -- due to obscount_2.sql
        itsl = jofftsl(jtsl)
        isum = jcount(itsl)
        ioff = joff(itsl)
        if (ODBMP_myproc == 1) write(0,*) itid,': jtsl, itsl, isum, ioff > ',jtsl, itsl, isum, ioff
        CALL REPROD_SEQNO(dbname_out, itsl, knumtsl, isum, ioff) ! Global access to @hdr-data
        if (ODBMP_myproc == 1) write(0,*) itid,': jtsl, itsl, isum, ioff < ',jtsl, itsl, isum, ioff
      enddo
!!$OMP END DO
!!$OMP END PARALLEL
    endif ! if (inumtsl > 0) then ...

    deallocate(joff,jofftsl,jtslcnt,jcount)
  endif
endif

IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)

END SUBROUTINE update_obsdb
