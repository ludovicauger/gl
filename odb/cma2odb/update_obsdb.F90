SUBROUTINE update_obsdb(log_io, dbname_in, dbname_out, LDtransform, &
 & KANDAT, KANTIM, knmxupd, kpools, knumtsl) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARCMA   , ONLY : JPMXOTP, JPMXUP
USE yomdb
USE odb_module
USE YOMCMDDR
USE YOMCMHDR , ONLY : NCDTBP   ,NCDTOC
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
END INTERFACE
character(len=*), intent(in) :: dbname_in, dbname_out
logical, intent(out)  :: LDtransform
INTEGER(KIND=JPIM), intent(in) :: log_io, KANDAT, KANTIM, knmxupd, kpools, knumtsl
INTEGER(KIND=JPIM), parameter :: imult = 100
INTEGER(KIND=JPIM) :: iret, iversion, i, j, irows, icols, rc, itype
INTEGER(KIND=JPIM) :: len_pred, len_slev, len_mlev, len_body
INTEGER(KIND=JPIM) :: info(3)
REAL(KIND=JPRB) :: zinfo(0)
logical :: LLbufrdata_present, LLECMA_update_case, LLddr_init, LLmake_tslotindex
logical :: LLtransform
INTEGER(KIND=JPIM) :: ibufrtype, isubtype, iobstype, icodetype, iseqno_offset, imxupd
INTEGER(KIND=JPIM) :: ilast_bufrtype, ilast_subtype, ilast_obstype, ilast_codetype
INTEGER(KIND=JPIM) :: istype, ilast_stype ! station_type@hdr
INTEGER(KIND=JPIM), allocatable :: mypools(:)
INTEGER(KIND=JPIM) :: ihandle, nmypools, jpool, ipoolno, jup, maxpoolno, itsl, jtsl
INTEGER(KIND=JPIM) :: nrows, ncols
INTEGER(KIND=JPIM) :: imxupd_db
character(len=64) :: CLtblname
INTEGER(KIND=JPIM) :: INSERT,INVAR,INVAL,INBIT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INSERT(INVAR,INVAL,INBIT) = IOR(INVAR,ISHFT(INVAL,INBIT))

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',0,ZHOOK_HANDLE)
call helber('Begin UPDATE_OBSDB[0]')

ihandle = getactivedb()

LDtransform = .FALSE.
LLECMA_update_case = (dbname_in == 'ECMA' .and. dbname_in == dbname_out)

iret = 0
iversion = 0
CALL GETDB('BUFRDATA_PRESENCE', iversion, iret, info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

LLbufrdata_present = .FALSE.
if (iret > 0) then
  ! Check if the first bufr.len@hdr in any pool is greater than zero ==> BUFR-present
  LLbufrdata_present = (maxval(MOBSU(1:iret,MLNK_HDR2BUFR(2))) > 0)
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

! Triggers (lat,lon) degrees=>radians & right shift of STATID & ident@hdr initialization
LDtransform = .TRUE. 

!== Update @hdr (all pools of 'dbname_out')

imxupd = knmxupd
imxupd_db = ODB_getval(ihandle, '$nmxupd') ! This is the *TRUE* '$NMXUPD' as defined in data layout

if (ODBMP_myproc == 1) write(0,*)'*** No. of reserved updates = ',imxupd,', $NMXUPD=',imxupd_db

!!do jpool=1,nmypools
call helber('Begin UPDATE_OBSDB[1]')
!!  ipoolno = mypools(jpool)
ipoolno = -1

iret = 0
iversion = 1
CALL GETDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB) 

irows = iret
if (irows <= 0) goto 100

do j=1,irows
  MOBHDR(j, MDBOCH) = 0
  MOBHDR(j, MDBONM) = j * iseqno_offset + ipoolno ! Non-reproducible 'seqno@hdr'; probably even duplicate
enddo

do jup=1,imxupd
  do j=1,irows
    MOBHDR(j, MLNK_HDR2UPDATE(1,jup)) = MOBHDR(j, MLNK_HDR2BODY(1)) ! offset
    MOBHDR(j, MLNK_HDR2UPDATE(2,jup)) = MOBHDR(j, MLNK_HDR2BODY(2)) ! length
  enddo
enddo

do jup=imxupd+1,imxupd_db
  do j=1,irows
    MOBHDR(j, MLNK_HDR2UPDATE(1,jup)) = MOBHDR(j, MLNK_HDR2BODY(1)) ! offset ; for now
    MOBHDR(j, MLNK_HDR2UPDATE(2,jup)) = MOBHDR(j, MLNK_HDR2BODY(2)) ! length ; for now
  enddo
enddo

ilast_bufrtype = -1
ilast_subtype = -1
ilast_obstype = -1
ilast_codetype = -1
ilast_stype = -1
do j=1,irows
  ibufrtype = MOBHDR(j, MDB_BUFRTYPE_AT_HDR)
  isubtype  = MOBHDR(j, MDB_SUBTYPE_AT_HDR)
  istype    = MOBHDR(j, MDB_STATION_TYPE_AT_HDR)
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
  if ( iobstype < 1 .or. iobstype > JPMXOTP ) then
    write(0,*)'UPDATE_OBSDB: Invalid iobstype=',iobstype,' found in row#',j
    CALL abortdb('UPDATE_OBSDB','Invalid iobstype',iobstype)
  endif
  MOBHDR(j, MDBOTP) = iobstype
  MOBHDR(j, MDBOCH) = INSERT(MOBHDR(j, MDBOCH), icodetype, NCDTBP)
enddo

100  continue

iret = irows
CALL PUTDB('UPDATE_HDR', iversion, iret, info, 0, ZINFO, 0)
call helber('End UPDATE_OBSDB[1]')
!!enddo

!== Update the rest (foreach pool of 'dbname_out' at a time)

do jpool=1,nmypools
  call helber('Begin UPDATE_OBSDB[2]')
  ipoolno = mypools(jpool)

!== Fill @update_* -tables

  rc = ODB_getsize(ihandle, '@body', irows, icols, poolno=ipoolno)

  do jup=1,imxupd
    CALL append_num(CLtblname, '@update_', jup)
    call helber('Before ODB_remove('//trim(CLtblname)//')')
    rc = ODB_remove(ihandle, CLtblname, poolno=ipoolno)
    INFO(1) = irows
    INFO(2) = ipoolno
    CALL GETATDB('@UPDATE', jup, INFO, 2)
    CALL PUTATDB('@UPDATE', jup, INFO, 2)
!!    rc = ODB_swapout(ihandle, CLtblname, poolno=ipoolno, save=.TRUE.)
    rc = ODB_pack(ihandle, CLtblname, poolno=ipoolno)
  enddo

  do jup=imxupd+1,imxupd_db
    CALL append_num(CLtblname, '@update_', jup)
    call helber('Before ODB_remove('//trim(CLtblname)//')')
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

  call helber('Before ODB_remove(@atovs_pred)')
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

  call helber('Before update_links(atovs)')
  len_pred =  1 ! Length per @atovs-spot
  len_slev = -1 ! N/A
  len_mlev = -1 ! N/A
  len_body = -1 ! N/A
  CALL update_links('atovs', ipoolno, len_pred, len_slev, len_mlev, len_body)
!!  rc = ODB_swapout(ihandle, '@atovs', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@atovs', poolno=ipoolno)

!== Fill in @ssmi-dependent tables and update their LINKs

  rc = ODB_getsize(ihandle, '@ssmi', irows, icols, poolno=ipoolno)

  call helber('Before ODB_remove(@ssmi_slev)')
  rc = ODB_remove(ihandle, '@ssmi_slev', poolno=ipoolno)
  INFO(1) = irows
  INFO(2) = ipoolno
  itype = NSSMI*IMULT + NSATEM
  INFO(3) = itype
  CALL GETATDB('@SATSLEV', -1, INFO, 3)
  CALL PUTATDB('@SATSLEV', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@ssmi_slev', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@ssmi_slev', poolno=ipoolno)

!== Hardcoding: no. of MLEV entries per @ssmi-spot set to 40
!***NOTE: Coding is SSM/I will change in the near future, therefore we accept this hardcoding

  call helber('Before ODB_remove(@ssmi_mlev)')
  rc = ODB_remove(ihandle, '@ssmi_mlev', poolno=ipoolno)
  INFO(1) = irows * 40
  INFO(2) = ipoolno
  itype = NSSMI*IMULT + NSATEM
  INFO(3) = itype
  CALL GETATDB('@SATMLEV', -1, INFO, 3)
  CALL PUTATDB('@SATMLEV', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@ssmi_mlev', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@ssmi_mlev', poolno=ipoolno)

!== Hardcoding: no. of BODY entries per @ssmi-spot set to 10
!***NOTE: Coding is SSM/I will change in the near future, therefore we accept this hardcoding

  call helber('Before ODB_remove(@ssmi_body)')
  rc = ODB_remove(ihandle, '@ssmi_body', poolno=ipoolno)
  INFO(1) = irows * 10
  INFO(2) = ipoolno
  itype = NSSMI*IMULT + NSATEM
  INFO(3) = itype
  CALL GETATDB('@SATBODY', -1, INFO, 3)
  CALL PUTATDB('@SATBODY', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@ssmi_body', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@ssmi_body', poolno=ipoolno)

  call helber('Before update_links(ssmi)')
  len_pred = -1 ! N/A
  len_slev =  1 ! Length per @ssmi-spot
  len_mlev = 40 ! Hardcoding
  len_body = 10 ! Hardcoding
  CALL update_links('ssmi', ipoolno, len_pred, len_slev, len_mlev, len_body)
!!  rc = ODB_swapout(ihandle, '@ssmi', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@ssmi', poolno=ipoolno)

!== Fill in @rtovs-dependent tables and update their LINKs

  rc = ODB_getsize(ihandle, '@rtovs', irows, icols, poolno=ipoolno)

  call helber('Before ODB_remove(@rtovs_pred)')
  rc = ODB_remove(ihandle, '@rtovs_pred', poolno=ipoolno)
  INFO(1) = irows
  INFO(2) = ipoolno
  itype = NGTHR1*IMULT + NSATEM  ! Note: NGTHR1 will handle NGTHR2 implicitly
  INFO(3) = itype
  CALL GETATDB('@SATPRED', -1, INFO, 3)
  CALL PUTATDB('@SATPRED', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@rtovs_pred', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@rtovs_pred', poolno=ipoolno)

  call helber('Before ODB_remove(@rtovs_slev)')
  rc = ODB_remove(ihandle, '@rtovs_slev', poolno=ipoolno)
  INFO(1) = irows
  INFO(2) = ipoolno
  itype = NGTHR1*IMULT + NSATEM  ! Note: NGTHR1 will handle NGTHR2 implicitly
  INFO(3) = itype
  CALL GETATDB('@SATSLEV', -1, INFO, 3)
  CALL PUTATDB('@SATSLEV', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@rtovs_slev', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@rtovs_slev', poolno=ipoolno)

!== Hardcoding: no. of MLEV entries per @rtovs-spot set to 43
!***NOTE: Coding is RTOVS will change in the near future, therefore we accept this hardcoding

  call helber('Before ODB_remove(@rtovs_mlev)')
  rc = ODB_remove(ihandle, '@rtovs_mlev', poolno=ipoolno)
  INFO(1) = irows * 43
  INFO(2) = ipoolno
  itype = NGTHR1*IMULT + NSATEM  ! Note: NGTHR1 will handle NGTHR2 implicitly
  INFO(3) = itype
  CALL GETATDB('@SATMLEV', -1, INFO, 3)
  CALL PUTATDB('@SATMLEV', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@rtovs_mlev', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@rtovs_mlev', poolno=ipoolno)

!== Hardcoding: no. of BODY entries per @rtovs-spot set to 45
!***NOTE: Coding is RTOVS will change in the near future, therefore we accept this hardcoding

  call helber('Before ODB_remove(@rtovs_body)')
  rc = ODB_remove(ihandle, '@rtovs_body', poolno=ipoolno)
  INFO(1) = irows * 45
  INFO(2) = ipoolno
  itype = NGTHR1*IMULT + NSATEM  ! Note: NGTHR1 will handle NGTHR2 implicitly
  INFO(3) = itype
  CALL GETATDB('@SATBODY', -1, INFO, 3)
  CALL PUTATDB('@SATBODY', -1, INFO, 3)
!!  rc = ODB_swapout(ihandle, '@rtovs_body', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@rtovs_body', poolno=ipoolno)

  call helber('Before update_links(rtovs)')
  len_pred =  1 ! Length per @rtovs-spot
  len_slev =  1 ! Length per @rtovs-spot
  len_mlev = 43 ! Hardcoding
  len_body = 45 ! Hardcoding
  CALL update_links('rtovs', ipoolno, len_pred, len_slev, len_mlev, len_body)
!!  rc = ODB_swapout(ihandle, '@rtovs', poolno=ipoolno, save=.TRUE.)
  rc = ODB_pack(ihandle, '@rtovs', poolno=ipoolno)

!== Check if @DESC table has > 0 length 
!   => disable (lat,lon) & statid transformations, since they were already done for this pool in the prev. run

  call helber('Before ODB_getsize(@desc)')
  iret = ODB_getsize(ihandle, '@desc', nrows, ncols, poolno=ipoolno)
  if (nrows > 0) then
    write(0,*)'***Warning in UPDATE_OBSDB: (lat,lon) & statid transformations already performed for pool=',ipoolno
    LLtransform = .FALSE.
  else
    LLtransform = .TRUE.
  endif

!== Fill/pass to DB: INDEX, TIMESLOT_INDEX, DDRS & DESC
!== ... and pass timeslot info to the @index-table
!== ... and massage (lat,lon), statid right justify etc., if LLtransform is .TRUE.

  LLddr_init = .TRUE.
  LLmake_tslotindex = .TRUE.
  call helber('Before CALL update_ddr_odb')
  CALL update_ddr_odb(log_io, dbname_in, dbname_out, &
   & kandat, kantim, ipoolno, imxupd, &
   & LLtransform, LLddr_init, LLmake_tslotindex) 

!== check integrity of (some) @LINKs
  call helber('Before CALL check_linksdb')
  CALL check_linksdb(ihandle, ipoolno, imxupd)

!== Flush to disk the recent updates
!!  CALL storedb(ipoolno)

!!  if (LLECMA_update_case) then
!!    !== We can release some memory now, since all necessary info has already been updated
!!    CALL SWAPOUTDB('*', ipoolno, .FALSE.)
!!  endif

  call helber('End UPDATE_OBSDB[2]')
  call helber('=======================')
enddo

deallocate(mypools)

if (LLECMA_update_case) LDtransform = .FALSE.

!== Make reproducible sequence number ?
if (LLECMA_update_case) then
  iseqno_offset = 0
  if (knumtsl < 0) then ! All timeslots in one go
    CALL reprod_seqno(dbname_out, -1, -1, iseqno_offset) ! Global access to @hdr-data
  else
    do jtsl=1,knumtsl    
      itsl = jtsl
      CALL reprod_seqno(dbname_out, itsl, knumtsl, iseqno_offset) ! Global access to @hdr-data
    enddo
  endif
endif

call helber('End UPDATE_OBSDB[0]')
IF (LHOOK) CALL DR_HOOK('UPDATE_OBSDB',1,ZHOOK_HANDLE)

END SUBROUTINE update_obsdb
