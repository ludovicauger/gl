SUBROUTINE xchangedatadistdb(cdwhat, cdtable, cdview,             &
                           & cdname_in, khandle_in,               &
                           & kall, ktype, kidx, kobstype,         &
                           & kcodetype, ksensor, kwindow_offset,  &
                           & kpools, kpoolids,                    &
                           & kpes, khdr_min) 

<<<<<<< HEAD:src/odb/cma2odb/xchangedatadistdb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/xchangedatadistdb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE context, only   : ctx
USE str, only       : toupper, tolower
USE odbutil, only   : ODB_getnames
USE yomdb
USE odbmp, only     : ODBMP_myproc
USE odbshared, only : ODB_lda, UNDEFDB_actual
USE odbgetput, only : ODB_addview
USE MPL_MODULE, ONLY: MPL_BARRIER
USE odb_module
USE odbutil, only   : ODB_getval
USE yomparallel, only : MYPROC

implicit none

#include "getactivedb.func.h"

#include "setactivedb.intfb.h"
#include "getdb.intfb.h"
#include "abortdb.intfb.h"
#include "putatdb.intfb.h"
#include "mapdb.intfb.h"
#include "ctxinitdb.intfb.h"

INTEGER(KIND=JPIM), intent(in)  :: khandle_in
INTEGER(KIND=JPIM), intent(in)  :: kall, ktype, kidx, kpools, kpes, khdr_min
INTEGER(KIND=JPIM), intent(in)  :: kpoolids(kpools)
INTEGER(KIND=JPIM), intent(in)  :: kobstype(:), kcodetype(:), ksensor(:), kwindow_offset(:)
character(len=*), intent(in)    :: cdwhat, cdtable, cdview, cdname_in

INTEGER(KIND=JPIM), parameter   :: imult = 100 ! See distributedb.F90 & itype : be consistent !!
character(len=128)              :: clwhat, cltable, clview, cltrueview, cltable_remove
character(len=128)              :: clACTIVERETR
character(len=64), allocatable  :: cnames_in(:), cnames_out(:)
INTEGER(KIND=JPIM)              :: info(8), nidxin, nidxout
logical                         :: LLrobhdr, LLrobody, LLsathdr, LLsatbody, &
                                 & LLsatpred, &
                                 & LLtmp, LLmobhdr, LLret
INTEGER(KIND=JPIM), allocatable :: idx(:)
INTEGER(KIND=JPIM)              :: jpool, j, jcol, jrow, jpoolid, iret, jup, itype
INTEGER(KIND=JPIM)              :: nrows, nra, ncols, icount, ime, isum
INTEGER(KIND=JPIM)              :: itgtidx, iwinidx, ksetidx, mapommidx, abnobidx, tslotidx
INTEGER(KIND=JPIM)              :: ifailmsg, idctx, imxupd, imxenkf, imxenda, imxfcdiag, iexecv
INTEGER(KIND=JPIM)              :: iobstype, icodetype, isensor
REAL(KIND=JPRD)                 :: ZHOOK_HANDLE
character(len=9)                :: obsdist_
integer(kind=JPIM)              :: rc
integer(kind=JPIM)              :: iwindow_offset

#include "activedb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('XCHANGEDATADISTDB',0,ZHOOK_HANDLE)
!*AFwrite(0,*)'Entering XCHANGEDATADISTDB for "'//trim(cdwhat)//'"'//trim(cdtable)

CALL setactivedb(cdname_in)

clwhat = trim(cdwhat)
CALL toupper(clwhat)

ime = ODBMP_myproc

LLtmp = LUNMAPDB_DO

LLrobhdr  = (clwhat == 'HDR' .or. clwhat == 'RADIANCE' .or. clwhat == 'AUXILIARY')
LLmobhdr  = (clwhat == 'INDEX' .or. clwhat == 'TIMESLOT_INDEX')
LLrobody  = (clwhat == 'BODY' .or. clwhat == 'ERRSTAT' .or. clwhat(1:7) == 'UPDATE_' .or. clwhat == 'AUXILIARY_BODY')
LLsathdr  = (clwhat == 'SATHDR' .or. clwhat == 'SAT' .or. clwhat == 'MODSURF' .or. &
             clwhat == 'ALLSKY' .or.  clwhat == 'GBRAD' .or. clwhat == 'COLLOCATED_IMAGER_INFORMATION' .or. &
             clwhat == 'RAINGG')
LLsatbody = (clwhat == 'SATBODY' .or. clwhat == 'ALLSKY_BODY' .or. clwhat == 'GBRAD_BODY' .or. &
             clwhat == 'RADIANCE_BODY' .or. clwhat == 'RESAT_AVERAGING_KERNEL' .or. &
             clwhat == 'RAINGG_BODY')
LLsatpred = (clwhat == 'SATPRED')

if (clwhat == 'INDEX') then
  itype = 0
else 
  itype = ktype
end if
!== Grab my PE's contribution (all pools that belong to me)

info(1) =  0  
info(2) = -1
info(3) = itype

info(5) =  0
info(6) = ktype
info(7) = kpes
info(8) = -1          ! $hdr_min for window_offset
iwindow_offset = -1

obsdist_='OBSDIST_'  ! should not be hard-coded
clview = trim(obsdist_)//trim(clwhat)  ! Always shorter than (or equal) the length of cdview
CALL toupper(clview)

!-- More fault tolerancy: Bail out, if the SQL(s) under clview are not available

LLret = .FALSE.

!$ CALL OML_SET_LOCK

!-- Get context id for the current (database,retrieval,version)-triplet
idctx = -1
ifailmsg = 0
CALL ctxid(COPENDB(NACTIVEDB), clview, itype, idctx, ifailmsg, iret)
if (iret < 0) then
  imxupd = ODB_getval(khandle_in, '$nmxupd')
  imxenkf = ODB_getval(khandle_in, '$nmxenkf')
  imxenda = ODB_getval(khandle_in, '$nmxenda')
  imxfcdiag = ODB_getval(khandle_in, '$nmxfcdiag')
  CALL ctxinitdb(COPENDB(NACTIVEDB), clview, itype, imxupd, imxenkf, imxenda, imxfcdiag)
  CALL ctxid(COPENDB(NACTIVEDB), clview, itype, idctx, ifailmsg, iret)
endif

if (iret < 0) then ! Don't know anything about this context
  write(0,*) '***Warning [XCHANGEDATADISTDB]: Do not know anything about the context=('//trim(clview)//',',itype,')'
  LLret = .TRUE.
else ! Check SQL-by-SQL by using fault-tolerant ODB_addview() to prevent unnecessary aborts
  icount = 0
  iexecv = ctx(idctx,it)%numview
  do j=1,iexecv
    if (ctx(idctx,it)%view(j)%execute .and. ctx(idctx,it)%view(j)%addview_abort) then
      cltrueview = ctx(idctx,it)%view(j)%name
      iret = ODB_addview(khandle_in, cltrueview, abort=.FALSE.)
      if (iret <= 0) then
!       write(0,*) '***Warning [XCHANGEDATADISTDB]: Failed to obtain view-handle for "'//trim(cltrueview)//'" : iret=',iret
!       write(0,*) '                        --> Context in concern=('//trim(clview)//',',itype,') skipped altogether'
        icount = icount + 1
        LLret = .TRUE.
      endif
    endif
  enddo
  if (LLret) iret = -(icount + 1000)
endif

!$ CALL OML_UNSET_LOCK

if (LLret) goto 99999

!-- Get data from input database. Exit immediately if no data was found
iret = 0
iobstype = -1
icodetype = -1
isensor = -1
! main tables to exchange i.e. hdr, index, body, errstat, update_*, sat
if (trim(cdname_in) .eq. 'ECMA') then ! if CCMA we process everything (with distribtype = 1) in one go
  iobstype = kobstype(kidx)
  icodetype = kcodetype(kidx)
  isensor = ksensor(kidx)
else
  info(6) = 1  ! we need to build link again if index table
! We need to set info(1) to the window_offset
  info(8) = kwindow_offset(kidx)
  iwindow_offset = info(8)
endif
!write(0,*) 'window_offset ', info(8), kwindow_offset(kidx)

CALL GETDB(clview, itype, iret, info(6), 3, -1, -1, -1, iobstype, icodetype, isensor) 
!YT write(0,*) 'clview = ', clview, ' number of rows ', iret, ' window_offset ', info(8), &
!YT            & MINVAL(ROBSU(:,MDBONM)), MAXVAL(ROBSU(:,MDBONM))

if (iret == 0) then
! Remove corresponding ODB tables for the list of pools involved in the distribution
  cltable_remove = trim(cdtable)
do jpool=1,kpools
  rc = ODB_remove(khandle_in, trim(cltable_remove), kpoolids(jpool))
end do
!== Loop over the pools belonging to myself

else 

LUNMAPDB_DO = .false. ! Disable UNMAPDB() temporarely
itgtidx = MDB_DISTRIBID_AT_HDR
iwinidx = MDB_WINDOW_OFFSET
clACTIVERETR = CACTIVERETR

if (clACTIVERETR(1:8) == '@UPDATE_') clACTIVERETR = '@UPDATE'

!== Prepare for the pool-loop

clview = trim(cdview)
CALL tolower(clview)


nidxin = ODB_getnames(khandle_in, clview, 'name')
allocate(cnames_in(nidxin))
nidxin = ODB_getnames(khandle_in, clview, 'name', cnames_in)

cltable = trim(cdtable)
CALL tolower(cltable)

nidxout = ODB_getnames(khandle_in, cltable, 'name')
allocate(cnames_out(nidxout))
nidxout = ODB_getnames(khandle_in, cltable, 'name', cnames_out)

allocate(idx(nidxout))

if (nidxin == 0 .or. nidxout == 0) then
  write(0,*)'*** Programming error in XCHANGEDATADB: '//trim(clwhat)
  write(0,*)'--> nidxin, nidxout = ',nidxin, nidxout
  CALL abortdb('XCHANGEDATADB','Programming error',-1)
endif

idx(:) = 0
do jcol=1,nidxout
  LOOP: do j=1,nidxin
    if (cnames_in(j) == cnames_out(jcol)) then
      idx(jcol) = j
      exit LOOP
    endif
  enddo LOOP
enddo

deallocate(cnames_in)
deallocate(cnames_out)

ncols = nidxout

! Remove corresponding ODB tables for the list of pools involved in the distribution
  cltable_remove = trim(cdtable)
do jpool=1,kpools
  rc = ODB_remove(khandle_in, trim(cltable_remove), kpoolids(jpool))
end do
!write(0,*) 'ODB_remove ', trim(cltable_remove), kpoolids

!== Loop over the pools belonging to myself

isum = 0
do jpool=1,kpools
  jpoolid = kpoolids(jpool) ! Destination pool id

  icount = 0
  do j=1,NROWS_ROBSU
    if (ROBSU(j,itgtidx)  + khdr_min -1 == jpoolid .and. &
        & ((iwindow_offset .eq. -1) .OR. &
        &  (ROBSU(j,iwinidx) .eq. iwindow_offset))) icount = icount + 1    
  enddo

  isum = isum + icount
  nrows = icount
  nra   = ODB_lda(nrows)

  if (LLrobhdr) then
    allocate(ROBHDR(nra,0:ncols))
    CALL fillin(ROBHDR)
  ELSEIF (LLmobhdr) then
    allocate(ROBHDR(nra,0:ncols))
    CALL fillin(ROBHDR)
  ELSEIF (LLrobody) then
    allocate(ROBODY(nra,0:ncols))
    CALL fillin(ROBODY)
  ELSEIF (LLsathdr) then
    allocate(SATHDR(nra,0:ncols))
    CALL fillin(SATHDR)
  ELSEIF (LLsatbody) then
    allocate(SATBODY(nra,0:ncols))
    CALL fillin(SATBODY)
  ELSEIF (LLsatpred) then
    allocate(SATPRED(nra,0:ncols))
    CALL fillin(SATPRED)
  endif

  info(1) = nrows
  info(2) = jpoolid
  info(3) = ktype
  info(4) = 1        ! Enforces reset of @LINK pointer
  cltable = '@'//trim(clwhat)
  CACTIVERETR = clACTIVERETR  ! Needed for kpools > 1
  LACTIVERETR = .TRUE.
  if (jpool == kpools) LUNMAPDB_DO = LLtmp
  if (cltable(1:8) == '@UPDATE_') then
    read(cltable(9:),*) jup
    CACTIVERETR ='@UPDATE' 
    CALL PUTATDB('@UPDATE', jup, info, 4)
  else
    if (trim(clwhat) == 'INDEX' .and. trim(cdname_in) == 'ECMA') then 
        info(3) = -1
    end if
    call toupper(cltable)
    CACTIVERETR = trim(cltable)
    CALL PUTATDB(trim(cltable), -1, info, 4)
  endif
enddo

LUNMAPDB_DO = LLtmp
deallocate(idx)

endif

if (associated(ROBSU)) then
  deallocate(ROBSU)
  nullify(ROBSU)
endif

CACTIVERETR=''
!-- Common exit path
99999 continue
IF (LHOOK) CALL DR_HOOK('XCHANGEDATADISTDB',1,ZHOOK_HANDLE)

CONTAINS


SUBROUTINE fillin(array)
implicit none
REAL(KIND=JPRD), intent(out) :: array(:,0:)
INTEGER(KIND=JPIM) :: idx_jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FILLIN',0,ZHOOK_HANDLE)
array(:,:) = 0
do jcol=1,ncols
  idx_jcol = idx(jcol)
  jrow = 0
  if (idx_jcol > 0) then
!OCL NOVREC
    do j=1,NROWS_ROBSU
      if (ROBSU(j,itgtidx) + khdr_min -1 == jpoolid .and. &
        & ((iwindow_offset .eq. -1) .OR. &
        &  (ROBSU(j,iwinidx) .eq. iwindow_offset))) then    
        jrow = jrow + 1
        if (jrow >  nrows) then
           write(0,*) "problem jrow > nrows ", jrow, nrows
           exit ! exit LOOP
        end if
        array(jrow,jcol) = ROBSU(j,idx_jcol)
      endif
    enddo
  endif
! Initialize the rest with zero (not missing data, since this maybe a @LINK --> havoc)
  if (jrow < nrows) array(jrow+1:nrows,jcol) = 0
enddo
if (jpool == 1) CALL quick_mapvardb(cltable, ncols)
IF (LHOOK) CALL DR_HOOK('FILLIN',1,ZHOOK_HANDLE)
END SUBROUTINE fillin

SUBROUTINE quick_mapvardb(cdtable, kcols)
implicit none
character(len=*), intent(in)   :: cdtable
INTEGER(KIND=JPIM), intent(in) :: kcols
INTEGER(KIND=JPIM) :: iretdummy, jj, ihandle
character(len=128) clvar(kcols)
ihandle = getactivedb()
iretdummy = ODB_getnames(ihandle, cdtable, 'name', clvar)
do jj=1,kcols
  CALL mapdb(clvar(jj), jj)
enddo
END SUBROUTINE quick_mapvardb

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE xchangedatadistdb
