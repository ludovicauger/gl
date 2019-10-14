SUBROUTINE xchangedatadb(cdwhat, cdtable, cdview, &
 & cdname_in, cdname_out, &
 & khandle_in, khandle_out, &
 & kall, ktype, kpools, kpoolids, kpes, LL_loadbalance_outdb) 

<<<<<<< HEAD:src/odb/cma2odb/xchangedatadb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/xchangedatadb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE context, only : ctx
USE str, only : toupper, tolower
USE odbutil, only : ODB_getnames
USE yomdb
USE odbmp, only : ODBMP_myproc
USE odbshared, only : ODB_lda, UNDEFDB_actual
USE odbgetput, only : ODB_addview
USE odbutil, only : ODB_getval

implicit none

#include "getactivedb.func.h"

#include "setactivedb.intfb.h"
#include "getdb.intfb.h"
#include "abortdb.intfb.h"
#include "putatdb.intfb.h"
#include "mapdb.intfb.h"
#include "ctxinitdb.intfb.h"

INTEGER(KIND=JPIM), intent(in) :: khandle_in, khandle_out, kall, ktype, kpools, kpes
INTEGER(KIND=JPIM), intent(in) :: kpoolids(kpools)
character(len=*), intent(in)   :: cdwhat, cdtable, cdview, cdname_in, cdname_out
LOGICAL, intent(in)            :: LL_loadbalance_outdb

INTEGER(KIND=JPIM), parameter :: imult = 100 ! See shuffledb.F90 & itype : be consistent !!
character(len=64) ::  clwhat, cltable, clview, clview_sql, cltrueview
character(len=128) ::  clACTIVERETR
character(len=64), allocatable :: cnames_in(:), cnames_out(:)
INTEGER(KIND=JPIM) :: info(7), nidxin, nidxout
logical :: LLrobhdr, LLrobody, LLsathdr, LLsatbody, &
 & LLsatpred, &
 & LLtmp, LLmobhdr, LLret
INTEGER(KIND=JPIM), allocatable :: idx(:)
INTEGER(KIND=JPIM) :: jpool, j, jcol, jrow, jpoolid, iret, jup
INTEGER(KIND=JPIM) :: nrows, nra, ncols, icount, ime, itgtidx, isum
INTEGER(KIND=JPIM) :: ifailmsg, idctx, imxupd, imxenkf, imxenda, imxfcdiag, iexecv
INTEGER(KIND=JPIM) :: iobstype, icodetype
character(len=12)  :: obsort_
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('XCHANGEDATADB',0,ZHOOK_HANDLE)
!write(0,*)'Entering XCHANGEDATADB for "'//trim(cdwhat)//'"'

clwhat = cdwhat
CALL toupper(clwhat)

ime = ODBMP_myproc

LLtmp = LUNMAPDB_DO

LLrobhdr  = (clwhat == 'HDR' .or. clwhat == 'RADIANCE' .or. clwhat == 'AUXILIARY' .or. clwhat == 'AEOLUS_HDR')
LLmobhdr  = (clwhat == 'INDEX' .or. clwhat == 'TIMESLOT_INDEX')
LLrobody  = (clwhat == 'BODY' .or. clwhat == 'ERRSTAT' .or. clwhat(1:7) == 'UPDATE_' .or. clwhat == 'AUXILIARY_BODY')
LLsathdr  = (clwhat == 'SATHDR' .or. clwhat == 'SAT' .or. clwhat == 'MODSURF'  .or. &
             clwhat == 'ALLSKY' .or. clwhat == 'CLOUD_SINK' .or. &
             clwhat == 'GBRAD' .or. clwhat == 'CONV' .or. clwhat == 'COLLOCATED_IMAGER_INFORMATION' .or. &
             clwhat == 'RAINGG' .or. clwhat == 'AEOLUS_AUXMET' .or. clwhat == 'AEOLUS_L2C')
LLsatbody = (clwhat == 'SATBODY' .or. clwhat == 'SURFEMISS_BODY' .or. clwhat == 'ALLSKY_BODY' .or. &
             clwhat == 'GBRAD_BODY' .or. clwhat == 'RESAT_AVERAGING_KERNEL' .or. &
                                             &    clwhat == 'CONV_BODY' .or. clwhat == 'RADIANCE_BODY' .or. &
             clwhat == 'RAINGG_BODY')
LLsatpred = (clwhat == 'SATPRED')

!== Grab my PE's contribution (all pools that belong to me)

CALL setactivedb(cdname_in)

info(1) =  0
info(2) = -1
info(3) = ktype

info(4) =  0
info(5) =  0
info(6) = kall
info(7) = kpes

obsort_='OBSORT_'
if (L_canari) obsort_='OBSORTCA_'
clview = trim(obsort_)//clwhat  ! Always shorter than (or equal) the length of cdview

if (L_canari) then
    clview = trim('OBSORTCA_')//clwhat  ! Always shorter than (or equal) the length of cdview
else
    if (LL_loadbalance_outdb)then
        clview = trim('OBSORT_')//clwhat  ! Always shorter than (or equal) the length of cdview
    else
        clview = trim('GETACTIVE_')//clwhat  ! Always shorter than (or equal) the length of cdview
    endif
endif

CALL toupper(clview)



!-- More fault tolerancy: Bail out, if the SQL(s) under clview are not available

LLret = .FALSE.
!$ CALL OML_SET_LOCK

!-- Get context id for the current (database,retrieval,version)-triplet
idctx = -1
ifailmsg = 0
CALL ctxid(COPENDB(NACTIVEDB), clview, ktype, idctx, ifailmsg, iret)
if (iret < 0) then
  imxupd = ODB_getval(khandle_in, '$nmxupd')
  imxenkf = ODB_getval(khandle_in, '$nmxenkf')
  imxenda = ODB_getval(khandle_in, '$nmxenda')
  imxfcdiag = ODB_getval(khandle_in, '$nmxfcdiag')
  CALL ctxinitdb(COPENDB(NACTIVEDB), clview, ktype, imxupd, imxenkf, imxenda, imxfcdiag)
  CALL ctxid(COPENDB(NACTIVEDB), clview, ktype, idctx, ifailmsg, iret)
endif

if (iret < 0) then ! Don't know anything about this context
  write(0,*) '***Warning [XCHANGEDATADB]: Do not know anything about the context=('//trim(clview)//',',ktype,')'
  LLret = .TRUE.
else ! Check SQL-by-SQL by using fault-tolerant ODB_addview() to prevent unnecessary aborts
  icount = 0
  iexecv = ctx(idctx,it)%numview
  do j=1,iexecv
    if (ctx(idctx,it)%view(j)%execute .and. ctx(idctx,it)%view(j)%addview_abort) then
      cltrueview = ctx(idctx,it)%view(j)%name
      iret = ODB_addview(khandle_in, cltrueview, abort=.FALSE.)
      if (iret <= 0) then
!       write(0,*) '***Warning [XCHANGEDATADB]: Failed to obtain view-handle for "'//trim(cltrueview)//'" : iret=',iret
!       write(0,*) '                        --> Context in concern=('//trim(clview)//',',ktype,') skipped altogether'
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
iobstype = MDIDB
icodetype = MDIDB
if (ktype > 0) then
  iobstype = mod(ktype,imult)
  if (iobstype == 0) iobstype = MDIDB
  icodetype = ktype/imult
  if (icodetype == 0) icodetype = MDIDB
endif

CALL GETDB(clview, ktype, iret, info(4), 4, MDIDB, MDIDB, -1, iobstype, icodetype, MDIDB) 

itgtidx = MDB_TARGET_AT_INDEX

if (iret == 0) goto 99999
!write(0,*) 'XCHANGEDATADB: GETDB of "'//trim(clview)//'" : iret=',iret

CALL setactivedb(cdname_out)

LUNMAPDB_DO = .false. ! Disable UNMAPDB() temporarely
clACTIVERETR = CACTIVERETR
if (clACTIVERETR(1:8) == '@UPDATE_') clACTIVERETR = '@UPDATE'
if (clACTIVERETR(1:6) == '@ENKF_') clACTIVERETR = '@ENKF'
if (clACTIVERETR(1:6) == '@ENDA_') clACTIVERETR = '@ENDA'

!== Prepare for the pool-loop

clview_sql = cdview
CALL tolower(clview_sql)

nidxin = ODB_getnames(khandle_in, clview_sql, 'name')
allocate(cnames_in(nidxin))
nidxin = ODB_getnames(khandle_in, clview_sql, 'name', cnames_in)

cltable  = cdtable
CALL tolower(cltable)

nidxout = ODB_getnames(khandle_out, cltable, 'name')
allocate(cnames_out(nidxout))
nidxout = ODB_getnames(khandle_out, cltable, 'name', cnames_out)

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

!-- Not an error; need more check on idx(:) being == 0 in subroutine fillin() though
!if (ANY(idx(:) == 0)) then
!  write(0,*) '*** Error in XCHANGEDATADB: idx=',idx(:)
!  CALL abortdb('XCHANGEDATADB', &
!   & 'Source view "'//trim(clview)// &
!   & '" does not have all the necessary columns '// &
!   & 'present in destination table "'//trim(cltable)//'"', &
!   & COUNT(idx(:) == 0)) 
!endif

deallocate(cnames_in)
deallocate(cnames_out)

ncols = nidxout

!== Loop over the pools belonging to myself

!write(0,'(i4,1x,a,1x,i10)') ime,'NROWS_ROBSU=',NROWS_ROBSU
isum = 0
do jpool=1,kpools
  jpoolid = kpoolids(jpool) ! Destination pool id

!  write(0,*) ime, ':', jpoolid, '>', MDB_TARGET_AT_INDEX
  icount = 0
  do j=1,NROWS_ROBSU
    if (ROBSU(j,itgtidx) == jpoolid) icount = icount + 1    
  enddo
  isum = isum + icount

  nrows = icount
  nra   = ODB_lda(nrows)

!  write(0,'(i4,1x,a,1x,i4,2(1x,i10),1x,i4)') &
!    ime,'--> XCHANGEDATADB: '//trim(clwhat),&
!    jpoolid,nra,nrows,ncols

  if (LLrobhdr) then
    allocate(ROBHDR(nra,0:ncols))
    CALL fillin(ROBHDR)
  ELSEIF (LLmobhdr) then
    allocate(ROBHDR(nra,0:ncols))
    CALL fillin(ROBHDR)
    if (clwhat == 'INDEX' .and. MDB_ABNOB_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit ABNOB-values, but reset them as would have been done in tslotindex.F90
      ROBHDR(:,MDB_ABNOB_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
    endif
    if (clwhat == 'INDEX' .and. MDB_KSET_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit KSET-values, but reset them as would have been done in tslotindex.F90
      ROBHDR(:,MDB_KSET_AT_INDEX) = 0
    endif
    if (clwhat == 'INDEX' .and. MDB_MAPOMM_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit MAPOMM-values, but reset them as would have been done in tslotindex.F90
      ROBHDR(:,MDB_MAPOMM_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
    endif
    if (clwhat == 'INDEX' .and. MDB_MAPTOVSCV_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit MAPTOVSCV-values, but reset them as would have been done in tslotindex.F90
      ROBHDR(:,MDB_MAPTOVSCV_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
    endif
    if ((L_canari).and.(clwhat == 'INDEX')) ROBHDR(:,MDB_TSLOT_AT_INDEX)=1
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
  cltable = '@'//cdwhat
  CALL toupper(cltable)
  CACTIVERETR = clACTIVERETR  ! Needed for kpools > 1
  LACTIVERETR = .TRUE.
  !if (.not.LL_loadbalance_outdb) CACTIVERETR = cltable
  if (jpool == kpools) LUNMAPDB_DO = LLtmp
  if (cltable(1:8) == '@UPDATE_') then
    read(cltable(9:),*) jup
    !if (.not.LL_loadbalance_outdb) CACTIVERETR = cltable(1:7)
    CALL PUTATDB('@UPDATE', jup, info, 4)
  else if (cltable(1:6) == '@ENKF_') then
    read(cltable(9:),*) jup
    !if (.not.LL_loadbalance_outdb) CACTIVERETR = cltable(1:5)
    CALL PUTATDB('@ENKF', jup, info, 4)
  else if (cltable(1:6) == '@ENDA_') then
    read(cltable(9:),*) jup
    !if (.not.LL_loadbalance_outdb) CACTIVERETR = cltable(1:5)
    CALL PUTATDB('@ENDA', jup, info, 4)
  else
    CALL PUTATDB(trim(cltable), -1, info, 4)
  endif


!  write(0,*) ime, ':', jpoolid, NROWS_ROBSU, ':', isum
enddo

if (isum /= NROWS_ROBSU) then
    write(0,*) ime,':',ROBSU(1:NROWS_ROBSU,itgtidx),isum,NROWS_ROBSU
    CALL abortdb('XCHANGEDATADB', 'Not all rows found their destination pool', isum)
endif

LUNMAPDB_DO = LLtmp

deallocate(idx)

if (associated(ROBSU)) then
  deallocate(ROBSU)
  nullify(ROBSU)
endif

!-- Common exit path
99999 continue
!write(0,*)'Leaving XCHANGEDATADB for "'//trim(cdwhat)//'" : iret=',iret
IF (LHOOK) CALL DR_HOOK('XCHANGEDATADB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE fillin(array)
implicit none
REAL(KIND=JPRD), intent(out) :: array(:,0:)
INTEGER(KIND=JPIM) :: idx_jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FILLIN',0,ZHOOK_HANDLE)

do jcol=1,ncols
  idx_jcol = idx(jcol)
  jrow = 0
  if (idx_jcol > 0) then
!OCL NOVREC
    do j=1,NROWS_ROBSU
      if (ROBSU(j,MDB_TARGET_AT_INDEX) == jpoolid) then
        jrow = jrow + 1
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

END SUBROUTINE xchangedatadb
