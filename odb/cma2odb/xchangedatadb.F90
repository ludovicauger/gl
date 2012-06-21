SUBROUTINE xchangedatadb(cdwhat, cdtable, cdview, &
 & cdname_in, cdname_out, &
 & khandle_in, khandle_out, &
 & kall, ktype, kpools, kpoolids) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE str, only : toupper, tolower
USE odbutil, only : ODB_getnames
USE yomdb
USE odbmp, only : ODBMP_myproc
USE odbshared, only : ODB_lda, UNDEFDB_actual

implicit none
INTERFACE
#include "getactivedb.h"
#include "setactivedb.h"
#include "getdb.h"
#include "abortdb.h"
#include "putatdb.h"
#include "mapdb.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: khandle_in, khandle_out, kall, ktype, kpools
INTEGER(KIND=JPIM), intent(in) :: kpoolids(kpools)
character(len=*), intent(in) :: cdwhat, cdtable, cdview, cdname_in, cdname_out
character(len=64) ::  clwhat, cltable, clview
character(len=128) ::  clACTIVERETR
character(len=64), allocatable :: cnames_in(:), cnames_out(:)
INTEGER(KIND=JPIM) :: info(6), nidxin, nidxout
logical :: LLrobhdr, LLrobody, LLsathdr, LLsatbody, &
 & LLsatpred, &
 & LLtmp, LLmobhdr 
INTEGER(KIND=JPIM), allocatable :: idx(:)
INTEGER(KIND=JPIM) :: jpool, j, jcol, jrow, jpoolid, iret, jup
INTEGER(KIND=JPIM) :: nrows, nra, ncols, icount, ime, itgtidx, isum
REAL(KIND=JPRB) :: ZINFO(0)
character(len=9) ::  obsort_
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('XCHANGEDATADB',0,ZHOOK_HANDLE)
clwhat = cdwhat
CALL toupper(clwhat)

ime = ODBMP_myproc

LLtmp = LUNMAPDB_DO

LLrobhdr  = (clwhat == 'HDR')
LLmobhdr  = (clwhat == 'INDEX' .or. clwhat == 'TIMESLOT_INDEX')
LLrobody  = (clwhat == 'BODY' .or. clwhat == 'ERRSTAT' .or. clwhat(1:7) == 'UPDATE_')
LLsathdr  = (clwhat == 'SATHDR' .or. clwhat == 'SAT')
LLsatbody = (clwhat == 'SATBODY')
LLsatpred = (clwhat == 'SATPRED')

!== Grab my PE's contribution (all pools that belong to me)

CALL setactivedb(cdname_in)

info(:) =  0
info(1) =  0
info(2) = -1
info(3) = ktype
info(6) = kall

obsort_='OBSORT_'
if (L_canari) obsort_='OBSORTCA_'
clview = trim(obsort_)//clwhat  ! Always shorter than (or equal) the length of cdview
CALL toupper(clview)
iret = 0
CALL GETDB(clview, ktype, iret, info(4), 3, ZINFO, 0, &
 & MDIDB, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

if (iret == 0 .AND. LHOOK) CALL DR_HOOK('XCHANGEDATADB',1,ZHOOK_HANDLE)
if (iret == 0) return

CALL setactivedb(cdname_out)

LUNMAPDB_DO = .false. ! Disable UNMAPDB() temporarely
itgtidx = MDB_TARGET_AT_INDEX
clACTIVERETR = CACTIVERETR
if (clACTIVERETR(1:8) == '@UPDATE_') clACTIVERETR = '@UPDATE'

!== Prepare for the pool-loop

clview = cdview
CALL tolower(clview)

nidxin = ODB_getnames(khandle_in, clview, 'name')
allocate(cnames_in(nidxin))
nidxin = ODB_getnames(khandle_in, clview, 'name', cnames_in)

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

if (ANY(idx(:) == 0)) then
  write(0,*) '*** Error in XCHANGEDATADB: idx=',idx(:)
  CALL abortdb('XCHANGEDATADB', &
   & 'Source view "'//trim(clview)// &
   & '" does not have all the necessary columns '// &
   & 'present in destination table "'//trim(cltable)//'"', &
   & COUNT(idx(:) == 0)) 
endif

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
    allocate(MOBHDR(nra,0:ncols))
    CALL ifillin(MOBHDR)
    if (clwhat == 'INDEX' .and. MDB_ABNOB_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit ABNOB-values, but reset them as would have been done in tslotindex.F90
      MOBHDR(:,MDB_ABNOB_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
    endif
    if (clwhat == 'INDEX' .and. MDB_KSET_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit KSET-values, but reset them as would have been done in tslotindex.F90
      MOBHDR(:,MDB_KSET_AT_INDEX) = 0
    endif
    if (clwhat == 'INDEX' .and. MDB_MAPOMM_AT_INDEX /= UNDEFDB_actual) then
      !-- Don't inherit MAPOMM-values, but reset them as would have been done in tslotindex.F90
      MOBHDR(:,MDB_MAPOMM_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
    endif
    if ((L_canari).and.(clwhat == 'INDEX')) MOBHDR(:,MDB_TSLOT_AT_INDEX)=1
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
  if (jpool == kpools) LUNMAPDB_DO = LLtmp
  if (cltable(1:8) == '@UPDATE_') then
    read(cltable(9:),*) jup
    CALL PUTATDB('@UPDATE', jup, info, size(info))
  else
    CALL PUTATDB(trim(cltable), -1, info, size(info))
  endif

!  write(0,*) ime, ':', jpoolid, NROWS_ROBSU, ':', isum
enddo

if (isum /= NROWS_ROBSU) then
  write(0,*) ime,':',ROBSU(1:NROWS_ROBSU,itgtidx)
  CALL abortdb('XCHANGEDATADB', 'Not all rows found their destination pool', isum)
endif

LUNMAPDB_DO = LLtmp

deallocate(idx)

if (associated(ROBSU)) then
  deallocate(ROBSU)
  nullify(ROBSU)
endif

IF (LHOOK) CALL DR_HOOK('XCHANGEDATADB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE fillin(array)
implicit none
REAL(KIND=JPRB), intent(out) :: array(:,0:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FILLIN',0,ZHOOK_HANDLE)
do jcol=1,ncols
  jrow = 0
!OCL NOVREC
  do j=1,NROWS_ROBSU
    if (ROBSU(j,MDB_TARGET_AT_INDEX) == jpoolid) then
      jrow = jrow + 1
      array(jrow,jcol) = ROBSU(j,idx(jcol))
    endif
  enddo
enddo
if (jpool == 1) CALL quick_mapvardb(cltable, ncols)

IF (LHOOK) CALL DR_HOOK('FILLIN',1,ZHOOK_HANDLE)
END SUBROUTINE fillin

SUBROUTINE ifillin(array)
implicit none
INTEGER(KIND=JPIM), intent(out) :: array(:,0:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IFILLIN',0,ZHOOK_HANDLE)
do jcol=1,ncols
  jrow = 0
!OCL NOVREC
  do j=1,NROWS_ROBSU
    if (ROBSU(j,MDB_TARGET_AT_INDEX) == jpoolid) then
      jrow = jrow + 1
      array(jrow,jcol) = ROBSU(j,idx(jcol))
    endif
  enddo
enddo
if (jpool == 1) CALL quick_mapvardb(cltable, ncols)
IF (LHOOK) CALL DR_HOOK('IFILLIN',1,ZHOOK_HANDLE)
END SUBROUTINE ifillin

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

END SUBROUTINE xchangedatadb
