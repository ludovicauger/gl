SUBROUTINE putatdb(cdretr, kset, kinfo, kinfolen)
#include "tsmbkind.h"

USE odb
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSCATT, NSATOB
USE YOMCOCTP, only : NSTOVS, NSTMCD
USE odbsort, only : keysort
USE odbutil, only : ODB_getval
USE odbmp, only : ODBMP_myproc
USE context, only : mctx_debug_proc

implicit none
INTERFACE
#include "getactivedb.h"
#include "abortdb.h"
#include "append_num.h"
END INTERFACE

character(len=*), intent(in) :: cdretr
INTEGER_M         , intent(in) :: kset, kinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
INTEGER_M :: ipool, iret, inrow, itype, icdt, iobt, ikey(2), ihandle, jup, imxupd, j
INTEGER_M :: iset
INTEGER_M, parameter :: imult = 100
character(len=80) cltable, cl_link
logical LLeCMA, LLCCMA, LLPREODB, LLPRESCREEN
logical llput, llzerolinkptr
INTEGER_M,parameter :: timesort_index_default = 1 ! == yes
INTEGER_M,save      :: timesort_index = timesort_index_default
logical, save :: first_time = .TRUE.

#include "openmp_obs.h"

!$OMP CRITICAL

ihandle = getactivedb()

if (first_time) then
  CALL util_igetenv('ODB_TIMESORT_INDEX', timesort_index_default, timesort_index)
  first_time = .FALSE.
endif

LLeCMA = (CACTIVEDB == 'ECMA' .or. CACTIVEDB == 'ECMASCR')
LLCCMA = (CACTIVEDB == 'CCMA')
LLPREODB = (CACTIVEDB == 'PREODB')
LLPRESCREEN = (CACTIVEDB == 'PRESCREEN')

inrow = 0
if (kinfolen >= 1) inrow = kinfo(1)
llput = (inrow >= 0)

ipool = -1
if (kinfolen >= 2) ipool = kinfo(2)

itype = 0
if (kinfolen >= 3) itype = kinfo(3)

llzerolinkptr = .FALSE.
if (kinfolen >= 4) llzerolinkptr = (kinfo(4) /= 0)

iset = kset
if (iset == MDIDB) iset = -1
iobt = -1
icdt = -1
cltable = '<default>'
if (len(cdretr) >= 4) then
  if (cdretr(1:4) == '@SAT') then
    iobt = mod(itype, imult)
    icdt = itype/imult
    if (iobt == NSATEM) then
      if (icdt == NGTHRB) then
        cltable = '@atovs'
      else if (icdt == NSSMI) then
        cltable = '@ssmi'
      else if (icdt == NGTHR1 .or. icdt == NGTHR2) then
        cltable = '@rtovs'
      else if (icdt == NSTRO3) then
        cltable = '@reo3'
      else if (icdt == NSTOVS .or. icdt == NSTMCD) then
        cltable = '@satem'
      endif
    else if (iobt == NSATOB) then
      cltable = '@satob'
!    else if (iobt == NSCATT .and. icdt == NSCAT2) then
    else if (iobt == NSCATT) then
      cltable = '@scatt'
    endif
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,i8,a,L1,a)') &
      ODBMP_myproc, &
      '> PUTATDB[it#',it,'](retr='//trim(cdretr)// &
      ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
      ', poolno=',ipool, &
      ', obstype=',iobt,', codetype=',icdt, &
      ', inrow=',inrow,', llput=',llput, &
      ', cltable='//trim(cltable)//')'
endif

if (CACTIVERETR /= cdretr) then
  if (.not.LACTIVERETR) then
    CALL abortdb('PUTATDB', &
        'No retrieval active for "'//trim(cdretr)//'"',kset)
  else
    CALL abortdb('PUTATDB', &
         'Wrong retrieval "'//trim(cdretr)//'". Active one is "'//&
         trim(CACTIVERETR)//'"',kset)
  endif
endif

select case (cdretr)
case ('@DESC')
cltable = '@desc'
if (llput) then
  if (LLPREODB) then
    CALL rlinks('hdr'  , MLNK_DESC2HDR , ROBHDR)
  else if (LLeCMA .or. LLCCMA) then
    CALL rlinks('ddrs'  , MLNK_DESC2DDRS , ROBHDR, .TRUE.)
    CALL rlinks('index' , MLNK_DESC2INDEX, ROBHDR, .TRUE.)
    CALL rlinks('timeslot_index' , MLNK_DESC2TIMESLOT_INDEX , ROBHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
endif
if (associated(ROBHDR)) then
  deallocate(ROBHDR)
  nullify(ROBHDR)
endif
NROWS_ROBHDR = 0
NCOLS_ROBHDR = 0

case ('@DDRS')
cltable = '@ddrs'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBDDR, inrow, poolno=ipool)
endif
if (associated(ROBDDR)) then
  deallocate(ROBDDR)
  nullify(ROBDDR)
endif
NROWS_ROBDDR = 0
NCOLS_ROBDDR = 0

case ('@POOLMASK')
cltable = '@poolmask'
if (llput) then
  iret = ODB_put(ihandle, cltable, MOBSU, inrow, poolno=ipool)
endif
if (associated(MOBSU)) then
  deallocate(MOBSU)
  nullify(MOBSU)
endif
NROWS_MOBSU = 0
NCOLS_MOBSU = 0

case ('@TIMESLOT_INDEX')
cltable = '@timeslot_index'
if (llput) then
  CALL ilinks('index' , MLNK_TIMESLOT_INDEX2INDEX , MOBHDR, .TRUE.)
  iret = ODB_put(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
endif
if (associated(MOBHDR)) then
  deallocate(MOBHDR)
  nullify(MOBHDR)
endif
NROWS_MOBHDR = 0
NCOLS_MOBHDR = 0

case ('@INDEX')
cltable = '@index'
if (llput) then
  CALL ilinks('hdr' , MLNK_INDEX2HDR , MOBHDR, .TRUE.)
  if (timesort_index /= 0) then
    ikey(1) =  MDB_TSLOT_AT_INDEX
    ikey(2) =  MLNK_INDEX2HDR(1)
    CALL keysort(iret,MOBHDR(:,1:),inrow,multikey=ikey(1:2))
  else
    write(0,*)'***Warning: @INDEX-table for pool=',ipool,' has NOT been time-sorted'
  endif
  iret = ODB_put(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
endif
if (associated(MOBHDR)) then
  deallocate(MOBHDR)
  nullify(MOBHDR)
endif
NROWS_MOBHDR = 0
NCOLS_MOBHDR = 0

case ('@HDR')
cltable = '@hdr'
if (llput) then
  if (LLPREODB .or. LLPRESCREEN) then
    CALL rlinks('body'   , MLNK_HDR2BODY   , ROBHDR)
    CALL rlinks('bufr'   , MLNK_HDR2BUFR   , ROBHDR)
  else if (LLeCMA .or. LLCCMA) then
    CALL rlinks('sat'    , MLNK_HDR2SAT    , ROBHDR)
    CALL rlinks('body'   , MLNK_HDR2BODY   , ROBHDR)
    imxupd = ODB_getval(ihandle, '$nmxupd')
    do j=1,size(MLNK_HDR2BODY)
      ROBHDR(1:inrow,MLNK_HDR2ERRSTAT(j)) = ROBHDR(1:inrow,MLNK_HDR2BODY(j))
      do jup=1,imxupd
        ROBHDR(1:inrow,MLNK_HDR2UPDATE(j,jup)) = ROBHDR(1:inrow,MLNK_HDR2BODY(j))
      enddo ! do jup=1,imxupd
    enddo ! do j=1,size(MLNK_HDR2BODY)
  endif
  iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
endif
if (associated(ROBHDR)) then
  deallocate(ROBHDR)
  nullify(ROBHDR)
endif
NROWS_ROBHDR = 0
NCOLS_ROBHDR = 0

case ('@BODY')
cltable = '@body'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
NROWS_ROBODY = 0
NCOLS_ROBODY = 0

case ('@ERRSTAT')
cltable = '@errstat'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
NROWS_ROBODY = 0
NCOLS_ROBODY = 0

case ('@UPDATE')
if (llput) then
  CALL append_num(cltable, '@update_', kset)
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
NROWS_ROBODY = 0
NCOLS_ROBODY = 0

case ('@SAT')
cltable = '@sat'
if (llput) then
  CALL rlinks('atovs'  , MLNK_SAT2ATOVS  , SATHDR)
  CALL rlinks('rtovs'  , MLNK_SAT2RTOVS  , SATHDR)
  CALL rlinks('reo3'   , MLNK_SAT2REO3   , SATHDR)
  CALL rlinks('satob'  , MLNK_SAT2SATOB  , SATHDR)
  if (LLeCMA) then
    CALL rlinks('scatt'  , MLNK_SAT2SCATT  , SATHDR)
    CALL rlinks('ssmi'   , MLNK_SAT2SSMI   , SATHDR)
    CALL rlinks('satem'  , MLNK_SAT2SATEM  , SATHDR)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@SATHDR')
if (llput) then
  if (LLECMA .or. LLCCMA) then
    if (cltable == '@atovs') then
      CALL rlinks('atovs_pred', MLNK_ATOVS2ATOVS_PRED, SATHDR)
    else if (cltable == '@satob') then
      continue
    else if (cltable == '@satem') then
      continue
    else if (cltable == '@scatt') then
      if (LLECMA) CALL rlinks('scatt_body', MLNK_SCATT2SCATT_BODY, SATHDR)
    else if (cltable == '@ssmi') then
      if (LLECMA) CALL rlinks('ssmi_body', MLNK_SSMI2SSMI_BODY, SATHDR)
      if (LLECMA) CALL rlinks('ssmi_slev', MLNK_SSMI2SSMI_SLEV, SATHDR)
      if (LLECMA) CALL rlinks('ssmi_mlev', MLNK_SSMI2SSMI_MLEV, SATHDR)
    else if (cltable == '@rtovs') then
      if (LLECMA) CALL rlinks('rtovs_body', MLNK_RTOVS2RTOVS_BODY, SATHDR)
      CALL rlinks('rtovs_slev', MLNK_RTOVS2RTOVS_SLEV, SATHDR)
      CALL rlinks('rtovs_mlev', MLNK_RTOVS2RTOVS_MLEV, SATHDR)
      CALL rlinks('rtovs_pred', MLNK_RTOVS2RTOVS_PRED, SATHDR)
    endif
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
NROWS_SATHDR = 0
NCOLS_SATHDR = 0

case ('@SATBODY')
cltable = trim(cltable)//'_body'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
endif
if (associated(SATBODY)) then
  deallocate(SATBODY)
  nullify(SATBODY)
endif
NROWS_SATBODY = 0
NCOLS_SATBODY = 0

case ('@SATSLEV')
cltable = trim(cltable)//'_slev'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATSLEV, inrow, poolno=ipool)
endif
if (associated(SATSLEV)) then
  deallocate(SATSLEV)
  nullify(SATSLEV)
endif
NROWS_SATSLEV = 0
NCOLS_SATSLEV = 0

case ('@SATMLEV')
cltable = trim(cltable)//'_mlev'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATMLEV, inrow, poolno=ipool)
endif
if (associated(SATMLEV)) then
  deallocate(SATMLEV)
  nullify(SATMLEV)
endif
NROWS_SATMLEV = 0
NCOLS_SATMLEV = 0

case ('@SATPRED')
cltable = trim(cltable)//'_pred'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATPRED, inrow, poolno=ipool)
endif
if (associated(SATPRED)) then
  deallocate(SATPRED)
  nullify(SATPRED)
endif
NROWS_SATPRED = 0
NCOLS_SATPRED = 0

case ('@BUFR')
cltable = '@bufr'
if (llput) then
  iret = ODB_put(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
endif
if (associated(MOBHDR)) then
  deallocate(MOBHDR)
  nullify(MOBHDR)
endif
NROWS_MOBHDR = 0
NCOLS_MOBHDR = 0

case default
CALL abortdb('PUTATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)
end select

if (cltable /= ' ') then
  CALL unmapdb(it)
  if (L_swapout) then
    iret = ODB_swapout(ihandle, cltable, poolno=ipool, save=llput)
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,i8,a,L1,a)') &
      ODBMP_myproc, &
      '< PUTATDB[it#',it,'](retr='//trim(cdretr)// &
      ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
      ', poolno=',ipool, &
      ', obstype=',iobt,', codetype=',icdt, &
      ', inrow=',inrow,', llput=',llput, &
      ', cltable='//trim(cltable)//')'
endif

CACTIVERETR = ' '
LACTIVERETR = .FALSE.

9999 continue

!$OMP END CRITICAL

return

CONTAINS

subroutine rlinks(clinktable, klink, parray, ldskip)
implicit none
character(len=*), intent(in) :: clinktable
INTEGER_M,          intent(in) :: klink(:)
REAL_B,          intent(inout) :: parray(:,0:)
logical,intent(in), optional :: ldskip
INTEGER_M :: j, ioffset, idummy, itmp
logical llskip

llskip = .FALSE.
if (present(ldskip)) then
  llskip = ldskip
endif

if (llskip) then
  ioffset = 0
else
  iret = ODB_getsize(ihandle, '@'//clinktable,ioffset, idummy, poolno=ipool)
endif

if (L_debug) then
  write(0,*)ipool,': rlinks='//clinktable//' : ',&
   &ioffset, idummy, klink(:), inrow
endif

do j=1,inrow
  itmp = parray(j,klink(2))
  if (itmp >= 0) then
    if (llzerolinkptr .OR. parray(j,klink(1)) == 0) then
      parray(j,klink(1)) = ioffset
    else
!--- !! Can be potentially hazardous, if klink(1)-column filled with rubbish !!
      ioffset = parray(j,klink(1))
    endif
    ioffset = ioffset + itmp
  endif
enddo
end subroutine rlinks


subroutine ilinks(clinktable, klink, karray, ldskip)
implicit none
character(len=*), intent(in) :: clinktable
INTEGER_M,          intent(in) :: klink(:)
INTEGER_M,       intent(inout) :: karray(:,0:)
logical,intent(in), optional :: ldskip
INTEGER_M :: j, ioffset, idummy, itmp
logical llskip

llskip = .FALSE.
if (present(ldskip)) then
  llskip = ldskip
endif

if (llskip) then
  ioffset = 0
else
  iret = ODB_getsize(ihandle, '@'//clinktable,ioffset, idummy, poolno=ipool)
endif

if (L_debug) then
  write(0,*)ipool,': ilinks='//clinktable//' : ',&
   &ioffset, idummy, klink(:), inrow
endif

do j=1,inrow
  itmp = karray(j,klink(2))
  if (itmp >= 0) then
    if (llzerolinkptr .OR. karray(j,klink(1)) == 0) then
      karray(j,klink(1)) = ioffset
    else
!--- !! Can be potentially hazardous, if klink(1)-column filled with rubbish !!
      ioffset = karray(j,klink(1))
    endif
    ioffset = ioffset + itmp
  endif
enddo
end subroutine ilinks

END SUBROUTINE putatdb


