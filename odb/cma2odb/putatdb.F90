SUBROUTINE putatdb(cdretr, kset, kinfo, kinfolen)
#include "tsmbkind.h"

USE odb
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSCATT, NSATOB
USE odbsort, only : keysort
implicit none

character(len=*), intent(in) :: cdretr
INTEGER_M         , intent(in) :: kset, kinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
INTEGER_M :: ipool, iret, inrow, itype, icdt, iobt, ikey(2), ihandle
INTEGER_M, parameter :: imult = 100
character(len=80) clrptfile, cltable
logical LLeCMA, LLCCMA, LLPREODB, LLPRESCREEN
logical llput, llzerolinkptr
INTEGER_M,external :: getactivedb 
ihandle = getactivedb()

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

if (CACTIVERETR /= cdretr) then
  if (CACTIVERETR == ' ') then
    CALL abortdb('PUTATDB', &
        'No retrieval active for "'//trim(cdretr)//'"',kset)
  else
    CALL abortdb('PUTATDB', &
         'Wrong retrieval "'//trim(cdretr)//'". Active one is "'//&
         trim(CACTIVERETR)//'"',kset)
  endif
endif

clrptfile = '/dev/null'

cltable = ' '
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
      endif
    else if (iobt == NSATOB) then
      cltable = '@satob'
!    else if (iobt == NSCATT .and. icdt == NSCAT2) then
    else if (iobt == NSCATT) then
      cltable = '@scatt'
    endif
  endif
endif

select case (cdretr)
case ('@DESC')
cltable = '@desc'
if (llput) then
  if (LLPREODB) then
    CALL rlinks('hdr'  , MLNK_desc2hdr , ROBHDR)
  else if (LLeCMA .or. LLCCMA) then
    CALL rlinks('ddrs'  , MLNK_desc2ddrs , ROBHDR, .TRUE.)
    CALL rlinks('index' , MLNK_desc2index, ROBHDR, .TRUE.)
  endif
  iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
endif
if (allocated(ROBHDR)) deallocate(ROBHDR)

case ('@DDRS')
cltable = '@ddrs'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBDDR, inrow, poolno=ipool)
endif
if (allocated(ROBDDR)) deallocate(ROBDDR)

case ('@INDEX')
cltable = '@index'
if (llput) then
  CALL ilinks('hdr' , MLNK_index2hdr , MOBHDR, .TRUE.)
  ikey(1) =  MDB_tslot_AT_index
  ikey(2) =  MLNK_index2hdr(1)
  CALL keysort(iret,MOBHDR(:,1:),inrow,multikey=ikey(1:2))
  iret = ODB_put(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
endif
if (allocated(MOBHDR)) deallocate(MOBHDR)

case ('@HDR')
cltable = '@hdr'
if (llput) then
  if (LLPREODB .or. LLPRESCREEN) then
    CALL rlinks('body'   , MLNK_hdr2body   , ROBHDR)
    CALL rlinks('bufr'   , MLNK_hdr2bufr   , ROBHDR)
  else if (LLeCMA .or. LLCCMA) then
    CALL rlinks('body'   , MLNK_hdr2body   , ROBHDR)
    CALL rlinks('update' , MLNK_hdr2update, ROBHDR)
    CALL rlinks('errstat', MLNK_hdr2errstat , ROBHDR)
    CALL rlinks('sat'    , MLNK_hdr2sat    , ROBHDR)
  endif
  iret = ODB_put(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
endif
if (allocated(ROBHDR)) deallocate(ROBHDR)

case ('@BODY')
cltable = '@body'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (allocated(ROBODY)) deallocate(ROBODY)

case ('@ERRSTAT')
cltable = '@errstat'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (allocated(ROBODY)) deallocate(ROBODY)

case ('@UPDATE')
cltable = '@update'
if (llput) then
  iret = ODB_put(ihandle, cltable, ROBODY, inrow, poolno=ipool)
endif
if (allocated(ROBODY)) deallocate(ROBODY)

case ('@SAT')
cltable = '@sat'
if (llput) then
  CALL rlinks('atovs'  , MLNK_sat2atovs  , SATHDR)
  CALL rlinks('rtovs'  , MLNK_sat2rtovs  , SATHDR)
  CALL rlinks('reo3'   , MLNK_sat2reo3   , SATHDR)
  CALL rlinks('satob'  , MLNK_sat2satob  , SATHDR)
  if (LLeCMA) then
    CALL rlinks('scatt'  , MLNK_sat2scatt  , SATHDR)
    CALL rlinks('ssmi'   , MLNK_sat2ssmi   , SATHDR)
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (allocated(SATHDR)) deallocate(SATHDR)

case ('@SATHDR')
if (llput) then
  if (LLECMA .or. LLCCMA) then
    if (cltable == '@atovs') then
      !CALL rlinks('atovs_body', MLNK_atovs2atovs_body, SATHDR)
      CALL rlinks('atovs_pred', MLNK_atovs2atovs_pred, SATHDR)
    else if (cltable == '@satob') then
      continue
    else if (cltable == '@scatt') then
      if (LLECMA) CALL rlinks('scatt_body', MLNK_scatt2scatt_body, SATHDR)
    else if (cltable == '@ssmi') then
      if (LLECMA) CALL rlinks('ssmi_body', MLNK_ssmi2ssmi_body, SATHDR)
      if (LLECMA) CALL rlinks('ssmi_slev', MLNK_ssmi2ssmi_slev, SATHDR)
      if (LLECMA) CALL rlinks('ssmi_mlev', MLNK_ssmi2ssmi_mlev, SATHDR)
    else if (cltable == '@rtovs') then
      if (LLECMA) CALL rlinks('rtovs_body', MLNK_rtovs2rtovs_body, SATHDR)
      CALL rlinks('rtovs_slev', MLNK_rtovs2rtovs_slev, SATHDR)
      CALL rlinks('rtovs_mlev', MLNK_rtovs2rtovs_mlev, SATHDR)
      CALL rlinks('rtovs_pred', MLNK_rtovs2rtovs_pred, SATHDR)
    endif
  endif
  iret = ODB_put(ihandle, cltable, SATHDR, inrow, poolno=ipool)
endif
if (allocated(SATHDR)) deallocate(SATHDR)

case ('@SATBODY')
cltable = trim(cltable)//'_body'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATBODY, inrow, poolno=ipool)
endif
if (allocated(SATBODY)) deallocate(SATBODY)

case ('@SATSLEV')
cltable = trim(cltable)//'_slev'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATSLEV, inrow, poolno=ipool)
endif
if (associated(SATSLEV)) then
  deallocate(SATSLEV)
  nullify(SATSLEV)
endif

case ('@SATMLEV')
cltable = trim(cltable)//'_mlev'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATMLEV, inrow, poolno=ipool)
endif
if (allocated(SATMLEV)) deallocate(SATMLEV)

case ('@SATPRED')
cltable = trim(cltable)//'_pred'
if (llput) then
  iret = ODB_put(ihandle, cltable, SATPRED, inrow, poolno=ipool)
endif
if (associated(SATPRED)) then
  deallocate(SATPRED)
  nullify(SATPRED)
endif

case ('@BUFR')
cltable = '@bufr'
if (llput) then
  iret = ODB_put(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
endif
if (allocated(MOBHDR)) deallocate(MOBHDR)

case default
CALL abortdb('PUTATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)
end select

if (cltable /= ' ') then
  CALL unmapdb()
  if (L_swapout) then
    iret = ODB_swapout(ihandle, cltable, poolno=ipool, save=llput)
  endif
endif

CACTIVERETR = ' '

9999 continue
return

CONTAINS

subroutine rlinks(clinktable, klink, parray, ldskip)
implicit none
character(len=*), intent(in) :: clinktable
INTEGER_M,          intent(in) :: klink(2)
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
INTEGER_M,          intent(in) :: klink(2)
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


