SUBROUTINE getatdb(cdretr, kset, kinfo, kinfolen)
#include "tsmbkind.h"

USE odb, only : ODB_getsize, ODB_get
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSCATT, NSATOB
implicit none

character(len=*), intent(in) :: cdretr
INTEGER_M         , intent(in) :: kset, kinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
INTEGER_M :: ipool, iret, inrow, incol, ildrow, itype, inra
INTEGER_M, parameter :: imult = 100
INTEGER_M :: iobt, icdt, ihandle
logical llget
character(len=80) cltable
INTEGER_M,external :: getactivedb

#include "openmp_obs.h"

!$ CALL OML_SET_LOCK()
ihandle = getactivedb()

inrow = 0
if (kinfolen >= 1) inrow = kinfo(1)
if (inrow >= 0) then
  ildrow = inrow + mod(inrow+1,2)
  llget = .FALSE.
else
  ildrow = 0
  llget = .TRUE.
endif
incol = 0

ipool = -1
if (kinfolen >= 2) ipool = kinfo(2)

itype = 0
if (kinfolen >= 3) itype = kinfo(3)

if (CACTIVERETR /= ' ') then
  CALL abortdb('GETATDB', &
        'Another retrieval "'//trim(CACTIVERETR)//'" already active for "'//&
        trim(cdretr)//'"',kset)
endif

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
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(ROBHDR)) then
  deallocate(ROBHDR)
  nullify(ROBHDR)
endif
if (llget) ildrow = inra
allocate(ROBHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBHDR(:,:) = 0
endif

case ('@DDRS')
cltable = '@ddrs'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(ROBDDR)) then
  deallocate(ROBDDR)
  nullify(ROBDDR)
endif
if (llget) ildrow = inra
allocate(ROBDDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBDDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBDDR(:,:) = 0
endif

case ('@INDEX')
cltable = '@index'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(MOBHDR)) then
  deallocate(MOBHDR)
  nullify(MOBHDR)
endif
if (llget) ildrow = inra
allocate(MOBHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  MOBHDR(:,:) = 0
endif

case ('@HDR')
cltable = '@hdr'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (kinfolen >= 1 .and. CACTIVEDB == 'PREODB') then
  kinfo(1) = inrow ! Previous length
endif
if (associated(ROBHDR)) then
  deallocate(ROBHDR)
  nullify(ROBHDR)
endif
if (llget) ildrow = inra
allocate(ROBHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBHDR(:,:) = 0
endif

case ('@BODY')
cltable = '@body'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
if (llget) ildrow = inra
allocate(ROBODY(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBODY(:,:) = 0
endif

case ('@ERRSTAT')
cltable = '@errstat'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
if (llget) ildrow = inra
allocate(ROBODY(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBODY(:,:) = 0
endif

case ('@UPDATE')
cltable = '@update'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(ROBODY)) then
  deallocate(ROBODY)
  nullify(ROBODY)
endif
if (llget) ildrow = inra
allocate(ROBODY(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  ROBODY(:,:) = -abs(MDIDB)
endif

case ('@SAT')
cltable = '@sat'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
if (llget) ildrow = inra
allocate(SATHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATHDR(:,:) = 0
endif

case ('@SATHDR')
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATHDR)) then
  deallocate(SATHDR)
  nullify(SATHDR)
endif
if (llget) ildrow = inra
allocate(SATHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATHDR(:,:) = 0
endif

case ('@SATBODY')
cltable = trim(cltable)//'_body'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATBODY)) then
  deallocate(SATBODY)
  nullify(SATBODY)
endif
if (llget) ildrow = inra
allocate(SATBODY(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATBODY, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATBODY(:,:) = 0
endif

case ('@SATSLEV')
cltable = trim(cltable)//'_slev'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATSLEV)) nullify(SATSLEV)
if (llget) ildrow = inra
allocate(SATSLEV(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATSLEV, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATSLEV(:,:) = 0
endif

case ('@SATMLEV')
cltable = trim(cltable)//'_mlev'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATMLEV)) then
  deallocate(SATMLEV)
  nullify(SATMLEV)
endif
if (llget) ildrow = inra
allocate(SATMLEV(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATMLEV, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATMLEV(:,:) = 0
endif

case ('@SATPRED')
cltable = trim(cltable)//'_pred'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(SATPRED)) nullify(SATPRED)
if (llget) ildrow = inra
allocate(SATPRED(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, SATPRED, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  SATPRED(:,:) = 0
endif

case ('@BUFR')
cltable = '@bufr'
iret = ODB_getsize(ihandle, cltable, inrow, incol, nra=inra, poolno=ipool)
if (associated(MOBHDR)) then
  deallocate(MOBHDR)
  nullify(MOBHDR)
endif
if (llget) ildrow = inra
allocate(MOBHDR(ildrow, 0:incol))
if (llget) then
  iret = ODB_get(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
  if (kinfolen >= 1) kinfo(1) = inrow
else
  MOBHDR(:,:) = 0
endif

case default
CALL abortdb('GETATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)

end select

if (incol <= 0) then
  CALL abortdb('GETATDB',&
   &'Invalid no. of columns in retrieval "'//&
   &trim(cdretr)//'"', incol)
endif

if (incol > 0.and. cltable /= ' ') then
  CALL mapvardb(1, cltable, incol)
endif

CACTIVERETR = cdretr

9999 continue
!$ CALL OML_UNSET_LOCK()

return

END SUBROUTINE getatdb
