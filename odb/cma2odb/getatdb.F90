SUBROUTINE getatdb(cdretr, kset, kinfo, kinfolen)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odb, only : ODB_getsize, ODB_get
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NGTHR1, NGTHR2, NSTRO3
USE YOMCOCTP, only : NSATEM, NSCATT, NSATOB
USE YOMCOCTP, only : NSTOVS, NSTMCD
USE odbmp, only : ODBMP_myproc
USE odbshared, only : ODB_lda
USE context, only : mctx_debug_proc

implicit none
INTERFACE
#include "getactivedb.h"
#include "abortdb.h"
#include "append_num.h"
#include "mapvardb.h"
END INTERFACE

character(len=*), intent(in) :: cdretr
INTEGER(KIND=JPIM)         , intent(in) :: kset, kinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
INTEGER(KIND=JPIM) :: ipool, iret, inrow, incol, INCOLV(1),ildrow, itype, inra, inrow_dummy
INTEGER(KIND=JPIM), parameter :: imult = 100
INTEGER(KIND=JPIM) :: iobt, icdt, ihandle
INTEGER(KIND=JPIM) :: iset
logical :: llget
character(len=80) ::  cltable
character(len=80) ::  cltablev(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!$OMP CRITICAL

IF (LHOOK) CALL DR_HOOK('GETATDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()

inrow = 0
if (kinfolen >= 1) inrow = kinfo(1)
if (inrow >= 0) then
  ildrow = ODB_lda(inrow)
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
      ELSEIF (icdt == NSSMI) then
        cltable = '@ssmi'
      ELSEIF (icdt == NGTHR1 .or. icdt == NGTHR2) then
        cltable = '@rtovs'
      ELSEIF (icdt == NSTRO3) then
        cltable = '@reo3'
      ELSEIF (icdt == NSTOVS .or. icdt == NSTMCD) then
        cltable = '@satem'
      endif
    ELSEIF (iobt == NSATOB) then
      cltable = '@satob'
!    else if (iobt == NSCATT .and. icdt == NSCAT2) then
    ELSEIF (iobt == NSCATT) then
      cltable = '@scatt'
    endif
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,2i8,i4,a,L1,a)') &
   & ODBMP_myproc, &
   & '> GETATDB[it#',it,'](retr='//trim(cdretr)// &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', poolno=',ipool, &
   & ', obstype=',iobt,', codetype=',icdt, &
   & ', sizes=',inrow,ildrow,incol,', llget=',llget, &
   & ', cltable='//trim(cltable)//')' 
endif

if (LACTIVERETR) then
  CALL abortdb('GETATDB', &
   & 'Another retrieval "'//trim(CACTIVERETR)//'" already active for "'//&
   & trim(cdretr)//'"',kset) 
endif

select case (cdretr)
case ('@DESC')
  cltable = '@desc'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBHDR)) then
    deallocate(ROBHDR)
    nullify(ROBHDR)
  endif
  if (llget) ildrow = inra
  allocate(ROBHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBHDR(:,:) = 0
  endif
  NROWS_ROBHDR=inrow
  NCOLS_ROBHDR=incol

case ('@DDRS')
  cltable = '@ddrs'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBDDR)) then
    deallocate(ROBDDR)
    nullify(ROBDDR)
  endif
  if (llget) ildrow = inra
  allocate(ROBDDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBDDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBDDR(:,:) = 0
  endif
  NROWS_ROBDDR=inrow
  NCOLS_ROBDDR=incol

case ('@POOLMASK')
  cltable = '@poolmask'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(MOBSU)) then
    deallocate(MOBSU)
    nullify(MOBSU)
  endif
  if (llget) ildrow = inra
  allocate(MOBSU(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, MOBSU, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    MOBSU(:,:) = 0
  endif
  NROWS_MOBSU=inrow
  NCOLS_MOBSU=incol

case ('@TIMESLOT_INDEX')
  cltable = '@timeslot_index'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(MOBHDR)) then
    deallocate(MOBHDR)
    nullify(MOBHDR)
  endif
  if (llget) ildrow = inra
  allocate(MOBHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    MOBHDR(:,:) = 0
  endif
  NROWS_MOBHDR=inrow
  NCOLS_MOBHDR=incol

case ('@INDEX')
  cltable = '@index'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(MOBHDR)) then
    deallocate(MOBHDR)
    nullify(MOBHDR)
  endif
  if (llget) ildrow = inra
  allocate(MOBHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    MOBHDR(:,:) = 0
  endif
  NROWS_MOBHDR=inrow
  NCOLS_MOBHDR=incol

case ('@HDR')
  cltable = '@hdr'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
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
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBHDR(:,:) = 0
  endif
  NROWS_ROBHDR=inrow
  NCOLS_ROBHDR=incol

case ('@BODY')
  cltable = '@body'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  if (llget) ildrow = inra
  allocate(ROBODY(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBODY(:,:) = 0
  endif
  NROWS_ROBODY=inrow
  NCOLS_ROBODY=incol

case ('@ERRSTAT')
  cltable = '@errstat'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  if (llget) ildrow = inra
  allocate(ROBODY(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBODY(:,:) = 0
  endif
  NROWS_ROBODY=inrow
  NCOLS_ROBODY=incol

case ('@UPDATE')
  CALL append_num(cltable, '@update_', kset)
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBODY)) then
    deallocate(ROBODY)
    nullify(ROBODY)
  endif
  if (llget) ildrow = inra
  allocate(ROBODY(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBODY, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBODY(:,:) = -abs(MDIDB)
  endif
  NROWS_ROBODY=inrow
  NCOLS_ROBODY=incol

case ('@SAT')
  cltable = '@sat'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATHDR)) then
    deallocate(SATHDR)
    nullify(SATHDR)
  endif
  if (llget) ildrow = inra
  allocate(SATHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATHDR(:,:) = 0
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@SATHDR')
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATHDR)) then
    deallocate(SATHDR)
    nullify(SATHDR)
  endif
  if (llget) ildrow = inra
  allocate(SATHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATHDR(:,:) = 0
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@SATBODY')
  cltable = trim(cltable)//'_body'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  if (llget) ildrow = inra
  allocate(SATBODY(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATBODY, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATBODY(:,:) = 0
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@SATSLEV')
  cltable = trim(cltable)//'_slev'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATSLEV)) nullify(SATSLEV)
  if (llget) ildrow = inra
  allocate(SATSLEV(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATSLEV, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATSLEV(:,:) = 0
  endif
  NROWS_SATSLEV=inrow
  NCOLS_SATSLEV=incol

case ('@SATMLEV')
  cltable = trim(cltable)//'_mlev'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATMLEV)) then
    deallocate(SATMLEV)
    nullify(SATMLEV)
  endif
  if (llget) ildrow = inra
  allocate(SATMLEV(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATMLEV, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATMLEV(:,:) = 0
  endif
  NROWS_SATMLEV=inrow
  NCOLS_SATMLEV=incol

case ('@SATPRED')
  cltable = trim(cltable)//'_pred'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATPRED)) nullify(SATPRED)
  if (llget) ildrow = inra
  allocate(SATPRED(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATPRED, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    SATPRED(:,:) = 0
  endif
  NROWS_SATPRED=inrow
  NCOLS_SATPRED=incol

case ('@BUFR')
  cltable = '@bufr'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(MOBHDR)) then
    deallocate(MOBHDR)
    nullify(MOBHDR)
  endif
  if (llget) ildrow = inra
  allocate(MOBHDR(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, MOBHDR, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    MOBHDR(:,:) = 0
  endif
  NROWS_MOBHDR=inrow
  NCOLS_MOBHDR=incol

case default
  CALL abortdb('GETATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)

end select

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,3i8,i4,a,L1,a)') &
   & ODBMP_myproc, &
   & '< GETATDB[it#',it,'](retr='//trim(cdretr)// &
   & ', db='//trim(COPENDB(NACTIVEDB))//', set=',iset, &
   & ', poolno=',ipool, &
   & ', obstype=',iobt,', codetype=',icdt, &
   & ', sizes=',iret,inrow,ildrow,incol,', llget=',llget, &
   & ', cltable='//trim(cltable)//')' 
endif

if (incol <= 0) then
  CALL abortdb('GETATDB',&
   & 'Invalid no. of columns in retrieval "'//&
   & trim(cdretr)//'"', incol) 
endif

if (incol > 0.and. cltable /= ' ') then
  incolv(1)=incol
  cltablev(1)=cltable
  CALL mapvardb(1, cltablev, incolv)
endif

CACTIVERETR = cdretr
LACTIVERETR = .TRUE.

9999 continue

!$OMP END CRITICAL

IF (LHOOK) CALL DR_HOOK('GETATDB',1,ZHOOK_HANDLE)

END SUBROUTINE getatdb
