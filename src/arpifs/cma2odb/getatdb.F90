SUBROUTINE getatdb(cdretr, kset, kinfo, kinfolen)
<<<<<<< HEAD:src/odb/cma2odb/getatdb.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/getatdb.F90
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE odb_module
USE odbgetput, only : ODB_get
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSSMI, NSTRESAT, NSATEM,&
  & NSCATT, NSATOB, NRADAR, NLIMB, NSMOS, NGPSRO, NDWLPCD
USE YOMCOCTP, only : NSTOVS, NSTMCD
USE odbmp, only : ODBMP_myproc
USE odbshared, only : ODB_lda
USE context, only : mctx_debug_proc

implicit none

#include "getactivedb.func.h"

#include "abortdb.intfb.h"
#include "append_num.h"
#include "mapdb.intfb.h"

character(len=*), intent(in) :: cdretr
INTEGER(KIND=JPIM)         , intent(in) :: kset, kinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
INTEGER(KIND=JPIM) :: ipool, iret, inrow, incol, ildrow, itype, inra, inrow_dummy
INTEGER(KIND=JPIM), parameter :: imult = 100
INTEGER(KIND=JPIM) :: iobt, icdt, ihandle, iretdummy
INTEGER(KIND=JPIM) :: iset, j
logical :: llget
character(len=80) ::  cltable
character(len=128), allocatable :: clvar(:)
character(len=len(cdretr)+20) clhook
INTEGER(KIND=JPIM) :: ilen_clhook
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"

ilen_clhook = len(clhook)
IF (LHOOK) CALL APPEND_NUM(CLHOOK, 'GETATDB:'//trim(cdretr), kset, &
                          &cdelim=',', kdoutlen=ilen_clhook)
IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),0,ZHOOK_HANDLE)

!$ CALL OML_SET_LOCK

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
      IF (icdt == NSMOS) then
        cltable = '@smos'
      else if (icdt == NSTRESAT) then
        cltable = '@resat'
      endif
    else if (iobt == NSATOB) then
      cltable = '@satob'
    else if (iobt == NLIMB .and. icdt == NGPSRO) then
      cltable = '@gnssro'
    else if (iobt == NSCATT) then
      cltable = '@scatt'
    else if (iobt == NRADAR) then
      if (icdt == 0) then
        cltable = '@radar_station'
      else
        cltable = '@radar'
      endif
    else if (iobt == NLIMB) then
      cltable = '@limb'
    else if (icdt == NDWLPCD) then
      cltable = '@aeolus_hdr'
    endif
  endif
endif

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
! on NEC platforms the length on stderr cannot exceed 132 characters
! therefore stdout is used (after all this is just for debugging)
! if this is not convenient to any other platforms a cpp macro could be used.
! write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,2i8,i4,a,L1,a)') &
  write(0,'(i4,a,i2,a)') &
      ODBMP_myproc, '> GETATDB[it#',it,'](retr='//trim(cdretr)// &
      ', db='//trim(COPENDB(NACTIVEDB))
  write(0,'(a,i4,a,i3,a,i2,a,i3,a,2i8,i4,a,L1,a)') &
      '       set=',iset, ', poolno=',ipool, &
      ', obstype=',iobt,', codetype=',icdt, &
      ', sizes=',inrow,ildrow,incol,', llget=',llget, &
      ', cltable='//trim(cltable)//')'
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

case ('@POOLMASK')
  cltable = '@poolmask'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  if (llget) ildrow = inra
  allocate(ROBSU(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, ROBSU, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
    ROBSU(:,:) = 0
  endif
  NROWS_ROBSU=inrow
  NCOLS_ROBSU=incol

case ('@TIMESLOT_INDEX')
  cltable = '@timeslot_index'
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

case ('@INDEX')
  cltable = '@index'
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

case ('@RADIANCE')
  cltable = '@radiance'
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

case ('@AUXILIARY')
  cltable = '@auxiliary'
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

case ('@AUXILIARY_BODY')
  cltable = '@auxiliary_body'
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

case ('@RESAT_AVERAGING_KERNEL')
  cltable = '@resat_averaging_kernel'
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

case ('@FCDIAGNOSTIC_BODY')
  CALL append_num(cltable, '@fcdiagnostic_body_', kset)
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
    SATBODY(:,:) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@ENKF')
  CALL append_num(cltable, '@enkf_', kset)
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

case ('@ENDA')
  CALL append_num(cltable, '@enda_', kset)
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

case ('@ENSEMBLE')
  cltable = '@ensemble'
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

case ('@AEOLUS_AUXMET')
  cltable = '@aeolus_auxmet'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@AEOLUS_L2C')
  cltable = '@aeolus_l2c'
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
    SATHDR(:,:) = -abs(MDIDB)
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

case ('@MODSURF')
  cltable='@modsurf'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@SURFBODY_FEEDBACK')
  cltable='@surfbody_feedback'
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
    SATBODY(:,:) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@GBRAD')
  cltable='@gbrad'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@RAINGG')
  cltable='@raingg'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@FCDIAGNOSTIC')
  cltable='@fcdiagnostic'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol


case ('@CONV')
  cltable='@conv'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@CLOUD_SINK')
  cltable='@cloud_sink'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@ALLSKY')
  cltable='@allsky'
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
    SATHDR(:,:) = -abs(MDIDB)
  endif
  NROWS_SATHDR=inrow
  NCOLS_SATHDR=incol

case ('@COLLOCATED_IMAGER_INFORMATION')
  cltable='@collocated_imager_information'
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
    SATHDR(:,:) = -abs(MDIDB)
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

case ('@GBRAD_BODY')
  cltable = '@gbrad_body'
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
    SATBODY(:,1:incol) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@RAINGG_BODY')
  cltable = '@raingg_body'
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
    SATBODY(:,1:incol) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@CONV_BODY')
  cltable = '@conv_body'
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
    SATBODY(:,1:incol) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@ALLSKY_BODY')
  cltable = '@allsky_body'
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
    SATBODY(:,1:incol) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol

case ('@RADIANCE_BODY')
  cltable = '@radiance_body'
  iret = ODB_getsize(ihandle, cltable, inrow_dummy, incol, nra=inra, poolno=ipool)
  if (associated(SATBODY)) then
    deallocate(SATBODY)
    nullify(SATBODY)
  endif
  if (llget) ildrow = inra
! write(0,*) 'getatdb @radiance_body nrows =' , ildrow, incol
  allocate(SATBODY(ildrow, 0:incol))
  if (llget) then
    inrow = inrow_dummy
    iret = ODB_get(ihandle, cltable, SATBODY, inrow, poolno=ipool)
    if (kinfolen >= 1) kinfo(1) = iret
  else
!write(0,*) 'Initialisation of RADIANCE_BODY to NULL'
    SATBODY(:,1:incol) = -abs(MDIDB)
  endif
  NROWS_SATBODY=inrow
  NCOLS_SATBODY=incol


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

case default
  CALL abortdb('GETATDB','Unsupported retrieval ="'//trim(cdretr)//'"',kset)

end select

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
! on NEC platforms the length on stderr cannot exceed 132 characters
! therefore stdout is used (after all this is just for debugging)
! if this is not convenient to any other platforms a cpp macro could be used.
! write(0,'(i4,a,i2,a,i4,a,i3,a,i2,a,i3,a,3i8,i4,a,L1,a)') &
  write(0,'(i4,a,i2,a)') &
      ODBMP_myproc, '> GETATDB[it#',it,'](retr='//trim(cdretr)// &
      ', db='//trim(COPENDB(NACTIVEDB))
  write(0,'(a,i4,a,i3,a,i2,a,i3,a,2i8,i4,a,L1,a)') &
      '       set=',iset, ', poolno=',ipool, &
      ', obstype=',iobt,', codetype=',icdt, &
      ', sizes=',inrow,ildrow,incol,', llget=',llget, &
      ', cltable='//trim(cltable)//')'
  call flush(6)
endif

if (incol <= 0) then
  CALL abortdb('GETATDB',&
   & 'Invalid no. of columns in retrieval "'//&
   & trim(cdretr)//'"', incol)
endif

if (incol > 0.and. cltable /= ' ') then
  allocate(clvar(incol))
  iretdummy = ODB_getnames(ihandle, cltable, 'name', clvar)
  do j=1,incol
    CALL mapdb(clvar(j), j)
  enddo
  deallocate(clvar)
endif

CACTIVERETR = cdretr
LACTIVERETR = .TRUE.

9999 continue

!$ CALL OML_UNSET_LOCK

IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE getatdb
