SUBROUTINE shuffledb(cdname_in, cdname_out, kall, kandat, kantim, knmxupd, kpes, LL_loadbalance_outdb)

USE PARKIND1 ,ONLY : JPIM     ,JPRD
USE YOMHOOK  ,ONLY : LHOOK,   DR_HOOK

USE odbmp, only    : ODBMP_myproc
USE odb, only      : ODB_swapout, ODB_pack
USE odbutil, only  : ODB_getnames, ODB_poolinfo
USE yomdb
USE YOMCOCTP, only : NGTHRB, NSCAT2, NSTRESAT, NRADA1, NSATEM, NALLSKY, NSSMI, &
                   & NSCATT, NSATOB, NRADAR, NLIMB, NGBRAD, NRADRR, NGPSRO, NRAINGG, NSMOS

implicit none
#include "abortdb.h"
#include "xchangedatadb.h"
#include "append_num.h"
#include "copie_radsta.h"

character(len=*), intent(in)    :: cdname_in, cdname_out
INTEGER(KIND=JPIM), intent(in)  :: kall, kandat, kantim, knmxupd, kpes
LOGICAL, intent(in)             :: LL_loadbalance_outdb

INTEGER(KIND=JPIM), parameter   :: imult = 100
INTEGER(KIND=JPIM)              :: n, ntables, ntables_in, j, j2, jloop, j2loop, imyproc
INTEGER(KIND=JPIM)              :: ihandle_in, ihandle_out, itype, iobt, icdt, iret
character(len=80)               ::  target, body(3 + knmxupd)
INTEGER(KIND=JPIM)              :: nsatparent, nsatchild
character(len=80)               :: satparent(8), satchild(2)
INTEGER(KIND=JPIM)              :: nsatobt(size(satparent)), nsatcdt(size(satparent))

INTEGER(KIND=JPIM)              :: nradparent, nradchild
character(len=80)               :: radparent(3), radchild(1)
INTEGER(KIND=JPIM)              :: nradobt(size(radparent)), nradcdt(size(radparent))

character(len=80), allocatable  :: ctables(:), ctables_in(:)
INTEGER(KIND=JPIM), allocatable :: mypoolids(:)
INTEGER(KIND=JPIM)              :: nidxin, nidxout, nmypools
logical                         :: LLRET, LLeCMA, LLCCMA, LLfound
logical, allocatable            :: LLdone(:)
INTEGER(KIND=JPIM), external    :: isopendb
CHARACTER (LEN = 12)            :: obsort_
REAL(KIND=JPRD)                 :: ZHOOK_HANDLE

!== Initialize

IF (LHOOK) CALL DR_HOOK('SHUFFLEDB',0,ZHOOK_HANDLE)

nsatparent = size(satparent)
satparent(1) = 'ssmi'  ; nsatobt(1) = NALLSKY ; nsatcdt(1) = NSSMI
satparent(2) = 'resat' ; nsatobt(2) = NSATEM ; nsatcdt(2) = NSTRESAT
satparent(3) = 'scatt' ; nsatobt(3) = NSCATT ; nsatcdt(3) = -1 ! i.e. any
satparent(4) = 'satob' ; nsatobt(4) = NSATOB ; nsatcdt(4) = -1 ! i.e. any
satparent(5) = 'limb'  ; nsatobt(5) = NLIMB  ; nsatcdt(5) = -1 ! i.e. any
satparent(6) = 'radar' ; nsatobt(6) = NRADAR ; nsatcdt(6) = NRADA1
satparent(7) = 'gnssro' ; nsatobt(7) = NLIMB ; nsatcdt(7) = NGPSRO
satparent(8) = 'smos' ; nsatobt(8) = NSATEM ; nsatcdt(8) = NSMOS

nsatchild = size(satchild)
satchild(1) = 'body'
satchild(2) = 'averaging_kernel'

nradparent = size(radparent)
radparent(1) = 'allsky'     ; nradobt(1) = NALLSKY ; nradcdt(1) = NSSMI
radparent(2) = 'cloud_sink' ; nradobt(2) = NSATEM ; nradcdt(2) =  -1  ! i.e. any
radparent(3) = 'collocated_imager_information'  ; nradobt(3) = NSATEM ; nradcdt(3) =  NGTHRB  ! i.e. any

nradchild = size(radchild)
radchild(1) = 'body'

LLeCMA = (cdname_out == 'ECMA')
LLCCMA = (cdname_out == 'CCMA')

obsort_ = 'OBSORT_'
if (.not.LL_loadbalance_outdb) obsort_ = 'GETACTIVE_'
if (L_canari) obsort_ = 'OBSORTCA_'


j = isopendb(cdname_in)
if (j > 0) then
  ihandle_in = NHANDLEDB(j)
else
  CALL abortdb('SHUFFLEDB','Incoming database "'//&
   & trim(cdname_in)//'" is not opened',1)
endif

j = isopendb(cdname_out)
if (j > 0) then
  ihandle_out = NHANDLEDB(j)
else
  CALL abortdb('SHUFFLEDB','Outgoing database "'//&
   & trim(cdname_out)//'" is not opened',2)
endif

!== How many and which are my pools ?

nmypools = ODB_poolinfo(ihandle_out)
allocate(mypoolids(nmypools))
nmypools = ODB_poolinfo(ihandle_out, mypoolids)

!== Find out tables (driven by outgoing database)

ntables = ODB_getnames(ihandle_out, '*', 'table')
allocate(ctables(ntables))
ntables = ODB_getnames(ihandle_out, '*', 'table', ctables)
allocate(LLdone(ntables))
LLdone(:) = .FALSE.

!== Find also out info about incoming tables
!   For older input databases it is possible that table is *ONLY* in output database ;-(
!   If that is the case, we do not process such (output) table at all

ntables_in = ODB_getnames(ihandle_in, '*', 'table')
allocate(ctables_in(ntables_in))
ntables_in = ODB_getnames(ihandle_in, '*', 'table', ctables_in)

do j=1,ntables
  LLfound = .FALSE.
  do j2=1,ntables_in
    if (ctables_in(j2) == ctables(j)) then
      LLfound = .TRUE.
      exit
    endif
  enddo
  if (.not.LLfound) then
    LLdone(j) = .TRUE. ! pretend that this output table has already been processed
!   write(0,*) '***Warning: Table "'//trim(ctables(j))//&
!     &        '" not in input database "'//trim(cdname_in)//&
!     &        '" --> skipped'
  endif
enddo

deallocate(ctables_in)

!== Do not accidentally update these tables here at all

target = 'desc'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

target = 'poolmask'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

target = 'timeslot_index'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

!== HDR-table

target = 'hdr'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

!== INDEX-table (must come after the HDR-table)

target = 'index'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

!== BODY, ERRSTAT & UPDATE -tables

n = size(body)
body(1) = 'body'
body(2) = 'errstat'
body(3) = 'auxiliary'
do j=1,knmxupd
  jloop = 3 + j
  CALL append_num(body(jloop), 'update_', j)
enddo

do jloop=1,n
  target = body(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    itype = 0
    CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
     & cdname_in, cdname_out, &
     & ihandle_in, ihandle_out, &
     & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
    LLdone(j) = .true.
    if (L_swapout) iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
enddo

if (L_canari) goto 100


!== MODSURF-table

target = 'modsurf'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

!== SAT-table

target = 'sat'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

!== RADIANCE-table
target = 'radiance'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

target = 'radiance_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif

!== AEOLUS-table
target = 'aeolus_hdr'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

target = 'aeolus_auxmet'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif

target = 'aeolus_l2c'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif


!== The rest of the satellites

do jloop=1,nsatparent
  target = satparent(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    iobt = nsatobt(jloop)
    icdt = nsatcdt(jloop)
    itype = max(0,icdt) * imult + iobt

    CALL xchangedatadb('sathdr',              &! cdwhat
     & '@'//target,          &! cdtable
     & trim(obsort_)//target,    &! cdview
     & cdname_in, cdname_out, &
     & ihandle_in, ihandle_out, &
     & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
    LLdone(j) = .true.

    do j2loop=1,nsatchild
      target = trim(satparent(jloop))//'_'//satchild(j2loop)
      j2 = table_lookup(target, LLdone)
      if (j2 > 0) then
        if (trim(satchild(j2loop)) == 'averaging_kernel') then
          CALL xchangedatadb(target,     &! cdwhat
           & '@'//target,                &! cdtable
           & trim(obsort_)//target,          &! cdview
           & cdname_in, cdname_out, &
           & ihandle_in, ihandle_out, &
           & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
        else
          CALL xchangedatadb('sat'//satchild(j2loop),    &! cdwhat
           & '@'//target,                &! cdtable
           & trim(obsort_)//target,          &! cdview
           & cdname_in, cdname_out, &
           & ihandle_in, ihandle_out, &
           & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
        endif
        LLdone(j2) = .true.
        if (L_swapout) then
          iret = ODB_swapout(ihandle_in, ctables(j2), poolno=-1)
        endif
      endif
    enddo

    if (iobt == NRADAR) then
      target = 'radar_station'
      j2 = table_lookup(target, LLdone)
      if (j2 > 0) then
        call copie_radsta(cdname_in, cdname_out,nmypools, mypoolids)
        LLdone(j2) = .true.
        if (L_swapout) then
          iret = ODB_swapout(ihandle_in,'@radar_station', poolno=-1)
        endif
      endif
    endif

    if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
    endif
  endif
enddo

!== conv tables
target='conv'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

target = 'conv_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif

!== gbrad tables
target='gbrad'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NGBRAD
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

target = 'gbrad_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif

!== raingg tables
target='raingg'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NRAINGG
  CALL xchangedatadb(target, '@'//target, trim(obsort_)//target, &
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
endif

target = 'raingg_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  CALL xchangedatadb(target,    &! cdwhat
   & '@'//target,                &! cdtable
   & trim(obsort_)//target,          &! cdview
   & cdname_in, cdname_out, &
   & ihandle_in, ihandle_out, &
   & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
  LLdone(j) = .true.
  if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
endif

!== radiance children
do jloop=1,nradparent
  target = radparent(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    iobt = nradobt(jloop)
    icdt = nradcdt(jloop)
    if (target /= 'allsky' .and. target /= 'collocated_imager_information' ) then
      itype=0
    else
      itype = max(0,icdt) * imult + iobt
    endif

    CALL xchangedatadb(target,              &! cdwhat
     & '@'//target,          &! cdtable
     & trim(obsort_)//target,    &! cdview
     & cdname_in, cdname_out, &
     & ihandle_in, ihandle_out, &
     & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
    LLdone(j) = .true.

    do j2loop=1,nradchild
      target = trim(radparent(jloop))//'_'//radchild(j2loop)
      j2 = table_lookup(target, LLdone)
      if (j2 > 0) then
        CALL xchangedatadb(target,    &! cdwhat
         & '@'//target,                &! cdtable
         & trim(obsort_)//target,          &! cdview
         & cdname_in, cdname_out, &
         & ihandle_in, ihandle_out, &
         & kall, itype, nmypools, mypoolids, kpes, LL_loadbalance_outdb)
        LLdone(j2) = .true.
        if (L_swapout) then
          iret = ODB_swapout(ihandle_in, ctables(j2), poolno=-1)
        endif
      endif
    enddo

    if (L_swapout) then
      iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
    endif
  endif
enddo

100 continue

!== Still some tables not done ?

!if (ODBMP_myproc == 1) then
!  do j=1,ntables
!    if (.not.LLdone(j)) then
!      write(0,*) '***Warning: Table#',j,' "'//trim(ctables(j))//'" not done. Please check!'
!    endif
!  enddo
!endif

deallocate(ctables)
deallocate(LLdone)
deallocate(mypoolids)

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,': SHUFFLEDB from '//trim(cdname_in)// &
   & ' to '//trim(cdname_out)//' completed.'
endif
IF (LHOOK) CALL DR_HOOK('SHUFFLEDB',1,ZHOOK_HANDLE)

CONTAINS

FUNCTION table_lookup(cdtable, LDdone) RESULT(rc)
implicit none
character(len=*), intent(in) :: cdtable
logical, intent(in) :: LDdone(:)
INTEGER(KIND=JPIM) :: rc, jj
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TABLE_LOOKUP',0,ZHOOK_HANDLE)
rc = 0
LYP: do jj=1,ntables
  if (cdtable == ctables(jj)(2:)) then
    if (.not.LLdone(jj)) rc = jj
    exit LYP
  endif
enddo LYP
!write(0,*) '>>table_lookup=',rc,' for '//trim(cdtable)
IF (LHOOK) CALL DR_HOOK('TABLE_LOOKUP',1,ZHOOK_HANDLE)
END FUNCTION table_lookup

END SUBROUTINE shuffledb
