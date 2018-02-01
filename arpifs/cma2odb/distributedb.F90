SUBROUTINE distributedb(cdname_in, kall, kpes, knmxupd, kidx, kobstype, kcodetype, ksensor, kwindow_offset, lpoolno)

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odbmp     ,only : ODBMP_myproc
USE odb       ,only : ODB_swapout, ODB_pack
USE odbutil   ,only : ODB_getnames, ODB_poolinfo
USE yomvirt  , ONLY : vnproc
USE YOMMP0   , ONLY : NPROC 
USE str, only       : toupper, tolower
USE yomdb
USE YOMCOCTP  ,only : NGTHRB, NSCAT2, NSTRESAT, NRADA1, NSATEM, NSSMI, &
                    & NSCATT, NSATOB, NRADAR, NLIMB, NGBRAD, NRADRR, NSMOS, NALLSKY, NRAINGG

implicit none

#include "abortdb.intfb.h"
#include "xchangedatadistdb.intfb.h"
#include "copie_radsta.intfb.h"

#include "append_num.h"

character(len=*), intent(in)                    :: cdname_in
INTEGER(KIND=JPIM), intent(in)                  :: kall, kpes, knmxupd, kidx
integer(kind=JPIM), dimension(:), intent(in)    :: kobstype, kcodetype, ksensor, kwindow_offset
integer(kind=JPIM), dimension(:), intent(inout) :: lpoolno

INTEGER(KIND=JPIM), parameter    :: imult = 100
INTEGER(KIND=JPIM)               :: n, ntables, i, j, j2, jloop, j2loop, imyproc
INTEGER(KIND=JPIM)               :: ihandle_in, itype, iobt, icdt, iret
character(len=80)                :: target, body(3 + knmxupd)
INTEGER(KIND=JPIM)               :: nsatparent, nsatchild
character(len=80)                :: satparent(7), satchild(2)
INTEGER(KIND=JPIM)               :: nsatobt(size(satparent)), nsatcdt(size(satparent))

INTEGER(KIND=JPIM)               :: nradparent, nradchild
character(len=80)                :: radparent(3), radchild(1)
INTEGER(KIND=JPIM)               :: nradobt(size(radparent)), nradcdt(size(radparent))

character(len=80), allocatable   :: ctables(:)
INTEGER(KIND=JPIM), allocatable  :: mypoolids(:)
INTEGER(KIND=JPIM), allocatable  :: allmypoolids(:)
INTEGER(KIND=JPIM)               :: nidxin, nmypools, allnmypools
INTEGER(KIND=JPIM)               :: ihdr_min
logical                          :: LLfound
logical, allocatable             :: LLdone(:)
INTEGER(KIND=JPIM), external     :: isopendb
CHARACTER (LEN = 9)              :: obsdist_
REAL(KIND=JPRD)                  :: ZHOOK_HANDLE

#include "openmp_obs.h"

!== Initialize

IF (LHOOK) CALL DR_HOOK('DISTRIBUTEDB',0,ZHOOK_HANDLE)

if (ODBMP_myproc == 1) write(0,*) 'Entering DISTRIBUTE_ODB for '//trim(cdname_in)

nsatparent = size(satparent)
!*AF Here you would need to add new tables which requires to be distributed on the model grid
!*AF no aeolus no radar_station, etc.
satparent(1) = 'resat'     ; nsatobt(1) = NSATEM ; nsatcdt(1) = NSTRESAT
satparent(2) = 'scatt'    ; nsatobt(2) = NSCATT ; nsatcdt(2) = -1 ! i.e. any
satparent(3) = 'satob'    ; nsatobt(3) = NSATOB ; nsatcdt(3) = -1 ! i.e. any
satparent(4) = 'limb'     ; nsatobt(4) = NLIMB  ; nsatcdt(4) = -1 ! i.e. any
satparent(5) = 'radar'    ; nsatobt(5) = NRADAR ; nsatcdt(5) = NRADA1
satparent(6) = 'ssmi'     ; nsatobt(6) = NSATEM ; nsatcdt(6) = NSSMI
satparent(7) = 'smos'     ; nsatobt(7) = NSATEM ; nsatcdt(7) = NSMOS

nsatchild = size(satchild)
satchild(1) = 'body'
satchild(2) = 'averaging_kernel'

nradparent = size(radparent)
radparent(1) = 'allsky'     ; nradobt(1) = NALLSKY ; nradcdt(1) = NSSMI
radparent(2) = 'cloud_sink' ; nradobt(2) = NSATEM ; nradcdt(2) =  -1  ! i.e. any
radparent(3) = 'collocated_imager_information'  ; nradobt(3) = NSATEM ; nradcdt(3) =  NGTHRB  ! i.e. any

nradchild = size(radchild)
radchild(1) = 'body'

obsdist_ = 'OBSDIST_'

j = isopendb(cdname_in)
if (j > 0) then
  ihandle_in = NHANDLEDB(j)
else
  CALL abortdb('DISTRIBUTEDB','Incoming database "'//&
             & trim(cdname_in)//'" is not opened',1) 
endif

!== How many and which are my pools ?
!*AFvnproc = NPROC
allnmypools = ODB_poolinfo(ihandle_in)
allocate(allmypoolids(allnmypools))
allnmypools = ODB_poolinfo(ihandle_in, allmypoolids)
!== compute hdr_min i.e. the minimun poolno for this sub-database

ihdr_min = MINVAL ( lpoolno, lpoolno > 0)
!*AFwrite(0,*) 'DISTRIBUTEDB: ihdr_min = ', ihdr_min
! Need to find the list of pools we will have to use with lpoolno
nmypools = 0
do i = 1, size(lpoolno)
  LLfound = .false.
  do j = 1, allnmypools
    if (lpoolno(i) .eq. allmypoolids(j)) then
      LLfound = .true.
      exit
    end if
  end do
  if (LLfound) then
    nmypools = nmypools + 1
  else 
    lpoolno(i) = 0
  end if
end do
! nmypoolno is the number of pools to use i.e. involved on my MPI task in distributedb
allocate(mypoolids(nmypools))
j = 1
do i = 1, size(lpoolno)
  if (lpoolno(i) /= 0 ) then 
     mypoolids(j) = lpoolno(i)
     j = j + 1
  end if
end do

!== Find out tables (driven by outgoing database)

ntables = ODB_getnames(ihandle_in, '*', 'table')
allocate(ctables(ntables))
ntables = ODB_getnames(ihandle_in, '*', 'table', ctables)
allocate(LLdone(ntables))
LLdone(:) = .FALSE.

target = 'desc'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

target = 'poolmask'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

target = 'timeslot_index'
j = table_lookup(target, LLdone)
if (j > 0) LLdone(j) = .true.

!== Radiance children body-tables (allsky_body, etc.)
do jloop=1,nradparent
    target = radparent(jloop)
    j = table_lookup(target, LLdone)
    if (j > 0) then
      iobt = nradobt(jloop)
      icdt = nradcdt(jloop)
      if (target /= 'allsky') then
         itype=0
      else
         itype = max(0,icdt) * imult + iobt
      endif
      do j2loop=1,nradchild
        target = trim(radparent(jloop))//'_'//radchild(j2loop)
        j2 = table_lookup(target, LLdone)
        if (j2 > 0) then
! process this table only if (codetype,obstype) corresponds except for CCMA where we shuffle everything in one go
!write(0,*) ' process this table only if (codetype,obstype) corresponds except for CCMA where we shuffle everything in one go', &
!'@'//target, kobstype(kidx), iobt, kcodetype(kidx), icdt
          if (trim(cdname_in) .eq. 'CCMA' .or. &
             ((iobt .eq. -1 .or. kobstype(kidx) .eq. iobt) .and.  &
              (icdt .eq. -1 .or. kcodetype(kidx) .eq. icdt))) then
!             write(0,*) ' SATBODY - itype - ', itype ,'for i', 'sat'//satchild(j2loop), '@'//target, trim(obsdist_)//target
              CALL xchangedatadistdb(target,     &! cdwhat
                                   & '@'//target,                 &! cdtable
                                   & trim(obsdist_)//target,      &! cdview
                                   & cdname_in, ihandle_in,       &
                                   & kall, itype, kidx, kobstype, &
                                   & kcodetype, ksensor, kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
              if (L_swapout) then
                 iret = ODB_swapout(ihandle_in, ctables(j2), poolno=-1)
              endif
          end if
          LLdone(j2) = .true.
        endif
      enddo
    end if
enddo

!== Radiance children hdr-tables (allsky, etc.)

do jloop=1,nradparent
  target = radparent(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    iobt = nradobt(jloop)
    icdt = nradcdt(jloop)
    if (target /= 'allsky') then
       itype=0
    else
       itype = max(0,icdt) * imult + iobt
    endif
! process this table only if (codetype,obstype) correspond
!write(0,*) ' process this table only if (codetype,obstype) corresponds except for CCMA where we shuffle everything in one go', &
!'@'//target, kobstype(kidx), iobt, kcodetype(kidx), icdt
    if (trim(cdname_in) .eq. 'CCMA' .or. &
       ((iobt .eq. -1 .or. kobstype(kidx) .eq. iobt) .and.  & 
        (icdt .eq. -1 .or. kcodetype(kidx) .eq. icdt))) then

!     write(0,*) ' SATHDR - itype - ', itype ,'for i', 'sat'//radparent(jloop), '@'//target, trim(obsdist_)//target
      CALL xchangedatadistdb(target,                        &! cdwhat
                           & '@'//target,                     &! cdtable
                           & trim(obsdist_)//target,          &! cdview
                           & cdname_in, ihandle_in,           &
                           & kall, itype, kidx,               &
                           & kobstype, kcodetype, ksensor, kwindow_offset, &
                           & nmypools, mypoolids, kpes, ihdr_min) 

      j2 = 0
      if (L_swapout) then
        iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
      endif
    end if
    LLdone(j) = .true.
  endif
enddo

!== Satellites tables no children

do jloop=1,nsatparent
    target = satparent(jloop)
    j = table_lookup(target, LLdone)
    if (j > 0) then
      iobt = nsatobt(jloop)
      icdt = nsatcdt(jloop)
      itype = max(0,icdt) * imult + iobt
      do j2loop=1,nsatchild
        target = trim(satparent(jloop))//'_'//satchild(j2loop)
        j2 = table_lookup(target, LLdone)
        if (j2 > 0) then
! process this table only if (codetype,obstype) corresponds except for CCMA where we shuffle everything in one go
          if (trim(cdname_in) .eq. 'CCMA' .or. &
             ((iobt .eq. -1 .or. kobstype(kidx) .eq. iobt) .and.  & 
              (icdt .eq. -1 .or. kcodetype(kidx) .eq. icdt))) then
!*AF              write(0,*) ' itype - ', itype ,'for i', 'sat'//satchild(j2loop), '@'//target, trim(obsdist_)//target
              CALL xchangedatadistdb('sat'//satchild(j2loop),     &! cdwhat
                                   & '@'//target,                 &! cdtable
                                   & trim(obsdist_)//target,      &! cdview
                                   & cdname_in, ihandle_in,       &
                                   & kall, itype, kidx, kobstype, &
                                   & kcodetype, ksensor, kwindow_offset, &
                                   & nmypools, mypoolids, kpes, ihdr_min) 
              if (L_swapout) then
                 iret = ODB_swapout(ihandle_in, ctables(j2), poolno=-1)
              endif
          end if
          LLdone(j2) = .true.
        endif
      enddo
    end if
enddo

!== The rest of the satellites but tables having children

do jloop=1,nsatparent
  target = satparent(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    iobt = nsatobt(jloop)
    icdt = nsatcdt(jloop)
    itype = max(0,icdt) * imult + iobt
! process this table only if (codetype,obstype) correspond
    if (trim(cdname_in) .eq. 'CCMA' .or. &
       ((iobt .eq. -1 .or. kobstype(kidx) .eq. iobt) .and.  & 
        (icdt .eq. -1 .or. kcodetype(kidx) .eq. icdt))) then

      CALL xchangedatadistdb('sathdr',                        &! cdwhat
                           & '@'//target,                     &! cdtable
                           & trim(obsdist_)//target,          &! cdview
                           & cdname_in, ihandle_in,           &
                           & kall, itype, kidx,               &
                           & kobstype, kcodetype, ksensor,kwindow_offset,     &
                           & nmypools, mypoolids, kpes, ihdr_min) 

!*AF problem when running interactively
!*AF not sure for radar --> to check with Dominique (Meteo-France)
      j2 = 0
      if (iobt == NRADAR) then
        target = 'radar_station'
        j2 = table_lookup(target, LLdone)
        if (j2 > 0) then
          call copie_radsta(cdname_in, cdname_in,nmypools, mypoolids)
          LLdone(j2) = .true.
          if (L_swapout) then
             iret = ODB_swapout(ihandle_in,'@radar_station', poolno=-1)
          endif
        endif
      endif

      if (L_swapout) then
        iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
      endif
    end if
    LLdone(j) = .true.
    if (iobt == NRADAR .and. j2 > 0) then
       LLdone(j2) = .true.
    end if
  endif
enddo

!== RADIANCE-table
!- body-part first
target = 'radiance_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype=0
  if (trim(cdname_in) .eq. 'CCMA' .or. &
      ((kobstype(kidx) .eq. NSATEM .and. kcodetype(kidx) .eq. NGTHRB) .or. &
       (kobstype(kidx) .eq. NALLSKY .or. kcodetype(kidx) .eq. NSSMI ))) then
      CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                           & cdname_in, ihandle_in,                               &
                           & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                           & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  endif
  LLdone(j) = .true.
endif

target = 'radiance'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  LLdone(j) = .true.
endif

!== SAT-table

target = 'sat'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min) 
  LLdone(j) = .true.
endif

!== GBRAD -table
!- body-part first
target = 'gbrad_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NGBRAD
  if (trim(cdname_in) .eq. 'CCMA' .or. &
      ((kobstype(kidx) .eq. NGBRAD) .and.  &
      (kcodetype(kidx) .eq. NRADRR))) then
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  endif
  LLdone(j) = .true.
endif

target = 'gbrad'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NGBRAD
  if (trim(cdname_in) .eq. 'CCMA' .or. &
      ((kobstype(kidx) .eq. NGBRAD) .and.  &
      (kcodetype(kidx) .eq. NRADRR))) then
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  endif
  LLdone(j) = .true.
endif

!== RAINGG -table
!- body-part first
target = 'raingg_body'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NRAINGG
  if (trim(cdname_in) .eq. 'CCMA' .or. &
      ((kobstype(kidx) .eq. NRAINGG) .and.  &
      (kcodetype(kidx) .eq. NRADRR))) then
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  endif
  LLdone(j) = .true.
endif

target = 'raingg'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = NRADRR * imult + NRAINGG
  if (trim(cdname_in) .eq. 'CCMA' .or. &
      ((kobstype(kidx) .eq. NRAINGG) .and.  &
      (kcodetype(kidx) .eq. NRADRR))) then
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  endif
  LLdone(j) = .true.
endif

!== MODSURF-table

target = 'modsurf'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,         &
                       & cdname_in, ihandle_in,                               &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,     &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min)
  LLdone(j) = .true.
endif

!== BODY, ERRSTAT & UPDATE -tables

n = size(body)
body(1) = 'auxiliary'
body(2) = 'errstat'
do j=1,knmxupd
  jloop = 2 + j
  CALL append_num(body(jloop), 'update_', j)
enddo
body(3+knmxupd) = 'body'

!* we shuffle for this obstype, codetype, sensor
do jloop=1,n
  target = body(jloop)
  j = table_lookup(target, LLdone)
  if (j > 0) then
    itype = 0
!*AF    if (ODBMP_myproc == 1) &
!*AF         write(0,*) 'xchangedatadistdb ', kidx,' for table ', target, trim(obsdist_)//target
    CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,     &
                         & cdname_in, ihandle_in,                           &
                         & kall, itype, kidx, kobstype, kcodetype, ksensor, &
                         & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min) 
    LLdone(j) = .true.
    if (L_swapout) iret = ODB_swapout(ihandle_in, ctables(j), poolno=-1)
  endif
enddo

!== INDEX-table (must come before the HDR-table)
!*AF if CCMA problem because links are defined for the old HDR table
target = 'index'
j = table_lookup(target, LLdone)
if (j > 0) then
  if (trim(cdname_in) == 'CCMA') then
    itype = 1
  else
    itype = 0
  end if
!*AF
!*AF  if (ODBMP_myproc == 1) write(0,*) 'xchangedatadistdb for table ', target, trim(obsdist_)//target
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,          &
                       & cdname_in, ihandle_in,                                &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,      &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min) 
  LLdone(j) = .true.
endif


!== HDR-table

target = 'hdr'
j = table_lookup(target, LLdone)
if (j > 0) then
  itype = 0
!*AF
!*AF  if (ODBMP_myproc == 1) write(0,*) 'xchangedatadistdb for table ', target, trim(obsdist_)//target
  CALL xchangedatadistdb(target, '@'//target, trim(obsdist_)//target,          &
                       & cdname_in, ihandle_in,                                &
                       & kall, itype, kidx, kobstype, kcodetype, ksensor,      &
                       & kwindow_offset, nmypools, mypoolids, kpes, ihdr_min) 
  LLdone(j) = .true.
endif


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
deallocate(allmypoolids)

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,': DISTRIBUTEDB from '//trim(cdname_in)// &
   & ' to '//trim(cdname_in)//' completed.' 
endif
IF (LHOOK) CALL DR_HOOK('DISTRIBUTEDB',1,ZHOOK_HANDLE)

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

#include "openmp_obs_undef.h"

END SUBROUTINE distributedb
