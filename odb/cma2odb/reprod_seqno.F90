SUBROUTINE reprod_seqno(dbname, ktslot, ktlast, kseqno_offset)

!-- Creates reproducible sequence numbers from 1..N w/o any gaps in between
!   Author: Sami Saarinen, 12-Oct-2001

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
use odb_module

implicit none
INTERFACE
#include "setactivedb.h"
#include "getdb.h"
#include "abortdb.h"
#include "putdb.h"
END INTERFACE

character(len=*), intent(in) :: dbname
INTEGER(KIND=JPIM), intent(in) :: ktslot, ktlast
INTEGER(KIND=JPIM), intent(inout) :: kseqno_offset

INTEGER(KIND=JPIM) :: info(0), iret, j, nrows, ngrp, jstart, jgrp, ityp1, ityp2, ityp3
INTEGER(KIND=JPIM) :: iseqno, i1, i2, i3, ilast_1, ilast_2, ilast_3
REAL(KIND=JPRB) :: zinfo(0)
INTEGER(KIND=JPIM), allocatable :: lengrp(:)
INTEGER(KIND=JPIM), parameter :: ireprod_default = 2 ! used to be 0
INTEGER(KIND=JPIM) :: ireprod
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('REPROD_SEQNO',0,ZHOOK_HANDLE)
if (dbname /= 'ECMA' .and. dbname /= 'ECMASCR' .AND. LHOOK) CALL DR_HOOK('REPROD_SEQNO',1,ZHOOK_HANDLE)
if (dbname /= 'ECMA' .and. dbname /= 'ECMASCR') return ! Enabled only on these DBs

call util_igetenv('ODB_REPRODUCIBLE_SEQNO', ireprod_default, ireprod)

if (ireprod /= 1 .and.     &! 1 : based on (bufrtype,subtype)-groups
   & ireprod /= 2 .and.     &! 2 : based on (obstype,obschar.codetype)-groups
   & ireprod /= 3 ) then     ! 3 : based on (obstype,obschar.codetype,sensor)-groups 
  IF (LHOOK) CALL DR_HOOK('REPROD_SEQNO',1,ZHOOK_HANDLE)
  return
endif

if (ODBMP_myproc == 1) then
  write(0,*)'REPROD_SEQNO: db='//trim(dbname)//&
   & ' : ODB_REPRODUCIBLE_SEQNO=',ireprod,&
   & ', ktslot, ktlast, kseqno_offset=',ktslot, ktlast, kseqno_offset 
endif

call helber('Begin REPROD_SEQNO')

!-- Get going !!

CALL setactivedb(dbname)

!!CALL syncdb()

call helber('Before GETDB REPROD_SEQNO')

CALL getdb('REPROD_SEQNO', ireprod, iret, info, 0, zinfo, 0, &
 & MDIDB, ktslot, -1, MDIDB, MDIDB, MDIDB) !-- Globally sorted ROBHDR is now available 

call helber('After GETDB REPROD_SEQNO')

nrows = NROWS_ROBHDR

if (ODBMP_myproc == 1) write(0,*)'REPROD_SEQNO: iret, nrows=',iret, nrows

if (ireprod == 1) then
  ityp1 = MDB_BUFRTYPE_AT_HDR
  ityp2 = MDB_SUBTYPE_AT_HDR
  ityp3 = 0
ELSEIF (ireprod == 2) then
  ityp1 = MDBOTP
  ityp2 = MDB_OBSCHAR_D_CODETYPE_AT_HDR
  ityp3 = 0
ELSEIF (ireprod == 3) then
  ityp1 = MDBOTP
  ityp2 = MDB_OBSCHAR_D_CODETYPE_AT_HDR
  ityp3 = MDBSSIA
endif

ngrp = 0
ilast_1 = -1
ilast_2 = -1
ilast_3 = -1 ; i3 = ilast_3
do j=1,nrows
  i1 = ROBHDR(j, ityp1)
  i2 = ROBHDR(j, ityp2)
  if (ityp3 > 0) i3 = ROBHDR(j, ityp3)
  if (ilast_1 /= i1 .OR. ilast_2 /= i2 .OR. ilast_3 /= i3) then
    ngrp = ngrp + 1
    ilast_1 = i1
    ilast_2 = i2
    ilast_3 = i3
  endif
enddo

allocate(lengrp(ngrp)) ; lengrp(:) = 0

jgrp = 0
ilast_1 = -1
ilast_2 = -1
ilast_3 = -1 ; i3 = ilast_3
do j=1,nrows
  i1 = ROBHDR(j, ityp1)
  i2 = ROBHDR(j, ityp2)
  if (ityp3 > 0) i3 = ROBHDR(j, ityp3)
  if (ilast_1 /= i1 .OR. ilast_2 /= i2 .OR. ilast_3 /= i3) then
    jgrp = jgrp + 1
    ilast_1 = i1
    ilast_2 = i2
    ilast_3 = i3
  endif
  lengrp(jgrp) = lengrp(jgrp) + 1
enddo

!-- Note: ROBHDR is presented us in a sorted form
iseqno = kseqno_offset
jstart = 0
do jgrp=1,ngrp
  do j=jstart+1,jstart+lengrp(jgrp)
    iseqno = iseqno + 1
    ROBHDR(j, MDBONM) = iseqno
  enddo
  jstart = jstart + lengrp(jgrp)
enddo

if (iseqno - kseqno_offset /= nrows) then
  write(0,*) '***Error in REPROD_SEQNO: ireprod,nrows,iseqno,ngrp,lengrp(1:ngrp)=',&
   & ireprod,nrows,iseqno,ngrp,lengrp(1:ngrp) 
  CALL abortdb('REPROD_SEQNO','Not all sequence numbers were initialized', &
   & iseqno - kseqno_offset - nrows) 
endif

kseqno_offset = iseqno ! for the next timeslot/chunk

deallocate(lengrp)

CALL putdb('REPROD_SEQNO', ireprod, iret, info, 0, zinfo, 0)

!-- Make sure they end up to disk right NOW !!!!
!if (ktslot == ktlast) then
!  CALL SWAPOUTDB('@hdr', -1, .TRUE.)
!  CALL SWAPOUTDB('@index', -1, .FALSE.) ! ... has @index already been updated ... by the way ?
!endif

call helber('End REPROD_SEQNO')
IF (LHOOK) CALL DR_HOOK('REPROD_SEQNO',1,ZHOOK_HANDLE)

END SUBROUTINE reprod_seqno
