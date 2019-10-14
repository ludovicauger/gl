SUBROUTINE reprod_seqno(ydodb,dbname, ktslot, ktlast, krows, kseqno_offset)

!-- Creates reproducible sequence numbers from 1..N w/o any gaps in between
!   Author: Sami Saarinen, 12-Oct-2001

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

use odb_module
USE DBASE_MOD, ONLY : DBASE
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW
USE LL_MOD,    ONLY : LL

implicit none

#include "abortdb.intfb.h"

#include "append_num.h"

CLASS(DBASE), intent(inout)  :: ydodb
character(len=*), intent(in) :: dbname
INTEGER(KIND=JPIM), intent(in) :: ktslot, ktlast, krows
INTEGER(KIND=JPIM), intent(inout) :: kseqno_offset

INTEGER(KIND=JPIM) :: info(0), iret, j, nrows, ngrp, jstart, jgrp, ityp1, ityp2, ityp3
INTEGER(KIND=JPIM) :: iseqno, i1, i2, i3, idx_seqno, ilast_1, ilast_2, ilast_3
INTEGER(KIND=JPIM), allocatable :: lengrp(:),nrows_per_pe(:),seqno_offsets(:)
INTEGER(KIND=JPIM), parameter :: ireprod_default = 4 ! Note: "4" is based on crc-32 checksum on press@body & obsvalue@body
INTEGER(KIND=JPIM)   :: ireprod, prev_offset
TYPE(IFS_DBASE_VIEW) :: ROBHDR
TYPE(LL)             :: WHERE_CONDS
CHARACTER(LEN=20)    :: SQL_NAME
REAL(KIND=JPRD)      :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('REPROD_SEQNO',0,ZHOOK_HANDLE)
if (dbname /= 'ECMA' .and. dbname /= 'ECMASCR') goto 9999 ! Enabled only on these DBs

call util_igetenv('ODB_REPRODUCIBLE_SEQNO', ireprod_default, ireprod)
idx_seqno = -1

if ( ireprod /= -1 .and.    &!-1 : non-reproducible seqno based on number of obs in each pool
   & ireprod /= 1 .and.     &! 1 : based on (bufrtype,subtype)-groups
   & ireprod /= 2 .and.     &! 2 : based on (obstype,codetype)-groups
   & ireprod /= 3 .and.     &! 3 : based on (obstype,codetype,sensor)-groups 
   & ireprod /= 4 .and.     &! 4 : based on (obstype,codetype,checksum[press,obsvalue])-groups [most reproducible]
   & ireprod /= 5 ) then     ! 5 : based on (obstype,codetype,checksum[press,obsvalue,varno,obs_error])-groups
  goto 9999
endif

if (ODBMP_myproc == 1) then
  write(0,'(a,i2,a,2i4,2i12)') ': REPROD_SEQNO: db='//trim(dbname)//&
   & ' : ODB_REPRODUCIBLE_SEQNO=',ireprod,&
   & ', ktslot, ktlast, krows, kseqno_offset=',ktslot, ktlast, krows, kseqno_offset 
endif

!-- Get going !!

! Non-reproducible Seqno 
if (ireprod == -1)then
 call where_conds%append('$tslot', -1.0_jprd)
 iret = ydodb%select("non_reprod_seqno",robhdr,params_ll=where_conds)
 nrows = robhdr%nrows

 idx_seqno = robhdr%get_column_index("seqno@hdr")

 ! Communicate the number of hdr rows in each PE globally
 allocate(nrows_per_pe(ODBMP_nproc))
 allocate(seqno_offsets(ODBMP_nproc))

 nrows_per_pe(:) = 0
 seqno_offsets(:) = 0

 nrows_per_pe(ODBMP_myproc) = nrows
 call ODBMP_global('max',nrows_per_pe)

 prev_offset = 0
 seqno_offsets(1) = 0
 do j = 2, ODBMP_myproc 
   seqno_offsets(j) = nrows_per_pe(j-1) + prev_offset   
   prev_offset = seqno_offsets(j)
 enddo

 ! Update seqno@hdr
 iseqno = seqno_offsets(ODBMP_myproc)
 do j = 1, nrows
   iseqno = iseqno+1
   robhdr%data(j,idx_seqno) = iseqno
 enddo

 iret = ydodb%put(robhdr)

 call where_conds%destroy()
 deallocate(nrows_per_pe)
 deallocate(seqno_offsets)

else
! Reproducible seqno

 call where_conds%append('$tslot',real(ktslot,jprd))
 call where_conds%append('replicate_PE',-1.0_jprd)

 call append_num(sql_name, "reprod_seqno_",ireprod)
 iret = ydodb%select(sql_name, robhdr, params_ll=where_conds)
 nrows = robhdr%nrows
 idx_seqno = robhdr%get_column_index("seqno@hdr")

 if (krows >= 0) then
  if (nrows /= krows) then
    write(0,*)'***Error in REPROD_SEQNO: nrows /= krows ; nrows, krows =',nrows, krows
    CALL abortdb('REPROD_SEQNO','Expected no. of rows [krows] /= nrows', nrows-krows)
  endif
 endif

 if (ODBMP_myproc == 1) write(0,*)'REPROD_SEQNO: iret, nrows=',iret, nrows

 if (ireprod == 1) then
  ityp1 = robhdr%get_column_index('bufrtype@hdr')
  ityp2 = robhdr%get_column_index('subtype@hdr')
  ityp3 = 0
 ELSEIF (ireprod == 2) then
  ityp1 = robhdr%get_column_index('obstype@hdr')
  ityp2 = robhdr%get_column_index('codetype@hdr')
  ityp3 = 0
 else if (ireprod == 3) then
  ityp1 = robhdr%get_column_index('obstype@hdr')
  ityp2 = robhdr%get_column_index('codetype@hdr')
  ityp3 = robhdr%get_column_index('sensor@hdr')
else if (any(ireprod == (/4,5/))) then
  ityp1 = robhdr%get_column_index('obstype@hdr')
  ityp2 = robhdr%get_column_index('codetype@hdr')
  ityp3 = robhdr%get_column_index('checksum@hdr')
 endif

 allocate(lengrp(nrows)) ! Max. possible no. of groups
 lengrp(:) = 0

 jgrp = 0
 ilast_1 = -1
 ilast_2 = -1
 ilast_3 = -1 ; i3 = ilast_3
 do j=1,nrows
  i1 = robhdr%data(j, ityp1)
  i2 = robhdr%data(j, ityp2)
  if (ityp3 > 0) i3 = robhdr%data(j, ityp3)
  if (ilast_1 /= i1 .OR. ilast_2 /= i2 .OR. ilast_3 /= i3) then
    jgrp = jgrp + 1
    ilast_1 = i1
    ilast_2 = i2
    ilast_3 = i3
  endif
  lengrp(jgrp) = lengrp(jgrp) + 1
 enddo
 ngrp = jgrp

 !-- Note: ROBHDR is presented us in a sorted form
 iseqno = kseqno_offset
 jstart = 0
 do jgrp=1,ngrp
  do j=jstart+1,jstart+lengrp(jgrp)
    iseqno = iseqno + 1
    robhdr%data(j, idx_seqno) = iseqno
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
 iret = ydodb%put(robhdr)
 call where_conds%destroy()

endif

9999 continue
IF (LHOOK) CALL DR_HOOK('REPROD_SEQNO',1,ZHOOK_HANDLE)

END SUBROUTINE reprod_seqno
