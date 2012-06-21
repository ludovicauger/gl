SUBROUTINE obs_sort_odb(log_io, knumtsl)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND2  ,ONLY : JPRH
#include "yomdb_defs.h"

USE PARCONST , ONLY : THOUSAND ,&
 & ONE_MILLION,JP_BIGNUM,NW_LAT   ,NW_LON   ,SE_LAT   ,&
 & SE_LON 
USE YOMSTDIN , ONLY : DUPLICATE_CHECK,&
 & TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,&
 & PRINT_NFIRST_OBS,TSCALE 
USE YOMPARALLEL, ONLY : MYPROC
USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO,&
 & JP_KEY_TIME,JP_KEY_OBSTYPE,JP_KEY_OBS_SUBTYPE,&
 & jp_key_dest_proc 
USE YOMPER   , ONLY : TIME_SLOT_YYYYMMDD, TIME_SLOT_HHMMSS
USE YOMWT    , ONLY : LWTINDEP, NWTMETHOD, LWTREMAP
USE yomvirt  , ONLY : vnprocA, vnprocB
USE odbsort   , ONLY : keysort
USE PARCMA   , ONLY : JPMXOTP
USE yomdb
USE yomcoctp, only : NSATEM, NSCATT
IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io, knumtsl

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "print_obs_odb.h"
#include "globe_split_odb.h"
#include "print_split_odb.h"
#include "ref_time.h"
#include "check_duplicates_odb.h"
END INTERFACE

INTERFACE COLLECT
#include "int_collect.h"
END INTERFACE

INTEGER(KIND=JPIM) :: error_code, i, j, k, key, isum, i_obs, t
INTEGER(KIND=JPIM) :: tslot, tstamp, number_of_obs
INTEGER(KIND=JPIM) :: owner_proc, dest_proc, obstype
INTEGER(KIND=JPIM) :: jj, kupdated, proc_entry, nn
INTEGER(KIND=JPIM) :: split_box(4,vnprocA,vnprocB,knumtsl)
INTEGER(KIND=JPIM) :: number_of_obs_per_box(vnprocA,vnprocB,knumtsl)
REAL(KIND=JPRB)    :: box_weight(vnprocA,vnprocB,knumtsl)

INTEGER(KIND=JPIM) :: iper_tslot(knumtsl)
INTEGER(KIND=JPIM) :: iper_tslot_obstype(JPMXOTP,knumtsl)
INTEGER(KIND=JPIM) :: iloc, jk

!-----------------------------------------------------------------------
!**   Automatic arrays
character(len=11), allocatable :: title(:)
INTEGER(KIND=JPIM) :: timestamp(knumtsl)
logical :: duplicates_exist
CHARACTER (LEN = 11) ::  chnum
INTEGER(KIND=JPIM) :: kk, obs_type, root
INTEGER(KIND=JPIM) :: init_ref_time, obs_ref_time, tmp_time
INTEGER(KIND=JPIM) :: mkey(2)
INTEGER(KIND=JPIM) :: local_number_of_obs_per_box(vnprocA,vnprocB)
REAL(KIND=JPRB) ::    local_box_weight(vnprocA,vnprocB)
character(len=1) ::  CLobs_distribution_info
logical :: LLprint_obs_distribution_info
INTEGER(KIND=JPIM) :: psj, psjj, ps_grps
INTEGER(KIND=JPIM), allocatable :: ps_obstype(:), ps_len(:)
INTEGER(KIND=JPIM), external :: get_thread_id
INTEGER(KIND=JPIM) :: it
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "timerdefs.h"

IF (LHOOK) CALL DR_HOOK('OBS_SORT_ODB',0,ZHOOK_HANDLE)
it = get_thread_id()

t1 = iusrcl()

if (myproc == 1) write(log_io,*)'=== OBS_SORT_ODB ==='

call codb_getenv('OBS_DISTRIBUTION_INFO',CLobs_distribution_info)
LLprint_obs_distribution_info = (CLobs_distribution_info == '1')

!-----------------------------------------------------------------------
!**   Set number of obs

number_of_obs = NROWS_ROBSU

!-----------------------------------------------------------------------

!*    Set reference time and change obs-array


!*    Scale latitudes and longitudes so that the origin is at 
!     (North Pole, Greenwich) 
!     i.e. the origin of the parallel computation in IFS

do kk=1,number_of_obs
  k = kk
!---  Latitude starts from north pole and is over the range [0..180] x million
!     LAT = +90 maps to   0
!     LAT =   0 maps to  90
!     LAT = -90 maps to 180
  ROBSU(k,jp_key_lat) = 90*one_million - int(ROBSU(k,jp_key_lat))

!---  Longitude starts from Greenwich and is over the range [0..360] x million
!     LON =    0 maps to   0
!     LON =  180 maps to 180
!     LON = -179 maps to 181 (for example)
  ROBSU(k,jp_key_lon) = mod(int(ROBSU(k,jp_key_lon)) + 360*one_million,&
   & 360*one_million) 
enddo

!-----------------------------------------------------------------------

!*    Print snapshot of (local) obs-headers

allocate(title(NCOLS_ROBSU+2))
title(:) = ' '

title(jp_key_lat)       = '   Latitude'
title(jp_key_lon)       = '  Longitude'
title(jp_key_seqno)     = ' Sequence #'
title(jp_key_time)      = 'Refer. time'
title(jp_key_obstype)   = ' Obstype(s)'
title(jp_key_dest_proc) = 'Dest. proc#'

CALL print_obs_odb(&
 & log_io, PRINT_NFIRST_OBS,&
 & '*** After initial modifications ***',&
 & ROBSU,number_of_obs,&
 & title) 

!-----------------------------------------------------------------------

!**   Sort OBS-table with respect to time, lat, lon and sequence number


mkey(1) = jp_key_time  + 1
mkey(2) = jp_key_seqno + 1
CALL keysort(error_code, ROBSU, number_of_obs,&
 & multikey=mkey(1:2), transposed=.FALSE.) 

CALL print_obs_odb(log_io,&
 & PRINT_NFIRST_OBS,&
 & '*** After keysort=([time,seqno]) ***',&
 & ROBSU,number_of_obs,&
 & title) 

!-----------------------------------------------------------------------

!*    Find out in which time slot the OBS belong to 
!     (OBS are now in time order)

!..   Time stamp values are taken from the arrays
!     TIME_SLOT_YYYYMMDD(:) and TIME_SLOT_HHMMSS(:).
!     These can initially be user defined (TIME_DELTA_4DVAR < 0) or
!     values can be generated in the routine GEN_TIMESLOT_DATA,
!     or they are taken from the DDR#1

timestamp(:) = 0

CALL ref_time(TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS,init_ref_time)

do tslot=1,knumtsl
  CALL ref_time(&
   & TIME_SLOT_YYYYMMDD(tslot), &
   & TIME_SLOT_HHMMSS(tslot), &
   & tmp_time) 
  timestamp(tslot) = tmp_time - init_ref_time
enddo

!-----------------------------------------------------------------------

!*    Determine number of digits in the largest
!     time slot sequence number to get the corresponding
!     next largest power-of-ten multiplier (TSCALE)


TSCALE = log10(dble(max(1,knumtsl))) + 1
TSCALE = 10**TSCALE
if (myproc == 1) write(log_io,*)'OBS_SORT_ODB: TSCALE=',TSCALE

!-----------------------------------------------------------------------

!*    Determine # of obs per time slot


iper_tslot(:) = 0
iper_tslot_obstype(:,:) = 0

tslot = 1
tstamp = timestamp(tslot)
do k=1,number_of_obs
  obs_ref_time = ROBSU(k,jp_key_time)
  do while (tslot < knumtsl .and. obs_ref_time > tstamp)
    tslot = tslot + 1
    tstamp = timestamp(tslot)
  ENDDO
  obs_ref_time = obs_ref_time*TSCALE + tslot
  ROBSU(k,jp_key_time) = obs_ref_time
  iper_tslot(tslot) = iper_tslot(tslot) + 1
  obs_type = ROBSU(k,jp_key_obstype)
  iper_tslot_obstype(obs_type,tslot) = iper_tslot_obstype(obs_type,tslot) + 1
enddo

! Include 59 seconds instead of 00 in TIME_SLOT_HHMMSS to make this
! consistent with tslotdb.F90, which now uses 1 second resolution
! However, observations are still partitioned between timeslots as usual
! i.e. RESULTS SHOULD NOT change, just the output below!!
! How this is possible ? It is 'cause ref_time resolution is in minutes
! i.e. seconds are always truncated away when calculating ref.diff

where (mod(TIME_SLOT_HHMMSS(:),100) == 0)
  TIME_SLOT_HHMMSS(:) = TIME_SLOT_HHMMSS(:) + 59
end where

if (myproc == 1) then
  write(log_io,*)'OBS_SORT_ODB: # of time slots=',knumtsl
  write(log_io,*)'# of obs. in each time slot:'
  write(log_io,'(1x,a10,2x,a15,2x,a9)')' ','Daytime @ start','Timestamp'
  write(log_io,'((1x,10x,2x,i8.8,":",i6.6,&
   & 2x,i9))')&
   & TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS,&
   & 0 
  write(log_io,'(1x,a10,2x,a15,2x,a9,2x,a12,2x,a12)')&
   & 'Timeslot#','Daytime @ end  ',&
   & 'Timestamp','No. of obs.','Total' 
  write(log_io,'((1x,i10,2x,i8.8,":",i6.6,&
   & 2x,i9,2x,i12,2x,i12))')&
   & (tslot,&
   & TIME_SLOT_YYYYMMDD(tslot), TIME_SLOT_HHMMSS(tslot),&
   & timestamp(tslot),&
   & iper_tslot(tslot), sum(iper_tslot(1:tslot)),&
   & tslot=1,knumtsl) 

  write(log_io,*)'OBS_SORT_ODB: Breakdown per obstype and timeslot'

  write(log_io,9001)'Obstype#','Timeslot(s)',(tslot,tslot=1,knumtsl)
  9001 format(1x,a10,1x,a15,:,/,(12x,7i9))

  do j=1,JPMXOTP
    isum = sum(iper_tslot_obstype(j,:))
    if (isum > 0) then
      write(log_io,9002)&
       & j,(iper_tslot_obstype(j,tslot),tslot=1,knumtsl) 
    endif
    9002 format(7x,i4,1x,7i9,:,/,(12x,7i9))
  enddo
  write(log_io,9002)&
   & jp_bignum, &
   & (sum(iper_tslot_obstype(:,tslot)),tslot=1,knumtsl) 
endif

CALL print_obs_odb(log_io, PRINT_NFIRST_OBS,&
 & '*** After TIME-slotting ***',&
 & ROBSU,number_of_obs,&
 & title) 

!************************************
!***  Loop over the time slots#1  ***
!************************************

k = 1
do tslot = 1,knumtsl
  number_of_obs = iper_tslot(tslot)

  split_box(:,:,:,tslot) = 0
  number_of_obs_per_box(:,:,tslot) = 0
  box_weight(:,:,tslot)  = 0

  if (myproc == 1) then
    write(log_io,&
     & '(/,1x,a,i4,a,i12,a,i8.8,":",i6.6)')&
     & '=== BEGIN Timeslot #',tslot,'; tstamp = ',&
     & timestamp(tslot),', ending at ',&
     & TIME_SLOT_YYYYMMDD(tslot), TIME_SLOT_HHMMSS(tslot) 
    write(log_io,'(1x,a,i12,a,i12)') &
     & 'OBS-table address=',k,&
     & ' No. of obs=',number_of_obs 
  endif

  write(chnum,'(i11)') tslot


!**   Sort partial OBS-table with respect to obs. sequence number

!         key = jp_key_seqno + 1
!         CALL keysort(error_code, ROBSU(k:k+number_of_obs-1,:),
!     $                number_of_obs, key=key,
!     $                transposed=.FALSE.)


!**   Check duplicates if requested


  if (DUPLICATE_CHECK) then
    key = jp_key_seqno
    CALL check_duplicates_odb(log_io, &
     & 'Timeslot #'//trim(adjustl(chnum)), key,&
     & ROBSU(k:k+number_of_obs-1,:), number_of_obs,&
     & duplicates_exist) 
    if (duplicates_exist) CALL abortdb('OBS_SORT_ODB',&
     & "Duplicate obs seqno's found",-1) 
  endif


!***  Print some obs BEFORE split

  CALL print_obs_odb(log_io, PRINT_NFIRST_OBS,&
   & '=== TIME-slot#'//trim(adjustl(chnum))//' [1] ===',&
   & ROBSU(k:k+number_of_obs-1,:),number_of_obs,&
   & title) 


!***  Split globe into the regions


  if (.not. LWTINDEP) then

!***  Conventional case: All obs. types in one go based on their weights

    if (number_of_obs > 0) then
      CALL globe_split_odb(log_io,&
       & 1,JPMXOTP,&
       & ROBSU(k:k+number_of_obs-1,:), number_of_obs,&
       & split_box(1,1,1,tslot), &
       & number_of_obs_per_box(1,1,tslot),&
       & box_weight(1,1,tslot)) 
    endif

  else

!***  Special case: Apply geographical sort for each obs. type present

!**   Sort partial OBS-table with respect to observation type

    mkey(1) = jp_key_obstype + 1
    mkey(2) = jp_key_obs_subtype + 1

    CALL keysort(error_code,&
     & ROBSU(k:k+number_of_obs-1,:),number_of_obs,&
     & multikey=mkey(1:2), transposed=.FALSE.) 

    jj = 0
    do j=1,JPMXOTP
      nn = iper_tslot_obstype(j,tslot)

      if (nn > 0) then
        if (j == NSATEM .and. NWTMETHOD == 107) then
!     "ps" stands for "pseudo"
          allocate(ps_obstype(nn))

!          if (myproc == 1) write(log_io,*) &
!                          '$$$ ps_obstype allocated @ j=7, nn=',nn

          ps_obstype(:) = ROBSU(k+jj:k+jj+nn-1,jp_key_obs_subtype)

!                     write(log_io,'((1x,i10,2x,i10))') 
!     $                    (psj,ps_obstype(psj),psj=1,nn)
          ps_grps = 1
          do psj=2,nn
            if ( ps_obstype(psj) /= ps_obstype(psj-1) ) then
              ps_grps = ps_grps + 1
            endif
          enddo

          allocate(ps_len(ps_grps))

!          if (myproc == 1) write(log_io,*) &
!                          '$$$ ps_len allocated, ps_grps=',ps_grps
          ps_len(:) = 0
          ps_len(1) = 1
          ps_grps = 1
          do psj=2,nn
            if ( ps_obstype(psj) /= ps_obstype(psj-1) ) then
              ps_grps = ps_grps + 1
            endif
            ps_len(ps_grps) = ps_len(ps_grps) + 1
          enddo

!          if (myproc == 1) write(log_io,'((1x,i10,2x,i10))') &
!                         (psj,ps_len(psj),psj=1,ps_grps)
          psjj = 0
          do psj=1,ps_grps
!            if (myproc == 1) write(log_io,'(1x,a,i10,2x,a,2x,2i10)') &
!                            'Group#',psj,', ps_len, psjj=', &
!                            ps_len(psj),psjj
            iloc = k+jj+psjj

            CALL globe_split_odb(log_io,&
             & ps_obstype(psjj+1), ps_obstype(psjj+1),&
             & ROBSU(iloc:iloc+ps_len(psj)-1,:), ps_len(psj),&
             & split_box(1,1,1,tslot), &
             & local_number_of_obs_per_box,&
             & local_box_weight) 

            number_of_obs_per_box(:,:,tslot) =&
             & number_of_obs_per_box(:,:,tslot) + &
             & local_number_of_obs_per_box(:,:) 
            box_weight(:,:,tslot) =&
             & box_weight(:,:,tslot) + local_box_weight(:,:) 

            psjj = psjj + ps_len(psj)
          enddo
!          if (myproc == 1) then
!            write(log_io,*)'>> psjj=',psjj
!            call flush(log_io)
!          endif
          deallocate(ps_len)
          deallocate(ps_obstype)

        else ! if (j == NSATEM .and. NWTMETHOD == 107) then ...

          iloc = k + jj

          CALL globe_split_odb(log_io,&
           & j,j,&
           & ROBSU(iloc:iloc+nn-1,:), nn,&
           & split_box(1,1,1,tslot), &
           & local_number_of_obs_per_box,&
           & local_box_weight) 

          number_of_obs_per_box(:,:,tslot) =&
           & number_of_obs_per_box(:,:,tslot) + &
           & local_number_of_obs_per_box(:,:) 
          box_weight(:,:,tslot) =&
           & box_weight(:,:,tslot) + local_box_weight(:,:) 

        endif ! if (j == NSATEM .and. NWTMETHOD == 107) then ... else ...

      endif ! if (nn > 0) then ...

      jj = jj + nn
    enddo

  endif


!***  Print some obs AFTER split

  CALL print_obs_odb(log_io, PRINT_NFIRST_OBS,&
   & '=== TIME-slot#'//trim(adjustl(chnum))//' [2] ===',&
   & ROBSU(k:k+number_of_obs-1,:),number_of_obs,&
   & title) 


!*    Print obs headers per timeslot

  if (myproc == 1) then
    if (LLprint_obs_distribution_info) then
      CALL print_split_odb(log_io,&
       & 'Splitting', tslot,&
       & ROBSU(k:k+number_of_obs-1,:), number_of_obs,&
       & split_box(1,1,1,tslot), &
       & number_of_obs_per_box(1,1,tslot),&
       & box_weight(1,1,tslot)) 
    endif

    write(log_io,'(1x,a,i4)')'=== END Timeslot #',tslot
  endif


!*    Move pointer to the next OBS-set

  k = k + number_of_obs

enddo

t2 = iusrcl()

if (myproc == 1) write(log_io,9000)'=== OBS_SORT_ODB', timediff(t1,t2)

deallocate(title)
IF (LHOOK) CALL DR_HOOK('OBS_SORT_ODB',1,ZHOOK_HANDLE)

END SUBROUTINE obs_sort_odb
