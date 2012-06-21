
SUBROUTINE batodb_obsort(ioadro)

!-------------------------------------------------------------
!  D. Puech   CNRM/GMAP/AAD    10/2002
!-------------------------------------------------------------

#include "tsmbkind.h"
#include "hugekind.h"
#include "yomdb_defs.h"

USE BATODB_MODULE
USE yomdb
USE PARCONST, ONLY : THOUSAND, ONE_MILLION, JP_BIGNUM, NW_LAT, &
   & NW_LON, SE_LAT, SE_LON
USE YOMSTDIN, ONLY : min_year
USE yomwt, only : LWTREMAP
USE yomcoctp, only : NSATEM, NSCATT
USE yomkeys, ONLY : jp_key_dest_proc,jp_key_lon,jp_key_lat,jp_key_seqno,jp_key_wt
USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB
USE yomparallel, only : COLLECT_NODE, myproc
USE odbsort, ONLY : keysort
IMPLICIT NONE

! === END OF INTERFACE BLOCK ===

INTERFACE
#include "globe_split_odb.h"
#include "ref_time.h"
#include "check_duplicates_odb.h"
END INTERFACE

INTERFACE COLLECT
#include "int_collect.h"
END INTERFACE

INTEGER_M, intent(IN) :: ioadro(INBOBS)

INTEGER_M :: jk_obstype, jk_codetype, jk_heure
INTEGER_M :: weight, number_of_obs, obstype, ioad
INTEGER_M :: i_reftime, init_ref_time, tslot, tstamp, tscale, it_date_slot(0:INBSLOT,2)
INTEGER_M :: jobs, error_code, j, k, key, jj, nn, iloc
REAL_B    :: rlat, rlon

INTEGER_M :: iodate(INBOBS),iotime(INBOBS)
INTEGER_M :: MHDR(INBOBS,0:8)
INTEGER_M :: split_box(4,1,INBPOOL,INBSLOT)
INTEGER_M :: number_of_obs_per_box(1,INBPOOL,INBSLOT)
REAL_B    :: box_weight(1,INBPOOL,INBSLOT)

INTEGER_M :: iper_tslot(INBSLOT), itslot(INBOBS)
INTEGER_M :: iper_tslot_obstype(JPMXOTP,INBSLOT)
logical :: LLremap

INTEGER_M  ikey(1), ipool, numwagon, iwork(INBOBS), itnbwag(INBOBS)
REAL_B :: vlat,vlon,tsave(INBOBS,1),vl

!-----------------------------------------------------------------------
!**   Automatic arrays
INTEGER_M :: timestamp(INBSLOT)
logical duplicates_exist
character*11 chnum
INTEGER_M :: obs_ref_time, tmp_time
INTEGER_M :: mkey(2)
INTEGER_M :: local_number_of_obs_per_box(1,INBPOOL)
REAL_B ::    local_box_weight(1,INBPOOL)

INTEGER_M :: psj, psjj, ps_grps
INTEGER_M, allocatable :: ps_obstype(:), ps_len(:)

!-----------------------------------------------------------------------

!**   Get reference time

min_year=TIME_INIT_YYYYMMDD/10000
CALL ref_time(TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS, init_ref_time)

!-----------------------------------------------------------------------

number_of_obs = INBOBS

!-----------------------------------------------------------------------
! sort initial
call batodb_initslot(ioadro,it_date_slot,itslot)
do jobs=1,number_of_obs
  vlat=int((90. - ZOBIN(ioadro(jobs)+NCILAT))*100000)
  vl=36000000.
  vlon=mod(ZOBIN(ioadro(jobs)+NCILON)*100000+vl,vl)/100000000.
  tsave(jobs,1)=itslot(jobs)*100000000 + vlat + vlon
enddo
ikey(1)=1
CALL keysort(error_code, tsave, number_of_obs, index=iwork, init=.TRUE., multikey=ikey)


!=============== NBPOOL > 1========================================

if (INBPOOL > 1) then

!-----------------------------------------------------------------------

jp_key_seqno = 1 ; jp_key_dest_proc = 6 ; jp_key_lat = 7 ; jp_key_lon = 8
jk_obstype = 2 ; jk_codetype = 3 ; jp_key_wt = 4 ; jk_heure = 5 
vnprocB=INBPOOL ; vnprocA=1 ; vnproc=INBPOOL
COLLECT_NODE=-1; myproc=1

MHDR(:,:)=0
numwagon=0

do jobs=1,number_of_obs

  itnbwag(iwork(jobs)) = numwagon 
  numwagon=numwagon+ZDATALOC(iwork(jobs),1)
  MHDR(jobs,jp_key_seqno) = jobs
  MHDR(jobs,jp_key_dest_proc) = 1

  ioad = ioadro(jobs)
  iodate(jobs) = int(ZOBIN(ioad+NCIDAT))
  iotime(jobs) = int(ZOBIN(ioad+NCIETM))
  CALL ref_time(iodate(jobs), iotime(jobs), i_reftime)
  i_reftime = i_reftime - init_ref_time
  MHDR(jobs,jk_heure)  = i_reftime

  MHDR(jobs,jk_codetype) = MOD( int(ZOBIN(ioad+NCIOCH)) , 1000 )

  MHDR(jobs,jk_obstype) = int(ZOBIN(ioad+NCIOTP))
  obstype = MHDR(jobs,jk_obstype)
  if (obstype == NSATEM) then
    weight = max(2,int(ZDATALOC(jobs,1)))
  else
    weight = 1
  endif
  MHDR(jobs,jp_key_wt) = weight

!---  Latitude starts from north pole and is over the range [0..180] x million
!     LAT = +90 maps to   0
!     LAT =   0 maps to  90
!     LAT = -90 maps to 180
  rlat       = ZOBIN(ioad+NCILAT)
  MHDR(jobs,jp_key_lat) = 90*one_million - nint(one_million * rlat)

!---  Longitude starts from Greenwich and is over the range [0..360] x million
!     LON =    0 maps to   0
!     LON =  180 maps to 180
!     LON = -179 maps to 181 (for example)
  rlon       = ZOBIN(ioad+NCILON)
  MHDR(jobs,jp_key_lon)  = nint(one_million * rlon)
  MHDR(jobs,jp_key_lon) = mod(MHDR(jobs,jp_key_lon) + 360*one_million,&
   &360*one_million)

enddo


!-----------------------------------------------------------------------

!**   Sort OBS-table with respect to time, lat, lon and sequence number


mkey(1) = jk_heure  + 1
mkey(2) = jp_key_seqno + 1
CALL keysort(error_code, MHDR, number_of_obs,&
             &multikey=mkey(1:2), transposed=.FALSE.)

!-----------------------------------------------------------------------

timestamp(:) = 0

do tslot=1,INBSLOT
  CALL ref_time( it_date_slot(tslot,1), it_date_slot(tslot,2), tmp_time)
  timestamp(tslot) = tmp_time - init_ref_time
enddo

!-----------------------------------------------------------------------

!*    Determine number of digits in the largest
!     time slot sequence number to get the corresponding
!     next largest power-of-ten multiplier (tscale)


tscale = log10(dble(max(1,INBSLOT))) + 1
tscale = 10**tscale

!-----------------------------------------------------------------------

!*    Determine # of obs per time slot


iper_tslot(:) = 0
iper_tslot_obstype(:,:) = 0

tslot = 1
tstamp = timestamp(tslot)
do jobs=1,number_of_obs
  obs_ref_time = MHDR(jobs,jk_heure)
  do while (tslot < INBSLOT .and. obs_ref_time > tstamp)
    tslot = tslot + 1
    tstamp = timestamp(tslot)
  end do
  obs_ref_time = obs_ref_time*tscale + tslot
  MHDR(jobs,jk_heure) = obs_ref_time
  iper_tslot(tslot) = iper_tslot(tslot) + 1
  obstype = MHDR(jobs,jk_obstype)
  iper_tslot_obstype(obstype,tslot) = iper_tslot_obstype(obstype,tslot) + 1
enddo

!************************************
!***  Loop over the time slots#1  ***
!************************************

k = 1
do tslot = 1,INBSLOT
  number_of_obs = iper_tslot(tslot)

  split_box(:,:,:,tslot) = 0
  number_of_obs_per_box(:,:,tslot) = 0
  box_weight(:,:,tslot)  = 0

  write(chnum,'(i11)') tslot

!**   Check duplicates if requested

  key = jp_key_seqno
  CALL check_duplicates_odb(0, &
   &'Timeslot #'//trim(adjustl(chnum)), key,&
   &MHDR(k:k+number_of_obs-1,:), number_of_obs,&
   &duplicates_exist)
  if (duplicates_exist) CALL abortdb('OBS_SORT_ODB',&
                               "Duplicate obs seqno's found",-1)

!***  Split globe into the regions

!***  Special case: Apply geographical sort for each obs. type present

!**   Sort partial OBS-table with respect to observation type

    mkey(1) = jk_obstype + 1
    mkey(2) = jk_codetype + 1

    CALL keysort(error_code,&
     &MHDR(k:k+number_of_obs-1,:),number_of_obs,&
     &multikey=mkey(1:2), transposed=.FALSE.)
    jj = 0
    do j=1,JPMXOTP
      nn = iper_tslot_obstype(j,tslot)

      if (nn > 0) then
        LLremap = .true.

        if (j == NSATEM .or. j == NSCATT) then 
        ! Do remapping only for SATEM or SCATT (high data volume)
          LWTREMAP = .true.
        else
          LWTREMAP = .false.
        endif

        if (j == NSATEM ) then
!     "ps" stands for "pseudo"
          allocate(ps_obstype(nn))

          ps_obstype(:) = MHDR(k+jj:k+jj+nn-1,jk_codetype)

          ps_grps = 1
          do psj=2,nn
            if ( ps_obstype(psj) /= ps_obstype(psj-1) ) then
              ps_grps = ps_grps + 1
            endif
          enddo

          allocate(ps_len(ps_grps))

          ps_len(:) = 0
          ps_len(1) = 1
          ps_grps = 1
          do psj=2,nn
            if ( ps_obstype(psj) /= ps_obstype(psj-1) ) then
              ps_grps = ps_grps + 1
            endif
            ps_len(ps_grps) = ps_len(ps_grps) + 1
          enddo

          psjj = 0
          do psj=1,ps_grps
            iloc = k+jj+psjj

            CALL globe_split_odb(6,&
             &ps_obstype(psjj+1), ps_obstype(psjj+1),&
             &MHDR(iloc:iloc+ps_len(psj)-1,:), ps_len(psj),&
             &split_box(1,1,1,tslot), &
             &local_number_of_obs_per_box,&
             &local_box_weight)

            number_of_obs_per_box(:,:,tslot) =&
             &number_of_obs_per_box(:,:,tslot) + &
             &local_number_of_obs_per_box(:,:)
            box_weight(:,:,tslot) =&
             &box_weight(:,:,tslot) + local_box_weight(:,:)

            psjj = psjj + ps_len(psj)
          enddo
          deallocate(ps_len)
          deallocate(ps_obstype)
        else
          iloc = k + jj

          CALL globe_split_odb(6,&
           &j,j,&
           &MHDR(iloc:iloc+nn-1,:), nn,&
           &split_box(1,1,1,tslot), &
           &local_number_of_obs_per_box,&
           &local_box_weight)

          number_of_obs_per_box(:,:,tslot) =&
           &number_of_obs_per_box(:,:,tslot) + &
           &local_number_of_obs_per_box(:,:)
          box_weight(:,:,tslot) =&
           &box_weight(:,:,tslot) + local_box_weight(:,:)
        endif

        LWTREMAP = LLremap
      endif ! if (nn > 0) then ...

      jj = jj + nn
    enddo

!*    Move pointer to the next OBS-set

  k = k + number_of_obs

enddo

endif
!===================================================

ITNBOPO(:)=0
ZDATALOC(:,8) = 1   ! num pool
if (INBPOOL > 1) then
  do jobs=1,INBOBS
    ipool=MHDR(jobs,jp_key_dest_proc)
    ZDATALOC(MHDR(jobs,jp_key_seqno),8)=ipool
    ITNBOPO(ipool)=ITNBOPO(ipool)+1
  enddo
  do jobs=1,INBOBS
    tsave(jobs,1)=1. + ZDATALOC(iwork(jobs),8)/10
  enddo
  ikey(1)=1
  CALL keysort(error_code, tsave, INBOBS, index=iodate, init=.TRUE., multikey=ikey)
endif

do jobs=1,INBOBS
  if (INBPOOL > 1) then
    ISORT(jobs)=iwork(iodate(jobs))
  else
    ISORT(jobs)=iwork(jobs)
    ITNBOPO(1)=INBOBS
  endif
  iodate(jobs)=int(ZDATALOC(jobs,1))
  iotime(jobs)=int(ZDATALOC(jobs,8))
enddo
do jobs=1,INBOBS
  ZDATALOC(jobs,1)=iodate(ISORT(jobs)) ! reorganisation nb niveaux
  ZDATALOC(jobs,5)=itslot(ISORT(jobs))
  ZDATALOC(jobs,8)=iotime(ISORT(jobs)) ! reorganisation pool
  ZDATALOC(jobs,9)=itnbwag(ISORT(jobs)) 
enddo

END SUBROUTINE batodb_obsort
