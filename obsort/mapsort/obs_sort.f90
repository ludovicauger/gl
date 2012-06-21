      SUBROUTINE obs_sort(
     $     log_io,
     $     min_obstype_used, max_obstype_used,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, max_number_of_obs,
     $     split_box, number_of_obs_per_box,
     $     box_weight)


      USE PARCONST , ONLY : MAXFILENAME_LEN,THOUSAND ,TEN_THOUSAND,
     &            ONE_MILLION,JP_BIGNUM,NW_LAT   ,NW_LON   ,SE_LAT   ,
     &            SE_LON
      USE YOMSTDIN , ONLY : NULOUT   ,DUPLICATE_CHECK,TIMECLUSTER_CHECK,
     &            NUM_TIME_SLOTS,TIME_INIT_YYYYMMDD,TIME_INIT_HHMMSS,
     &            PRINT_NFIRST_OBS,TSCALE
      USE YOMPARALLEL, ONLY : MYPROC   ,MYPROCA  ,MYPROCB , 
     &            nprocA, nprocB,COLLECT_NODE
      USE YOMKEYS  , ONLY : JP_KEY_LAT,JP_KEY_LON,JP_KEY_SEQNO,
     &            JP_KEY_PROC,JP_KEY_TIME,JP_KEY_OBSTYPE,
     &            JP_KEY_OBS_SUBTYPE,JP_KEY_STATID_PART1,
     &            JP_KEY_STATID_PART2, JP_KEY_J,
     &            jp_key_owner_proc, jp_key_dest_proc
      USE YOMPER   , ONLY : PER_TSLOT,PER_TSLOT_OBSTYPE,
     &            PER_TSLOT_OBSTYPE_LOCAL,TIME_SLOT_YYYYMMDD,
     &            TIME_SLOT_HHMMSS,TIME_SLOT_WEIGHT,
     &            TIME_SLOT_PART_CORNERS
      USE YOMWT    , ONLY : LWTINDEP, NWTMETHOD
      use yomnumc  , only : NMDI 
      USE strhandler, only : expand_string
      USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB, is_virtual
      USE ecsort   , ONLY : keysort, sorting_method

      implicit none

      integer, intent(in)    :: log_io
      integer, intent(in)    :: min_obstype_used, max_obstype_used
      integer, intent(in)    :: dim1_obs, max_number_of_obs, k_obs
      integer, intent(in)    :: cmanobs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(out)   :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer, intent(out)   ::
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,    intent(out)   :: 
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "print_obs.h"
#include "globe_split.h"
#include "print_split.h"
#include "ref_time.h"
#include "check_duplicates.h"
      END INTERFACE

      INTERFACE COLLECT
#include "int_collect.h"
      END INTERFACE

      integer error_code, i, j, k, key, isum, i_obs, t
      integer tslot, tstamp, number_of_obs
      integer owner_proc, dest_proc, obstype
      integer jj, kupdated, proc_entry, nn
      integer refLAT, refLON, refSID1, refSID2, refOBSTYPE

c-----------------------------------------------------------------------
c**   Automatic arrays
      character(len=11) title(11)
      logical is_hollerith(11)
      integer timestamp(NUM_TIME_SLOTS)
      logical duplicates_exist
      character*11 chnum
      integer kk, obs_type, root
      integer init_ref_time, obs_ref_time, tmp_time
      character(len=MAXFILENAME_LEN) filename(1)
      integer obstmp(dim1_obs,3)
      integer mkey(2)
      integer local_number_of_obs_per_box(vnprocA,vnprocB)
      real    local_box_weight(vnprocA,vnprocB)

      integer psj, psjj, ps_grps
      integer, allocatable :: ps_obstype(:), ps_len(:)

#include "timerdefs.h"

      t1 = iusrcl()

      if (myproc == 1) write(NULOUT,*)'=== OBS_SORT ==='

c-----------------------------------------------------------------------
c**   Set number of obs

      number_of_obs = cmanobs

c-----------------------------------------------------------------------
c
c*    Set reference time and change obs-array
c

c*    Scale latitudes and longitudes so that the origin is at 
c     (North Pole, Greenwich) 
c     i.e. the origin of the parallel computation in IFS

      do kk=1,number_of_obs
         k = k_obs + kk
c---  Latitude starts from north pole and is over the range [0..180] x million
c     LAT = +90 maps to   0
c     LAT =   0 maps to  90
c     LAT = -90 maps to 180
         obs(jp_key_lat,k) = 90*one_million - obs(jp_key_lat,k)

c---  Longitude starts from Greenwich and is over the range [0..360] x million
c     LON =    0 maps to   0
c     LON =  180 maps to 180
c     LON = -179 maps to 181 (for example)
         obs(jp_key_lon,k) = mod(obs(jp_key_lon,k) + 360*one_million,
     $                           360*one_million)
      enddo

c-----------------------------------------------------------------------
c
c*    Print snapshot of (local) obs-headers
c

      title(:) = ' '
      is_hollerith(:) = .FALSE.

      title(1) = '   Latitude'
      title(2) = '  Longitude'
      title(3) = ' Sequence #'
      title(4) = 'WT+owner PE'
      title(5) = 'Refer. time'
      title(6) = 'CMA-pointer'
      title(7) = 'Rep. length'
      title(8) = ' Obstype(s)'

      if (jp_key_j > 0) title(jp_key_j) = '  J-pointer'

      if (jp_key_statid_part1 > 0) then
         title(jp_key_statid_part1) = '  SID-part1' 
         is_hollerith(jp_key_statid_part1:jp_key_statid_part1) = .TRUE.
      endif

      if (jp_key_statid_part2 > 0) then
         title(jp_key_statid_part2) = '  SID-part2' 
         is_hollerith(jp_key_statid_part2:jp_key_statid_part2) = .TRUE.
      endif

      CALL print_obs(
     $     log_io, PRINT_NFIRST_OBS,
     $     '*** After initial modifications ***',
     $     obs(1,k_obs+1),dim1_obs,number_of_obs,
     $     title, is_hollerith)

c-----------------------------------------------------------------------
c
c*    The message passing phase: Combine the local OBS-tables
c     After this the OBS-table will be in the TIME-order and 
c     exactly in the same order in each processor
c

      root = -1

      write(log_io,*)'OBS_SORT:  number_of_obs[in]=',number_of_obs

      CALL collect(log_io, 
     $     obs, dim1_obs, max_number_of_obs,
     $     k_obs, number_of_obs,
     $     root)

      write(log_io,*)'OBS_SORT: number_of_obs[out]=',number_of_obs

      if (number_of_obs /= max_number_of_obs) then
         write(log_io,*)
     $   "*** Error in OBS_SORT: # of obs. & max. # of obs. don't agree"
         write(log_io,*)"     # of obs. =",number_of_obs
         write(log_io,*)"max. # of obs. =",max_number_of_obs
         call endrun
      endif

c-----------------------------------------------------------------------
c
c**   Sort OBS-table with respect to time, lat, lon and sequence number
c

      mkey(1) = jp_key_time
      mkey(2) = jp_key_seqno
      CALL keysort(error_code, obs, max_number_of_obs,
     $             multikey=mkey(1:2), transposed=.TRUE.)

      CALL print_obs(log_io, 
     $     PRINT_NFIRST_OBS,
     $     '*** After GLOBAL COLLECT (key=[time,seqno]) ***',
     $     obs,dim1_obs,max_number_of_obs,
     $     title, is_hollerith)

c-----------------------------------------------------------------------
c
c*    Find out in which time slot the OBS belong to 
c     (OBS are now in time order)
c

c..   Original coding (before 5/1/1997)
c         do tslot=1,NUM_TIME_SLOTS
c            timestamp(tslot) = tslot * TIME_DELTA_4DVAR
c         enddo

c..   Time stamp values are taken from the arrays
c     TIME_SLOT_YYYYMMDD(:) and TIME_SLOT_HHMMSS(:).
c     These can initially be user defined (TIME_DELTA_4DVAR < 0) or
c     values can be generated in the routine GEN_TIMESLOT_DATA,
c     or they are taken from the DDR#1

      timestamp(:) = 0

      CALL ref_time(
     $     TIME_INIT_YYYYMMDD, 
     $     TIME_INIT_HHMMSS,
     $     init_ref_time)

      do tslot=1,NUM_TIME_SLOTS
         CALL ref_time(
     $        TIME_SLOT_YYYYMMDD(tslot), 
     $        TIME_SLOT_HHMMSS(tslot), 
     $        tmp_time)
         timestamp(tslot) = tmp_time - init_ref_time
      enddo

c-----------------------------------------------------------------------
c
c*    Determine number of digits in the largest
c     time slot sequence number to get the corresponding
c     next largest power-of-ten multiplier (TSCALE)
c

      TSCALE = log10(dble(max(1,NUM_TIME_SLOTS))) + 1
      TSCALE = 10**TSCALE
      write(log_io,*)'OBS_SORT: TSCALE=',TSCALE

c-----------------------------------------------------------------------
c
c*    Determine # of obs per time slot
c

      PER_TSLOT(2,:) = 0
      PER_TSLOT_OBSTYPE(:,:) = 0

      tslot = 1
      tstamp = timestamp(tslot)
      do k=1,number_of_obs
         obs_ref_time = obs(jp_key_time,k)
         do while (tslot < NUM_TIME_SLOTS .and. obs_ref_time > tstamp) 
            tslot = tslot + 1
            tstamp = timestamp(tslot)
         end do
         obs_ref_time = obs_ref_time*TSCALE + tslot
         obs(jp_key_time,k) = obs_ref_time
         PER_TSLOT(2,tslot) = PER_TSLOT(2,tslot) + 1
         obs_type = obs(jp_key_obs_subtype,k)/ten_thousand
         PER_TSLOT_OBSTYPE(obs_type,tslot) = 
     $   PER_TSLOT_OBSTYPE(obs_type,tslot) + 1
      enddo

      write(log_io,*)'OBS_SORT: # of time slots=',NUM_TIME_SLOTS
      write(log_io,*)'# of obs. in each time slot:'
      write(log_io,'(1x,a10,2x,a15,2x,a9)')
     $     ' ','Daytime @ start',
     $     'Timestamp'
      write(log_io,'((1x,10x,2x,i8.8,":",i6.6,
     $     2x,i9))')
     $     TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS,
     $     0
      write(log_io,'(1x,a10,2x,a15,2x,a9,2x,a12,2x,a12)')
     $     'Timeslot#','Daytime @ end  ',
     $     'Timestamp','No. of obs.','Total'
      write(log_io,'((1x,i10,2x,i8.8,":",i6.6,
     $     2x,i9,2x,i12,2x,i12))')
     $     (tslot,
     $     TIME_SLOT_YYYYMMDD(tslot), TIME_SLOT_HHMMSS(tslot),
     $     timestamp(tslot),
     $     PER_TSLOT(2,tslot), sum(PER_TSLOT(2,:tslot)),
     $     tslot=1,NUM_TIME_SLOTS)

      write(log_io,*)'OBS_SORT: Breakdown per obstype and timeslot'

      write(log_io,9001)
     $     'Obstype#','Timeslot(s)',
     $     (tslot,tslot=1,NUM_TIME_SLOTS)
 9001 format(1x,a10,1x,a15,:,/,(12x,7i9))

      do j=min_obstype_used,max_obstype_used
         isum = sum(PER_TSLOT_OBSTYPE(j,:))
         if (isum > 0) then
            write(log_io,9002) 
     $           j,(PER_TSLOT_OBSTYPE(j,tslot),tslot=1,NUM_TIME_SLOTS)
         endif
 9002    format(7x,i4,1x,7i9,:,/,(12x,7i9))
      enddo
      write(log_io,9002) 
     $     jp_bignum, 
     $     (sum(PER_TSLOT_OBSTYPE(:,tslot)),tslot=1,NUM_TIME_SLOTS)

      title(5) = 'Ref.t+TSLOT'

      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     '*** After TIME-slotting ***',
     $     obs,dim1_obs,number_of_obs,
     $     title, is_hollerith)

c************************************
c***  Loop over the time slots#1  ***
c************************************

      title(4) = 'Owner+Dest.'

      k = 1
      do tslot = 1,NUM_TIME_SLOTS

         split_box(:,:,:,tslot) = 0
         number_of_obs_per_box(:,:,tslot) = 0
         box_weight(:,:,tslot)  = 0

         number_of_obs = PER_TSLOT(2,tslot)

         write(log_io,
     $        '(/,1x,a,i4,a,i12,a,i8.8,":",i6.6)')
     $        '=== BEGIN Timeslot #',tslot,'; tstamp = ',
     $        timestamp(tslot),', ending at ',
     $        TIME_SLOT_YYYYMMDD(tslot), TIME_SLOT_HHMMSS(tslot)
         write(log_io,'(1x,a,i12)')
     $        '    Starting address to OBS-table :',k

         write(chnum,'(i11)') tslot

c
c**   Sort partial OBS-table with respect to obs. sequence number
c
!         key = jp_key_seqno
!         CALL keysort(error_code, obs(:,k:k+number_of_obs-1), 
!     $                number_of_obs, key=key,
!     $                transposed=.TRUE.)

c
c**   Check duplicates if requested
c

         if (DUPLICATE_CHECK) then
            key = jp_key_seqno
            CALL check_duplicates(log_io,
     $           'Timeslot #'//trim(adjustl(chnum)), key,
     $           obs(1,k), dim1_obs, number_of_obs,
     $           duplicates_exist)
            if (duplicates_exist) CALL endrun
         endif

c
c***  Print some obs BEFORE split
c
         CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $        '=== TIME-slot#'//trim(adjustl(chnum))//' [1] ===',
     $        obs(1,k),dim1_obs,number_of_obs,
     $        title, is_hollerith)

c
c***  Split globe into the regions
c

         if (.not. LWTINDEP) then
c
c***  Conventional case: All obs. types in one go based on their weights
c

            if (number_of_obs > 0) then
               CALL globe_split(log_io, 
     I              min_obstype_used,max_obstype_used,
     B              obs(1,k), dim1_obs, number_of_obs,
     O              split_box(1,1,1,tslot), 
     O              number_of_obs_per_box(1,1,tslot),
     O              box_weight(1,1,tslot))
            endif

         else
c
c***  Special case: Apply geographical sort for each obs. type present
c

c
c**   Sort partial OBS-table with respect to observation type
c
            key = jp_key_obstype
            CALL keysort(error_code,
     $           obs(:,k:k+number_of_obs-1),number_of_obs,
     $           key=key, transposed=.TRUE.)

            jj = 0
            do j=min_obstype_used,max_obstype_used
               nn = PER_TSLOT_OBSTYPE(j,tslot)

               if (nn > 0) then
                  if (j == 7 .and. NWTMETHOD == 107) then
c     "ps" stands for "pseudo"
                     allocate(ps_obstype(nn))

!                     write(log_io,*)
!     $                    '$$$ ps_obstype allocated @ j=7, nn=',nn
                     ps_obstype(:) = 
     $               obs(jp_key_obstype,k+jj:k+jj+nn-1)

!                     write(log_io,'((1x,i10,2x,i10))') 
!     $                    (psj,ps_obstype(psj),psj=1,nn)
                     ps_grps = 1
                     do psj=2,nn
                        if ( ps_obstype(psj) /= 
     $                       ps_obstype(psj-1) ) then
                           ps_grps = ps_grps + 1
                        endif
                     enddo

                     allocate(ps_len(ps_grps))

!                     write(log_io,*) 
!     $                    '$$$ ps_len allocated, ps_grps=',ps_grps
                     ps_len(:) = 0
                     ps_len(1) = 1
                     ps_grps = 1
                     do psj=2,nn
                        if ( ps_obstype(psj) /= 
     $                       ps_obstype(psj-1) ) then
                           ps_grps = ps_grps + 1
                        endif
                        ps_len(ps_grps) = ps_len(ps_grps) + 1
                     enddo

!                     write(log_io,'((1x,i10,2x,i10))') 
!     $                    (psj,ps_len(psj),psj=1,ps_grps)
                     psjj = 0
                     do psj=1,ps_grps
!                        write(log_io,'(1x,a,i10,2x,a,2x,2i10)')
!     $                       'Group#',psj,', ps_len, psjj=',
!     $                       ps_len(psj),psjj
                        CALL globe_split(log_io, 
     I                       ps_obstype(psjj+1), ps_obstype(psjj+1),
     B                       obs(1,k+jj+psjj), dim1_obs, ps_len(psj),
     O                       split_box(1,1,1,tslot), 
     O                       local_number_of_obs_per_box,
     O                       local_box_weight)

                        number_of_obs_per_box(:,:,tslot) = 
     $                  number_of_obs_per_box(:,:,tslot) + 
     $                       local_number_of_obs_per_box(:,:)
                        box_weight(:,:,tslot) = 
     $                  box_weight(:,:,tslot) + local_box_weight(:,:)

                        psjj = psjj + ps_len(psj)
                     enddo

!                     write(log_io,*)'>> psjj=',psjj
!                     call flush(log_io)
                     deallocate(ps_len)
                     deallocate(ps_obstype)
                  else
                     CALL globe_split(log_io, 
     I                    j,j,
     B                    obs(1,k+jj), dim1_obs, nn,
     O                    split_box(1,1,1,tslot), 
     O                    local_number_of_obs_per_box,
     O                    local_box_weight)
                     
                     number_of_obs_per_box(:,:,tslot) = 
     $               number_of_obs_per_box(:,:,tslot) + 
     $                    local_number_of_obs_per_box(:,:)
                     box_weight(:,:,tslot) = 
     $               box_weight(:,:,tslot) + local_box_weight(:,:)
                  endif
               endif

               jj = jj + nn
            enddo

         endif

c
c***  Print some obs AFTER split
c
         CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $        '=== TIME-slot#'//trim(adjustl(chnum))//' [2] ===',
     $        obs(1,k),dim1_obs,number_of_obs,
     $        title, is_hollerith)

c
c*    Print obs headers per timeslot
c         
         CALL print_split(log_io,
     I        'Splitting', tslot,
     I        obs(1,k), dim1_obs, number_of_obs,
     I        split_box(1,1,1,tslot), 
     I        number_of_obs_per_box(1,1,tslot),
     I        box_weight(1,1,tslot))

         write(log_io,'(/,1x,a,i4)')
     $        '=== END Timeslot #',tslot

c
c*    Move pointer to the next OBS-set
c
         k = k + number_of_obs

      enddo

c************************************
c***  Loop over the time slots#2  ***
c************************************

c
c**   Perform timecluster check
c

      if (TIMECLUSTER_CHECK .and. NUM_TIME_SLOTS > 1) then

         write(log_io,*) '*** Performing 4D-VAR timecluster check ...'

         k = 0

         do tslot = 1,NUM_TIME_SLOTS-1

            number_of_obs = PER_TSLOT(2,tslot)

c
c*    Check the existence of the same LAT, LON, and STATID entries
c     in the OBS-table for timeslots [tslot+1 ... NUM_TIME_SLOTS].
c     These entries are measurements from the same station, but on
c     different timeslot.
c     Make sure that they end up in the same destination
c     processor as in the timeslot "tslot".
c     Since we essentially have to check ALL OBS-entries beyond
c     current timeslot "tslot", we don't have to loop over the
c     timeslots [tslot+1 ... NUM_TIME_SLOTS], but use instead 
c     a superloop from the begining of the "tslot+1" till
c     global number of obs -- "max_number_of_obs".
c
            
            write(log_io,'(1x,a,i3,a,i8,a)')
     $           '-- Timeslot#',tslot,
     $           ': ',number_of_obs,' observations '//
     $           ' will be scanned for timeclusters.'
            
            kupdated = 0
            
            do j=k+1,k+number_of_obs
               
               obstmp(:,1) = obs(:,j)
               
               refLAT  = obs(jp_key_lat, j)
               refLON  = obs(jp_key_lon, j)
               refSID1 = obs(jp_key_statid_part1, j)
               refSID2 = obs(jp_key_statid_part2, j)
               refOBSTYPE = obs(jp_key_obstype, j)
               
               proc_entry = obs(jp_key_proc, j)
               dest_proc  = mod(proc_entry,ten_thousand)
               
               do jj=k+number_of_obs+1,max_number_of_obs
                  if ( refSID2 == obs(jp_key_statid_part2, jj) .and.
     $                 refLAT  == obs(jp_key_lat, jj) .and.
     $                 refLON  == obs(jp_key_lon, jj) .and.
     $                 refSID1 == obs(jp_key_statid_part1, jj) .and.
     $                 refOBSTYPE == obs(jp_key_obstype, jj) )  then
                     
                     if (proc_entry /= obs(jp_key_proc, jj)) then
c--   Found and has even different proc. entry field than the reference
c     ==> update the jj'th "jp_key_proc" entry in the OBS-table
                        
                        obstmp(:,2) = obs(:,jj)
                        
                        owner_proc = obs(jp_key_proc,jj)/ten_thousand
                        
                        obs(jp_key_proc,jj) =
     $                       owner_proc * ten_thousand + dest_proc
                        
                        obstmp(:,3) = obs(:,jj)
                        
                        write(log_io,*)
     $                       'Destination proc. status in '//
     $                       'OBS-table entry#',
     $                       jj,' has been updated.'
                        
                        CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $                       'Row#1:reference, #2:before update, '//
     $                       '#3:after update : ',
     $                       obstmp,dim1_obs,size(obstmp, dim=2),
     $                       title, is_hollerith)
                        
                        kupdated = kupdated + 1
                        
                     endif      ! if (proc_entry /= obs(jp_key_proc, jj))
                  endif

               enddo

            enddo               ! do j=k+1,k+number_of_obs

            write(log_io,'(1x,a,i8,a,i3,a,i3,a)')
     $           '   Total ',kupdated,' entries updated from '//
     $           'the subsequent timeslots [',
     $           tslot+1,' ...',NUM_TIME_SLOTS,' ]'

c
c*    Move pointer to the next OBS-set
c
            k = k + number_of_obs
               
         enddo                  ! do tslot = 1,NUM_TIME_SLOTS-1
      endif                     ! if (TIMECLUSTER_CHECK .and. NUM_TIME_SLOTS > 1)

c************************************
c***  Loop over the time slots#3  ***
c************************************

c
c**   Miscellaneous updates
c

      PER_TSLOT_OBSTYPE_LOCAL(:,:) = 0

      k = 0
      do tslot = 1,NUM_TIME_SLOTS

         number_of_obs = PER_TSLOT(2,tslot)

c
c*    Calculate how many particular obs. types per local proc., per timeslot
c

         do j=k+1,k+number_of_obs
            dest_proc = mod(obs(jp_key_proc,j),ten_thousand)
            obstype   = obs(jp_key_obstype,j)/ten_thousand
            if (dest_proc == myproc) then
               PER_TSLOT_OBSTYPE_LOCAL(obstype, tslot) =
     $         PER_TSLOT_OBSTYPE_LOCAL(obstype, tslot) + 1
            endif
         enddo

c
c***  Update local TIME_SLOT_WEIGHT for DDR#1 purposes
c     Update local TIME_SLOT_PART_CORNERS for DDR#1 purposes
c

         if (.not. is_virtual) then

            TIME_SLOT_WEIGHT(tslot) = 
     $           int(box_weight(myprocA, myprocB, tslot))

            TIME_SLOT_PART_CORNERS(NW_lat, tslot) = 
     $           90*thousand -
     $           split_box(NW_lat, myprocA, myprocB, tslot)/thousand

            TIME_SLOT_PART_CORNERS(NW_lon, tslot) = 
     $           split_box(NW_lon, myprocA, myprocB, tslot)/thousand

            TIME_SLOT_PART_CORNERS(SE_lat, tslot) = 
     $           90*thousand -
     $           split_box(SE_lat, myprocA, myprocB, tslot)/thousand

            TIME_SLOT_PART_CORNERS(SE_lon, tslot) = 
     $           split_box(SE_lon, myprocA, myprocB, tslot)/thousand

         else
            TIME_SLOT_WEIGHT(tslot) = NMDI
            TIME_SLOT_PART_CORNERS(NW_lat, tslot) = NMDI
            TIME_SLOT_PART_CORNERS(NW_lon, tslot) = NMDI
            TIME_SLOT_PART_CORNERS(SE_lat, tslot) = NMDI
            TIME_SLOT_PART_CORNERS(SE_lon, tslot) = NMDI
         endif

c
c*    Move pointer to the next OBS-set
c
         k = k + number_of_obs

      enddo

      do k=1,max_number_of_obs
         owner_proc = obs(jp_key_proc,k)/ten_thousand
         dest_proc  = mod(obs(jp_key_proc,k),ten_thousand)
         t          = mod(obs(jp_key_time,k),TSCALE)
         
         if (COLLECT_NODE > 0) dest_proc = COLLECT_NODE
            
c**   Store TIMESLOT-info effectively in "jp_key_seqno" by shifting
c     the sequence number by TSCALE
         
         obs(jp_key_seqno, k) = obs(jp_key_seqno, k) * TSCALE + t

c**   Overwrite effectively the locations at "jp_key_proc" & "jp_key_time"
c     (aliased to "jp_key_owner_proc" & "jp_key_dest_proc" in init_common())
c     by "owner_proc" & "dest_proc" to improve the cache performance
c     in routine "cma_copy_buffer" and "bufr_copy_buffer"

         obs(jp_key_owner_proc,k) = owner_proc
         obs(jp_key_dest_proc ,k) = dest_proc
      enddo

c**   Don't forget to re-assign a new value for "jp_key_time" since it now
c     refers to "jp_key_seqno"

      jp_key_time = jp_key_seqno
      

      t2 = iusrcl()
      write(log_io,9000)'OBS_SORT'    , timediff(t1,t2)

      if (myproc == 1) 
     $write(NULOUT,9000)'=== OBS_SORT', timediff(t1,t2)

      END SUBROUTINE obs_sort
