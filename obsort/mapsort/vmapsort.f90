      SUBROUTINE vmapsort(log_io, info, retcode,
     $     obs, 
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     split_box, number_of_obs_per_box, box_weight,
     $     CMA_DDRS,
     $     cmafile_out)

      USE PARCONST , ONLY : MAXFILENAME_LEN,MAXFILES ,MIN_OBSTYPE,
     &     ten_thousand
      USE YOMKEYS  , ONLY : 
     &     JP_KEY_MAXKEY, jp_key_len, jp_key_dest_proc, jp_key_j,
     &     JP_KEY_STATID_PART1, JP_KEY_STATID_PART2
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC, MAX_MSGLEN
      USE YOMSIZEOF, ONLY : SIZEOF_REAL
      USE yomvirt  , ONLY : vnproc, vnprocA, vnprocB, is_virtual,
     &     myrrpe, nrrpes
      USE yomstdin , only : SHUFFLE_CMA, NUM_OUTPUT_FILES,
     &     SORT_DATA, RUN_TYPE, NULOUT, NUM_TIME_SLOTS, maxreplen,
     &     PRINT_NFIRST_OBS, CMA_OUTPUT
      USE PARCMA   , ONLY : JPMXOTP
      USE YOMCMA   , ONLY : NMXDDRS
      USE strhandler, only: expand_string

      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode

      integer,       intent(inout)   :: obs(:,:)
      real,          intent(in)      :: CMA_INPUT_ARRAY(:)
      integer,       intent(in)      :: CMA_INPUT_PTR(:)
      integer,       intent(in)      :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer,       intent(in)      ::  
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,          intent(in)      ::    
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,          intent(inout)   :: CMA_DDRS(:,0:)
      character(len=*), intent(in), optional :: cmafile_out
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "allocate_msg.h"
#include "write_cma.h"
#include "update_ddr.h"
#include "vcma_traffic_info.h"
#include "vcma_shuffle.h"
#include "memory_usage.h"
#include "ifs_write.h"
#include "print_obs.h"
#include "optimal_msglen.h"
#include "write_obsmap.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "real_global.h"
      END INTERFACE

c-----------------------------------------------------------------------
c**   Variable declarations

      integer, parameter :: max_obstype = JPMXOTP
      integer ddrlength
      integer cmalength, cmanobs
      integer  new_cmalength,  new_cmanobs
      integer inew_cmalength, inew_cmanobs
      integer dim1_obs, global_nobs
      integer kmax_msglen, size_per_item, iflag
      integer max_report_len, max_ddrs
      integer proposed_len, old_len
      integer mype, j, k, dest_proc
      integer nobs, lencma, idx

c-----------------------------------------------------------------------
c**   Allocatable arrays

      real, allocatable :: CMA_OUTPUT_ARRAY(:)

c-----------------------------------------------------------------------
c**   Automatic arrays

      real local_DDR(size(CMA_DDRS,dim=1))
      integer CMAPTR(nrrpes), CMALEN(nrrpes), NUMOBS(nrrpes)
      integer  SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
      integer  RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
      character(len=MAXFILENAME_LEN) outfile(vnproc)
      character(len=11) title(11)
      logical is_hollerith(11)

      if (myproc == 1) write(NULOUT,*)'=== VMAPSORT ==='

c-----------------------------------------------------------------------
c**   Initialize some variables

      info(:) = 0
      retcode = 0
      cmalength  = size(CMA_INPUT_ARRAY)
      cmanobs    = size(CMA_INPUT_PTR)
      dim1_obs = size(obs, dim=1)
      global_nobs = size(obs, dim=2)
      new_cmalength = 0
      new_cmanobs   = 0
      ddrlength = size(CMA_DDRS, dim=1)
      max_report_len = 0
      max_ddrs = NMXDDRS

      if (RUN_TYPE /= 2) then
         retcode = -1
         goto 1998
      endif

c-----------------------------------------------------------------------
c**   Expand output CMA-filenames in a round-robin fashion to get rid 
c     of '%':s etc.

      if (NUM_OUTPUT_FILES > 0 .and. present(cmafile_out)) then
         idx = index(cmafile_out,'.')
         if (idx > 0) then
            outfile(:) = trim(adjustl(cmafile_out(1:idx)))//'%s'
         else
            outfile(:) = trim(adjustl(cmafile_out))//'.%s'
         endif
         NUM_OUTPUT_FILES = 1
      else
         NUM_OUTPUT_FILES = 0
      endif

      if (NUM_OUTPUT_FILES > 0) then
         CALL expand_string(
     $        myproc, vnproc,
     $        0, 0, 
     $        outfile)
      endif

c-----------------------------------------------------------------------
c**   Calculate size of the new local CMA and number of obs.
c     Get also information how many messages are to be sent between
c     each processor pair in turn

      CALL vcma_traffic_info(
     $     log_io,
     $     obs, dim1_obs, global_nobs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)

c-----------------------------------------------------------------------
c**   Print some obs to stdout after CMA_TRAFFIC_INFO

      title(:) = ' '
      is_hollerith(:) = .FALSE.

      title(1) = '   Latitude'
      title(2) = '  Longitude'
      title(3) = 'Seqno+TSLOT'
      title(4) = 'Owner proc.'
      title(5) = 'Dest. proc.'
      title(6) = 'CMA-pointer'
      title(7) = 'Report len.'
      title(8) = '    Obstype'

      if (jp_key_j > 0) title(jp_key_j) = '  J-pointer'

      if (jp_key_statid_part1 > 0) then
         title(jp_key_statid_part1) = '  SID-part1' 
         is_hollerith(jp_key_statid_part1:jp_key_statid_part1) = .TRUE.
      endif

      if (jp_key_statid_part2 > 0) then
         title(jp_key_statid_part2) = '  SID-part2' 
         is_hollerith(jp_key_statid_part2:jp_key_statid_part2) = .TRUE.
      endif

      CALL print_obs(log_io, PRINT_NFIRST_OBS,
     $     '*** After mods made in VCMA_TRAFFIC_INFO ***',
     $     obs, dim1_obs, global_nobs,
     $     title, is_hollerith)

c-----------------------------------------------------------------------
c**   Initialize the "round-robin" -related arrays

      do j=1,nrrpes
         mype = myrrpe(j)
         lencma = 0
         nobs = 0
         do k=1,global_nobs
            dest_proc = obs(jp_key_dest_proc,k)
            if (dest_proc == mype) then
               lencma = lencma + obs(jp_key_len,k)
               nobs = nobs + 1
            endif
         enddo
         cmalen(j) = lencma
         numobs(j) = nobs
      enddo

      cmaptr(1) = 0
      do j=2,nrrpes
         cmaptr(j) = cmaptr(j-1) + cmalen(j-1)
      enddo

      inew_cmalength = sum(cmalen(:))
      inew_cmanobs   = sum(numobs(:))

      if (inew_cmalength /= new_cmalength .or.
     $    inew_cmanobs   /= new_cmanobs) then
         write(log_io,*)
     $   '*** Error in VMAPSORT: New CMA-length/# of obs. mismatch'
         write(log_io,*)
     $        ' new_cmalength = ', new_cmalength
         write(log_io,*)
     $        'inew_cmalength = ',inew_cmalength
         write(log_io,*)
     $        ' new_cmanobs = ', new_cmanobs
         write(log_io,*)
     $        'inew_cmanobs = ',inew_cmanobs
         call endrun
      endif

c-----------------------------------------------------------------------
c**   Write information for IFS purposes to aid its obs. memory alloc

      CALL ifs_write(
     $     log_io,
     $     min_obstype, max_obstype,
     $     obs, dim1_obs, global_nobs,
     $     split_box, number_of_obs_per_box,
     $     box_weight)

c-----------------------------------------------------------------------
c**   Check whether sorting is bypassed completely

      if (.not. SORT_DATA) then
         write(log_io,*)
     $        '*** Warning in VMAPSORT: Shuffling will be '//
     $        'completely bypassed'
         SHUFFLE_CMA  = .FALSE.
      endif

c-----------------------------------------------------------------------
c**   Allocate memory for CMA-data to be received

      size_per_item = sizeof_real
      ALLOCATE(CMA_OUTPUT_ARRAY(new_cmalength))

      call ALLOCATE_MSG(log_io,
     $     'CMA_OUTPUT_ARRAY',size_per_item,
     $     size(CMA_OUTPUT_ARRAY),shape(CMA_OUTPUT_ARRAY))

c-----------------------------------------------------------------------
c**   Shuffle CMA-data

      if (SHUFFLE_CMA) then
         proposed_len = 
     $        ((new_cmalength + nproc - 1) / nproc ) * sizeof_real

         CALL optimal_msglen(log_io,
     $        MAX_MSGLEN, proposed_len,
     $        old_len)
         
         kmax_msglen = MAX_MSGLEN/sizeof_real
         
         CALL vcma_shuffle(
     $        log_io,
     $        kmax_msglen,
     $        1, NUM_TIME_SLOTS,
     $        obs, dim1_obs, global_nobs,
     $        cmalength, cmanobs,
     $        CMA_INPUT_ARRAY,
     $        SEND_TRAFFIC, RECV_TRAFFIC,
     $        new_cmalength, new_cmanobs,
     $        CMA_OUTPUT_ARRAY,
     $        cmaptr, cmalen)
         
         MAX_MSGLEN = old_len
      else
         write(log_io,*)
     $        '*** Warning in VMAPSORT: Shuffling of CMA-data '//
     $        'is bypassed, since SHUFFLE_CMA was set to FALSE.'
      endif

c-----------------------------------------------------------------------
c**   Write out OBSMAP (PE#1 only) and CMA-data

      if (SHUFFLE_CMA .and. NUM_OUTPUT_FILES > 0) then
         local_DDR(:) = 0
         if (myproc == 1) local_DDR(:) = CMA_DDRS(:,1)
         CALL global('SUM', log_io, local_DDR, size(local_DDR), -1)

         CALL write_obsmap(log_io, obs, dim1_obs, global_nobs,
     $        local_DDR)

         do j=1,nrrpes
            mype = myrrpe(j)
            CMA_OUTPUT(1) = outfile(mype)

            write(log_io,*)
     $           'VMAPSORT: Writing CMA-file#',j,' of ',
     $           nrrpes,' : "'//trim(adjustl(CMA_OUTPUT(1)))//'"'

            CMA_DDRS(:,1) = local_DDR(:)

            CALL update_ddr(
     $           log_io,
     $           .TRUE.,        ! The existing timeslot data has to be altered
     $           ddrlength,
     $           cmalen(j), numobs(j),
     $           CMA_DDRS, 
     $           CMA_OUTPUT_ARRAY(cmaptr(j)+1:cmaptr(j)+cmalen(j)),
     $           mype)
            
            max_report_len = max(max_report_len, maxreplen)
            
            CALL write_cma(
     $           log_io, 
     $           ddrlength,
     $           cmalen(j),
     $           CMA_DDRS,
     $           CMA_OUTPUT_ARRAY(cmaptr(j)+1:cmaptr(j)+cmalen(j)))

         enddo
      else
         write(log_io,*) 
     $   '*** Warning in VMAPSORT: No output CMA-files requested'
         write(log_io,*) '  SHUFFLE_CMA      = ',SHUFFLE_CMA
         write(log_io,*) '  NUM_OUTPUT_FILES = ',NUM_OUTPUT_FILES
      endif

c-----------------------------------------------------------------------
c**   Release memory allocated by the CMA data structures

      if (allocated(CMA_OUTPUT_ARRAY))  then
         call memory_usage(log_io,'CMA_OUTPUT_ARRAY',
     $        -size(CMA_OUTPUT_ARRAY),sizeof_real)
         DEALLOCATE(CMA_OUTPUT_ARRAY)
      endif

 1998 continue

c-----------------------------------------------------------------------
c**   Fill the info vector

      iflag = 0

      info(1) = iflag
      info(2) = 0
      info(3) = 0
      info(4) = new_cmanobs
      info(5) = new_cmalength
      info(6) = max_ddrs
      info(7) = ddrlength
      info(8) = max_report_len

      END SUBROUTINE vmapsort
