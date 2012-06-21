      SUBROUTINE bufr_form_explist(log_io, 
     $     num_cmplist, new_bufrnobs,
     $     BUFR_OUTPUT_CMPLIST,
     $     nobs_from_bufr)


      USE YOMSEQNO,  ONLY : NSEQNO_OBSORT
      USE YOMSIZEOF, ONLY : SIZEOF_INT

      implicit none

      integer, intent(in) :: log_io
      integer, intent(in) :: num_cmplist, new_bufrnobs
      integer, intent(in) :: 
     $     BUFR_OUTPUT_CMPLIST(num_cmplist, new_bufrnobs)
      integer, intent(out):: nobs_from_bufr

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "memory_usage.h"
#include "allocate_msg.h"
#include "freemem_obsort.h"
      END INTERFACE

      integer j, jj, k, nobs, obs_seqno
      integer, allocatable :: TMP_LIST(:)

c--   Find out number of CMA-reports/obs.

      nobs_from_bufr = 0
      do j=1,new_bufrnobs
         nobs           = BUFR_OUTPUT_CMPLIST(2,j)
         nobs_from_bufr = nobs_from_bufr + nobs
      enddo

c--   Check if extension of the NSEQNO_OBSORT is needed

      if (ALLOCATED(NSEQNO_OBSORT)) then
         jj = size(NSEQNO_OBSORT)
      else
         jj = 0
      endif

c--   Extend NSEQNO_OBSORT by copying its current
c     content into the temporary array

      allocate(TMP_LIST(jj + nobs_from_bufr))
      call ALLOCATE_MSG(log_io,
     $     'TMP_LIST',sizeof_int,
     $     size(TMP_LIST),shape(TMP_LIST))

      if (ALLOCATED(NSEQNO_OBSORT)) then
         TMP_LIST(1:jj) = NSEQNO_OBSORT(:)

         CALL freemem_obsort(log_io, 'NSEQNO_OBSORT')
      endif

c--   Expand sequence numbers from compressed list into the
c     expanded list

      do j=1,new_bufrnobs 
         nobs      = BUFR_OUTPUT_CMPLIST(2,j)
         obs_seqno = BUFR_OUTPUT_CMPLIST(num_cmplist,j)

         do k=1,nobs
            jj = jj + 1
            TMP_LIST(jj) = obs_seqno + k - 1
         enddo
      enddo

c--   Move contents of the temporary array into the NSEQNO_OBSORT-array

      allocate(NSEQNO_OBSORT(size(TMP_LIST)))
      call ALLOCATE_MSG(log_io,
     $     'NSEQNO_OBSORT',sizeof_int,
     $     size(NSEQNO_OBSORT),shape(NSEQNO_OBSORT))

      NSEQNO_OBSORT(:) = TMP_LIST(:)

c--   Free temporary space

      call memory_usage(log_io,'TMP_LIST',
     $     -size(TMP_LIST),sizeof_int)
      DEALLOCATE(TMP_LIST)

      END SUBROUTINE bufr_form_explist


