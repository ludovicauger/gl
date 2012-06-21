      SUBROUTINE fill_seqnolist(log_io, 
     $     list_length, bufrnobs, bufrlength,
     $     obs_seqno_offset,
     $     bufr_in)


      USE YOMSIZEOF, ONLY : SIZEOF_INT
      USE YOMSEQNO , ONLY : DIM2_CMP_SEQNO_LIST,NUM_CMP_SEQNO_LIST,
     &            CMP_SEQNO_LIST

      implicit none

      integer, intent(in)       :: log_io
      integer, intent(in)       :: 
     $     list_length, bufrnobs, bufrlength
      integer, intent(inout)    :: obs_seqno_offset
      integer, intent(in), OPTIONAL :: bufr_in(:)

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "read_bufr.h"
#include "crack_bufr_hdr.h"
#include "allocate_msg.h"
#include "freemem_obsort.h"
      END INTERFACE

      integer BUFR_INPUT_ARRAY(bufrlength)
      integer BUFR_INPUT_PTR(bufrnobs)
      integer BUFR_INPUT_LEN(bufrnobs)
      integer TMP_LIST(list_length, dim2_CMP_SEQNO_LIST)
      integer i, j, ii
      integer bufrlength_inout
      integer local_obs_seqno_offset

c--   Copy BUFR_IN, if given

      if (present(bufr_in)) then
         BUFR_INPUT_ARRAY(1:) = bufr_in(:)
      endif

c--   Read BUFR-file into the memory

      bufrlength_inout = bufrlength

      CALL read_bufr(
     $     log_io,
     $     bufrlength_inout, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN)

c--   Pick up the contents of the (compressed) sequence number list
c     gathered so far (4Dvar with possible multiple BUFRSORTs)

      ii = list_length - bufrnobs

      if (ALLOCATED(CMP_SEQNO_LIST)) then
         do j=1,dim2_CMP_SEQNO_LIST
            do i=1,ii
               TMP_LIST(i,j) = CMP_SEQNO_LIST(i,j)
            enddo
         enddo
c         TMP_LIST(1:ii,:) = CMP_SEQNO_LIST(:,:)

         CALL freemem_obsort(log_io, 'CMP_SEQNO_LIST')
      endif

c--   Crack BUFR-header to get # of CMA-obs. per BUFR-message

c--   Obsolete since 12-Jul-1996
c      ii = list_length - bufrnobs
c
c      do j=1,bufrnobs
c         CALL crack_bufr_hdr(
c     $        log_io,
c     $        BUFR_INPUT_LEN(j), BUFR_INPUT_PTR(j), 
c     $        BUFR_INPUT_ARRAY(1:bufrlength_inout),
c     $        obs_type, obs_subtype, nbodies)
c         ii = ii + 1
c         TMP_LIST(ii,1) = obs_seqno_offset + 1
c         TMP_LIST(ii,2) = obs_type
c         TMP_LIST(ii,3) = obs_subtype
c         TMP_LIST(ii,4) = nbodies
c         obs_seqno_offset = obs_seqno_offset + nbodies
c      enddo

      if (bufrnobs > 0) then
         ii = list_length - bufrnobs + 1
         
         CALL crack_bufr_hdr(
     $        log_io, bufrnobs, ii - 1,
     $        BUFR_INPUT_LEN, BUFR_INPUT_PTR, 
     $        BUFR_INPUT_ARRAY(1:bufrlength_inout),
c    (        obs_type,        obs_subtype,     nbodies        )
     $        TMP_LIST(ii:,2), TMP_LIST(ii:,3), TMP_LIST(ii:,4))


         local_obs_seqno_offset = 0
         
         ii = list_length - bufrnobs
         do j=1,bufrnobs
            ii = ii + 1
            local_obs_seqno_offset = 
     $      local_obs_seqno_offset + TMP_LIST(ii,4)
         enddo

         ii = list_length - bufrnobs + 1
         TMP_LIST(ii,1) = obs_seqno_offset + 1
         do j=2,bufrnobs
            ii = ii + 1
            TMP_LIST(ii,1) = TMP_LIST(ii-1,1) + TMP_LIST(ii-1,4)
         enddo
      
         obs_seqno_offset = obs_seqno_offset + local_obs_seqno_offset
      endif

c--   Move contents of the temporary array into the CMP_SEQNO_LIST-array

      allocate(CMP_SEQNO_LIST(list_length, dim2_CMP_SEQNO_LIST))
      call ALLOCATE_MSG(log_io,
     $     'CMP_SEQNO_LIST',sizeof_int,
     $     size(CMP_SEQNO_LIST),shape(CMP_SEQNO_LIST))

c--   Store total number of seqnos in the list now
      NUM_CMP_SEQNO_LIST = list_length

      do j=1,dim2_CMP_SEQNO_LIST
         do i=1,list_length
            CMP_SEQNO_LIST(i,j) = TMP_LIST(i,j)
         enddo
      enddo

c      CMP_SEQNO_LIST(:,:) = TMP_LIST(:,:)

      END SUBROUTINE fill_seqnolist


