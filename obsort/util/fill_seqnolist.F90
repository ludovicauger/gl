SUBROUTINE fill_seqnolist(log_io,&
     &list_length, bufrnobs, bufrlength,&
     &obs_seqno_offset,&
     &bufr_in)


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSIZEOF, ONLY : SIZEOF_INT
USE YOMSEQNO , ONLY : DIM2_CMP_SEQNO_LIST,NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST


IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)       :: log_io
INTEGER(KIND=JPIM), intent(in)       :: list_length, bufrnobs, bufrlength
INTEGER(KIND=JPIM), intent(inout)    :: obs_seqno_offset
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: bufr_in(:)



! === END OF INTERFACE BLOCK ===
INTERFACE
#include "read_bufr.h"
#include "crack_bufr_hdr.h"
#include "allocate_msg.h"
#include "freemem_obsort.h"
END INTERFACE

INTEGER(KIND=JPIM) :: BUFR_INPUT_ARRAY(bufrlength)
INTEGER(KIND=JPIM) :: BUFR_INPUT_PTR(bufrnobs)
INTEGER(KIND=JPIM) :: BUFR_INPUT_LEN(bufrnobs)
INTEGER(KIND=JPIM) :: TMP_LIST(list_length, dim2_CMP_SEQNO_LIST)
INTEGER(KIND=JPIM) :: i, j, ii
INTEGER(KIND=JPIM) :: bufrlength_inout
INTEGER(KIND=JPIM) :: local_obs_seqno_offset

!--   Copy BUFR_IN, if given

if (present(bufr_in)) then
  BUFR_INPUT_ARRAY(1:) = bufr_in(:)
endif

!--   Read BUFR-file into the memory

bufrlength_inout = bufrlength

CALL read_bufr(&
     &log_io,&
     &bufrlength_inout, bufrnobs,&
     &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN)

!--   Pick up the contents of the (compressed) sequence number list
!     gathered so far (4Dvar with possible multiple BUFRSORTs)

ii = list_length - bufrnobs

if (ALLOCATED(CMP_SEQNO_LIST)) then
  do j=1,dim2_CMP_SEQNO_LIST
    do i=1,ii
      TMP_LIST(i,j) = CMP_SEQNO_LIST(i,j)
    enddo
  enddo
!         TMP_LIST(1:ii,:) = CMP_SEQNO_LIST(:,:)

  CALL freemem_obsort(log_io, 'CMP_SEQNO_LIST')
endif

!--   Crack BUFR-header to get # of CMA-obs. per BUFR-message

!--   Obsolete since 12-Jul-1996
!      ii = list_length - bufrnobs

!      do j=1,bufrnobs
!         CALL crack_bufr_hdr(
!     $        log_io,
!     $        BUFR_INPUT_LEN(j), BUFR_INPUT_PTR(j), 
!     $        BUFR_INPUT_ARRAY(1:bufrlength_inout),
!     $        obs_type, obs_subtype, nbodies)
!         ii = ii + 1
!         TMP_LIST(ii,1) = obs_seqno_offset + 1
!         TMP_LIST(ii,2) = obs_type
!         TMP_LIST(ii,3) = obs_subtype
!         TMP_LIST(ii,4) = nbodies
!         obs_seqno_offset = obs_seqno_offset + nbodies
!      enddo

if (bufrnobs > 0) then
  ii = list_length - bufrnobs + 1

  CALL crack_bufr_hdr(&
   &log_io, bufrnobs, ii - 1,&
   &BUFR_INPUT_LEN, BUFR_INPUT_PTR, &
   &BUFR_INPUT_ARRAY(1:bufrlength_inout),&
!    (        obs_type,        obs_subtype,     nbodies        )
   &TMP_LIST(ii:,2), TMP_LIST(ii:,3), TMP_LIST(ii:,4))


  local_obs_seqno_offset = 0

  ii = list_length - bufrnobs
  do j=1,bufrnobs
    ii = ii + 1
    local_obs_seqno_offset = local_obs_seqno_offset + TMP_LIST(ii,4)
  enddo

  ii = list_length - bufrnobs + 1
  TMP_LIST(ii,1) = obs_seqno_offset + 1
  do j=2,bufrnobs
    ii = ii + 1
    TMP_LIST(ii,1) = TMP_LIST(ii-1,1) + TMP_LIST(ii-1,4)
  enddo

  obs_seqno_offset = obs_seqno_offset + local_obs_seqno_offset
endif

!--   Move contents of the temporary array into the CMP_SEQNO_LIST-array

allocate(CMP_SEQNO_LIST(list_length, dim2_CMP_SEQNO_LIST))
call ALLOCATE_MSG(log_io,&
     &'CMP_SEQNO_LIST',sizeof_int,&
     &size(CMP_SEQNO_LIST),shape(CMP_SEQNO_LIST))

!--   Store total number of seqnos in the list now
NUM_CMP_SEQNO_LIST = list_length

do j=1,dim2_CMP_SEQNO_LIST
  do i=1,list_length
    CMP_SEQNO_LIST(i,j) = TMP_LIST(i,j)
  enddo
enddo

!      CMP_SEQNO_LIST(:,:) = TMP_LIST(:,:)

END SUBROUTINE fill_seqnolist



