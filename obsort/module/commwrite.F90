MODULE commwrite

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMPARALLEL, ONLY : NPROC, MYPROC
USE YOMSIZEOF  , ONLY : SIZEOF_REAL, SIZEOF_INT
USE MPL_MODULE


IMPLICIT NONE

private

INTERFACE
#include "memory_usage.h"
END INTERFACE

INTERFACE COMM_WRITE
MODULE PROCEDURE real_COMM_WRITE, int_COMM_WRITE
END INTERFACE

PUBLIC :: COMM_WRITE

logical io_PE
INTEGER(KIND=JPIM) :: i, j, k, len, iret
INTEGER(KIND=JPIM) :: ack
INTEGER(KIND=JPIM), parameter :: acklen  = 1
INTEGER(KIND=JPIM), parameter :: acktype = 1
INTEGER(KIND=JPIM), parameter :: acktag  = 100
INTEGER(KIND=JPIM) :: msgtype, msgtag, chunksize
INTEGER(KIND=JPIM) :: recvcount

CONTAINS

!--   Real version

SUBROUTINE real_COMM_WRITE(&
     &log_io, write_func,&
     &output, concat_PE,&
     &chunks, offset,&
     &msgbuflen, array, saved_buflen)


external write_func
INTEGER(KIND=JPIM), intent(in) :: log_io, output, msgbuflen
INTEGER(KIND=JPIM), intent(in) :: concat_PE
INTEGER(KIND=JPIM), intent(in) :: chunks(:), offset
REAL(KIND=JPRB),    intent(in) :: array(:)
INTEGER(KIND=JPIM), intent(in), optional :: saved_buflen

REAL(KIND=JPRB), allocatable :: msgbuf(:)
REAL(KIND=JPRB), allocatable, save :: saved_buf(:,:)

write(log_io,*)'real_COMM_WRITE: concat_PE=',concat_PE,&
     &', data length=',size(array)

io_PE = (concat_PE == myproc)

if (io_PE .and. present(saved_buflen)) then
  if (allocated(saved_buf)) then
    call memory_usage(log_io,'saved_buf', -size(saved_buf),sizeof_real)
    deallocate(saved_buf)
  endif
  allocate(saved_buf(saved_buflen, nproc))
  call memory_usage(log_io,'saved_buf', size(saved_buf),sizeof_real)
endif

msgtype = 2
msgtag  = 200

if (io_PE) then
  allocate(msgbuf(msgbuflen))
  call memory_usage(log_io,'msgbuf', size(msgbuf),sizeof_real)

  do j=nproc,1,-1
    len = chunks(j + offset)

    if (.not. present(saved_buflen)) then
      if (allocated(saved_buf)) then
        chunksize = size(saved_buf, dim=1) * sizeof_real
        CALL write_func(output, saved_buf(1,j), chunksize, iret)
      endif
    endif

    if (j /= concat_PE) then
      len = len/sizeof_real

      k = 0
      do while (len > 0)
        ack  = min(msgbuflen, len)

        CALL MPL_SEND(ack,KDEST=j,KTAG=acktag,KERROR=iret)
        CALL MPL_RECV(msgbuf(1:ack),KSOURCE=j,KTAG=msgtag,KERROR=iret, &
                    & KOUNT=recvcount)

        if (present(saved_buflen)) then
          chunksize = min(recvcount, saved_buflen - k)
          do i=1,chunksize
            saved_buf(i+k,j) = msgbuf(i)
          enddo
          k = k + chunksize
        else
          chunksize = recvcount * sizeof_real
          CALL write_func(output, msgbuf, chunksize, iret)
        endif

        len = len - recvcount
      enddo
    else
      if (present(saved_buflen)) then
        chunksize = min(len/sizeof_real,saved_buflen)
        do i=1,chunksize
          saved_buf(i,j) = array(i)
        enddo
      else
        chunksize = len
        CALL write_func(output, array, chunksize, iret)
      endif
    endif
  enddo

  call memory_usage(log_io,'msgbuf', -size(msgbuf),sizeof_real)
  deallocate(msgbuf)
else

  j = myproc
  len = chunks(j + offset)
  len = len/sizeof_real
  k = 0

  do while (len > 0)
    CALL MPL_RECV(ack,KSOURCE=concat_PE,KTAG=acktag,KERROR=iret, &
                    & KOUNT=recvcount)

    CALL MPL_SEND(array(k+1:k+ack),KDEST=concat_PE,KTAG=msgtag,KERROR=iret)

    len = len - ack
    k   =   k + ack
  enddo

endif

if ( io_PE .and. .not. present(saved_buflen) .and. allocated(saved_buf)) then
  call memory_usage(log_io,'saved_buf',-size(saved_buf),sizeof_real)
  deallocate(saved_buf)
endif

END SUBROUTINE real_COMM_WRITE

!--   Integer version

SUBROUTINE int_COMM_WRITE(&
     &log_io, write_func,&
     &output, concat_PE,&
     &chunks, offset,&
     &msgbuflen, array, saved_buflen)


external write_func
INTEGER(KIND=JPIM), intent(in) :: log_io, output, msgbuflen
INTEGER(KIND=JPIM), intent(in) :: concat_PE
INTEGER(KIND=JPIM), intent(in) :: chunks(:), offset
INTEGER(KIND=JPIM), intent(in) :: array(:)
INTEGER(KIND=JPIM), intent(in), optional :: saved_buflen

INTEGER(KIND=JPIM), allocatable :: msgbuf(:)
INTEGER(KIND=JPIM), allocatable, save :: saved_buf(:,:)

write(log_io,*)'int_COMM_WRITE: concat_PE=',concat_PE,&
     &', data length=',size(array)

io_PE = (concat_PE == myproc)

if (io_PE .and. present(saved_buflen)) then
  if (allocated(saved_buf)) then
    call memory_usage(log_io,'saved_buf', -size(saved_buf),sizeof_int)
    deallocate(saved_buf)
  endif
  allocate(saved_buf(0:saved_buflen, nproc))
  call memory_usage(log_io,'saved_buf', size(saved_buf),sizeof_int)
  saved_buf(0,:) = 0
endif

msgtype = 1
msgtag  = 200

if (io_PE) then
  allocate(msgbuf(msgbuflen))
  call memory_usage(log_io,'msgbuf', size(msgbuf),sizeof_int)

  do j=nproc,1,-1
    if (.not. present(saved_buflen)) then
      if (allocated(saved_buf)) then
        chunksize = saved_buf(0,j) * sizeof_int
        CALL write_func(output, saved_buf(1,j), chunksize, iret)
      endif
    endif

    len = chunks(j + offset)

    if (j /= concat_PE) then
      len = len/sizeof_int

      k = 0
      do while (len > 0)
        ack  = min(msgbuflen, len)

        CALL MPL_SEND(ack,KDEST=j,KTAG=acktag,KERROR=iret)

        CALL MPL_RECV(msgbuf(1:ack),KSOURCE=j,KTAG=msgtag,KERROR=iret, &
                    & KOUNT=recvcount)

        if (present(saved_buflen)) then
          chunksize = min(recvcount, saved_buflen - k)
          do i=1,chunksize
            saved_buf(i+k,j) = msgbuf(i)
          enddo
          k = k + chunksize
        else
          chunksize = recvcount * sizeof_int
          CALL write_func(output, msgbuf, chunksize, iret)
        endif

        len = len - recvcount
      enddo

      if (present(saved_buflen)) saved_buf(0,j) = k
    else
      if (present(saved_buflen)) then
        chunksize = min(len/sizeof_int,saved_buflen)
        do i=1,chunksize
          saved_buf(i,j) = array(i)
        enddo
        saved_buf(0,j) = chunksize
      else
        chunksize = len
        CALL write_func(output, array, chunksize, iret)
      endif
    endif
  enddo

  call memory_usage(log_io,'msgbuf', -size(msgbuf),sizeof_int)
  deallocate(msgbuf)
else

  j = myproc
  len = chunks(j + offset)
  len = len/sizeof_int
  k = 0

  do while (len > 0)
    CALL MPL_RECV(ack,KSOURCE=concat_PE,KTAG=acktag,KERROR=iret, &
                & KOUNT=recvcount)

    CALL MPL_SEND(array(k+1:k+ack),KDEST=concat_PE,KTAG=msgtag,KERROR=iret)

    len = len - ack
    k   =   k + ack
  enddo

endif

if ( io_PE .and. .not. present(saved_buflen) .and. allocated(saved_buf)) then
  call memory_usage(log_io,'saved_buf',-size(saved_buf),sizeof_int)
  deallocate(saved_buf)
endif

END SUBROUTINE int_COMM_WRITE

END MODULE commwrite
