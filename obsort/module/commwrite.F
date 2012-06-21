      MODULE commwrite

      USE YOMPARALLEL, ONLY : NPROC, MYPROC
      USE YOMSIZEOF  , ONLY : SIZEOF_REAL, SIZEOF_INT

      implicit none
      private

      INTERFACE
#include "memory_usage.h"
      END INTERFACE

      INTERFACE COMM_WRITE
      MODULE PROCEDURE real_COMM_WRITE, int_COMM_WRITE
      END INTERFACE
      
      PUBLIC :: COMM_WRITE

      logical io_PE
      integer i, j, k, len, iret
      integer ack
      integer, parameter :: acklen  = 1
      integer, parameter :: acktype = 1
      integer, parameter :: acktag  = 100
      integer msgtype, msgtag, chunksize
      integer recvcount, recvfrom, recvtag

      CONTAINS

c--   Real version

      SUBROUTINE real_COMM_WRITE(
     $     log_io, write_func,
     $     output, concat_PE,
     $     chunks, offset,
     $     msgbuflen, array, saved_buflen)

      implicit none
      external write_func
      integer, intent(in) :: log_io, output, msgbuflen
      integer, intent(in) :: concat_PE
      integer, intent(in) :: chunks(:), offset
      real,    intent(in) :: array(:)
      integer, intent(in), optional :: saved_buflen

      real, allocatable :: msgbuf(:)
      real, allocatable, save :: saved_buf(:,:)

      write(log_io,*)'real_COMM_WRITE: concat_PE=',concat_PE,
     $     ', data length=',size(array)

      io_PE = (concat_PE == myproc)

      if (io_PE .and. present(saved_buflen)) then
         if (allocated(saved_buf)) then
            call memory_usage(log_io,'saved_buf', 
     $           -size(saved_buf),sizeof_real)
            deallocate(saved_buf)
         endif
         allocate(saved_buf(saved_buflen, nproc))
         call memory_usage(log_io,'saved_buf', 
     $        size(saved_buf),sizeof_real)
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
                  CALL write_func(output, saved_buf(1,j), 
     $                 chunksize, iret)
               endif
            endif

            if (j /= concat_PE) then
               len = len/sizeof_real

               k = 0
               do while (len > 0)
                  ack  = min(msgbuflen, len)

                  CALL mpe_send(ack, acklen, acktype, j, acktag,
     $                 0, 0, 0,
     $                 iret)
                  
                  CALL mpe_recv(msgbuf, ack, msgtype, j, msgtag,
     $                 0, 0, 0,
     $                 recvcount, recvfrom, recvtag, 
     $                 iret)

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
            CALL mpe_recv(ack, acklen, acktype, concat_PE, acktag,
     $           0, 0, 0,
     $           recvcount, recvfrom, recvtag, 
     $           iret)

            CALL mpe_send(array(k + 1), ack, msgtype,
     $           concat_PE, msgtag,
     $           0, 0, 0,
     $           iret)

            len = len - ack
            k   =   k + ack
         enddo

      endif

      if ( io_PE .and. 
     $     .not. present(saved_buflen) .and. 
     $     allocated(saved_buf)) then
         call memory_usage(log_io,'saved_buf',
     $        -size(saved_buf),sizeof_real)
         deallocate(saved_buf)
      endif

      END SUBROUTINE real_COMM_WRITE

c--   Integer version

      SUBROUTINE int_COMM_WRITE(
     $     log_io, write_func,
     $     output, concat_PE,
     $     chunks, offset,
     $     msgbuflen, array, saved_buflen)

      implicit none
      external write_func
      integer, intent(in) :: log_io, output, msgbuflen
      integer, intent(in) :: concat_PE
      integer, intent(in) :: chunks(:), offset
      integer, intent(in) :: array(:)
      integer, intent(in), optional :: saved_buflen

      integer, allocatable :: msgbuf(:)
      integer, allocatable, save :: saved_buf(:,:)

      write(log_io,*)'int_COMM_WRITE: concat_PE=',concat_PE,
     $     ', data length=',size(array)

      io_PE = (concat_PE == myproc)

      if (io_PE .and. present(saved_buflen)) then
         if (allocated(saved_buf)) then
            call memory_usage(log_io,'saved_buf', 
     $           -size(saved_buf),sizeof_int)
            deallocate(saved_buf)
         endif
         allocate(saved_buf(0:saved_buflen, nproc))
         call memory_usage(log_io,'saved_buf', 
     $        size(saved_buf),sizeof_int)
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
                  CALL write_func(output, saved_buf(1,j), 
     $                 chunksize, iret)
               endif
            endif

            len = chunks(j + offset)

            if (j /= concat_PE) then
               len = len/sizeof_int

               k = 0
               do while (len > 0)
                  ack  = min(msgbuflen, len)

                  CALL mpe_send(ack, acklen, acktype, j, acktag,
     $                 0, 0, 0,
     $                 iret)
                  
                  CALL mpe_recv(msgbuf, ack, msgtype, j, msgtag,
     $                 0, 0, 0,
     $                 recvcount, recvfrom, recvtag, 
     $                 iret)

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
            CALL mpe_recv(ack, acklen, acktype, concat_PE, acktag,
     $           0, 0, 0,
     $           recvcount, recvfrom, recvtag, 
     $           iret)

            CALL mpe_send(array(k + 1), ack, msgtype,
     $           concat_PE, msgtag,
     $           0, 0, 0,
     $           iret)

            len = len - ack
            k   =   k + ack
         enddo

      endif

      if ( io_PE .and. 
     $     .not. present(saved_buflen) .and. 
     $     allocated(saved_buf)) then
         call memory_usage(log_io,'saved_buf',
     $        -size(saved_buf),sizeof_int)
         deallocate(saved_buf)
      endif

      END SUBROUTINE int_COMM_WRITE

      END MODULE commwrite
