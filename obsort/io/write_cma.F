      SUBROUTINE write_cma(
     $     log_io, 
     $     ddrlength, 
     $     cmalength,
     $     CMA_DDRS, CMA_OUTPUT_ARRAY)

      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_OUTPUT_FILES,CMA_OUTPUT,
     &            USE_NEWCMAIO, SYNC_WRITE
      USE YOMPARALLEL, ONLY : NPROC, MYPROC, MAX_MSGLEN
      USE YOMSIZEOF, ONLY : SIZEOF_REAL, SIZEOF_INT
      USE COMMWRITE
      USE yomvirt, only : is_virtual

      implicit none
      integer, intent(in) :: log_io, ddrlength, cmalength
      real,    intent(in) :: CMA_DDRS(:, 0:)
      real,    intent(in) :: CMA_OUTPUT_ARRAY(:)
! === END OF INTERFACE BLOCK ===

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      INTERFACE
#include "optimal_msglen.h"
#include "memory_usage.h"
      END INTERFACE

      character(len=MAXFILENAME_LEN) filename
      integer output, error_code, iretlock
      integer j, numbins, binfactor
      integer k, kk, iret
      integer msglen, bytes_in, bytes_out
      integer proposed_len, old_len, imax
      integer output_0, output_1, cmp_method
      integer tmp(2 * nproc), chunksize(2)
      logical io_error, io_PE, msgpass
      logical next_j
      integer max_packed_ddrlength, max_packed_cmalength
      integer act_packed_ddrlength, act_packed_cmalength
      integer, allocatable :: packed_DDR(:), packed_CMA(:)
      integer info(32 + 1 + 1 + 2 * nproc)
      integer concat_PE
      logical write_mr2d_info
      external cma_writeb

#include "timerdefs.h"

      t1 = iusrcl()
      tbytes = 0

      if (myproc == 1) write(NULOUT,*)'=== WRITE_CMA ==='

c-----------------------------------------------------------------------

      write(log_io,*)'WRITE_CMA: ddrlength, cmalength=',
     $     ddrlength, cmalength

      io_error = .FALSE.

      do j=1,min(NUM_OUTPUT_FILES,1)
         next_j = .FALSE.
         cmp_method = 0
         write_mr2d_info = .TRUE.

         filename = CMA_OUTPUT(j)
         
         if (USE_NEWCMAIO .and. .not. is_virtual) then
            CALL cma_get_concat_byname(filename, concat_PE)
            if (concat_PE < 0) then
               write_mr2d_info = .TRUE.
               concat_PE = abs(concat_PE)
            endif
            concat_PE = max(0,min(concat_PE, nproc))
            if (concat_PE > 0) then
               write(log_io,*)'WRITE_CMA: I/O-PE is PE#',concat_PE
            endif
         else
            concat_PE = 0
         endif

         msgpass = (concat_PE > 0)
         io_PE   = (concat_PE == 0) .or. (concat_PE == myproc)

         if (USE_NEWCMAIO) then
            
            if (io_PE) then
               CALL cma_open(output, filename, 'w', error_code)
               numbins = error_code

               if (numbins < 1) then
                  write(log_io,*)
     $                 '*** Error in opening CMA-file "'//
     $                 trim(adjustl(filename))//'" for write : rc=',
     $                 error_code
                  io_error = .TRUE.
                  cmp_method = -1
               endif

               CALL cma_bin_info(output, numbins, binfactor)

c--   DDRs --> output_0, CMA-reports --> output_1 (can be the same bins)
               if (numbins == 1) then
                  output_0 = output
                  output_1 = output
               else
                  output_0 = 0 * binfactor + mod(output,binfactor)
                  output_1 = 1 * binfactor + mod(output,binfactor)
               endif
            endif

c--   Check whether it is going to be a packed file or not

            if (msgpass) then
               if (io_PE .and. cmp_method == 0) then
                  CALL cma_is_packed(output, cmp_method)
               endif

               tmp(1) = cmp_method ! All but io_PE 
               CALL global('SUM', log_io, tmp(1:1), 1, -1)
               cmp_method = tmp(1)
            endif

            if (cmp_method == -1) next_j = .TRUE.
            if (next_j) cycle   ! do j=1,min(NUM_OUTPUT_FILES,1)

c--   Receive MR2D (concatenated file) information
c     If packed, then packing must be performed first to figure out
c     packed length (for both cases the length units will be in bytes)

            if (msgpass) then
               if (cmp_method == 0) then
                  chunksize(1) = sizeof_real * ddrlength
                  chunksize(2) = sizeof_real * cmalength
               else
                  max_packed_ddrlength = 
     $                 ddrlength * (sizeof_real/sizeof_int)
                  max_packed_cmalength = 
     $                 cmalength * (sizeof_real/sizeof_int)

                  allocate(packed_DDR(max_packed_ddrlength))
                  call memory_usage(log_io,'packed_DDR',
     $                 size(packed_DDR),sizeof_int)

                  CALL cma2pcma(cmp_method,
     $                 CMA_DDRS(1,j), ddrlength,
     $                 packed_DDR, max_packed_ddrlength,
     $                 bytes_in, bytes_out,
     $                 iret)

                  if (iret /= 0) then
                     write(0,*)
     $               '*** Error: Unable to pack DDRs on PE#',myproc
                     call ENDRUN
                  endif

                  chunksize(1) = bytes_out
                  act_packed_ddrlength = bytes_out/sizeof_int

                  allocate(packed_CMA(max_packed_cmalength))
                  call memory_usage(log_io,'packed_CMA',
     $                 size(packed_CMA),sizeof_int)

                  CALL cma2pcma(cmp_method,
     $                 CMA_OUTPUT_ARRAY, cmalength,
     $                 packed_CMA, max_packed_cmalength,
     $                 bytes_in, bytes_out,
     $                 iret)

                  if (iret /= 0) then
                     write(0,*)
     $               '*** Error: Unable to pack CMA on PE#',myproc
                     call ENDRUN
                  endif

                  chunksize(2) = bytes_out
                  act_packed_cmalength = bytes_out/sizeof_int
               endif

               tmp(:) = 0
               tmp(        myproc) = chunksize(1)
               tmp(nproc + myproc) = chunksize(2)
               CALL global('SUM', log_io, tmp, size(tmp), -1)

               if (io_PE .and. write_mr2d_info) then
                  info(:) = 0
                  info(33) = 1
                  info(34) = nproc
                  if (numbins == 1) then
                     kk = 0
                     do k=nproc,1,-1
                        info(34 + kk + 1) = k
                        info(34 + kk + 2) = tmp(k) + tmp(nproc + k)
                        kk = kk + 2
                     enddo
                     CALL cma_info(output, info, size(info), iret)
                  else
                     kk = 0
                     do k=nproc,1,-1
                        info(34 + kk + 1) = k
                        info(34 + kk + 2) = tmp(k)
                        kk = kk + 2
                     enddo
                     CALL cma_info(output_0, info, size(info), iret)
                     kk = 0
                     do k=nproc,1,-1
                        info(34 + kk + 1) = k
                        info(34 + kk + 2) = tmp(nproc + k)
                        kk = kk + 2
                     enddo
                     CALL cma_info(output_1, info, size(info), iret)
                  endif
               endif
            endif

c--   Receive DDRs from other procs when concatenating
c     Use packed form, if compressed

            if (msgpass) then
               
               proposed_len = max(tmp(myproc),tmp(myproc + nproc))

               msglen = MAX_MSGLEN
               CALL optimal_msglen(log_io,
     $              msglen, proposed_len,
     $              old_len)

               imax = maxval(tmp(1:nproc))

               if (cmp_method == 0) then
                  imax = imax/sizeof_real
                  if (numbins == 1) then
                     CALL comm_write(log_io, cma_writeb,
     $                    output_0, concat_PE,
     $                    tmp, 0,
     $                    min(imax,msglen/sizeof_real),
     $                    CMA_DDRS(1:ddrlength,j),
     $                    imax)
                  else
                     CALL comm_write(log_io, cma_writeb,
     $                    output_0, concat_PE,
     $                    tmp, 0,
     $                    min(imax,msglen/sizeof_real),
     $                    CMA_DDRS(1:ddrlength,j))
                  endif
               else
                  imax = imax/sizeof_int
                  if (numbins == 1) then
                     CALL comm_write(log_io, cma_writeb,
     $                    output_0, concat_PE,
     $                    tmp, 0,
     $                    min(imax,msglen/sizeof_int),
     $                    packed_DDR(1:act_packed_ddrlength),
     $                    imax)
                  else
                     CALL comm_write(log_io, cma_writeb,
     $                    output_0, concat_PE,
     $                    tmp, 0,
     $                    min(imax,msglen/sizeof_int),
     $                    packed_DDR(1:act_packed_ddrlength))
                  endif

                  call memory_usage(log_io,'packed_DDR',
     $                 -size(packed_DDR),sizeof_int)
                  deallocate(packed_DDR)
               endif

               error_code = ddrlength

            else

               if (SYNC_WRITE) call mpe_lock(0,iretlock)
               CALL cma_write(output_0, CMA_DDRS(1,j), 
     $              ddrlength, error_code)
               if (SYNC_WRITE) call mpe_unlock(0,iretlock)

            endif

         else

            CALL oldcma_open(output, filename, 'w', 
     $           info, 0, error_code) 

            if (error_code /= 0) then
               write(log_io,*)
     $              '*** Error in opening CMA-file "'//
     $              trim(adjustl(filename))//'" for write : rc=',
     $              error_code
               io_error = .TRUE.
               cycle            ! do j=1,min(NUM_OUTPUT_FILES,1)
            endif
            
            if (SYNC_WRITE) call mpe_lock(0,iretlock)
            CALL oldcma_write(output, CMA_DDRS(1,j), 
     $                        ddrlength, 0, error_code)
            if (SYNC_WRITE) call mpe_unlock(0,iretlock)

            if (error_code /= ddrlength) then
               write(log_io,*)
     $              '*** Error in writing CMA-file "'//
     $              trim(adjustl(filename))//'" for DDRS-write : rc=',
     $              error_code
               io_error = .TRUE.
               cycle            ! do j=1,min(NUM_OUTPUT_FILES,1)
            endif

         endif

         if (msgpass) then

               imax = maxval(tmp(nproc+1:2*nproc))

               if (cmp_method == 0) then
                  CALL comm_write(log_io, cma_writeb,
     $                 output_1, concat_PE,
     $                 tmp, nproc,
     $                 min(imax,msglen)/sizeof_real,
     $                 CMA_OUTPUT_ARRAY(1:cmalength))
               else
                  CALL comm_write(log_io, cma_writeb,
     $                 output_1, concat_PE,
     $                 tmp, nproc,
     $                 min(imax,msglen)/sizeof_int,
     $                 packed_CMA(1:act_packed_cmalength))

                  call memory_usage(log_io,'packed_CMA',
     $                 -size(packed_CMA),sizeof_int)
                  deallocate(packed_CMA)
               endif

               error_code = cmalength

         else

            if (cmalength > 0) then
               if (SYNC_WRITE) call mpe_lock(0,iretlock)
               if (USE_NEWCMAIO) then
                  CALL cma_write(output_1, CMA_OUTPUT_ARRAY(1), 
     $                 cmalength, error_code)
               else
                  CALL oldcma_write(
     $                 output, CMA_OUTPUT_ARRAY(1), 
     $                 cmalength, -1, error_code)
               endif
               if (SYNC_WRITE) call mpe_unlock(0,iretlock)

               if (error_code /= cmalength) then
                  write(log_io,*)
     $            '*** Error in writing CMA-file "'//
     $            trim(adjustl(filename))//'" for DATA-write : rc=',
     $            error_code
                  io_error = .TRUE.
                  cycle         ! do j=1,min(NUM_OUTPUT_FILES,1)
               endif
            endif
            
         endif
         
         if (io_PE) then
            if (SYNC_WRITE) call mpe_lock(0,iretlock)
            if (USE_NEWCMAIO) then
               CALL cma_close(output, error_code)
            else
               CALL oldcma_close(output, error_code)
            endif
            if (SYNC_WRITE) call mpe_unlock(0,iretlock)
         endif

         tbytes = tbytes + sizeof_real * (ddrlength + cmalength)
      enddo
         
      if (io_error) call ENDRUN

      t2 = iusrcl()
      if (tbytes > 0) then
         write(log_io,9100)'WRITE_CMA', timediff(t1,t2),
     $                                  MBsecs(tbytes, t1, t2)
      else
         write(log_io,9000)'WRITE_CMA', timediff(t1,t2)
      endif

      if (myproc == 1) then
         if (tbytes > 0) then
            write(NULOUT,9100)'=== WRITE_CMA', timediff(t1,t2), 
     $                                         MBsecs(tbytes, t1, t2)
         else
            write(NULOUT,9000)'=== WRITE_CMA', timediff(t1,t2)
         endif
      endif

      END SUBROUTINE write_cma


