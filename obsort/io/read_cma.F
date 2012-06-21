      SUBROUTINE read_cma(
     $     log_io,
     $     LD_INPUT_PTR, LD_PER_PROC, LD_PRINT_REFTIMES,
     $     first_file, last_file,
     $     ddrlength,
     $     cmalength, cmanobs,
     $     CMA_DDRS, CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     global_nobs, k_obs)
      

      USE PARCONST , ONLY : MAXFILENAME_LEN,JP_BIGNUM
      USE YOMSTDIN , ONLY : NULOUT   ,CMA_DATALEN,CMA_GLOBAL_LEN,
     &            CMA_GLOBAL_NOBS,CMA_INPUT, USE_NEWCMAIO,
     &            SYNC_READ
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,LMERGE
      USE YOMPER   , ONLY : PER_PROC
      USE YOMSIZEOF, ONLY : SIZEOF_REAL
      USE YOMCMDDR , ONLY : NCD1OT   ,NCD1OD
      USE YOMCMHDR , ONLY : NCMRLN
      USE yomvirt  , only : vnproc

      implicit none

      integer, intent(in)  ::
     $     log_io,
     $     ddrlength,
     $     cmalength, cmanobs
      logical, intent(in)  :: 
     $     LD_INPUT_PTR, LD_PER_PROC, LD_PRINT_REFTIMES
      integer, intent(in)  :: first_file, last_file
      REAL, intent(out)    :: CMA_DDRS(:, 0:)
      REAL, intent(out)    :: CMA_INPUT_ARRAY(:)
      INTEGER, intent(out) :: CMA_INPUT_PTR(cmanobs)

      integer, intent(out) :: global_nobs, k_obs
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "ref_time.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      character(len=MAXFILENAME_LEN) filename
      integer error_code, input, anal_ref_time
      integer j, i_ptrcma, report_len
      logical io_error
      integer numbins, binfactor, iretlock
      integer NANDAT, NANTIM

      integer msg(2*vnproc), info(0)

#include "timerdefs.h"

      t1 = iusrcl()
      tbytes = 0

      if (myproc == 1) write(NULOUT,*)'=== READ_CMA ==='

c-----------------------------------------------------------------------
c**   Read all CMA-file(s) in-core

      write(log_io,*)'READ_CMA: ddrlength, cmalength, cmanobs=',
     $     ddrlength, cmalength, cmanobs

      io_error = .FALSE.
   
      j = 0
      if (CMA_DATALEN(j,1) > 0) then
         i_ptrcma = CMA_DATALEN(j,1)
      else
         i_ptrcma = 0
      endif

      do j=first_file, last_file

         filename = CMA_INPUT(j)
         
         if (SYNC_READ) call mpe_lock(0, iretlock)
         if (USE_NEWCMAIO) then
            CALL cma_attach(input, filename, 'r', error_code)
         else
            CALL oldcma_open(input, filename, 'r', 
     $           info, size(info), error_code)
         endif
         if (SYNC_READ) call mpe_unlock(0, iretlock)

         

c--   Possibly file does not exist, which is ok
         if (error_code == -1) then
            CMA_DDRS(:,j) = 0
            cycle               ! j=first_file, last_file
         endif

         if (SYNC_READ) call mpe_lock(0, iretlock)
         if (USE_NEWCMAIO) then
            CALL cma_get_ddrs(input, CMA_DDRS(1,j), ddrlength, 
     $           error_code)
         else
            CALL oldcma_read(input, CMA_DDRS(1,j), ddrlength, 
     $           0, error_code)
         endif
         if (SYNC_READ) call mpe_unlock(0, iretlock)

         if (error_code /= ddrlength) then
            write(log_io,*)
     $           '*** Error in READ_CMA: Unable to read DDRs from '//
     $           'file "'//trim(adjustl(filename))//'"; rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=first_file, last_file
         endif

         if (SYNC_READ) call mpe_lock(0, iretlock)
         if (USE_NEWCMAIO) then
c--   Check whether a logical file has been split into number of bins
            CALL cma_bin_info(input, numbins, binfactor)

            if (numbins > 1) then
c--   Be concerned about two bins only (for the moment; later make a loop)
c     The CMA-data should be read from the bin#1 since
c     the DDRs are already got from the bin#0 with cma_get_ddrs()
               input = 1 * binfactor + mod(input,binfactor)
            endif

            if (CMA_DATALEN(j,1) > 0) then
               CALL cma_read(input, CMA_INPUT_ARRAY(i_ptrcma + 1),
     $                       CMA_DATALEN(j,1), error_code)
            else
               error_code = 0
            endif
         else
            if (CMA_DATALEN(j,1) > 0) then
               CALL oldcma_read(input, CMA_INPUT_ARRAY(i_ptrcma + 1),
     $                          CMA_DATALEN(j,1), -1, error_code)
            else
               error_code = 0
            endif
         endif
         if (SYNC_READ) call mpe_unlock(0, iretlock)

         if (error_code /= CMA_DATALEN(j,1)) then
            write(log_io,*)
     $           '*** Error in READ_CMA: Unable to read DATA from '//
     $           'file "'//trim(adjustl(filename))//'"; rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=first_file, last_file
         endif

         i_ptrcma = i_ptrcma + CMA_DATALEN(j,1)

         if (USE_NEWCMAIO) then
            CALL    cma_close(input, error_code)
         else
            CALL oldcma_close(input, error_code)
         endif

         tbytes = tbytes + sizeof_real * (ddrlength + CMA_DATALEN(j,1))
      enddo

      if (io_error) CALL endrun

      t2 = iusrcl()
      if (tbytes > 0) then
         write(log_io,9100)'READ_CMA', timediff(t1,t2),
     $                                 MBsecs(tbytes, t1, t2)
      else
         write(log_io,9000)'READ_CMA', timediff(t1,t2)
      endif

      if (myproc == 1) then
         if (tbytes > 0) then
            write(NULOUT,9100)'=== READ_CMA', timediff(t1,t2), 
     $                                        MBsecs(tbytes, t1, t2)
         else
            write(NULOUT,9000)'=== READ_CMA', timediff(t1,t2)
         endif
      endif

c-----------------------------------------------------------------------
c**   Find out pointers to individual CMA-reports

      if (LD_INPUT_PTR) then
         i_ptrcma = 0
         do j=1,cmanobs
            CMA_INPUT_PTR(j) = i_ptrcma
            report_len = CMA_INPUT_ARRAY(i_ptrcma + NCMRLN)
            i_ptrcma = i_ptrcma + report_len
         enddo
      endif

c-----------------------------------------------------------------------
c**   Get global CMA-array length and number of observations

      if (LD_PER_PROC) then
         PER_PROC(:,:) = 0
         PER_PROC(1,myproc) = cmalength
         PER_PROC(2,myproc) = cmanobs
         
         msg = reshape(PER_PROC, shape(msg))
         call GLOBAL('MAX',log_io, msg, size(msg), -1)
         PER_PROC(:,:) = reshape(msg, shape(PER_PROC(:,:)))
         
         CMA_GLOBAL_LEN  = sum(PER_PROC(1,:))
         CMA_GLOBAL_NOBS = sum(PER_PROC(2,:))
         
         write(log_io,*)'READ_CMA: Global CMA-array length = ',
     $        CMA_GLOBAL_LEN
         write(log_io,*)'           Number of observations = ',
     $        CMA_GLOBAL_NOBS
         write(log_io,*)'READ_CMA: Breakdown per proc.:'
         write(log_io,'((1x,a5,1x, a12,5x,a12))')
     $        'Proc#','CMA-length','# of obs',
     $        '-----','----------','--------'
         write(log_io,'((1x,i5,":",i12,5x,i12))') 
     $        (j, PER_PROC(:,j),j=1,vnproc)
         write(log_io,'((1x,a5,1x, a12,5x,a12))')
     $        '-----','----------','--------'
         write(log_io,'((1x,i5,":",i12,5x,i12))') 
     $        jp_bignum,sum(PER_PROC(1,:)),sum(PER_PROC(2,:))
         write(log_io,*)
      endif

c-----------------------------------------------------------------------
c**   Fill return values

      if (LD_PER_PROC) then
         global_nobs = CMA_GLOBAL_NOBS
         k_obs = 0
         if (LMERGE) then
            do j=1,myproc-1
               k_obs = k_obs + PER_PROC(2,j)
            enddo
         endif
      else
         global_nobs = cmanobs
         k_obs = 0
      endif

      write(log_io,'(1x,a,i5,a,i12)')
     $     'READ_CMA: Starting address in the OBS-table for proc#',
     $     myproc,' is k_obs+1 =',k_obs+1

c-----------------------------------------------------------------------
c**   Print all analysis reference times

      if (LD_PRINT_REFTIMES) then
         do j=first_file, last_file
            filename = CMA_INPUT(j)
            NANDAT = CMA_DDRS(NCD1OD,j)
            NANTIM = CMA_DDRS(NCD1OT,j)
            CALL ref_time(NANDAT, NANTIM, anal_ref_time)
            write(log_io,'(1x,a,i4,a,i12,a,2i12)')
     $           'READ_CMA: Analysis reference time#',
     $           j,' (file="'//trim(adjustl(filename))//'") : ',
     $           anal_ref_time,' at ',
     $           NANDAT, NANTIM
         enddo
      endif

      END SUBROUTINE read_cma
