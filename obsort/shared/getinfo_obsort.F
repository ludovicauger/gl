      SUBROUTINE getinfo_obsort(
     I     klog_io, 
     O     kinfo, 
     I     kinfo_len,
     O     kerror_code,
     I     bufrfile, cmafile)


      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSIZEOF, ONLY : SIZEOF_INT
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC
      USE YOMSTDIN , ONLY : USE_NEWCMAIO, SYNC_READ
      USE strhandler, only : expand_string

      implicit none

      integer, intent(in)  :: klog_io, kinfo_len
      integer, intent(out) :: kinfo(kinfo_len)
                                ! Contents of the information vector upon return:
                                ! (1) = Flag used upon supplying the output data
                                !       0 = CMA & BUFR-file does not exist
                                !      32 = BUFR-file exist
                                !      64 = CMA-file exist
                                !     IOR = (partial) sum of the previous values
                                ! (2) = total length of BUFR-data (in integer words)
                                ! (3) = # of BUFR messages
                                ! (4) = # of observations/reports in CMA
                                ! (5) = CMA-length (in 64-bit real words)
                                ! (6) = # of DDR's
                                ! (7) = total length of the DDR-blocks
                                ! (8) = max. CMA-report length found

      integer, intent(out) :: kerror_code
      character*(*), intent(inout), optional :: bufrfile
      character*(*), intent(inout), optional :: cmafile

! === END OF INTERFACE BLOCK ===


      integer log_io, info(8), iflag, error_code, n, j
      integer input, numbins, iretlock
      integer tmp_info(32)
      character(len=MAXFILENAME_LEN) filename(1)
      logical okay

      log_io = klog_io
      info(:) = 0
      kinfo(:) = 0
      iflag = 0
      error_code = 0
      kerror_code = 0

c-----------------------------------------------------------------------
c**   Examine BUFR-file (if given)

      if (present(bufrfile)) then
         if (bufrfile /= ' ') then
            filename(1) = bufrfile
            CALL expand_string(myproc, nproc, 0, 0, filename)
            bufrfile = filename(1)

            write(log_io,*)'GETINFO_OBSORT: Examining BUFR-file "'//
     $           trim(adjustl(bufrfile))//'" ...'
            tmp_info(:) = 0

            if (SYNC_READ) call mpe_lock(0, iretlock)
            CALL oldbufr_open(input, bufrfile, 'r',
     $           tmp_info, size(tmp_info), error_code)
            if (error_code == 0) then
               iflag = IOR(iflag, 32)
               CALL util_numprod(input, 'BUFR', n)
               info(3) = n
               info(2) = tmp_info(1)/sizeof_int + n
               CALL oldbufr_close(input, error_code)
            endif
            if (SYNC_READ) call mpe_unlock(0, iretlock)
         endif
      endif
      
c-----------------------------------------------------------------------
c**   Examine CMA-file (if given)

      if (present(cmafile)) then
         if (cmafile /= ' ') then
            filename(1) = cmafile
            CALL expand_string(myproc, nproc, 0, 0, filename)
            cmafile = filename(1)
            
            write(log_io,*)'GETINFO_OBSORT: Examining CMA-file "'//
     $           trim(adjustl(cmafile))//'" ...'
            tmp_info(:) = 0

            okay = .FALSE.
            if (SYNC_READ) call mpe_lock(0, iretlock)
            if (USE_NEWCMAIO) then
               CALL cma_attach(input, cmafile, 'r', error_code)
               numbins = error_code
               okay = (numbins >= 1)
            else
               CALL oldcma_open(input, cmafile, 'r',
     $              tmp_info, size(tmp_info), error_code)
               okay = (error_code == 0)
            endif
            if (SYNC_READ) call mpe_unlock(0, iretlock)

            if (okay) then
               if (USE_NEWCMAIO) then
                  if (SYNC_READ) call mpe_lock(0, iretlock)
                  CALL cma_info(input, tmp_info, size(tmp_info), 
     $                 error_code)
                  if (SYNC_READ) call mpe_unlock(0, iretlock)
               endif

               iflag = IOR(iflag, 64)
               info(4) = tmp_info(3)
               info(5) = tmp_info(4)
               info(6) = tmp_info(1)
               info(7) = tmp_info(2)
               info(8) = tmp_info(5)

               if (USE_NEWCMAIO) then
                  CALL cma_detach(input, error_code)
               else
                  CALL oldcma_close(input, error_code)
               endif
            endif
         endif
      endif

c-----------------------------------------------------------------------

      kerror_code = error_code

      info(1) = iflag

      write(log_io,*) 'GETINFO_OBSORT: Return code=',kerror_code
      write(log_io,'(1x,a,1x,b10.7," = ",i12)') 
     $                '                Info-flag:',iflag, info(1)
      write(log_io,*) 
     $                '            Bits positions from right-to-left :'
      write(log_io,*) 
     $     '              6 = BUFR-file exist'
      write(log_io,*)
     $     '              7 = CMA-file exist'
      write(log_io,*)'Length of BUFR-data (in integer words) : ',info(2)
      write(log_io,*)'Number of BUFR-messages                : ',info(3)
      write(log_io,*)'Number of observations in the CMA-file : ',info(4)
      write(log_io,*)'Length of CMA-data (in real words)     : ',info(5)
      write(log_io,*)'Number of DDRs found                   : ',info(6)
      write(log_io,*)'Length of DDRs (total)                 : ',info(7)
      write(log_io,*)'The longest CMA-report length          : ',info(8)

c-----------------------------------------------------------------------

 9999 continue

      if (kerror_code /= 0) then
         write(log_io,*)'GETINFO_OBSORT: Error code = ',kerror_code
      endif

      do j=1,min(size(info),size(kinfo),kinfo_len)
         kinfo(j) = info(j)
      enddo
     

      END SUBROUTINE getinfo_obsort


