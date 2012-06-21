      SUBROUTINE getinfo_obsort(
     I     klog_io, 
     O     kinfo, 
     I     kinfo_len,
     O     kerror_code,
     I     bufrfile, cmafile)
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
      END SUBROUTINE getinfo_obsort
