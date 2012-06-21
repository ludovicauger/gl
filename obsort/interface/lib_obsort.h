      SUBROUTINE lib_obsort(
     I     CD_run_id,
     I     klog_io, kcollect_node,
     O     kinfo,
     I     kinfo_len,
     O     kerror_code,
     I     bufr_in,  bufrfile_in,
     O     bufr_out, bufrfile_out,
     I     ddr_in,  cma_in,  cmafile_in,
     O     ddr_out, cma_out, cmafile_out)
      implicit none
      character*(*), intent(in) :: CD_run_id
      integer, intent(in)  :: klog_io, kcollect_node
      integer, intent(in)  :: kinfo_len
      integer, intent(out) :: kinfo(kinfo_len)
                                ! Contents of the information vector upon return:
                                ! (1) = Flag used upon supplying the output data
                                !       1 = BUFR-data is stored in an array (array returned)
                                !       2 = BUFR-data is written to a file (filename returned)
                                !       4 = CMA-data (DDR) is stored in an array (array returned)
                                !       8 = CMA-data is stored in an array (array returned)
                                !      16 = CMA-data is written to a file (filename returned)
                                !     IOR = (partial) sum of the previous values
                                ! (2) = total length of BUFR-data (in integer words)
                                ! (3) = # of BUFR messages
                                ! (4) = # of observations/reports in CMA
                                ! (5) = CMA-length (in 64-bit real words)
                                ! (6) = # of DDR's
                                ! (7) = total length of the DDR-blocks
                                ! (8) = max. CMA-report length found
      integer, intent(out) :: kerror_code
      integer,       intent(inout), optional :: bufr_in(:)
      character*(*), intent(in), optional    :: bufrfile_in(:)
      integer,       intent(out), optional   :: bufr_out(:)
      character*(*), intent(inout), optional :: bufrfile_out
      real,          intent(in), optional    :: ddr_in(:)
      real,          intent(inout), optional :: cma_in(:)
      character*(*), intent(in), optional    :: cmafile_in(:)
      real,          intent(out), optional   :: ddr_out(:), cma_out(:)
      character*(*), intent(inout), optional :: cmafile_out
      END SUBROUTINE lib_obsort
