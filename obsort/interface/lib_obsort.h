SUBROUTINE lib_obsort(&
    &CD_run_id,&
    &klog_io, kcollect_node,&
    &kinfo,&
    &kinfo_len,&
    &kerror_code,&
    &bufr_in,  bufrfile_in,&
    &bufr_out, bufrfile_out,&
    &ddr_in,  cma_in,  cmafile_in,&
    &ddr_out, cma_out, cmafile_out)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

character*(*), intent(in) :: CD_run_id
INTEGER(KIND=JPIM), intent(in)  :: klog_io, kcollect_node
INTEGER(KIND=JPIM), intent(in)  :: kinfo_len
INTEGER(KIND=JPIM), intent(out) :: kinfo(kinfo_len)
! Contents of the information vector upon return:
! Contents of the information vector upon return:
! (1) = Flag used upon supplying the output data
! (1) = Flag used upon supplying the output data
!       1 = BUFR-data is stored in an array (array returned)
!       1 = BUFR-data is stored in an array (array returned)
!       2 = BUFR-data is written to a file (filename returned)
!       2 = BUFR-data is written to a file (filename returned)
!       4 = CMA-data (DDR) is stored in an array (array returned)
!       4 = CMA-data (DDR) is stored in an array (array returned)
!       8 = CMA-data is stored in an array (array returned)
!       8 = CMA-data is stored in an array (array returned)
!      16 = CMA-data is written to a file (filename returned)
!      16 = CMA-data is written to a file (filename returned)
!     IOR = (partial) sum of the previous values
!     IOR = (partial) sum of the previous values
! (2) = total length of BUFR-data (in integer words)
! (2) = total length of BUFR-data (in integer words)
! (3) = # of BUFR messages
! (3) = # of BUFR messages
! (4) = # of observations/reports in CMA
! (4) = # of observations/reports in CMA
! (5) = CMA-length (in 64-bit real words)
! (5) = CMA-length (in 64-bit real words)
! (6) = # of DDR's
! (6) = # of DDR's
! (7) = total length of the DDR-blocks
! (7) = total length of the DDR-blocks
! (8) = max. CMA-report length found
! (8) = max. CMA-report length found
INTEGER(KIND=JPIM), intent(out) :: kerror_code
INTEGER(KIND=JPIM),       intent(inout), optional :: bufr_in(:)
character*(*), intent(in), optional    :: bufrfile_in(:)
INTEGER(KIND=JPIM),       intent(out), optional   :: bufr_out(:)
character*(*), intent(inout), optional :: bufrfile_out
REAL(KIND=JPRB),          intent(in), optional    :: ddr_in(:)
REAL(KIND=JPRB),          intent(inout), optional :: cma_in(:)
character*(*), intent(in), optional    :: cmafile_in(:)
REAL(KIND=JPRB),          intent(out), optional   :: ddr_out(:), cma_out(:)
character*(*), intent(inout), optional :: cmafile_out
END SUBROUTINE lib_obsort
