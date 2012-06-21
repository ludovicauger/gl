SUBROUTINE getinfo_obsort(&
    &klog_io, &
    &kinfo, &
    &kinfo_len,&
    &kerror_code,&
    &bufrfile, cmafile)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: klog_io, kinfo_len
INTEGER(KIND=JPIM), intent(out) :: kinfo(kinfo_len)
! Contents of the information vector upon return:
! Contents of the information vector upon return:
! (1) = Flag used upon supplying the output data
! (1) = Flag used upon supplying the output data
!       0 = CMA & BUFR-file does not exist
!       0 = CMA & BUFR-file does not exist
!      32 = BUFR-file exist
!      32 = BUFR-file exist
!      64 = CMA-file exist
!      64 = CMA-file exist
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
character*(*), intent(inout), optional :: bufrfile
character*(*), intent(inout), optional :: cmafile
END SUBROUTINE getinfo_obsort
