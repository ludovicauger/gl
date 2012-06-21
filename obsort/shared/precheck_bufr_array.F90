SUBROUTINE precheck_bufr_array(log_io, BUFR_IN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSTDIN , ONLY : BUFR_DATALEN,BUFR_NOBS
USE YOMSIZEOF, ONLY : SIZEOF_INT


IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: BUFR_IN(:)
!-----------------------------------------------------------------------
!**   Get some crucial information from BUFR-array for memory allocation


! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: nobs, j, error_code

write(log_io,*)'PRECHECK_BUFR_ARRAY:'

j = 0
nobs = 0

BUFR_DATALEN(j,1) = size(BUFR_IN)

if (size(BUFR_IN) > 0) then
  CALL util_numprod_array(BUFR_IN(1),&
   &size(BUFR_IN) * sizeof_int,&
   &'BUFR', error_code)
else
  error_code = 0
endif

if (error_code < 0) then
  write(log_io,'(1x,a,i10)')&
   &'*** Error in trying to calculate'//&
   &' # of products in BUFR-array "'//&
   &' : rc=',&
   &error_code 
  call endrun
else
  nobs = error_code
endif

BUFR_NOBS(j,1) = nobs

write(log_io,*)'                     # of msgs=',BUFR_NOBS(j,1)
write(log_io,*)'                     Data length=',BUFR_DATALEN(j,1)

END SUBROUTINE precheck_bufr_array




