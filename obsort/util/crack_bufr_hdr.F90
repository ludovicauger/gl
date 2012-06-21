SUBROUTINE crack_bufr_hdr(&
        &log_io, n, offset,&
        &BUFR_LEN, BUFR_PTR, BUFR_ARRAY,&
        &obs_type, obs_subtype, nbodies)



#include "tsmbkind.h"

USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2
USE COMSEC1  , ONLY : NS1006   ,NS1007
USE COMSUP   , ONLY : NSP006



IMPLICIT NONE


INTEGER_M, intent(in)  :: log_io, n, offset
INTEGER_M, intent(in)  :: BUFR_LEN(:), BUFR_PTR(:), BUFR_ARRAY(:)
INTEGER_M, intent(out) :: obs_type(:), obs_subtype(:), nbodies(:)



! === END OF INTERFACE BLOCK ===
INTEGER_M ::&
     &KSUP   (NPSUP ) , &
     &KSEC0  (NPSEC0) , &
     &KSEC1  (NPSEC1) ,&
     &KSEC2  (NPSEC2)

INTEGER_M :: j, error_code

do j=1,n
  CALL BUS012(BUFR_LEN(j), BUFR_ARRAY(BUFR_PTR(j)+1),&
   &KSUP,KSEC0,KSEC1,KSEC2,&
   &error_code)

  if (error_code /= 0) then
    write(log_io,*)'CRACK_BUFR_HDR: Error code ',error_code,' from BUS012'
    write(log_io,*)'                Loop index j=',j,' with offset ',offset
    CALL ABOR1('SUBROUTINE crack_bufr_hdr')
  endif

  obs_type(j)    = KSEC1(NS1006)
  obs_subtype(j) = KSEC1(NS1007)
  nbodies(j)     = KSUP (NSP006)
enddo

END SUBROUTINE crack_bufr_hdr
