      SUBROUTINE crack_bufr_hdr(
     $        log_io, n, offset,
     $        BUFR_LEN, BUFR_PTR, BUFR_ARRAY,
     $        obs_type, obs_subtype, nbodies)



      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE COMSUP   , ONLY : NSP006


      implicit none

      integer, intent(in)  :: log_io, n, offset
      integer, intent(in)  :: BUFR_LEN(:), BUFR_PTR(:), BUFR_ARRAY(:)
      integer, intent(out) :: obs_type(:), obs_subtype(:), nbodies(:)

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "endrun.h"
      END INTERFACE

      integer
     $     KSUP   (NPSUP ) , 
     $     KSEC0  (NPSEC0) , 
     $     KSEC1  (NPSEC1) ,
     $     KSEC2  (NPSEC2)

      integer j, error_code

      do j=1,n
         CALL BUS012(BUFR_LEN(j), BUFR_ARRAY(BUFR_PTR(j)+1), 
     $        KSUP,KSEC0,KSEC1,KSEC2,
     $        error_code)
         
         if (error_code /= 0) then
         write(log_io,*)
     $   'CRACK_BUFR_HDR: Error code ',error_code,' from BUS012'
         write(log_io,*)
     $   '                Loop index j=',j,' with offset ',offset
         CALL ENDRUN
         endif

         obs_type(j)    = KSEC1(NS1006)
         obs_subtype(j) = KSEC1(NS1007)
         nbodies(j)     = KSUP (NSP006)
      enddo

      END SUBROUTINE crack_bufr_hdr
