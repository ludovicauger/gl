      SUBROUTINE matchup_report(
     $     log_io, 
     $     CCMA, ECMA,
     $     error_code)
      implicit none
      integer, intent(in) :: log_io
      real, intent(in)    :: CCMA(:)
      real, intent(inout) :: ECMA(:)
      integer, intent(out):: error_code
      END SUBROUTINE matchup_report
