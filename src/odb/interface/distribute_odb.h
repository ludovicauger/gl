INTERFACE
SUBROUTINE DISTRIBUTE_ODB(log_io, dbase, &
                       force_writable, force_swapout, &
                       kandat, kantim, knmxupd, &
                       ktbmar, ktfmar, &
                       num_time_slots)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(inout) :: kandat, kantim, num_time_slots
INTEGER(KIND=JPIM), intent(in) :: ktbmar, ktfmar, knmxupd
logical  , intent(in) :: force_writable, force_swapout
character(len=*), intent(in) :: dbase
END SUBROUTINE DISTRIBUTE_ODB
END INTERFACE
