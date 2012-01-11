SUBROUTINE SHUFFLE_ODB(log_io, dbase_in, dbase_out, &
                       force_writable, force_swapout, force_all, &
                       kandat, kantim, knmxupd, &
                       ktbmar, ktfmar, &
                       num_time_slots, &
                       kprocA, kprocB, &
                       KWTMETHOD, LdWTINDEP, LdWTREMAP, LIFS)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

implicit none

INTEGER(KIND=JPIM), intent(in) :: log_io, kprocA, kprocB
INTEGER(KIND=JPIM), intent(inout) :: kandat, kantim, num_time_slots
INTEGER(KIND=JPIM), intent(in) :: ktbmar, ktfmar, knmxupd
INTEGER(KIND=JPIM), intent(in) :: KWTMETHOD
logical  , intent(in) :: force_writable, force_swapout, force_all, LdWTINDEP, LdWTREMAP, LIFS
character(len=*), intent(in) :: dbase_in, dbase_out
END SUBROUTINE SHUFFLE_ODB
