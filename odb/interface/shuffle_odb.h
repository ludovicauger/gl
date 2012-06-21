SUBROUTINE SHUFFLE_ODB(log_io, dbase_in, dbase_out, &
                       force_writable, force_swapout, &
                       kandat, kantim, knmxupd, &
                       ktbmar, ktfmar, &
                       num_time_slots, &
                       kprocA, kprocB, &
                       KWTMETHOD, LdWTINDEP, LdWTREMAP)
#include "tsmbkind.h"

implicit none

INTEGER_M, intent(in) :: log_io, kprocA, kprocB
INTEGER_M, intent(inout) :: kandat, kantim
INTEGER_M, intent(in) :: ktbmar, ktfmar, num_time_slots, knmxupd
INTEGER_M, intent(in) :: KWTMETHOD
logical  , intent(in) :: force_writable, force_swapout, LdWTINDEP, LdWTREMAP
character(len=*), intent(in) :: dbase_in, dbase_out
END SUBROUTINE SHUFFLE_ODB
