SUBROUTINE merge_clusters_odb(&
    &along_what,&
    &log_io, key, np, proc_pos,&
    &obs, break_even, &
    &nobs)

#include "tsmbkind.h"

IMPLICIT NONE

character*(*), intent(in) :: along_what
INTEGER_M, intent(in)       :: log_io, key, np, proc_pos
INTEGER_M, intent(inout)    :: obs(:,0:)
INTEGER_M, intent(inout)    :: break_even(np)
INTEGER_M, intent(inout)    :: nobs(np)
END SUBROUTINE merge_clusters_odb
