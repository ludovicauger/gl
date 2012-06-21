SUBROUTINE vmapsort(log_io, info, retcode,&
    &obs, &
    &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &split_box, number_of_obs_per_box, box_weight,&
    &CMA_DDRS,&
    &cmafile_out)
#include "tsmbkind.h"

USE yomvirt,  only : vnprocA,vnprocB
USE yomstdin, only : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(out) :: info(:), retcode
INTEGER_M,       intent(inout)   :: obs(:,:)
REAL_B,          intent(in)      :: CMA_INPUT_ARRAY(:)
INTEGER_M,       intent(in)      :: CMA_INPUT_PTR(:)
INTEGER_M,       intent(in)      :: &
    &split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER_M,       intent(in)      ::  &
    &number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL_B,          intent(in)      ::    &
    &box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL_B,          intent(inout)   :: CMA_DDRS(:,0:)
character(len=*), intent(in), optional :: cmafile_out
END SUBROUTINE vmapsort
