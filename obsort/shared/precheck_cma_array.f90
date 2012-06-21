SUBROUTINE precheck_cma_array(log_io, ddr_in)


#include "tsmbkind.h"

USE YOMSTDIN , ONLY : CMA_DATALEN,CMA_NOBS
USE YOMCMDDR , ONLY : NCD1TO   ,NCD1AL



IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
REAL_B,    intent(in) :: ddr_in(:)



! === END OF INTERFACE BLOCK ===
INTERFACE
#include "sync_timeslot_data.h"
END INTERFACE

INTEGER_M :: j, pddr_1, lenddr
REAL_B :: ddr_1(size(ddr_in))

j = 0
pddr_1 = 0
lenddr = size(ddr_in)

if (pddr_1 + NCD1AL <= lenddr) then
  CMA_DATALEN(j,1) = ddr_in(pddr_1 + NCD1AL)
else
  CMA_DATALEN(j,1) = 0
endif

if (pddr_1 + NCD1TO <= lenddr) then
  CMA_NOBS(j,1)    = ddr_in(pddr_1 + NCD1TO)
else
  CMA_NOBS(j,1)    = 0
endif

write(log_io,*)'                       # of obs.=',CMA_NOBS(j,1)
write(log_io,*)'                     Data length=',CMA_DATALEN(j,1)


ddr_1(:) = ddr_in(:)
!--   Synchronize timeslot info in DDR#1 across the proc boundaries
CALL sync_timeslot_data(log_io, ddr_1)


END SUBROUTINE precheck_cma_array
