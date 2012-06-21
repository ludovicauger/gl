SUBROUTINE free_mem(cd_case)

#include "tsmbkind.h"

use parobs, only    : JP_realen
USE YOMFIELDS, ONLY : FIELDS
use yomiod, only : nout, nstderr


IMPLICIT NONE

character*(*), intent(in) :: cd_case

! === END OF INTERFACE BLOCK ===
INTEGER_M :: cnt

write(NOUT,*)'FREE_MEM: "'//cd_case//'"'

cnt = 0

if (cd_case == 'OBS_FILE') then

  call memory_usage(NOUT,'OBS_FILE',-cnt,JP_realen)

else if (cd_case == 'FIELDS.fields') then

  if (allocated(FIELDS)) then
    cnt = cnt + size(FIELDS)
    deallocate(FIELDS)
  endif

  call memory_usage(NOUT,'FIELDS(fields)',-cnt,JP_realen)

else
  write(nstderr,*)'FREE_MEM: Unrecognized keyword "'//cd_case//'"'
  call ENDRUN
endif

END SUBROUTINE free_mem
