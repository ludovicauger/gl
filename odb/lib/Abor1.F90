SUBROUTINE ABOR1(msg)
#include "tsmbkind.h"
implicit none
character(len=*),intent(in) :: msg
write(0,*) 'Calling dummy ABOR1 under ODB ...'
write(0,*) msg
call abort()
END SUBROUTINE ABOR1

SUBROUTINE BEXIT(iret)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in) :: iret
#ifdef RS6K
call xl__trbk()
#endif
call exit(iret)
END SUBROUTINE BEXIT
