SUBROUTINE syncdb()
#include "tsmbkind.h"
use odbmp, only : ODBMP_sync
implicit none
CALL ODBMP_sync()
END SUBROUTINE syncdb
