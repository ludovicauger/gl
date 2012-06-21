FUNCTION array_bounds_db(POBSAR,KSIZE,KADDR,CDFILE,KLINE) RESULT(z)

#include "tsmbkind.h"
USE odbshared, only : ODB_abort
implicit none
INTEGER_M, INTENT(IN)        :: KSIZE,KADDR,KLINE
REAL_B, INTENT(IN)           :: POBSAR(*)
CHARACTER(len=*), INTENT(IN) :: CDFILE
REAL_B z

if (KADDR < 1 .or. KADDR > KSIZE) then
  write(0,*) &
      '*** Error: Invalid POBSAR(1:',KSIZE,') address ',KADDR,&
      ' in "'//trim(CDFILE)//'", line = ',KLINE
  CALL ODB_abort('ARRAY_BOUNDS_DB', 'Invalid POBSAR-address', KADDR)
endif

z = POBSAR(KADDR)
END FUNCTION array_bounds_db
