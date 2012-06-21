#ifdef RS6K
@PROCESS NOEXTCHK
#endif
SUBROUTINE uniquenumdb(p, kldim, kvals, klen, keff)

#include "tsmbkind.h"

implicit none
INTEGER_M, intent(in)  :: klen, kldim, kvals
REAL_B,    intent(in)  :: p(kldim, klen)
INTEGER_M, intent(out) :: keff
INTEGER_M, parameter :: UI_RATIO = 2 ! sizeof(real(8)) / sizeof(integer(4))
INTEGER_M :: hash(klen)
INTEGER_M i, itag, is_unique, ihash

keff = 0
if (klen <= 1) then
  keff = klen
  return
endif

CALL cODB_hash_init()

CALL cODB_vechash(&
     kvals * UI_RATIO, &
     kldim * UI_RATIO,&
     klen, &
     p(1,1), hash(1))

keff = 0
do i=1,klen
  itag = i
  CALL cODB_d_unique( &
       kvals, p(1,i), hash(i), &
       is_unique, itag, ihash)
  if (is_unique == 1) keff = keff + 1
enddo

CALL cODB_hash_init()

END SUBROUTINE uniquenumdb
