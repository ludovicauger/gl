SUBROUTINE intcoldb(khandle, cdview, kintcol, ldbad)
!-- Returns highest column rank number that has integer types.
!   Warns if mixture of non-integers and integers were found
!   prior (and including) that column (i.e. LDBAD=.true.)
#include "tsmbkind.h"
USE odbutil, only : ODB_getnames
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
INTEGER_M    , intent(in)    :: khandle
character(len=*), intent(in) :: cdview
INTEGER_M    , intent(out)   :: kintcol
logical      , intent(out)   :: ldbad
INTEGER_M :: itypes, j, iret
character(len=64), allocatable :: types(:)
logical,   allocatable :: LLint(:)

kintcol = 0
ldbad = .TRUE.

itypes = ODB_getnames(khandle, cdview, 'type')
allocate(types(itypes))
allocate(LLint(itypes))
iret = ODB_getnames(khandle, cdview, 'type', types)

if (iret /= itypes) then
  CALL abortdb('INTCOLDB',&
               'Inconsistent no. of type-strings returned',iret)
endif

do j=1,itypes
  LLint(j) = ( &
      index(types(j),'int') > 0 .or. &
      index(types(j),'short') > 0 .or. &
      index(types(j),'char') > 0 .or. &
      types(j) == 'Bitfield' .or. &
      types(j) == 'hhmmss' .or. &
      types(j) == 'yyyymmdd' )
  if (LLint(j)) kintcol = j
enddo

if (kintcol > 0) then
  ldbad = any(.not.LLint(1:kintcol))
endif

deallocate(LLint)
deallocate(types)

END SUBROUTINE intcoldb
