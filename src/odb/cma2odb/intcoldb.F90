SUBROUTINE intcoldb(khandle, cdview, kintcol, ldbad)
!-- Returns highest column rank number that has integer types.
!   Warns if mixture of non-integers and integers were found
!   prior (and including) that column (i.e. LDBAD=.true.)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbutil, only : ODB_getnames
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
INTEGER(KIND=JPIM)    , intent(in)    :: khandle
character(len=*), intent(in) :: cdview
INTEGER(KIND=JPIM)    , intent(out)   :: kintcol
logical      , intent(out)   :: ldbad
INTEGER(KIND=JPIM) :: itypes, j, iret
character(len=64), allocatable :: types(:)
logical,   allocatable :: LLint(:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('INTCOLDB',0,ZHOOK_HANDLE)
kintcol = 0
ldbad = .TRUE.

itypes = ODB_getnames(khandle, cdview, 'type')
allocate(types(itypes))
allocate(LLint(itypes))
iret = ODB_getnames(khandle, cdview, 'type', types)

if (iret /= itypes) then
  CALL abortdb('INTCOLDB',&
   & 'Inconsistent no. of type-strings returned',iret) 
endif

do j=1,itypes
  LLint(j) = ( &
   & index(types(j),'int') > 0 .or. &
   & types(j) == 'linkoffset_t' .or. &
   & types(j) == 'linklen_t' .or. &
   & types(j) == 'Bitfield' .or. &
   & types(j) == 'yyyymmdd' .or. &
   & types(j) == 'hhmmss' .or. &
   & index(types(j),'short') > 0 .or. &
   & index(types(j),'char') > 0)
  if (LLint(j)) kintcol = j
enddo

if (kintcol > 0) then
  ldbad = any(.not.LLint(1:kintcol))
endif

deallocate(LLint)
deallocate(types)
IF (LHOOK) CALL DR_HOOK('INTCOLDB',1,ZHOOK_HANDLE)

END SUBROUTINE intcoldb
