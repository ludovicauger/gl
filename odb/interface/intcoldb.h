SUBROUTINE intcoldb(khandle, cdview, kintcol, ldbad)
!-- Returns highest column rank number that has integer types.
!   Warns if mixture of non-integers and integers were found
!   prior (and including) that column (i.e. LDBAD=.true.)
#include "tsmbkind.h"
implicit none
INTEGER_M    , intent(in)    :: khandle
character(len=*), intent(in) :: cdview
INTEGER_M    , intent(out)   :: kintcol
logical      , intent(out)   :: ldbad
END SUBROUTINE intcoldb
