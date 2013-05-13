INTERFACE
SUBROUTINE intcoldb(khandle, cdview, kintcol, ldbad)
!-- Returns highest column rank number that has integer types.
!   Warns if mixture of non-integers and integers were found
!   prior (and including) that column (i.e. LDBAD=.true.)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM)    , intent(in)    :: khandle
character(len=*), intent(in) :: cdview
INTEGER(KIND=JPIM)    , intent(out)   :: kintcol
logical      , intent(out)   :: ldbad
END SUBROUTINE intcoldb
END INTERFACE
