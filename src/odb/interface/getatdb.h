INTERFACE
SUBROUTINE getatdb(cdretr, kset, kinfo, kinfolen)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdretr
INTEGER(KIND=JPIM)         , intent(in) :: kset, kinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
END SUBROUTINE getatdb
END INTERFACE
