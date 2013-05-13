INTERFACE
SUBROUTINE opendb(cdname, cdstat, kinfo, kinfolen)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM)    , intent(in)    :: kinfolen
INTEGER(KIND=JPIM)    , intent(inout) :: kinfo(kinfolen)
character(len=*), intent(in) :: cdname
character(len=*), intent(in) :: cdstat
END SUBROUTINE opendb
END INTERFACE
