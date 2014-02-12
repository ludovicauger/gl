INTERFACE
SUBROUTINE shuffledb(cdname_in, cdname_out, kall, kandat, kantim, knmxupd, kpes)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdname_in, cdname_out
INTEGER(KIND=JPIM), intent(in) :: kall, kandat, kantim, knmxupd, kpes
END SUBROUTINE shuffledb
END INTERFACE
