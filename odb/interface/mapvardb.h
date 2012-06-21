SUBROUTINE mapvardb(kviews, cdname, ksize)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in) :: kviews, ksize(kviews)
character(len=*), intent(in) :: cdname(kviews)
END SUBROUTINE mapvardb
