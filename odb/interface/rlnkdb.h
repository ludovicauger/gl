SUBROUTINE rlnkdb(parent, kpa, pchild, kch, klink, kret)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in)  :: kpa, kch
REAL(KIND=JPRB),    intent(in)  :: parent(kpa), pchild(kch)
INTEGER(KIND=JPIM), intent(out) :: klink(kpa+1), kret
END SUBROUTINE rlnkdb
