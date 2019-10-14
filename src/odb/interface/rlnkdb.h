INTERFACE
SUBROUTINE rlnkdb(parent, kpa, pchild, kch, klink, kret)
<<<<<<< HEAD
     USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02
implicit none
INTEGER(KIND=JPIM), intent(in)  :: kpa, kch
REAL(KIND=JPRD),    intent(in)  :: parent(:), pchild(:)
INTEGER(KIND=JPIM), intent(out) :: klink(:), kret
END SUBROUTINE rlnkdb
END INTERFACE
