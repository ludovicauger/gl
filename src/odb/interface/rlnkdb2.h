INTERFACE
SUBROUTINE rlnkdb2(koffset, &
                  parr_in, klda, krows, kcol1, kcol2, &
                  ktarget, karr_out)
<<<<<<< HEAD
  USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02
implicit none
INTEGER(KIND=JPIM), intent(in)  :: koffset
INTEGER(KIND=JPIM), intent(in)  :: klda, krows, kcol1, kcol2, ktarget
REAL(KIND=JPRD)   , intent(in)  :: parr_in(klda, kcol1:kcol2)
INTEGER(KIND=JPIM), intent(out) :: karr_out(krows + 1)
END SUBROUTINE rlnkdb2
END INTERFACE
