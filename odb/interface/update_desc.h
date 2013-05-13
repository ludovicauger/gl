INTERFACE
SUBROUTINE update_desc(kpoolno, &
      & KLATLON_RAD)
USE PARKIND1  ,ONLY : JPIM
implicit none
INTEGER(KIND=JPIM), intent(in) :: kpoolno
INTEGER(KIND=JPIM), intent(in), optional :: KLATLON_RAD
END SUBROUTINE update_desc
END INTERFACE
