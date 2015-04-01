INTERFACE
subroutine SatMidpoint(latA,lonA,latC,lonC,latM,lonM)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none
  real(JPRB),intent(in)  :: latA, lonA ! radian
  real(JPRB),intent(in)  :: latC, lonC
  real(JPRB),intent(out) :: latM, lonM ! midpoint
END SUBROUTINE SatMidpoint
END INTERFACE
