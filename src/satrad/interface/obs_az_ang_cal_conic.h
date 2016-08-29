INTERFACE
subroutine obs_az_ang_cal_conic(latdeg,londeg,azm,scannum,error)
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  implicit none
  integer(JPIM),intent(in) :: scannum
  real(JPRB),intent(in)  :: latdeg(scannum)
  real(JPRB),intent(in)  :: londeg(scannum)
  real(JPRB),intent(out) :: azm(scannum) ! satellite azimuth angle (deg)
  integer(JPIM),intent(out) :: error ! 0 = all OK ; Not 0 = failed to compute azimuth
END SUBROUTINE obs_az_ang_cal_conic
END INTERFACE
