SUBROUTINE QSATW(P,T,QS)
  
  USE glkind,           ONLY : jprb
  USE konstants,        ONLY : epsilo

  IMPLICIT NONE

  REAL(kind=jprb), INTENT(in) :: P, T

  REAL(kind=jprb), INTENT(out) :: QS

!   COMPUTES SATURATED SPECIFIC HUMIDITY (QS=EPSILON*EMAX(T)/P)
!   EVAPORATION PRESSURE CALCULATED OVER WATER

  REAL(KIND=jprb) :: esw
  REAL(KIND=jprb) :: c1es,c2es,c3es,c4es

  PARAMETER (c1es=610.78_jprb,c2es=17.269_jprb,c3es=273.16_jprb,c4es=35.86_jprb)

  esw = c1es*exp(c2es*(T-c3es)/(T-c4es))

  QS = (esw*epsilo)/(P-((1.-epsilo)*esw))

  RETURN

END SUBROUTINE QSATW
