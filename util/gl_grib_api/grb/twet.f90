SUBROUTINE TWET(P,T,Q,EPS,TIW)

! Routine to calculate wet bulb temperature
! Esbjörn Olsson SMHI 2013

  USE glkind,           ONLY : jprb
  USE konstants,        ONLY : levap, cp

  IMPLICIT NONE

  REAL(kind=jprb), INTENT(in) :: P, T, Q, EPS

  REAL(kind=jprb), INTENT(out) :: TIW

  REAL(kind=jprb) :: T2, B, F, TLOW, THIGH, DQSDT, DFDT, DT, QSAT, QSATH, QSATL


  T2 = T
  B = levap/cp

  DO

     CALL QSATW(P,T2,QSAT)
     F = T2-T+B*(QSAT-Q)
     TLOW = T2-0.1_jprb
     THIGH = T2+0.1_jprb
     CALL QSATW(P,TLOW,QSATL)
     CALL QSATW(P,THIGH,QSATH)
     DQSDT = 5._jprb*(QSATH-QSATL)
     DFDT = 1._jprb+B*DQSDT
     DT = -F/DFDT
     T2 = T2+DT
     IF(ABS(DT) < EPS)EXIT

  ENDDO

  TIW = T2

  RETURN

END SUBROUTINE TWET
