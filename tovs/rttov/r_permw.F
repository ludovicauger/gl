      SUBROUTINE R_PERMW (F_GHZ, T_K, EPS_R, EPS_I)
!
! Permittivity of water from Ray (1972)
! P. Bauer 08/03/2000

      IMPLICIT NONE

      INTEGER, PARAMETER :: NW = 3

      REAL :: FAC0, FAC1, FAC2, FAC3, FAC4
      REAL :: CONV, PI, GHZTOHZ
      REAL :: T_K, CTEMP

      REAL :: EPSSTAT, EPSINF, EPS_R, EPS_I
      REAL :: F_GHZ, ALPHA, SIGMA, LAMBDA, LAMBDAS

      REAL                :: W_MICRON 
      REAL, DIMENSION(NW) :: W_MICRON0, BETA, DELTA, GAMMA
      REAL                :: THETA, EXPO
      REAL, DIMENSION(2)  :: R_REF
      
      COMPLEX             :: C_REF
      
      EQUIVALENCE (C_REF, R_REF (1))
      
      INTEGER I100

      DATA W_MICRON0 / 17.0 , 62.0 , 300.0  /
      DATA BETA      /  0.39,  0.41,   0.25 /
      DATA DELTA     /  0.45,  0.35,   0.47 /
      DATA GAMMA     /  1.3 ,  1.7 ,   3.0  /

      COMMON / ENVIRO1 / CONV, PI, GHZTOHZ

      CTEMP   = T_K - 273.15
      LAMBDA  = 29.997 / F_GHZ
      
      FAC0    = CTEMP - 25.0
      EPSSTAT = 78.54 * (1.0 - 4.579 E-03 * FAC0
     +                       + 1.19  E-05 * FAC0 * FAC0
     +                       - 2.8   E-08 * FAC0 * FAC0 * FAC0)
      EPSINF  = 5.27137 + 0.0216474 * CTEMP - 0.00131198 * CTEMP * CTEMP
      ALPHA   = -16.8129 / T_K + 0.0609265
      LAMBDAS = 0.00033836 * EXP (2513.98 / T_K)
      
      SIGMA   = 12.5664 E+08

      FAC1    = (LAMBDAS / LAMBDA) ** (1.0 - ALPHA)
      FAC2    = (LAMBDAS / LAMBDA) ** (2.0 * (1.0 - ALPHA))
      FAC3    = SIN (ALPHA * PI / 2.0)
      FAC4    = COS (ALPHA * PI / 2.0)
      
      EPS_R = EPSINF + (EPSSTAT - EPSINF) * (1.0 + FAC1 * FAC3)
     +        / (1.0 + 2.0 * FAC1 * FAC3 + FAC2)
      EPS_I = (EPSSTAT - EPSINF) * FAC1 * FAC4
     +        / (1.0 + 2.0 * FAC1 * FAC3 + FAC2)
     +        + SIGMA * LAMBDA * 18.8307 E-10
     
      C_REF = SQRT (CMPLX (EPS_R,EPS_I))
      
!** eq. 8
      IF (F_GHZ .GT. 100.0) THEN
         W_MICRON = 29.997 E+04 / F_GHZ
	 THETA    = 1.0 E-04 * (T_K - 298.0) 
     +	          * EXP ((W_MICRON / 4.0) ** 0.25)
     
         DO 100 I100 = 1, NW
	    EXPO = ABS (LOG (W_MICRON / W_MICRON0 (I100)) 
     +	         / DELTA (I100))
	    
	    R_REF (2) = R_REF (2) 
     +	              + BETA (I100) / EXP (EXPO ** GAMMA (I100))	    
100	 CONTINUE      
      
         EPS_R = R_REF (1) * R_REF (1) - R_REF (2) * R_REF (2) 
	 EPS_I = 2 * R_REF (1) * R_REF (2)
      END IF

      RETURN
      END
