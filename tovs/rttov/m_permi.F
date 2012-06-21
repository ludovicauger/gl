      SUBROUTINE M_PERMI (F_GHZ, T_K, EPS_R, EPS_I)

!  Permittivity of ice (no ionic contr.) from Hufford (1991), 
!  modified by Mishima et al. (1983), Maetzler and Wegmueller (1987)
!  P. Bauer 08/03/2000

      IMPLICIT NONE

      REAL F_GHZ, FAC
      REAL EPS_R, EPS_I, ALPHA, BETA, BETAM, DBETA, THETA, T_K, TK

      TK = T_K
      IF (TK .GT. 273.16) TK = 273.16
      
      EPS_R = 3.1884 + 9.1 E-04 * (TK - 273.0)

      THETA = 300.0 / TK
      ALPHA = 1.0 E-04 * (50.4 + 62.0 * (THETA - 1.0))
     +      * EXP (-22.1 * (THETA - 1.0))
     
      FAC   = EXP (335.0 / TK)
      BETAM = 0.0207 * FAC / (TK * (FAC - 1.0) * (FAC - 1.0))
     +      + 1.16 E-11 * F_GHZ  * F_GHZ 
      DBETA = EXP (-10.02 + 0.0364 * (TK - 273.0))
      BETA  = BETAM + DBETA 
     
      EPS_I = ALPHA / F_GHZ + BETA * F_GHZ

      RETURN
      END
