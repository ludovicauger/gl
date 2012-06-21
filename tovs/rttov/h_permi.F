      SUBROUTINE H_PERMI (F_GHZ, T_K, EPS_R, EPS_I)

! Permittivity of ice (no ionic contr.) from Hufford (1991)
!  P. Bauer 08/03/2000

      IMPLICIT NONE

      REAL F_GHZ, EPS_R, EPS_I, A, B, THETA, T_K, TK

      EPS_R = 3.15

      TK = T_K
      IF (TK .GT. 273.16) TK = 273.16

      THETA = 300.0 / TK
      A     = 1.0 E-04 * (50.4 + 62.0 * (THETA - 1.0))
     +      * EXP (-22.1 * (THETA - 1.0))
      B     = 1.0 E-04 * (0.633 / THETA - 0.131)
     +      + (7.36 E-04 * THETA / (THETA - 0.9927))
     +      * (7.36 E-04 * THETA / (THETA - 0.9927))
      EPS_I = A / F_GHZ + B * F_GHZ

      RETURN
      END
