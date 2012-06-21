      SUBROUTINE L_PERMW (F_GHZ, T_K, EPS_R, EPS_I)
!
! Permittivity of water (no ionic contr.) from Liebe et al. (1989)
!  P. Bauer 08/03/2000

      IMPLICIT NONE

      REAL EPS0, EPS1, EPS2, FP, FS, FAC1, FAC2, FAC3, FAC4, FAC5, FAC6
      REAL T_K, THETA

      REAL F_GHZ, EPS_R, EPS_I

      THETA = 300.0 / T_K
      FAC1  = THETA - 1.0
      FAC2  = FAC1 * FAC1

      EPS0 = 77.66 + 103.3 * FAC1
      EPS1 = 5.48
      EPS2 = 3.51
      
      FP   = 20.09 -  142.0 * FAC1 + 294.0 * FAC2
      FS   = 590.0 - 1500.0 * FAC1
     
      FAC3 = F_GHZ / FP
      FAC4 = 1.0 + FAC3 * FAC3
      FAC5 = F_GHZ / FS
      FAC6 = 1.0 + FAC5 * FAC5
     
      EPS_R = (EPS0 - EPS1) / FAC4  
     +      + (EPS1 - EPS2) / FAC6 + EPS2
      EPS_I = (EPS0 - EPS1) * FAC3 / FAC4 
     +      + (EPS1 - EPS2) * FAC5 / FAC6

      RETURN
      END
