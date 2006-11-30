      SUBROUTINE OCEAN (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
            
      USE YOAMSU  , ONLY : NFREQ, NSFC
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE
      
      REAL(KIND=JPRB) E_MOD (NFREQ,NSFC), CTHETA, T_S, TB_OBS (NFREQ), F_ICE, LWP, E_RET (NFREQ)
      REAL(KIND=JPRB) TB_DEP (NFREQ)

      REAL(KIND=JPRB) D0, D1, D2
      
      INTEGER(KIND=JPIM) ID_SFC

      D0  =  8.240 - (2.622 - 1.846 * CTHETA) * CTHETA
      D1  =  0.754
      D2  = -2.265
      
      IF (TB_OBS (1) < 285.0 .AND. TB_OBS (2) < 285.0) &
     &    LWP = CTHETA * (D0 + D1 * LOG (285.0 - TB_OBS (1)) &
     &	                     + D2 * LOG (285.0 - TB_OBS (2)))
     
!* ocean
      ID_SFC = 1
      E_RET (:) = E_MOD (:,1)
      
!* clouds o/ ocean
      IF (LWP > 0.1) ID_SFC = 10
!* rain o/ ocean
      IF (LWP > 0.3) ID_SFC = 11
      
      RETURN
      END SUBROUTINE OCEAN
