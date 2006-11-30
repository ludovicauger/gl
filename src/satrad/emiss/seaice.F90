      SUBROUTINE SEAICE (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

! amsu_surf

      USE YOAMSU  , ONLY : NFREQ, NSFC
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE 
      
      REAL(KIND=JPRB) E_MOD (NFREQ,NSFC), CTHETA, T_S, TB_OBS (NFREQ), F_ICE, LWP, E_RET (NFREQ)

      REAL(KIND=JPRB) E_ACT, DTB, DTB_MIN, TB_DEP (NFREQ)
      REAL(KIND=JPRB) A, B, C, D
      
      INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
            
!* sea ice fraction retrieved from local (retrieved) emissivity vs. open water emissivity (at 23.8 GHz)
      A =  1.7340E+00 - 0.6236E+00 * CTHETA                            
      B =  6.9906E-03 + 2.5512E-03 * CTHETA
      C = -1.0666E-03
      D = -9.0883E-03

      E_ACT = A + B * TB_OBS (2) + C * TB_OBS (1) + D * TB_OBS (3)      

!* interpolate between open water and fresh sea ice emissivities
      F_ICE = (E_ACT - E_MOD (1,1)) / (E_MOD (1,7) - E_MOD (1,1))        
     
      IF (F_ICE .GT. 1.0) F_ICE = 1.0_JPRB
      IF (F_ICE .LT. 0.0) F_ICE = 0.0_JPRB

      DTB_MIN = 9999.9_JPRB
      
      IF (F_ICE > 0.5) THEN      
         DO ISFC = 7, 9
	    DTB = 0.0_JPRB
	    
            DO IFREQ = 1, NFREQ
	       E_ACT = E_MOD (IFREQ,1) + F_ICE * (E_MOD (IFREQ,ISFC) - E_MOD (IFREQ,1)) 
	       
	       DTB   = DTB + (TB_OBS (IFREQ) - T_S * E_ACT) ** 2.0
	    END DO
            DTB = SQRT (DTB)
	    
	    IF (DTB < DTB_MIN) THEN
	       DTB_MIN = DTB
	       ID_SFC  = ISFC
	    END IF	        	       
         END DO

         E_RET (:) = E_MOD (:,1) + F_ICE * (E_MOD (:,ID_SFC) - E_MOD (:,1)) 
      END IF

      RETURN
      END SUBROUTINE SEAICE
