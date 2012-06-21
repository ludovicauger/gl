      SUBROUTINE LAND (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
            
      USE YOAMSU  , ONLY : NFREQ, NSFC
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE
      
      REAL(KIND=JPRB) E_MOD (NFREQ,NSFC), CTHETA, T_S, TB_OBS (NFREQ), F_ICE, LWP, E_RET (NFREQ)
      REAL(KIND=JPRB) TB_DEP (NFREQ), DTB, DTB_MIN
      
      INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
      
      DTB_MIN = 9999.9_JPRB
      
      DO ISFC = 2, 3
	 DTB = 0.0_JPRB
	    
         DO IFREQ = 1, NFREQ
	    DTB = DTB + (TB_OBS (IFREQ) - T_S * E_MOD (IFREQ,ISFC)) ** 2.0
	 END DO
         DTB = SQRT (DTB)
	 
	 IF (DTB < DTB_MIN) THEN
	     DTB_MIN = DTB
	     ID_SFC  = ISFC
	 END IF	        	       
      END DO

      E_RET (:) = E_MOD (:,ID_SFC)

!* this are the new lines using F. Weng's 23.8, 31.4, 50.3 GHz land surface emissivities
      E_RET (1) =  7.344616E-01 + 7.651617E-04 * TB_OBS (1) &
                                + 4.906263E-03 * TB_OBS (2) &
                                - 4.967451E-03 * TB_OBS (3) 
      E_RET (2) =  6.540201E-01 - 1.602319E-03 * TB_OBS (1) &
                                + 6.560924E-03 * TB_OBS (2) &  
                                - 3.925177E-03 * TB_OBS (3)  
      E_RET (3) = -4.119000E-02 - 9.091600E-03 * TB_OBS (1) &
                                + 1.217200E-02 * TB_OBS (2) &  
                                + 4.885100E-04 * TB_OBS (3)  

      RETURN
      END SUBROUTINE LAND
