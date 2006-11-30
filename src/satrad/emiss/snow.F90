      SUBROUTINE SNOW (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

      USE YOAMSU  , ONLY : NFREQ, NSFC
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE
      
      REAL(KIND=JPRB) E_MOD (NFREQ,NSFC), CTHETA, T_S, TB_OBS (NFREQ), F_ICE, LWP, E_RET (NFREQ)
      REAL(KIND=JPRB) TB_DEP (NFREQ), E_WAT, E_SNOW, E_ACT

      REAL(KIND=JPRB) DTB, DTB_MIN
      
      INTEGER(KIND=JPIM) ID_SFC, IFREQ, ISFC
      
      DTB_MIN = 9999.9_JPRB
      
      IF ((TB_OBS (1) - TB_OBS (2) > 1.0 .AND. TB_OBS (4) < 230.0) .OR. &
     &    (TB_OBS (1) - TB_OBS (4) > 1.0 .AND. TB_OBS (1) < 258.0)) THEN
     
         DO ISFC = 4, 6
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

         IF (F_ICE > 0.0) THEN
!* o/ ocean
            E_RET (:) = E_MOD (:,1) + F_ICE * (E_MOD (:,ID_SFC) - E_MOD (:,1)) 
         ELSE
!* o/ land
            E_RET (:) = E_MOD (:,ID_SFC)                              
         END IF
      END IF

      RETURN
      END SUBROUTINE SNOW 
