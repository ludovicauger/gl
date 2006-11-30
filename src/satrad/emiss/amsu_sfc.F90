      SUBROUTINE AMSU_SFC (CTHETA, ID_LS, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET, TB_DEP)

USE PARKIND1  ,ONLY : JPIM     ,JPRB 

!* AMSU surface identification from R. Ferraro et al.
!* (http://psbsgi1.nesdis.noaa.gov:8080/PSB/IMAGES/mspps/mspps.html)
!* P.Bauer 11/07/2000

!* Emissivity calculation from Grody (IEEE TGARS, 26, 850-859, 1988)

!* in:    CTHETA = cosine of zenith angle
!*        ID_LS  = land/sea flag (0: ocean, 1: land)
!*        TB_OBS = observed brightness temperature at 23.8, 31.4, 50.3, 89.9 GHz
!* out:   ID_SFC = surface type ID (1: water, 
!*                                  2: dry land  (caution: includes vegetation)
!*                                  3: wet land  (caution: may represent land-water mixture)
!*                                  4: wet snow  (caution: may also be snow without significant scattering)
!*                                  5: dry snow
!*                                  6: refrozen snow 
!*                                  7: new sea ice, 
!*                                  8: 2nd yr. sea ice
!*                                  9: multi yr. sea ice
!*                                 10: clouds over water
!*                                 11: rain over water/land
!*        F_ICE  = fraction of sea ice overage
!*        LWP    = cloud liquid water path (over ocean)
!*        E_RET  = surface emissivity at 23.8, 31.4, 50.3, 89.9 GHz
!*        TB_DEP = departures (TB_obs - T_skin * emissivity)

      USE YOAMSU  , ONLY : NFREQ, NSFC
      USE YOMLUN2 , ONLY : NULOUT
      
      IMPLICIT NONE
      
      REAL(KIND=JPRB) CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL(KIND=JPRB) TB_DEP (NFREQ), E_MOD (NFREQ,NSFC)

      INTEGER(KIND=JPIM) ID_LS, ID_SFC

!* reset output      
      F_ICE      = 0.0_JPRB
      LWP        = 0.0_JPRB
      E_RET  (:) = 0.0_JPRB
      TB_DEP (:) = 0.0_JPRB
      
!* pre-calculate emissivities at 23.8, 31.4, 50.3, 89.9 GHz for 9 sfc. types
      CALL E_GRODY (E_MOD)
      
!* o/ ocean
      IF (ID_LS == 0) THEN                                                  
         ID_SFC = 1
!* check sea ice fraction
         CALL SEAICE (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      
!* if sea ice and enough scattering then snow may be present
         IF (F_ICE > 0.5) THEN 
            IF (ID_SFC > 7) CALL SNOW (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)

	 ELSE
!* if not, either cloudfree/rainfree ocean or clouds/rain
	    CALL OCEAN (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
	 END IF
      ELSE  
         ID_SFC = 2
!* o/ land
         CALL LAND (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)   
 
!* raincheck o/ land
	 IF (TB_OBS (1) - TB_OBS (4) > 3.0) ID_SFC = 11
	 
!* same snow check as for seaice (may override rain o/ land)
         CALL SNOW (E_MOD, CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET) 
      END IF
      
!* mark weird emissivites (model will not provide 1.0)
      WHERE (E_RET > 1.0 .OR. E_RET < 0.1) E_RET (:) = 1.0_JPRB
      
!* get primitive TB-departures and cut off too low emissivities
      TB_DEP (:) = TB_OBS (:) - E_RET (:) * T_S

      RETURN
      END SUBROUTINE AMSU_SFC
