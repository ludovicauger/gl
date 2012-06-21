       SUBROUTINE AMSU_SFCX (CTHETA, ID_LS, T_S, TB_OBS,   
     &                      ID_SFC, F_ICE, LWP, E_RET, TB_DEP)


!* AMSU surface identification from R. Ferraro et al.
!* (http://psbsgi1.nesdis.noaa.gov:8080/PSB/IMAGES/mspps/mspps.html)
!* P.Bauer 11/07/2000

!* Emissivity calculation from Grody (IEEE TGARS, 26, 850-859, 1991)
!* snow: dry snow
!* ice : second year ice

!* in:    CTHETA = cosine of zenith angle
!*        ID_LS  = land/sea flag (0: ocean, 1: land)
!*        TB_OBS = observed brightness temperature at 23.8, 31.4, 50.3, 89.9 GHz
!* out:   ID_SFC = surface type ID (1: water, 
!*                                  2: dry land
!*                                  3: wet land
!*                                  4: wet snow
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

      


      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG




      INTEGER ID_LS, I100
      
      ID_SFC     = 0
      F_ICE      = 0.0
      LWP        = 0.0
      E_RET  (:) = 0.0
      TB_DEP (:) = 0.0
     
      IF (ID_LS == 0) THEN                                                ! over ocean:
         CALL SEAICE (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      
         IF (ID_SFC > 7) 
     & CALL SNOW (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)   
	                                                                  ! snow over sea ice
	  IF (F_ICE < 0.5) THEN
	     CALL OCEAN (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
	      
	     CALL RAIN  (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)  ! clouds/rain over water
	  END IF
      ELSE  
         CALL LAND (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)   
 
	  IF (TB_OBS (1) - TB_OBS (4) > 3.0) ID_SFC = 11                   ! rain over land
         CALL SNOW (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)       ! snow over land
      END IF
      
      DO 100 I100 = 1, NFREQ
         TB_DEP (I100) = TB_OBS (I100) - E_RET (I100) * T_S
100   CONTINUE	 

      RETURN
      END SUBROUTINE AMSU_SFCX
!***********************************************************************
      REAL FUNCTION E_LIN (ID_SFC, F_ACT)



      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL  E_LOG

      
      REAL F_ACT

      E_LIN = AN (ID_SFC) + BN (ID_SFC) * ALOG10 (F_ACT)

      IF (F_ACT > 55.0) E_LIN = 0.0

      RETURN
      END FUNCTION E_LIN
!**
!***********************************************************************
      SUBROUTINE SEAICE (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)

      


      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG

      REAL E_WAT, E_ICE, E_ACT, DTB, DTB_MIN
      REAL A, B, C, D
      
      INTEGER I100, I110, I200
      
      A =  1.7340E+00 - 0.6236E+00 * CTHETA                           ! coefficients
      B =  6.9906E-03 + 2.5512E-03 * CTHETA
      C = -1.0666E-03
      D = -9.0883E-03

      E_ACT = A + B * TB_OBS (2) + C * TB_OBS (1) + D * TB_OBS (3)      ! emissivity at 23.8 GHz

      F_ICE = (E_ACT            - E_LIN (1, F (1)))  
     &      / (E_LIN (7, F (1)) - E_LIN (1, F (1)))                     ! fractional ice coverage
     
      IF (F_ICE > 1.0) F_ICE = 1.0
      IF (F_ICE < 0.0) F_ICE = 0.0

      DTB_MIN = 9999.9
      
      IF (F_ICE > 0.5) THEN      
         DO 100 I100 = 1, 3
	    DTB = 0.0
	    
            DO 110 I110 = 1, 3
               E_WAT = E_LIN (1       , F (I110))                       ! water emissivities
	       E_ICE = E_LIN (6 + I100, F (I110))                       ! ice emissivities
	    
	       E_ACT = E_WAT + F_ICE * (E_ICE - E_WAT)                  ! interpolation = fct.(F_ICE)
	       
	       DTB   = DTB + (TB_OBS (I110) - T_S * E_ACT)              ! TB-departures
     &                     * (TB_OBS (I110) - T_S * E_ACT)
110	    CONTINUE
            DTB = SQRT (DTB)
	    IF (DTB < DTB_MIN) THEN
	       DTB_MIN = DTB
	       ID_SFC  = 6 + I100
	    END IF	        	       
100      CONTINUE
      
         DO 200 I200 = 1, 4
            E_WAT = E_LIN (1     , F (I200))                            ! water emissivities
	    E_ICE = E_LIN (ID_SFC, F (I200))                            ! ice emissivities
	    
            E_RET (I200) = E_WAT + F_ICE * (E_ICE - E_WAT)              ! interpolation = fct.(F_ICE)
200      CONTINUE
      END IF

      RETURN
      END SUBROUTINE SEAICE
!**
!***********************************************************************
      SUBROUTINE RAIN (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
      



      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG

      REAL D0, D1, D2
            
      D0  =  8.240 - (2.622 - 1.846 * CTHETA) * CTHETA
      D1  =  0.754
      D2  = -2.265
      
      IF (TB_OBS (1) < 285.0 .AND. TB_OBS (2) < 285.0)  
     &    LWP = CTHETA * (D0 + D1 * ALOG (285.0 - TB_OBS (1))  
     &	                     + D2 * ALOG (285.0 - TB_OBS (2)))
     
      IF (LWP > 0.1) ID_SFC = 10                                     ! clouds
      IF (LWP > 0.3) ID_SFC = 11                                     ! rain
      
      RETURN
      END SUBROUTINE RAIN
!**
!***********************************************************************
      SUBROUTINE SNOW (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
            
      


      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG

      REAL DTB, DTB_MIN, E_WAT, E_SNOW
      
      INTEGER I100, I110, I200
      
      DTB_MIN = 9999.9
      
      IF ((TB_OBS (1) - TB_OBS (2) > 1.0 .AND. TB_OBS (4) < 230.0) .OR.  
     &    (TB_OBS (1) - TB_OBS (4) > 1.0 .AND. TB_OBS (1) < 258.0)) THEN
     
         DO 100 I100 = 1, 3
	    DTB = 0.0
	    
            DO 110 I110 = 1, 3
	       E_ACT = E_LIN (3 + I100, F (I110))                       ! snow emissivities
	    
	       DTB   = DTB + (TB_OBS (I110) - T_S * E_ACT)              ! TB-departures
     &                     * (TB_OBS (I110) - T_S * E_ACT)
110	    CONTINUE
            DTB = SQRT (DTB)
	    IF (DTB < DTB_MIN) THEN
	       DTB_MIN = DTB
	       ID_SFC  = 3 + I100
	    END IF	        	       
100      CONTINUE

         DO 200 I200 = 1, 3
            E_WAT  = E_LIN (1     , F (I200))                           ! water emissivities
	    E_SNOW = E_LIN (ID_SFC, F (I200))                           ! snow emissivities
	    
	    IF (F_ICE > 0.0) THEN 
                E_RET (I200) = E_WAT + F_ICE * (E_SNOW - E_WAT)         ! over water: interpolation = fct.(F_ICE)
            ELSE
	        E_RET (I200) = E_SNOW                                   ! snow over land emissivities
	    END IF	    
200      CONTINUE
      END IF

      RETURN
      END SUBROUTINE SNOW 
!**
!***********************************************************************
      SUBROUTINE LAND (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
            
      


      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG

      REAL DTB, DTB_MIN
      
      INTEGER I100, I110, I200
      
      DTB_MIN = 9999.9
      
      DO 100 I100 = 1, 2
    	 DTB = 0.0
	    
         DO 110 I110 = 1, 3
	    E_ACT = E_LIN (1 + I100, F (I110))                           ! land emissivities
	    
	    DTB   = DTB + (TB_OBS (I110) - T_S * E_ACT)                  ! TB-departures
     &                  * (TB_OBS (I110) - T_S * E_ACT)
110	 CONTINUE
         DTB = SQRT (DTB)
	 IF (DTB < DTB_MIN) THEN
	     DTB_MIN = DTB
	     ID_SFC  = 1 + I100
	 END IF	        	       
100   CONTINUE

      DO 200 I200 = 1, 3
         E_RET (I200) = E_LIN (ID_SFC, F (I200))
200   CONTINUE

!* this are the new lines using F. Weng's 23.8, 31.4, 50.3 GHz land surface emissivities
      E_RET (1) =  7.344616 E-01 + 7.651617 E-04 * TB_OBS (1)
     &                           + 4.906263 E-03 * TB_OBS (2)  
     &                           - 4.967451 E-03 * TB_OBS (3)  
      E_RET (2) =  6.540201 E-01 - 1.602319 E-03 * TB_OBS (1)
     &                           + 6.560924 E-03 * TB_OBS (2)  
     &                           - 3.925177 E-03 * TB_OBS (3)  
      E_RET (3) = -4.119000 E-02 - 9.091600 E-03 * TB_OBS (1)
     &                           + 1.217200 E-02 * TB_OBS (2)  
     &                           + 4.885100 E-04 * TB_OBS (3)  

      RETURN
      END SUBROUTINE LAND
!**
!***********************************************************************
      SUBROUTINE OCEAN (CTHETA, T_S, TB_OBS, ID_SFC, F_ICE, LWP, E_RET)
            
      


      INTEGER, PARAMETER :: NFREQ = 4
      INTEGER, PARAMETER :: NSFC  = 9

      REAL, DIMENSION (NFREQ) :: F  = (/ 23.8, 31.4, 50.3, 89.0 /)
      REAL, DIMENSION (NSFC ) :: AN = (/ 0.061,  0.950,  0.282,  0.950,  
     &                                   1.173,  2.018,  0.950,  1.040,  
     &                                   1.243 /)
      REAL, DIMENSION (NSFC ) :: BN = (/ 0.274,  0.000,  0.292,  0.000,  
     &                                  -0.230, -0.844,  0.000, -0.107,  
     &                                  -0.310 /)
      REAL, DIMENSION (NSFC ) :: E0 = (/ 0.0  ,  0.0  ,  0.0  ,  0.76 ,  
     &                                   0.90 ,  0.97 ,  0.95 ,  0.93 ,  
     &                                   0.92  /)
      REAL, DIMENSION (NSFC ) :: EI = (/ 0.0  ,  0.0  ,  0.0  ,  0.99 ,  
     &                                   0.75 , 0.53  ,  0.95 ,  0.83 ,  
     &                                   0.64  /)
      REAL, DIMENSION (NSFC ) :: W0 = (/ 1.0  ,  1.0  ,  1.0  ,  9.0  ,  
     &                                  33.0  , 32.0  ,  1.0  , 31.0  ,  
     &                                  31.0   /)
      REAL, DIMENSION (NSFC ) :: K  = (/ 0.0  ,  0.0  ,  0.0  ,  2.0  ,  
     &                                   3.0  ,  4.0  ,  0.0  ,  2.0  ,  
     &                                   2.0   /)




      REAL CTHETA, T_S, TB_OBS (NFREQ), E_RET (NFREQ), F_ICE, LWP
      REAL TB_DEP (NFREQ)
      REAL E_LIN, E_LOG

      INTEGER I100
      
      ID_SFC = 1
      
      DO 100 I100 = 1, 3
         E_RET (I100) = E_LIN (ID_SFC, F (I100))
100   CONTINUE	 

      RETURN
      END SUBROUTINE OCEAN
!**
!***********************************************************************
