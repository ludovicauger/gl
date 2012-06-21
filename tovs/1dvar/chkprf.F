C******************* ROUTINE CHKPRF *********************************
C
C         ROUTINE TO CHECK ALL VARIABLES WITHIN PHYSICALLY REASONABLE
C         LIMITS BEFORE ANY FURTHER ITERATION BY 1-D VAR
C         HUMIDITY PROFILE IS ADJUSTED TO GIVE REASONABLE MINIMUM VALUE
C         AND TO SOME SATURATION LIMIT SPECIFIED BY SATLIM.
C
C      IFAIL = 0 Good profile 
C      IFAIL = 887 Temp Profile outside RTTOV limits
C      IFAIL = 888 Temp profile outside physically meaningful limits
C
C    EXTERNAL ECSVP
C********************************************************************
C
        SUBROUTINE CHKPRF(PROF,PPSSAT,SATLIM,IFAIL)
C
        REAL PROF(67),PROF0(67),PLEVS(40),TMAX(40),TMIN(40),QMIN(15)
        DATA PLEVS/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0,
     * 10.,15.,20.,25.,30.,50.,60.,70.,85.,100.,
     * 115.,135.,150.,200.,250.,300.,350.,
     * 400.,430.,475.,
     * 500.,570.,620.,670.,700.,780.,850.,920.,
     * 950.,1000./
        DATA TMAX/
     * 305.,301.,317.,323.,322.,322.,314.,302.,296.,292.,274.,268.,
     * 263.,261.,260.,258.,258.,257.,257.,256.,255.,254.,253.,255.,
     * 259.,264.,272.,279.,283.,288.,290.,296.,299.,304.,306.,312.,
     * 317.,320.,322.,350./
        DATA TMIN/
     * 187.,200.,193.,178.,179.,179.,178.,178.,178.,176.,172.,172.,
     * 168.,168.,168.,170.,172.,173.,171.,168.,173.,175.,175.,182.,
     * 185.,187.,193.,195.,198.,202.,204.,209.,212.,215.,217.,220.,
     * 221.,217.,216.,150./
        DATA QMIN/-6.,-6.,-6.,-6.,-6.,-6.,-4.3,-4.1,-4.0,-3.9,-2.8,
     * -2.5,-2.5,-2.5,-2.5/   
        DATA HTOL/0.0/
C
C         SAVE INCOMING PROFILE
        DO  I=1,67
            PROF0(I)=PROF(I)
        END DO
        PSURF = PPSSAT/100.
C 
C     Check surface pressure within limits
        IF(PSURF.GT.1100. .OR. PSURF.LT.400.)THEN
          IFAIL = 888
          RETURN
        ENDIF
C
C         CHECK TEMPERATURE PROFILE WITHIN HARD LIMITS, ELSE FAIL
        DO  I=1,40
            IF (PROF(I).GT.400. .OR. PROF(I).LT.150.) THEN
            IFAIL=888
            RETURN
            ENDIF
        END DO  
C          
C         CHECK TEMPERATURE PROFILE WITHIN SOFT LIMITS FOR RTTOV
        DO  I=1,40
            IF (PLEVS(I).LT.PSURF)THEN
            IF (PROF(I).GT.TMAX(I).OR.PROF(I).LT.TMIN(I)) THEN
            IFAIL=887
            ENDIF
            ENDIF
        END DO    
C
C         CHECK SURFACE TEMPS WITHIN HARD LIMITS, ELSE FAIL
        DO  I=56,58
            IF (I.NE.57) THEN
            IF (PROF(I).GT.400..OR.PROF(I).LT.150.) THEN
            IFAIL=888
            RETURN
            ENDIF
            ENDIF
        END DO   
C
C         CHECK MIXING RATIOS FOR SUPER-SATURATION AND MIN VALUE
C         (and reset to SATLIM * 100pc  humidity if required)
C
        DO    I=41,55
         PROF(I) = MAX(PROF(I),QMIN(I-40))  ! set min mix ratio 
         A=ECSVP(PROF(I-15))*SATLIM/100.
         A = 622.*A/(PLEVS(I-15)-A)
         IF(A.GT.0)THEN
           A = ALOG(A)+HTOL
         ELSE
           IFAIL = 888
           RETURN
         ENDIF
         IF (PROF(I).GT.A) THEN
           PROF(I)=MIN(PROF(I),A)
         ENDIF
        END DO  
C..check surface value and correct if necessary     
        A=ECSVP(PROF(56))*SATLIM/100.
        A = 622.*A/(PROF(59)-A)
        IF(A.GT.0)THEN
          A = ALOG(A)+HTOL
        ELSE
          IFAIL = 888
          RETURN
        ENDIF
        IF (PROF(57).GT.A) THEN
          PROF(57)=MIN(PROF(57),A)
        ENDIF
        IF (PROF(57).LT.-3.) THEN
          PROF(57) = -3.
        ENDIF
C
      RETURN
      END
