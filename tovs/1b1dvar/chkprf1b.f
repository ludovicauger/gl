C******************* ROUTINE CHKPRF1B *******************************
C
C         ROUTINE TO CHECK ALL VARIABLES WITHIN PHYSICALLY REASONABLE
C         LIMITS BEFORE ANY FURTHER ITERATION BY 1-D VAR
C********************************************************************
C
        SUBROUTINE CHKPRF1B(PROF,SATLIM,IFAIL)
C
        REAL PROF(67),PROF0(67),PLEVS(40)
        DATA PLEVS/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0,
     * 10.,15.,20.,25.,30.,50.,60.,70.,85.,100.,
     * 115.,135.,150.,200.,250.,300.,350.,
     * 400.,430.,475.,
     * 500.,570.,620.,670.,700.,780.,850.,920.,
     * 950.,1000./
        DATA TMAX/400./,TMIN/150./,HTOL/0.0/
C
      IFAIL=0
C         SAVE INCOMING PROFILE
        DO  I=1,67
            PROF0(I)=PROF(I)
        END DO
C
C         CHECK TEMPERATURE PROFILE WITHIN LIMITS, ELSE FAIL
        DO  I=1,40
            IF (PROF(I).GT.TMAX.OR.PROF(I).LT.TMIN) THEN
            IFAIL=888
            RETURN
            ENDIF
        END DO    
C
C         CHECK SURFACE TEMPS WITHIN LIMITS, ELSE FAIL
        DO  I=56,58
            IF (I.NE.57) THEN
            IF (PROF(I).GT.400..OR.PROF(I).LT.150.) THEN
            IFAIL=888
            RETURN
            ENDIF
            ENDIF
        END DO   
C
C         CHECK MIXING RATIOS FOR SUPER-SATURATION
C         (and reset to SATLIM * 100pc  humidity if required)
        DO    I=41,55
        A=SVP(PROF(I-15))*SATLIM
            A=ALOG(622.*A/(PLEVS(I-15)-A))+HTOL
      IF (PROF(I).GT.A) THEN
            PROF(I)=MIN(PROF(I),A)
      ENDIF
        END DO  
        A=SVP(PROF(56))*SATLIM
        A=ALOG(622.*A/(PROF(59)-A))+HTOL
      IF (PROF(57).GT.A) THEN
        PROF(57)=MIN(PROF(57),A)
      ENDIF
C
C       OZONE,CLOUD AND EMIS PARAMETERS FOR PHYSICAL LIMITS
        IF(PROF(60).LT.50..OR.PROF(60).GT.600.)THEN
        IFAIL=333
        RETURN
        ENDIF
        IF(PROF(61).LT.50..OR.PROF(61).GT.1000.)THEN
        IFAIL=444
        RETURN
        ENDIF
        IF(PROF(62).LT.0..OR.PROF(62).GT.1.)THEN
        IFAIL=555
        RETURN
        ENDIF
        IF(PROF(63).LT.0.1.OR.PROF(63).GT.1.)THEN
        IFAIL=333
        RETURN
        ENDIF

C
      RETURN
      END
C               CALCULATES SATURATED VAPOUR PRESSURE IN MB
C               GIVEN TEMPERATURE IN K.
C               VALUE CORRESPONDS TO SVP OVER WATER FOR TEMP .GE. 5 DEG.
C               TO SVP OVER ICE FOR TEMP .LE. 8 DEG.C, AND TO
C               TRANSITIONAL VALUES BETWEEN.
C               THIS IS THE FORMULA USED BY MET.O.11 AND MET.O.2B.
C
C
        FUNCTION SVP(T)
C
C               ESTAB CONTAINS SVP FROM -90 TO 65 DEG.C AT 1 DEG INTERVA
        real ESTAB(156)
        data  (ESTAB(i),i=1,60) /
     *9.672E-5,1.160E-4,1.388E-4,1.658E-4,1.977E-4,2.353E-4,
     *2.796E-4,3.316E-4,3.925E-4,4.638E-4,5.472E-4,6.444E-4,
     *7.577E-4,8.894E-4,1.042E-3,1.220E-3,1.425E-3,1.662E-3,
     *1.936E-3,2.252E-3,2.615E-3,3.032E-3,3.511E-3,4.060E-3,
     *4.688E-3,5.406E-3,6.225E-3,7.159E-3,8.223E-3,9.432E-3,
     *1.080E-2,1.236E-2,1.413E-2,1.612E-2,1.838E-2,2.092E-2,
     *2.380E-2,2.703E-2,3.067E-2,3.476E-2,3.935E-2,4.449E-2,
     *5.026E-2,5.671E-2,6.393E-2,7.198E-2,8.097E-2,9.098E-2,
     *1.021E-1,1.145E-1,1.283E-1,1.436E-1,1.606E-1,1.794E-1,
     *2.002E-1,2.233E-1,2.488E-1,2.769E-1,3.079E-1,3.421E-1/
        data  (ESTAB(i),i=61,120)   /
     *3.798E-1,4.213E-1,4.669E-1,5.170E-1,5.720E-1,6.323E-1,
     *6.985E-1,7.709E-1,8.502E-1,9.370E-1,   1.032,   1.135,
     *   1.248,   1.371,   1.506,   1.652,   1.811,   1.984,
     *   2.172,   2.376,   2.597,   2.889,   3.097,   3.522,
     *  3.8619,  4.2148,  4.5451,  4.8981,  5.2753,   5.678,
     *  6.1078,  6.5662,  7.0547,  7.5753,  8.1294,  8.7192,
     *  9.3465,  10.013,  10.722,  11.474,  12.272,  13.119,
     *  14.017,  14.969,  15.977,  17.044,  18.173,  19.367,
     *  20.630,  21.964,  23.373,  24.861,  26.430,  28.086,
     *  29.831,  31.671,  33.608,  35.649,  37.796,  40.055/
        data  (ESTAB(i),i=121,156) /
     *  42.430,  44.927,  47.551,  50.307,  53.200,  56.236,
     *  59.422,  62.762,  66.264,  69.934,  73.777,  77.803,
     *  82.015,  86.423,  91.034,  95.855,  100.89,  106.16,
     *  111.66,  117.40,  123.40,  129.65,  136.17,  142.98,
     *  150.07,  157.46,  165.16,  173.18,  181.53,  190.22,
     *  199.26,  208.67,  218.45,  228.61,  239.18,  250.16/
C
        TT=T-183.15             ! 183.15 = 273.15 - 90
        IF (TT.LE.0.) THEN
            SVP=ESTAB(1)
        ELSE
            IND=INT(TT)+1
            IND=MIN(IND,155)
            T0=IND-1
            E0=ESTAB(IND)
            E1=ESTAB(IND+1)
            SVP=E0+(TT-T0)*(E1-E0)
        ENDIF
        RETURN
        END
