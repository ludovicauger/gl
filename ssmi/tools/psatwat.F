      SUBROUTINE PSATWAT ( MODEL, JNPF, N, P, T, Q, QSAT, RH )
C
C     Computes the water vapour specific humidity at saturation 
C     and the relative humidity.
C     Saturation pressure over water or ice as a local array.
C
C Input:
C     MODEL: saturation water vapour specific humidity model
C     JNPF: number of profiles
C     N: number of levels for each profile
C     P: pressure profile (hPa)
C     T: temperature profile (K)
C     Q: specific humidity profile (kg/kg)
C
C Output:
C     QSAT: saturation specific humidity profile (kg/kg)
C     RH: relative humidity profile (between 0 and 1)
C
C Local:
C     PSAT: saturation pressure profile (hPa)
C
C......................................................................
C
C IF model=0
C **********
C Use the saturation water pressure function ( Es(Td) ) from the analysis
C See the documentation ECMWF Research Manual 3rd edition page 5.5 and 5.6
C
C IF model=1 use the formula of LIEBE 1981
C **********
C 
C IF model=2 use the 'unified' saturation water pressure function
C **********
C
C Author: L. Phalippou (12/05/92)
C Revised: E. Gerard (08/05/97) 
C     Formulation (model=2) taken from tovscode (R. Saunders, ecsvp.F)
C Revised: E. Gerard (16/06/97)
C     Less expensive alfa formulation from tovscode (P. Unden, ecsvp.F)
C Revised: E. Gerard (27/08/98)
C     Vectorisation
C
C......................................................................
C
      INTEGER MODEL,JNPF
      INTEGER IOBS
C      
      REAL P(N), T(JNPF,N), Q(JNPF,N), QSAT(JNPF,N), RH(JNPF,N)
      REAL PSAT(N)
C
      IF ( MODEL.EQ.0 .OR. MODEL.EQ.1 ) THEN
C       Constants use in Es(Td) see RD documentation
C       Original C1 = 610.78
C       C1 for PS in mBar
        C1 = 6.1078
        CLIQ3=  17.269
        CICE3=  21.875
        CLIQ4=  35.86
        CICE4=   7.66
        TMELT = 273.16
      ELSE IF ( MODEL.EQ.2 ) THEN
        RHPA=0.01
        R1ES=611.21
        R3LES=17.502
        R3IES=22.587
        R4LES=32.19
        R4IES=-0.7
        RTT= 273.16
        RTWAT=RTT
        RTICE=RTT-23.
C       RLPTRC=RTICE+(RTWAT-RTICE)/SQRT(2.)
C       RLPAL1=0.15
      ELSE
        PRINT*,'Wrong model in PSATWAT'
        STOP
      ENDIF
      
C
      IF ( MODEL.EQ.0 ) THEN
        DO IOBS=1,JNPF
          DO 10 I=1,N
            IF ( T(IOBS,I).LT.TMELT ) THEN
              PSAT(I)= C1 * EXP( CICE3*(T(IOBS,I)-TMELT) / 
     .                          (T(IOBS,I)-CICE4) )
            ELSE
              PSAT(I)= C1 * EXP( CLIQ3*(T(IOBS,I)-TMELT) / 
     .                          (T(IOBS,I)-CLIQ4) )
            ENDIF
            RH(IOBS,I)=( 1.608*Q(IOBS,I)/(1.+0.608*Q(IOBS,I)) )
     .                     *P(I)/PSAT(I)
            QSAT(IOBS,I)=0.622*PSAT(I)/(P(I)-0.378*PSAT(I))
10        CONTINUE
        ENDDO
      ELSE IF ( MODEL.EQ.1 ) THEN
        DO IOBS=1,JNPF
          DO 20 I=1,N
            PSAT(I)=24.09*((300./T(IOBS,I))**5)
     .                    *10**(10.-9.834*(300./T(IOBS,I)))
            RH(IOBS,I)=( 1.608*Q(IOBS,I)/(1.+0.608*Q(IOBS,I)) )
     .                     *P(I)/PSAT(I)
            QSAT(IOBS,I)=0.622*PSAT(I)/(P(I)-0.378*PSAT(I))
20        CONTINUE
        ENDDO
      ELSE IF ( MODEL.EQ.2 ) THEN
        DO IOBS=1,JNPF
          DO 30 I=1,N
C           ALFA is calculated to distinguish the three cases:
C                       ALFA=1            water phase
C                       ALFA=0            ice phase
C                       0 < ALFA < 1      mixed phase
C           ALFA modified to have smooth form
C           This form is too expensive (+25 % in total CPU time):
C           ALFA=0.5*(TANH(RLPAL1*(T(IOBS,I)-RLPTRC))+1.)
C           This form is the one used from cy16r3 on:
            ALFA=MIN(1.,((MAX(RTICE,MIN(RTWAT,T(IOBS,I)))-RTICE)
     .           /(RTWAT-RTICE))**2)
            PSAT(I) = R1ES * RHPA *
     .      (    ALFA *EXP(R3LES*(T(IOBS,I)-RTT)/(T(IOBS,I)-R4LES))+
     .       (1.-ALFA)*EXP(R3IES*(T(IOBS,I)-RTT)/(T(IOBS,I)-R4IES))  )
            RH(IOBS,I)=( 1.608*Q(IOBS,I)/(1.+0.608*Q(IOBS,I)) )
     .                                  *P(I)/PSAT(I)
            QSAT(IOBS,I)=0.622*PSAT(I)/(P(I)-0.378*PSAT(I))

30        CONTINUE
        ENDDO
      ENDIF
C
      RETURN
      END
