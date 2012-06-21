      SUBROUTINE QERR(P,T,Q,RH,RHERR,RHERR2,QER)
C
C ROUTINE.
C --------
C     QERR    
C
C PURPOSE.
C --------
C     ROUTINE TO COMPUTE A Q BACKGROUND ERROR PROFILE GIVEN A 
C     P, T AND Q PROFILE. THE FORMULATION (SEE RES DEPT MEMO R43.12/PU/10)
C     IS A SIMPLE EMPIRICAL FORMULATION BASED ON T AND RH
C  rherr = -0.002*T - 0.0033*|T-273| + 0.25*RH - 0.35*|RH-0.4| + 0.7 
C     THE ERROR IS REDUCED OVER THE SEA BELOW 800hPa BY AN EMPIRICAL
C     CORRECTION FACTOR. 
C
C INTERFACE.
C ----------
C     CALL QERR(P,T,Q,RH,RHERR,RHERR2,QER)
C
C INPUT.
C ------
C   P(NBLEV)   - Pressure profile in Pa
C   T(NBLEV)   - Tempearture profile in degK
C   Q(NBLEV)   - Water vapour profile in Kg/Kg
C
C OUTPUT.
C -------
C   RH(NBLEV)    - Relative humidity profile (0->1)
C   RHERR(NBLEV) - Relative humidity error profile (0->1)
C   RHERR2(NBLEV)- Relative humidity error profile comp from QER (0->1)
C   QER(NBLEV)  - Specific humidity error profile in Kg/Kg
C
C EXTERNALS.
C ----------
C       NONE   
C
C AUTHOR.
C -------
C Roger Saunders (May 96)
C
C     Array and variable declaration
C     ==============================
C
      PARAMETER(JPLEV=40)
      REAL P(JPLEV),T(JPLEV),Q(JPLEV),RH(JPLEV)
      REAL RHERR(JPLEV),QER(JPLEV)
      REAL ES,RHERR2(JPLEV)
C     
      DATA RETV / 0.608 /
      DATA ZP0  / 800.E02 /
      DATA ZA   / 0.5 /
      DATA ZB   / 125.E02 /
      DATA ZC   / 2.0 /
C
C
C   1.0 Compute RH and Q background error profile
C   =============================================
C
      DO 100 I=1,JPLEV
         ES=ECSVP(T(I))
         ZQT0 = MAX(0., Q(I))
C...compute relative humidity from Q         
         RH(I)=( P(I)*ZQT0*(RETV+1.) ) / ( (1.+RETV*ZQT0)*ES )
C...compute relative humidity error profile         
         RHERR(I)=-0.002*T(I)-0.0033*ABS(T(I)-273.)
     .            +0.25*RH(I)-0.35*ABS(RH(I)-0.4)+0.70
         RHERR(I)=MIN(0.18,MAX(0.06,RHERR(I)))
C...compute specific humidity error profile
         QER(I)=RHERR(I)*ES*(RETV+1.)*P(I) /
     .           ( (RETV+1.)*P(I) - RH(I)*RETV*ES )**2
C..Reduce errors in stratosphere where TOVS has no sensitivity 
         IF (P(I).LT.0.95E4) THEN    ! above 95hPa
            QER(I)=1.25E-8
         ENDIF
         QER(I)=MAX(QER(I),1.25E-8)
C..Reduce errors in marine boundary layer         
         IF (P(I).GT.ZP0) THEN
            QER(I)=QER(I)*(1.-ZA+ZA*EXP( -( (P(I)-ZP0)/ZB )**ZC ) )
         ENDIF
C...error on RH (added)
         RHERR2(I)=QER(I)/(ES*(RETV+1.)*P(I)) *
     .            ( (RETV+1.)*P(I) - RH(I)*RETV*ES )**2
C     
C        equivalent expression     
C        RHERR2(I)=
C     .    QER(i)*(es*(retv+1)*p(i))/((1+retv*q(i))*es)**2
100   CONTINUE
C        
      RETURN
      END 
