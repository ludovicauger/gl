      SUBROUTINE GENPRF1B(IS,P1DIN,NLEV,PTSAT,PHUSAT,PPSSAT,
     *                PTSSAT,PT2SAT,PHU2SAT,PROFX)
C
C ROUTINE.
C --------
C     GENPRF
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR1B TO GENERATE BACKGROUND PROFILE
C     FROM THE INPUT PROVIDED (BY IFS) AND EXTRAPOLATE TO 0.1 HPa
C
C INTERFACE.
C ----------
C   CALL GENPRF1B(IS,P1DIN,NLEV,PTSAT,PHUSAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PROFX)C
C INPUT.
C ------
C    IS      - advar mode option (1/0/-1)
C    P1DIN   - array of TOVS measurement data
C    PTSAT   - array of model temperature profile (K)
C    PHUSAT  - array of model humidity profile (Kg/Kg)
C    PPSSAT  - model surface pressure (HPa)
C    PTSSAT  - model surface skin temperature (K)
C    PT2SAT  - model 2m temperature (K)
C    PHU2SAT - model 2m specific humidity (Kg/Kg)
C
C
C OUTPUT.
C -------
C    PROFX   - profile for input to RTTOV
C
C
C EXTERNALS.
C ----------
C       EXTRAP / NEXTRAP - extrapolates profile to 0.1 HPa
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C
C
C     1.0  Array and variable declaration
C     ===================================
C
      PARAMETER (JPTLNPF=67)  !length of RT model input vector
      PARAMETER (N1DIN=110)   !length of 1DVAR input vector (data)
C
      DIMENSION
     *P1DIN(N1DIN),PTSAT(NLEV),PHUSAT(NLEV),
C    *PPSSAT,PTSSAT,PT2SAT,PHU2SAT,
     *PROFX(JPTLNPF),PROF(JPTLNPF),PMLTV(4)
C
      DIMENSION KSURF(1),PANGL(1),PANGS(1)
      COMMON /COMAUXRT/YEMIS,YNCLD,YPCLD,YOZONE,KSURF,PANGL,PANGS
C
C     2.0 Construct vector from model input
C     =====================================
      PROF(:)=0.0
      DO IL=11,40
      PROF(IL)=PTSAT(IL)
      ENDDO
      DO IL=41,55
      PROF(IL)=PHUSAT(IL-15)
      PROF(IL)=ALOG(PROF(IL)*1000.)
      ENDDO
      PROF(56)=PT2SAT
      PROF(57)=ALOG(PHU2SAT*1000.)
      PROF(58)=PTSSAT
      PROF(59)=PPSSAT/100.
      PROF(60)=YOZONE
C     USE BACKGROUND CLOUD HEIGHT FROM HIRS-8
      PROF(61)=MIN(MAX((P1DIN(88)-200.)*10.,200.),1000.)
      PROF(62)=YNCLD
      PROF(63)=YEMIS
C
C     3.0 Extrapolate profile from model top to 0.1HPa
C     ================================================
      PROFX(:)=PROF(:)
      IF (IS.NE.-1) THEN
      PMLTV(1)=P1DIN(60)
      PMLTV(2)=P1DIN(63)
      PMLTV(3)=P1DIN(66)
      PMLTV(4)=P1DIN(69)
      CALL NEXTRAP1B(PROF,PROFX,PMLTV)
      ENDIF
C
      RETURN
      END

