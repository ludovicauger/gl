       SUBROUTINE GETBIAS1B(KSATID,KSCPOS,P1DIN,NDVCH,KDVCH,BCOR)
C
C ROUTINE.
C --------
C     GETBIAS1B
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY ADVAR1B TO GENERATE BIAS CORRECTIONS TO
C     BE APPLIED TO MEASURED BRIGHTNESS TEMPERATURES             
C
C INTERFACE.
C ----------
C            CALL GETBIAS1B(KSATID,KSCPOS,P1DIN,NDVCH,KDVCH,BCOR)
C
C INPUT.
C ------
C    KSATID  - satellite identifier                       
C    P1DIN   - array of TOVS measurement data             
C    NDVCH   - number of TOVS channels used in 1DVAR 
C    KDVCH   - indices of TOVS channels used in 1DVAR 
C
C OUTPUT.
C -------
C    BCOR    - bias corrections                 
C    KSCPOS  - minibox (scan) number            
C
C EXTERNALS.
C ----------
C       NONE
C
C AUTHOR.
C -------
C Tony McNally (Oct 95)
C
C
C     1.0  Array and variable declaration
C     ===================================
C
      PARAMETER (JPTSATS=14)
      PARAMETER (JPTCHAN=27)  
      PARAMETER (N1DIN=110)   !length of 1DVAR input vector (data)
C
      DIMENSION
     *P1DIN(N1DIN),KDVCH(NDVCH),BCOR(NDVCH),
     *BCCOEF(JPTCHAN,4,JPTSATS),SCCOEF(JPTCHAN,18,JPTSATS)
C
      COMMON /COMBCOR/IBCYMD,IBCDAT,BCCOEF,SCCOEF
C
C
C     2.0 Calculate radiance bias for sounding
C     ========================================
      ITVYMD=MOD(NINT(P1DIN(2)),100)*10000+
     *           NINT(P1DIN(3))*100+NINT(P1DIN(4))
      ITVDAT=IYMD2C(ITVYMD)
      IF(ABS(IBCDAT-ITVDAT).GT.90) THEN
      WRITE(0,*)'BIAS DATES PROBLEM:ABORTING'
      WRITE(0,*)'COEFFICIENTS DATE:',IBCYMD
      WRITE(0,*)'DATA DATE:',ITVYMD
      CALL ABORT
      ENDIF
      KSCPOS=P1DIN(13)
      IF (KSCPOS.LT.1.OR.KSCPOS.GT.56) THEN
      WRITE(0,*)'ABORTING UNRECOGNIZED SCAN POSITION:',P1DIN(13)
      CALL ABORT
      ENDIF
C     
      BCOR(:)=0.0
      DO JCH=1,NDVCH
      BCOR(JCH)=BCCOEF(KDVCH(JCH),1,KSATID)*P1DIN(102)+ 
     *          BCCOEF(KDVCH(JCH),2,KSATID)*P1DIN(103)+
     *          BCCOEF(KDVCH(JCH),3,KSATID)*P1DIN(104)+
     *          BCCOEF(KDVCH(JCH),4,KSATID)               
      END DO
C
      RETURN
      END



























