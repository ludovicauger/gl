      SUBROUTINE GETBIAS(KSATID,KSCPOS,P1DIN,PRED,NDVCH,KDVCH,
     *                   BCOR,IFAIL)
C
      IMPLICIT NONE
C
C     ROUTINE.
C     --------
C     GETBIAS
C
C     PURPOSE.
C     --------
C     ROUTINE CALLED BY ADVAR TO GENERATE BIAS CORRECTIONS TO
C     BE APPLIED TO MEASURED BRIGHTNESS TEMPERATURES             
C
C     INTERFACE.
C     ----------
C     CALL GETBIAS(KSATID,KSCPOS,P1DIN,PRED,NDVCH,KDVCH,BCOR,IFAIL)
C
C     INPUT.
C     ------
C     KSATID  - satellite identifier                       
C     P1DIN   - array of TOVS measurement data             
C     PRED    - array of TOVS bias predictors ( model OR radiances )
C     KDVCH   - indices of TOVS channels used in 1DVAR 
C
C     OUTPUT.
C     -------
C     BCOR    - bias corrections                 
C     KSCPOS  - minibox (scan) number   
C     IFAIL   - Error code set to 999 if bad scan angle or bias coeffs
C               or no MSU data
C
C     EXTERNALS.
C     ----------
C     FUNCTION SCORR(LAT,KCHAN,KSCPOS,KSATID) ! returns scan correction
C     FUNCTION IYMD2C(YYMMDD)                 ! converts date(to Julian?)
C
C     AUTHOR.
C     -------
C     Tony McNally (Oct 95)
C     Modified to check for non-zero coefficients R.Saunders (Oct 96)
C     Corrected bug in check R. Saunders (Jan 97)
C     Added check for no MSU data (Apr 97)
C     Converted to F90, generalized predictors, B. Harris (Apr 97)
C
C     1.0  Array and variable declaration
C     ===================================
C
      INTEGER, PARAMETER :: JPTSATS=14
      INTEGER, PARAMETER :: JPTCHAN=27  
      INTEGER, PARAMETER :: JPRED=8      ! Maximum number of bias predictors+1
      INTEGER, PARAMETER :: JBAND=18     ! Max number of scan bands
      INTEGER, PARAMETER :: N1DIN=110    ! Length of 1DVAR input vector (data)
C
      INTEGER :: IND1(30) = (/1,2,3,4,5,6,1,2,3,4,5,6,1,2,3,4,5,6,
     *                        1,2,3,4,5,6,1,2,3,4,5,6/)
      INTEGER :: IND2(6)  = (/1,2,3,1,2,3/)
C
      INTEGER, INTENT(IN)  :: NDVCH
      INTEGER, INTENT(IN)  :: KSATID
      INTEGER, INTENT(IN)  :: KDVCH(NDVCH)
      INTEGER, INTENT(OUT) :: IFAIL
      INTEGER, INTENT(OUT) :: KSCPOS
C
      REAL, INTENT(IN)  :: P1DIN(N1DIN), PRED(JPRED)
      REAL, INTENT(OUT) :: BCOR(NDVCH)
C
      INTEGER, EXTERNAL :: IYMD2C
      REAL,    EXTERNAL :: SCORR
C
      REAL    :: BCCOEF(JPTCHAN,JPRED,JPTSATS),
     *           SCCOEF(JPTCHAN,18,JBAND,JPTSATS)
      INTEGER :: IBCYMD, IBCDAT, NX, NS
C
      COMMON /COMBCOR/ IBCYMD,IBCDAT,BCCOEF,SCCOEF,NX,NS
C
C
      INTEGER :: ITVYMD, ITVDAT, ISCAN, I1, I2, JCH
C
      REAL :: BCHECK
      REAL :: LAT
C
C     2.0 Calculate radiance bias for sounding
C     ========================================
      ITVYMD = MOD(NINT(P1DIN(2)),100)*10000 + NINT(P1DIN(3))*100
     *         + NINT(P1DIN(4))
      ITVDAT = IYMD2C(ITVYMD)
      IF (ABS(IBCDAT-ITVDAT) > 90) THEN
        WRITE(0,*) 'BIAS FILE DATES PROBLEM:ABORTING'
        WRITE(0,*) 'COEFFICIENTS DATE:', IBCYMD
        WRITE(0,*) 'DATA DATE:', ITVYMD
        CALL ABORT
      ENDIF
C
C     ...Get TOVS scan position.....      
      KSCPOS = 0
      ISCAN = P1DIN(13)
      I1 = MOD(ISCAN,1000)/10
      IF ((I1 < 1) .OR. (I1 > 30)) THEN
        WRITE(0,*) ' UNRECOGNIZED SCAN POSITION:'
        IFAIL = 999
        RETURN
      ENDIF
      I1 = IND1(I1)
      I2 = MOD(ISCAN,10)
      IF ((I2 < 1) .OR. (I2 > 6)) THEN
        WRITE(0,*) ' UNRECOGNIZED SCAN POSITION:'
        IFAIL = 999
        RETURN
      ENDIF
      I2 = IND2(I2)
      KSCPOS = (I1-1)*3 + I2
      IF ((KSCPOS < 1) .OR. (KSCPOS > 18)) THEN
        WRITE(0,*) ' UNRECOGNIZED SCAN POSITION:', KSCPOS
        IFAIL = 999
        RETURN
      ENDIF
      LAT = P1DIN(8)          ! Tovs latitude for scan band correction
C
C     Initialize array
      BCOR(:) = 0.0      
C
C     Get bias corrections......     
      BCHECK = 0.0
C
C     Get scan correction
C
      IF (NX == -1) THEN      ! Old MSU Predictors
C       Check MSU data is valid
        IF ((PRED(1) > 350.0) .OR. (PRED(1) < 150.0)) IFAIL = 999
        IF ((PRED(2) > 350.0) .OR. (PRED(2) < 150.0)) IFAIL = 999
        IF ((PRED(3) > 350.0) .OR. (PRED(3) < 150.0)) IFAIL = 999
        IF (IFAIL == 999) THEN
          WRITE(0,*) ' *** MSU DATA MISSING ***'
          RETURN
        ENDIF
        DO JCH=1, NDVCH
          BCOR(JCH) = SCORR(LAT,KDVCH(JCH),KSCPOS,KSATID) +
     *                SUM(BCCOEF(KDVCH(JCH),1:3,KSATID)*PRED(1:3)) + 
     *                BCCOEF(KDVCH(JCH),4,KSATID)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO
      ELSE                 ! New Bias Predictors
        DO JCH=1, NDVCH
          BCOR(JCH) = SCORR(LAT,KDVCH(JCH),KSCPOS,KSATID) +
     *                SUM(BCCOEF(KDVCH(JCH),1:NX,KSATID)*PRED(1:NX)) + 
     *                BCCOEF(KDVCH(JCH),NX+1,KSATID)  
          BCHECK = BCHECK + ABS(BCOR(JCH))            
        ENDDO
      ENDIF
C
      IF (BCHECK == 0.0) THEN
        WRITE(0,*) ' BIAS COEFFICIENTS ZERO:'
        IFAIL = 999
      ENDIF
C
      RETURN
      END
