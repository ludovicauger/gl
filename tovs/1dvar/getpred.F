      SUBROUTINE GETPRED(NX,pred,temp,input_hum,T_skin)
C
C ROUTINE.
C --------
C     GETPRED
C
C PURPOSE.
C --------
C     ROUTINE CALLED TO CREATE MODEL LAYER THICKNESS, TOTAL COLUMN
C     WATER VAPOUR AND SURFACE SKIN TEMPERATURE BIAS PREDICTORS
C
C INTERFACE.
C ----------
C     CALL GETPRED(NX,pred,temp,input_hum,T_skin)
C
C INPUT.
C ------
C   NX        - NUMBER OF BIAS PREDICTORS USED
C   TEMP      - ARRAY OF MODEL TEMPERATURES (40 LEVELS)
C   INPUT_HUM - ARRAY OF MODEL HUMDITIES (15 LEVELS)
C   T_SKIN    _ MODEL SKIN TEMP 
C
C OUTPUT.
C -------
C   PRED      - MODEL BIAS PREDICTORS
C
C AUTHOR.
C -------
C   Brett Harris (April 96)
C
C
      IMPLICIT NONE
C
C     temp - 40 level temperatures
C     hum  - 15 level moistures
C     T-skin - model skin temperature
C
C     pred(1) - 1000-300 thickness
C     pred(2) - 200-50 thickness
C     pred(3) - T_skin
C     pred(4) - total column precipitable water
C
      INTEGER, PARAMETER :: JPRTLEV = 40
      INTEGER, PARAMETER :: JPHUMLV = 15
C
      REAL, PARAMETER :: Kth = 287.0597*0.5/9.806650
      REAL, PARAMETER :: Kpc = 100.0*0.5/9.806650
C
      INTEGER, INTENT(IN) :: NX
      REAL, INTENT(IN) :: temp(JPRTLEV), input_hum(JPHUMLV), T_skin
      REAL, INTENT(OUT) :: pred(NX)
C
      REAL :: tv(JPRTLEV), hum(JPRTLEV)
C
      LOGICAL, SAVE :: FIRST = .TRUE.
C
      REAL :: PLEVS(JPRTLEV)=(/0.1,0.2,0.5,1.0,1.5,2.0,3.0,4.0,5.0,7.0, 
     *              10.0,15.0,20.0,25.0,30.0,50.0,60.0,70.0,85.0,100.0,
     *                       115.0,135.0,150.0,200.0,250.0,300.0,350.0,
     *                       400.0,430.0,475.0,500.0,570.0,620.0,670.0,
     *                       700.0,780.0,850.0,920.0,950.0,1000.0/)
C
      REAL, SAVE :: DLP(JPRTLEV-1), DP(JPRTLEV-1)
C
      INTEGER :: IST, ILAY, I
C
C     If first time compute log P(i)/P(i-1) and P(i)-P(i-1)
      IF (FIRST) THEN
        DLP(1:JPRTLEV-1) = LOG(PLEVS(2:JPRTLEV)) - 
     $                     LOG(PLEVS(1:JPRTLEV-1))
        DP(1:JPRTLEV-1) = PLEVS(2:JPRTLEV) - PLEVS(1:JPRTLEV-1)
        FIRST = .FALSE.
      ENDIF
C
C     1.0 Convert all temperatures to virtual temperatures
C     ----------------------------------------------------
C
      hum(JPRTLEV-JPHUMLV+1:JPRTLEV) = EXP(input_hum(1:JPHUMLV))/1000.0
      hum(1:JPRTLEV-JPHUMLV) = 0.0
C
      tv =  temp/(1.0 - 0.6*hum)
C
C     2.0 Construct averages for NESDIS thick layers
C     ----------------------------------------------
C
      pred(1) = Kth*SUM((tv(27:40) + tv(26:39))*DLP(26:39))
      pred(2) = Kth*SUM((tv(17:24) + tv(16:23))*DLP(16:23))
      pred(3) = T_skin
      pred(4) = Kpc*SUM((hum(2:40) + hum(1:39))*DP(1:39))
C
      RETURN
      END SUBROUTINE GETPRED
