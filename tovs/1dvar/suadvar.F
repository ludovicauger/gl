      SUBROUTINE SUADVAR(NLEV,ZLEVS,NSATID,KIDSAT,KPPF)
C
      IMPLICIT NONE
C
C ROUTINE.
C --------
C     SUADVAR
C
C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO
C     SETUP COEFFICIENTS AND DATA REQUIRED FOR THE 1DVAR ANALYSIS
C     OF TOVS RADIANCES 
C
C INTERFACE.
C ----------
C     CALL SUADVAR(NLEV,ZLEVS,NSATID,KIDSAT,KPPF)
C INPUT
C -----
C   NSATID - NUMBER OF SATELLITES TO PROCESS (MAX OF 3)
C   KIDSAT - ARRAY OF SAT IDs (E.G. 14 FOR NOAA-14)
C   KPPF   - max no. profiles processed in parallel 
C
C OUTPUT.
C -------
C   NLEV   - number of pressure levels in RT model             
C   ZLEVS  - array  of pressure levels in RT model             
C
C AUTHOR.
C -------
C Tony McNally (July 95)
C Roger Saunders modified to add a third satellite (Sep 96) 
C Brett Harris modified for new bias predictors (Apr 97)
C and new latitudinally dependent scan predictors (May 97).
C
C     External Routines
C     -----------------
C
      INTEGER, EXTERNAL :: IYMD2C
C
C     Parameter Statements
C     --------------------
C
      INTEGER, PARAMETER :: JPTSATS=14
      INTEGER, PARAMETER :: JPNSATS=3
      INTEGER, PARAMETER :: JPTTYPS= 3
      INTEGER, PARAMETER :: JPTCHAN=27
      INTEGER, PARAMETER :: JPRTLEV=40
      INTEGER, PARAMETER :: IUTMP=77
      INTEGER, PARAMETER :: JPRED=8      ! Maximum number of predictors+1
      INTEGER, PARAMETER :: JBAND=18     ! Number of scan bands
C
C
C     Set up variables for call to SUADVAR interface
C     -----------------------------------------
C
      INTEGER, INTENT(IN)  :: NSATID, KIDSAT(NSATID), KPPF
      INTEGER, INTENT(OUT) :: NLEV
      REAL   , INTENT(OUT) :: ZLEVS(JPRTLEV)
C
C
C     Set up COMMON blocks filled in SUADVAR
C     --------------------------------------
C
      REAL    :: FCBKERR(62,62)                                     ! COMBKER
C
      REAL    :: RMTBERR(JPTSATS,JPTTYPS,JPTCHAN)                   ! COMTBER
C
      INTEGER :: IBCYMD, IBCDAT, NX, NS                             ! COMBCOR
      REAL    :: BCCOEF(JPTCHAN,JPRED,JPTSATS)
      REAL    :: SCCOEF(JPTCHAN,18,JBAND,JPTSATS)
C
      INTEGER :: KSURF(1)
      REAL    :: YEMIS, YNCLD, YPCLD, YOZONE, PANGL(1), PANGS(1)    ! COMAUXRT
C
      INTEGER :: ICNVLIM                                            ! COMAUXDV
      REAL    :: YEMDMP, YNCDMP, YPCDMP, YO3DMP, CSTLIM(JPTCHAN)
C
      INTEGER :: NFMCHAN(JPTSATS), KFMCHAN(JPTSATS,JPTCHAN)         ! COMFMCH
C
      INTEGER :: N1DCHAN(JPTSATS,JPTTYPS),                          ! COM1DCH
     *           K1DCHAN(JPTSATS,JPTTYPS,JPTCHAN)
C
      INTEGER :: KIDSAT1(3)                                         ! COMIDSAT
C
      COMMON /COMBKER/  FCBKERR
      COMMON /COMTBER/  RMTBERR
      COMMON /COMBCOR/  IBCYMD, IBCDAT, BCCOEF, SCCOEF, NX, NS
      COMMON /COMAUXRT/ YEMIS, YNCLD, YPCLD, YOZONE, PANGL, PANGS, KSURF
      COMMON /COMAUXDV/ YEMDMP, YNCDMP, YPCDMP, YO3DMP, CSTLIM, ICNVLIM
      COMMON /COMFMCH/  NFMCHAN,KFMCHAN
      COMMON /COM1DCH/  N1DCHAN,K1DCHAN
      COMMON /COMIDSAT/ KIDSAT1
C
C
C     Local Variables
C     ---------------
      INTEGER :: I,IB,IERR,IL,ISAT,ISATDUM,ITYP,ICH,ICHAN
      INTEGER :: JL
      REAL    :: X1,X2,X3,X4,X5,ZYY,ZMM,ZDD

      REAL :: PLEVS(JPRTLEV) = (/10.0,20.0,50.0,100.0,150.0,200.0,300.0,
     *                           400.0,500.0,700.0,1000.0,1500.0,2000.0,
     *                           2500.0,3000.0,5000.0,6000.0,7000.0,
     *                           8500.0,10000.0,11500.0,13500.0,15000.0,
     *                           20000.0,25000.0,30000.0,35000.0,
     *                           40000.0,43000.0,47500.0,50000.0,
     *                           57000.0,62000.0,67000.0,70000.0,
     *                           78000.0,85000.0,92000.0,95000.0,
     *                           100000.0/)
C
      REAL :: CSTLIM1(JPTCHAN) = (/(4.0,i=1,8), 100.0, (6.0,i=1,3),
     *                             (4.0,i=1,14), 6.0/)
C
      CHARACTER(LEN=3) :: CBIASF, CNPRED, CNBAND
      CHARACTER(LEN=17) :: CSHEAD
      INTEGER :: NBIASF
      INTEGER :: SATID
C
C     1.0 RETURN RADIATIVE TRANSFER INFORMATION 
C
      KIDSAT1 = 0
      KIDSAT1(1:NSATID) = KIDSAT(1:NSATID)
C      
      CALL RTTVI(IERR,KIDSAT,NSATID,1,1,KPPF)
C
      NLEV = JPRTLEV
      ZLEVS(1:NLEV) = PLEVS(1:NLEV)                                 
C                                                       
C                                                       
C     2.0 SET UP DUMMY CLOUD,OZONE AND EMISSIVITY PARAMETERS     
C     ======================================================
      YEMIS = 1.0              !SURFACE EMISSIVITY
      YNCLD = 0.0              !CLOUD AMOUNT     
      YPCLD = 500.0            !CLOUD PRESSURE  
      YOZONE = 347.0           !TOTAL COLUMN OZONE IN DU
      KSURF(1) = 1             !RTTOV SRFACE TYPE (DUMMY)     
      PANGS(1) = 0.0             
      PANGL(1) = 0.0      
C
C
C     3.0 OPEN AND READ BACKGROUND ERROR COVARIANCE MATRIX     
C     ====================================================  
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='fcbkerr.dat')
      DO IL=1, 62                                     
        READ(IUTMP,1) FCBKERR(IL,1:62), X1, X2, X3, X4, X5     
      END DO                                          
 1    FORMAT(6E13.6)                                 
      CLOSE(IUTMP)                                                   
C
C
C     4.0  OPEN AND READ RANDOM TB ERRORS FOR ALL SATELLITES    
C     ======================================================   
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='rmtberr.dat')
C
      DO ISAT=1, JPTSATS 
        READ(IUTMP,*) ISATDUM
        IF (ISAT /= ISATDUM) THEN
          WRITE(0,*)'TOVSCODE: rmtberr FILE PROBLEM:ABORTING'
          CALL ABORT
        ENDIF
        DO ITYP=1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
          READ(IUTMP,*)
          READ(IUTMP,2) RMTBERR(ISAT,ITYP,1:JPTCHAN)               
        ENDDO
      ENDDO
 2    FORMAT(10F7.2)
      CLOSE(IUTMP)                                             
C
C
C     5.0  OPEN AND READ CHANNEL INFORMATION ON ALL SATELLITES    
C     ========================================================
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='chanspec.dat')
C
      DO ISAT=1, JPTSATS
        READ(IUTMP,*) ISATDUM
        READ(IUTMP,*)
        IF (ISAT /= ISATDUM) THEN
          WRITE(0,*)' TOVSCODE: chanspec FILE PROBLEM:ABORTING'
          CALL ABORT
        ENDIF
        READ(IUTMP,10) NFMCHAN(ISAT)
 10     FORMAT(I7)
        READ(IUTMP,11) KFMCHAN(ISAT,1:NFMCHAN(ISAT))
 11     FORMAT(10I7)
        DO ITYP=1, JPTTYPS     !CLEAR,P.CLOUDY,CLOUDY
          READ(IUTMP,*)
          READ(IUTMP,10) N1DCHAN(ISAT,ITYP)
          READ(IUTMP,11) K1DCHAN(ISAT,ITYP,1:N1DCHAN(ISAT,ITYP))
        ENDDO
      END DO
      CLOSE(IUTMP)                
C
C                                                           
C     6.0  SET CONVERGENCE AND QC CRITERIA                  
C     ====================================                    
      ICNVLIM = 5
      CSTLIM(1:JPTCHAN) = CSTLIM1(1:JPTCHAN)
C                                                    
C                                                    
C     7.0 OPEN AND READ TB BIAS CORRECTION COEFFICIENTS
C     =================================================                
      OPEN (IUTMP,FORM='FORMATTED',ACTION='READ',STATUS='OLD',
     *  FILE='bcor.dat')

      DO ISAT=1, JPTSATS 

        READ(IUTMP,*)
        READ(IUTMP,110) SATID,ZYY,ZMM,ZDD,CBIASF,CNPRED
 110    FORMAT(1X,I2,1X,F7.0,1X,F4.0,1X,F4.0,1X,A3,2X,A3)
        IF (CBIASF(1:3) == '   ') THEN
          NBIASF=-1
        ELSE
          READ(CBIASF,'(I3)') NBIASF
        ENDIF
        IF (CNPRED(1:3) == '   ') THEN
          NX = -1
          PRINT *, 'USING OLD MSU BIAS PREDICTORS'
        ELSE
          READ(CNPRED,'(I3)') NX
          PRINT *, 'USING MODEL BIAS PREDICTORS, NX = ', NX
        ENDIF
        IF (NX >= JPRED) THEN
          WRITE(0,*) 'TOO MANY BIAS PREDICTORS IN BCOR.DAT:ABORTING'
          CALL ABORT
        ENDIF
C
        IBCYMD = MOD(NINT(ZYY),100)*10000+NINT(ZMM)*100+NINT(ZDD)
        IBCDAT = IYMD2C(IBCYMD)
        IF (ISAT /= SATID) THEN
          WRITE(0,*)' TOVSCODE:BIASCOR FILE PROBLEM:ABORTING'
          CALL ABORT
        ENDIF

        READ(IUTMP,*)
        IF (NX == -1) THEN
          DO I=1, JPTCHAN
            READ(IUTMP,20) ICH, BCCOEF(I,1:4,ISAT)
 20         FORMAT(I3,4F12.4)
          ENDDO
        ELSE
          DO I=1, JPTCHAN
            READ(IUTMP,21) ICH, BCCOEF(I,1:NX+1,ISAT)
 21         FORMAT(I3,8F16.8)
          ENDDO
        ENDIF

        READ(IUTMP,25) CSHEAD, CNBAND
 25     FORMAT(1X,A17,A3)
        IF (CNBAND(1:3) == '   ') THEN
          NS = -1
          PRINT *, 'USING GLOBAL SCAN CORRECTION'
        ELSE
          READ(CNBAND,'(I3)') NS
          PRINT *, 'USING BANDED SCAN CORRECTION, NS = ', NS
        ENDIF
        IF (NS > JBAND) THEN
          WRITE(0,*) 'TOO MANY SCAN BANDS IN BCOR.DAT:ABORTING'
          CALL ABORT
        ENDIF
C
        IF (NS == -1) THEN
          DO I=1, JPTCHAN
            READ(IUTMP,30) ICH, SCCOEF(I,1:18,1,ISAT)
 30         FORMAT(I3,18F6.2)
          ENDDO
        ELSE
          DO I=1, JPTCHAN
            DO IB=1, NS
              READ(IUTMP,30) ICH, SCCOEF(I,1:18,IB,ISAT)
            ENDDO
          ENDDO
        ENDIF
C
      ENDDO
      CLOSE(IUTMP)                                             
C                                               
C     8.0  End of routine                      
C     ===================                     
      RETURN                                 
      END                                   
