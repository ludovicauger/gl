      SUBROUTINE ADVAR(IS,P1DIN,NLEV,PPSAT,
     *                 PTSAT,PHUSAT,PCLASAT,PCLQSAT,
     *                 PU10SAT,PV10SAT,PPSSAT,PTSSAT,
     *                 PT2SAT,PHU2SAT,PORSAT,PLSSAT,
     *                 KNCHFM,KCHFM,PRADM,PRADB,PRADS,
     *                 KNCH1D,KCH1D,P1DOUT,ZDEP,LPRINT)

C ROUTINE.
C --------
C    ADVAR

C PURPOSE.
C --------
C     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
C     PRODUCE RETRIEVED PROFILE ESTIMATES FROM A 1-DIMENSIONAL
C     VARIATIONAL ANALYSIS OF THE MEASURED RADIANCES.
C     SETTING THE SWITCH IS=0 DISABLES THE 1-D VAR AND JUST RETURNS
C     MODEL RADIANCES 
C     NEW OPTION IS=-1 DISABLES 1-D VAR AND EXTRAPOLATION AND ALSO ALLOWS 
C     REQUIRED CHANNELS TO BE INPUT VIA KNCHFM AND KCHFM. THIS OPTION IS 
C     INTENDED ONLY FOR USE BY 3DVAR 

C INTERFACE.
C ----------
C     CALL ADVAR(IS,P1DIN,NLEV,PPSAT,PTSAT,PHUSAT,PCLASAT,PCLQSAT,
C    *   PU10SAT,PV10SAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PORSAT,PLSSAT,
C    *   KNCHFM,KCHFM,PRADM,PRADB,PRADS,KNCH1D,KCH1D,P1DOUT,LPRINT)

C INPUT.
C ------
C    IS      - switch (1/0/-1 : on/off) for variational analysis
C    P1DIN   - array of satellite measured data (as BUFR) 
C    NLEV    - number of levels for supply of model profiles 
C    PPSAT   - array of model pressure levels (HPa)   
C    PTSAT   - array of model temperature profile (K)
C    PHUSAT  - array of model humidity profile (Kg/Kg)
C    PCLASAT - array of model cloud amount profile
C    PCLQSAT - array of model cloud liquid water profile
C    PU10SAT - model 10m wind U component (m/s)
C    PV10SAT - model 10m wind V component (m/s)
C    PPSSAT  - model surface pressure (Pa)
C    PTSSAT  - model surface skin temperature (K)
C    PT2SAT  - model 2m temperature (K)
C    PHU2SAT - model 2m specific humidity (Kg/Kg)
C    PORSAT  - model orography (m)
C    PLSSAT  - model land sea flag
C    LPRINT  - diagnostic print option 
C *** only if IS=-1 ***
C    KNCHFM  - number of channels required
C    KCHFM   - indices of channels required
C *********************
C
C OUTPUT.
C -------
C *** only if IS=1 or 0 ***
C    KNCHFM  - number of TOVS channels processed by forward model
C    KCHFM   - array of TOVS channel indices processed
C **************************
C    PRADM   - array of TOVS radiances computed from model profile (K)
C    PRADB   - estimate of radiance bias (K)                              
C    PRADS   - estimate of radiance standard deviation (K) 
C    KNCH1D  - actual number of TOVS channels used in 1DVAR 
C    KCH1D   - flags indicating indices of channels used in 1DVAR
C    P1DOUT  - array containing results/diagnosis of 1DVAR analysis
C    word (1)  pressure (HPa)
C         (2)  background temperature (K)
C         (3)  1DVAR adjusted temperature (K)
C         (4)  background specific humidity (Kg/Kg)
C         (5)  1DVAR adjusted specific humidity ( Kg/Kg)
C              ... repeat 40 times ... 
C       (201)  background surface pressure (HPa)          
C       (202)  1DVAR adjusted surface pressure (HPa)       
C       (203)  background surface skin temperature (K)
C       (204)  1DVAR adjusted surface skin temperature (K)
C       (205)  background surface 2m temperature (K)
C       (206)  1DVAR adjusted surface 2m temperature (K) 
C       (207)  background 2m specific humidity (Kg/Kg)
C       (208)  1DVAR adjusted 2m specific humidity (Kg/Kg) 
C       (209)  background microwave surface emissivity
C       (210)  1DVAR adjusted microwave surface emissivity 
C       (211)  background total column ozone (DU)
C       (212)  1DVAR adjusted total column ozone (DU) 
C       (213)  background cloud top pressure (HPa)    
C       (214)  1DVAR adjusted cloud top pressure (HPa) 
C       (215)  background cloud amount                
C       (216)  1DVAR adjusted cloud amount           
C       (217)  1DVAR number of iterations for convergence
C       (218)  1DVAR failure indicator 
C              nn = Measurement cost fn to high for channel nn (nn=1->27)
C              99 = Minimisation failed to converge
C              55 = At edge of swath
C              66 = Failed stability check (not applied at present)
C             100 = Window channel cloud check failed 
C             5nn = |Ob-Fg radiance| >sqrt[K.C.K+E] (nn=channel number 01-27)
C             6nn = |Ob-Fg radiance| >20K (nn=channel number 01-27)
C             7nn = Bad Fg radiance (nn=channel number 01-27)
C             887 = Fg profile outside RTTOV limits
C             888 = Bad fg profile
C             9nn = Bad TOVS radiance (nn=channel number 01-27)
C             999 = Bad scan angle or bias coeffs or no MSU
C      (219 to 219+KNCH1D)  1DVAR radiance cost values                  
C    ZDEP - array containing obs-fg thickness departures        
C
C EXTERNALS.
C ----------
C       EXTRAP / NEXTRAP - extrapolates profile to 0.1 HPa
C       RTTOV - radiative transfer code interface
C       VARAN - 1DVAR iterative adjustment 
C       GENPRF - generates background profile from input
C       CHKPRF - checks physical bounds on profile
C       SETCH - sets channels to be used in 1DVAR adjustment
C
C AUTHOR.
C -------
C Tony McNally (July 95) 
C Converted to F90 by B. Harris and added model bias predictors (Apr 97)
C
C     1.0  Array and variable declaration
C     ===================================
C
      IMPLICIT NONE
C
C     Parameter statements
C     --------------------
      INTEGER, PARAMETER :: JPTCHAN = 27      ! Total number of TOVS channels
      INTEGER, PARAMETER :: JPTSATS = 14      ! Total number of TOVS satellites
      INTEGER, PARAMETER :: JPTTYPS = 3       ! Number of (cloud) processing types
      INTEGER, PARAMETER :: JPRTLEV = 40      ! Number of RT model levels
      INTEGER, PARAMETER :: JPTLNPF = 67      ! Length of RT model input vector
      INTEGER, PARAMETER :: JPTNLAY = 15      ! Number of mean layer Tv        
      INTEGER, PARAMETER :: JPTNPWC = 3       ! Number of PWC layers
      INTEGER, PARAMETER :: JPRED   = 8       ! Maximum number of bias predictors+1
      INTEGER, PARAMETER :: JBAND   = 18      ! Max number of scan bands
      INTEGER, PARAMETER :: N1DIN   = 110     ! Length of 1DVAR input vector (data)
      INTEGER, PARAMETER :: N1DOUT  = 250     ! Length of 1DVAR output vector
C
C     Set up arrays for call to ADVAR interface
C     -----------------------------------------
C
      INTEGER, INTENT(IN) :: IS, NLEV
      LOGICAL, INTENT(IN) :: LPRINT
C
      REAL,    INTENT(IN) :: PPSSAT, PTSSAT, PORSAT, PLSSAT, PU10SAT
      REAL,    INTENT(IN) :: PV10SAT, PT2SAT, PHU2SAT
      REAL,    INTENT(IN) :: PTSAT(NLEV), PHUSAT(NLEV), P1DIN(N1DIN)
      REAL,    INTENT(IN) :: PPSAT(NLEV), PCLASAT(NLEV), PCLQSAT(NLEV)
C
      INTEGER, INTENT(INOUT) :: KNCHFM, KNCH1D
      INTEGER, INTENT(INOUT) :: KCHFM(JPTCHAN), KCH1D(JPTCHAN)
C
      REAL, INTENT(OUT) :: PRADM(JPTCHAN), PRADB(JPTCHAN)
      REAL, INTENT(OUT) :: PRADS(JPTCHAN), P1DOUT(N1DOUT), ZDEP(JPTNLAY)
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
C
      COMMON /COMBKER/  FCBKERR
      COMMON /COMTBER/  RMTBERR
      COMMON /COMBCOR/  IBCYMD, IBCDAT, BCCOEF, SCCOEF, NX, NS
      COMMON /COMAUXRT/ YEMIS, YNCLD, YPCLD, YOZONE, PANGL, PANGS, KSURF
      COMMON /COMAUXDV/ YEMDMP, YNCDMP, YPCDMP, YO3DMP, CSTLIM, ICNVLIM
C
C     Set up other arrays used in ADVAR 
C     ---------------------------------
C
      REAL :: TBCOV(JPTCHAN,JPTCHAN), TBERR(JPTCHAN)
C
      REAL :: PROFB(JPTLNPF), TBB(JPTCHAN)
      REAL :: TBM(JPTCHAN), COSTB(JPTLNPF), COSTM(JPTCHAN)
      REAL :: PROFN(JPTLNPF), BCOR(JPTCHAN), TVB(JPTNLAY), TVN(JPTNLAY)
      REAL :: PWCB(JPTNPWC), PWCN(JPTNPWC), TVBSTB(3), TVBSTN(3)
      REAL :: DZB(JPTNLAY), DZN(JPTNLAY)
C
      REAL :: PRED(JPRED)
C
      INTEGER :: KDVCH(JPTCHAN), KFMCH(JPTCHAN)
C
      INTEGER :: ITBOFF = 80
      REAL    :: SATLIM = 1.0
C
      INTEGER :: IFAIL, IFAILPRF, ICNV, IRETYP, ILEV
      INTEGER :: JCH, JCHAN
      INTEGER :: KSATID, KSCPOS, KSFTYP
      INTEGER :: NDVCH, NFMCH
C
      REAL    :: XLAT, XLON
C
C     1.0 Initialize variables and arrays
C     ===================================
      P1DOUT(:) = 0.0
      PRADM(:) = 0.0
      PRADB(:) = 0.0
      PRADS(:) = 0.0
      PROFB(:) = 0.0 
      PROFN(:) = 0.0 
      TVB(:) = 0.0 
      TBB(:) = 0.0 
      TVN(:) = 0.0 
      DZB(:) = 0.0 
      DZN(:) = 0.0 
      ZDEP(:) = 0.0 
      PWCB(:) = 0.0 
      PWCN(:) = 0.0
      COSTM(:) = 0.0
      KDVCH(:) = 0 
      IFAIL = 0
      IFAILPRF = 0
      ICNV = 0
      NDVCH = 0
C
 100  CONTINUE
C
C     2.0 Construct 1DVAR/RTTOV vector from ECMWF model input
C     =======================================================
C
      XLAT = P1DIN(8)
      XLON = P1DIN(9)
C
      CALL GENPRF(IS,P1DIN,NLEV,PTSAT,PHUSAT,PPSSAT,PTSSAT,PT2SAT,
     *            PHU2SAT,PROFB)
C
      IF (LPRINT) THEN
        PRINT *, ' '
        PRINT *, 'INPUT PROFILE AND MEASUREMENTS:'
        PRINT 101, PROFB
        PRINT 102, P1DIN 
        PRINT *, '1DVAR MODE IS=', IS
      ENDIF
C
 101  FORMAT(1X, / (1X,10F7.2))
 102  FORMAT(1X, / (1X,5F12.2))
C
      CALL CHKPRF(PROFB,PPSSAT,SATLIM,IFAILPRF)
C
      IF (IFAILPRF == 888) THEN
        PRINT 103, 'BACKGROUND CHKPRF FAILURE LAT/LON ', XLAT, XLON
 103    FORMAT(1X, A, 2F8.2)
      ENDIF
C
      IF (LPRINT) THEN
        PRINT *, ' '
        PRINT *, 'CHECKED INPUT PROFILE :'
        PRINT 101, PROFB
      ENDIF
C
 200  CONTINUE
C
C     3.0 Perform background radiative transfer calculations
C     ======================================================
C
      KSATID = P1DIN(1)
C
      IF (IS == -1) THEN
        NFMCH = KNCHFM
        KFMCH(1:NFMCH) = KCHFM(1:NFMCH)
      ELSE
        IRETYP = 4  
        CALL SETCH(KSATID,IRETYP,NFMCH,KFMCH)
      ENDIF
C
      IF (IFAILPRF /= 888)
     *  CALL RTMOD(PROFB,NFMCH,KFMCH,KSATID,PRADM,IFAIL)
C
      IF (NX == -1) THEN
        PRED(1:3) = P1DIN(102:104)  ! Old MSU Predictors
      ELSE   
        CALL GETPRED(NX,PRED(1:NX),PROFB(1:40),PROFB(41:55),PROFB(58))
      ENDIF
C
      IF ((LPRINT) .AND. (NX /= -1)) THEN
        PRINT *, ' '
        PRINT *, 'MODEL PREDICTORS : Z(1000-700) Z(200-50)     T_skin'//
     *           '        TCW'
        PRINT 202, PRED(1:NX)
 202    FORMAT(16X,8F12.2)
      ENDIF
C
      CALL GETBIAS(KSATID,KSCPOS,P1DIN,PRED,NFMCH,KFMCH,PRADB,IFAIL)
C
      IRETYP = P1DIN(12)
      KSFTYP = P1DIN(20)
C
      CALL SETE(KSATID,PROFB,KSFTYP,IRETYP,NFMCH,KFMCH,PRADS,TBCOV)
C
      IF (LPRINT) THEN
C
        PRINT *, ' '
        PRINT *, 'CHANNELS MODELLED BY RTTOV FOR SAT:', KSATID
        PRINT 201, KFMCH(1:NFMCH)
C
        PRINT *, ' '
        PRINT *, 'COMPUTED VALUES'
        PRINT 101, PRADM(1:NFMCH)
C
        PRINT *, ' '
        PRINT *, 'COMPUTED BIASES'
        PRINT 101, PRADB(1:NFMCH)
C
        PRINT *, ' '
        PRINT *, 'COMPUTED STDEV'
        PRINT 101, PRADS(1:NFMCH)
C
      ENDIF 
C
 201  FORMAT(1X, / (1X,10I7))
C
 300  CONTINUE
C
C     4.0 Execute 1DVAR if required
C     =============================
C
      IF ((IS == 1) .AND. (IFAIL < 990)) THEN
C
C       4.1 Select channels to be used 
C       ------------------------------
C
        IRETYP = P1DIN(12)
C
        CALL SETCH(KSATID,IRETYP,NDVCH,KDVCH)
C
        IF (IFAILPRF /= 888)
     *    CALL RTMOD(PROFB,NDVCH,KDVCH,KSATID,TBB,IFAIL)
C
        IF (LPRINT) THEN
C
          PRINT *, ' '
          PRINT *, 'CHANNELS SELECTED FOR 1DVAR:', NDVCH  
          PRINT 201, KDVCH(1:NDVCH)
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND VALUES:'
          PRINT 101, TBB(1:NDVCH)
C
        ENDIF
C
C       4.2 Extract measurements for selected channels
C       ----------------------------------------------
C
        DO JCH=1, NDVCH
          TBM(JCH) = P1DIN(ITBOFF+KDVCH(JCH))
        ENDDO
C
        KSFTYP = P1DIN(20)
C
        IF (LPRINT) THEN
          PRINT *, ' '
          PRINT *, 'MEASURED VALUES:'
          PRINT 101, TBM(1:NDVCH)
        ENDIF
C
C       4.3 Apply bias correction to measured values
C       --------------------------------------------
C
        CALL GETBIAS(KSATID,KSCPOS,P1DIN,PRED,NDVCH,KDVCH,BCOR,IFAIL)
C
        IF (LPRINT) THEN
          PRINT *, ' '
          PRINT *, 'BIASES FOR THIS SOUNDING:'
          PRINT 101, BCOR(1:NDVCH)
        ENDIF
C
        TBM(1:NDVCH) = TBM(1:NDVCH) - BCOR(1:NDVCH)
C
        IF (LPRINT) THEN
          PRINT *, ' '
          PRINT *, 'BIAS CORRECTED MEASURED VALUES:'
          PRINT 101, TBM(1:NDVCH)
        ENDIF
C
C       4.4 Perform iterative adjustment
C       --------------------------------
C
        IF (IFAILPRF /= 888) THEN
          CALL VARAN(LPRINT,PROFB,TBM,NDVCH,KDVCH,IRETYP,PPSSAT,
     *               KSATID,KSFTYP,XLAT,XLON,PROFN,ICNV,IFAIL,
     *               COSTB,COSTM)
        ELSE
          PROFN(:) = PROFB(:)   
        ENDIF
C
C       4.5 Check stability of final profile vs background
C       --------------------------------------------------
C
        IF ((IFAILPRF /= 888) .AND. (IFAIL < 888)) THEN
           CALL PPADVAR(PROFB,TVB,DZB,PWCB,TVBSTB)
           CALL PPADVAR(PROFN,TVN,DZN,PWCN,TVBSTN)
        ENDIF
C
C       XSTABB = TVBSTB(1) - TVBSTB(3)
C       XSTABN = TVBSTN(1) - TVBSTN(3)
C       IF (ABS(XSTABN-XSTABB) > 3.5) THEN
C         IFAIL = 66
C         PRINT *, 'STABILITY VIOLATION (not acted on):',
C     *            (XSTABN-XSTABB), XLAT, XLON
C       ENDIF
C
C       4.6 Check scan position and reject extreme limb   
C       -----------------------------------------------
C
        IF ((KSCPOS <= 2) .OR. (KSCPOS >= 17)) IFAIL=55
C
C       4.7 Diagnostic printing of results
C       ----------------------------------
C
C       IF (IFAIL /= 0)
C    *    PRINT 471, XLAT,XLON,IFAIL,KSATID,ICNV,IRETYP,KSFTYP,KSCPOS
C471      FORMAT(1X,'1DV FAIL:',2F7.1,6I6)
C
        IF (LPRINT) THEN
C
          PRINT *, ' '
          PRINT 472, XLAT, XLON, IFAIL, KSATID, ICNV, IRETYP,
     *               KSFTYP, KSCPOS
 472      FORMAT(1X, '1DV REPORT:', 2F7.1, 6I6)
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND PROFILE:' 
          PRINT 101, PROFB
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND MEAN LAYER VIRTUAL TEMPERATURES'
          PRINT 101, TVB  
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND LAYER THICKNESSES'
          PRINT 301, DZB  
 301      FORMAT(1X, / (1X,10F7.1))
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND PWC' 
          PRINT 302, PWCB 
 302      FORMAT(1X, / (1X,10F10.5))
C
          PRINT *, ' '
          PRINT *, 'RETRIEVED PROFILE:'
          PRINT 101, PROFN
C
          PRINT *, ' '
          PRINT *, 'RETRIEVED MEAN LAYER VIRTUAL TEMPERATURES'
          PRINT 101, TVN  
C
          PRINT *, ' '
          PRINT *, 'BACKGROUND LAYER THICKNESSES'
          PRINT 301, DZN  
C
          PRINT *, ' '
          PRINT *, 'RETRIEVED PWC' 
          PRINT 302, PWCN 
C
          PRINT *, ' '
          PRINT *, 'RETRIEVED INCREMENTS:'
          PRINT 101, PROFN(1:40)-PROFB(1:40)
          PRINT 101, EXP(PROFN(41:55))-EXP(PROFB(41:55))
C
          PRINT *, ' '
          PRINT *, 'MEASUREMENT COST :'
          PRINT 101, COSTM(1:NDVCH)
C
        ENDIF
C
      ENDIF     ! End of 1dvar branch
C
 400  CONTINUE
C
C     5.0 Construct output array containing model radiances
C     =====================================================
C
      IF (IS /= -1) THEN
        KNCHFM = NFMCH   
        KCHFM(1:NFMCH)=KFMCH(1:NFMCH)
      ENDIF
C
 500  CONTINUE
C
C     6.0 Construct output array containing retrieved profiles
C     =========================================================
C
      IF (IS == 1) THEN
C
        IF (IFAIL >= 990) PROFN(:) = PROFB(:)
C
        DO ILEV=1, NLEV
C
          P1DOUT( (ILEV-1)*5 + 1 ) = PPSAT(ILEV)
          P1DOUT( (ILEV-1)*5 + 2 ) = PROFB(ILEV)
          P1DOUT( (ILEV-1)*5 + 3 ) = PROFN(ILEV)
C
          IF (ILEV > 25) THEN
            P1DOUT( (ILEV-1)*5 + 4 ) = EXP(PROFB(ILEV+15))/1000.0
            P1DOUT( (ILEV-1)*5 + 5 ) = EXP(PROFN(ILEV+15))/1000.0
          ELSE
            P1DOUT( (ILEV-1)*5 + 4 ) = PHUSAT(ILEV)
            P1DOUT( (ILEV-1)*5 + 5 ) = PHUSAT(ILEV)
          ENDIF
C
        ENDDO  
C
        P1DOUT( 201 ) = PROFB(59)*100.0
        P1DOUT( 202 ) = PROFN(59)*100.0
        P1DOUT( 203 ) = PROFB(58)
        P1DOUT( 204 ) = PROFN(58)
        P1DOUT( 205 ) = PROFB(56)
        P1DOUT( 206 ) = PROFN(56)
        P1DOUT( 207 ) = EXP(PROFB(57))/1000.0
        P1DOUT( 208 ) = EXP(PROFN(57))/1000.0
        P1DOUT( 209 ) = PROFB(63)
        P1DOUT( 210 ) = PROFN(63)
        P1DOUT( 211 ) = PROFB(60)
        P1DOUT( 212 ) = PROFN(60)
        P1DOUT( 213 ) = PROFB(61)
        P1DOUT( 214 ) = PROFN(61)
        P1DOUT( 215 ) = PROFB(62)
        P1DOUT( 216 ) = PROFN(62)
        P1DOUT( 217 ) = ICNV
        P1DOUT( 218 ) = MAX(IFAIL,IFAILPRF)
C
        KNCH1D = NDVCH   
        KCH1D(1:NDVCH) = KDVCH(1:NDVCH)
C
        DO JCHAN=1, KNCH1D 
          P1DOUT( (KCH1D(JCHAN)+218) ) = COSTM(JCHAN)
        END DO  
C
        ZDEP(:) = DZN(:) - DZB(:)
C
      ENDIF
C
 600  CONTINUE
C
C     8.0  End of routine
C     ===================
C
      RETURN
      END SUBROUTINE ADVAR
