       SUBROUTINE ADVAR1B(IS,P1DIN,NLEV,PPSAT,
     *                PTSAT,PHUSAT,PCLASAT,PCLQSAT,
     *                PU10SAT,PV10SAT,PPSSAT,PTSSAT,
     *                PT2SAT,PHU2SAT,PORSAT,PLSSAT,
     *                KNCHFM,KCHFM,PRADM,PRADB,PRADS,
     *                KNCH1D,KCH1D,P1DOUT,ZDEP,LPRINT)
C
C ROUTINE.
C --------
C     ADVAR1B
C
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
C
C INTERFACE.
C ----------
C     CALL ADVAR1B(IS,P1DIN,NLEV,PPSAT,PTSAT,PHUSAT,PCLASAT,PCLQSAT,
C    *   PU10SAT,PV10SAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PORSAT,PLSSAT,
C    *   KNCHFM,KCHFM,PRADM,PRADB,PRADS,KNCH1D,KCH1D,P1DOUT,LPRINT)
C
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
C       (219 to 219+KNCH1D)  1DVAR radiance cost values                 
C     ZDEP - array containing obs-fg thickness departures        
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
C
C
C     1.0  Array and variable declaration
C     ===================================
C
C     Parameter statements
C     --------------------
      PARAMETER (JPTCHAN=27)  !total number of TOVS channels
      PARAMETER (JPTSATS=14)  !total number of TOVS satellites
      PARAMETER (JPTTYPS= 3)  !number of (cloud) processing types
      PARAMETER (JPRTLEV=40)  !number of RT model levels
      PARAMETER (JPTLNPF=67)  !length of RT model input vector
      PARAMETER (JPTNLAY=15)  !number of mean layer Tv        
      PARAMETER (JPTNPWC= 3)  !number of PWC layers
      PARAMETER (N1DIN=110)   !length of 1DVAR input vector (data)
      PARAMETER (N1DOUT=250)  !length of 1DVAR output vector
C
C     Set up arrays for call to ADVAR1B interface
C     -----------------------------------------
      DIMENSION 
     *PTSAT(NLEV),PHUSAT(NLEV),P1DIN(N1DIN),
     *PPSAT(NLEV),PCLASAT(NLEV),PCLQSAT(NLEV),
C    *PPSSAT,PTSSAT,PORSAT,
C    *PLSSAT,PU10SAT,PV10SAT,
C    *PT2SAT,PHU2SAT
     *PRADM(JPTCHAN),PRADB(JPTCHAN),KCH1D(JPTCHAN),
     *PRADS(JPTCHAN),KCHFM(JPTCHAN),P1DOUT(N1DOUT)
      LOGICAL LPRINT
C
C     Set up COMMON blocks filled in SUADVAR 
C     --------------------------------------
      DIMENSION 
     * RMTBERR(JPTSATS,JPTTYPS,JPTCHAN),KIDSAT(2),
     * BCCOEF(JPTCHAN,4,JPTSATS),SCCOEF(JPTCHAN,18,JPTSATS),
     * CSTLIM(JPTCHAN),TBCOV(JPTCHAN,JPTCHAN),TBERR(JPTCHAN)
      DIMENSION KSURF(1),PANGL(1),PANGS(1)
C
      COMMON /COMTBER/RMTBERR
      COMMON /COMBCOR/IBCYMD,IBCDAT,BCCOEF,SCCOEF
      COMMON /COMAUXRT/YEMIS,YNCLD,YPCLD,YOZONE,KSURF,PANGL,PANGS
      COMMON /COMAUXDV/YEMDMP,YNCDMP,YPCDMP,YO3DMP,ICNVLIM,CSTLIM
C
C     Set up other arrays used in ADVAR1B 
C     ---------------------------------
      DIMENSION 
     *PROFB(JPTLNPF),TBB(JPTCHAN),KDVCH(JPTCHAN),KFMCH(JPTCHAN),
     *TBM(JPTCHAN),COSTB(JPTLNPF),COSTM(JPTCHAN),PROFN(JPTLNPF),
     *BCOR(JPTCHAN),TVB(JPTNLAY),TVN(JPTNLAY),PWCB(JPTNPWC),
     *PWCN(JPTNPWC),TVBSTB(3),TVBSTN(3),DZB(JPTNLAY),DZN(JPTNLAY),
     *ZDEP(JPTNLAY)
C
      DATA ITBOFF/80/,SATLIM/1.0/
C
C     1.0 Initialize variables and arrays
C     ===================================
      P1DOUT(:)=0.0
      PRADM(:)=0.0
      PRADB(:)=0.0
      PRADS(:)=0.0
      PROFB(:)=0.0 
      PROFN(:)=0.0 
      TVB(:)=0.0 
      TVN(:)=0.0 
      DZB(:)=0.0 
      DZN(:)=0.0 
      ZDEP(:)=0.0 
      PWCB(:)=0.0 
      PWCN(:)=0.0 
C
100   CONTINUE
C
C
C     2.0 Construct 1DVAR/RTTOV vector from ECMWF model input
C     =======================================================
      CALL GENPRF1B(IS,P1DIN,NLEV,PTSAT,PHUSAT,
     * PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PROFB)
      IF (LPRINT) THEN
      PRINT*,'INPUT PROFILE AND MEASUREMENTS:'
      WRITE(6,'(10F7.2)')PROFB
      WRITE(6,'(5F12.2)')P1DIN 
      PRINT*,'1DVAR MODE IS=',IS
      ENDIF
      CALL CHKPRF1B(PROFB,SATLIM,IFAIL)
      IF(IFAIL.NE.0) THEN
      PRINT*,'BACKGROUND CHKPRF FAILURE'
      RETURN
      ENDIF
      IF (LPRINT) THEN
      PRINT*,'CHECKED INPUT PROFILE :'
      WRITE(6,'(10F7.2)')PROFB
      ENDIF
200   CONTINUE
C
C
C     3.0 Perform background radtiative transfer calculations
C     =======================================================
      KSATID=P1DIN(1)
      PANGL(1)= -49.5 + (P1DIN(13)-1)*1.80 
      IF (IS.EQ.-1) THEN
      NFMCH=KNCHFM
      DO JCH=1,NFMCH
      KFMCH(JCH)=KCHFM(JCH)
      ENDDO
      ELSE
      IRETYP=4  
      CALL SETCH(KSATID,IRETYP,NFMCH,KFMCH)
      ENDIF
      CALL RTMOD(PROFB,NFMCH,KFMCH,KSATID,PRADM)
      CALL GETBIAS1B(KSATID,KSCPOS,P1DIN,NFMCH,KFMCH,PRADB)
      IRETYP=P1DIN(12)
      CALL SETE(KSATID,IRETYP,NFMCH,KFMCH,PRADS,TBCOV)
C
      IF (LPRINT) THEN
      PRINT*,'CHANNELS MODELLED BY RTTOV FOR SAT:',KSATID
      WRITE(6,'(10I8)')(KFMCH(JCH),JCH=1,NFMCH)
      PRINT*,'COMPUTED VALUES AT SCAN ANGLE=',PANGL(1)
      WRITE(6,'(10F8.2)')(PRADM(JCH),JCH=1,NFMCH)
      PRINT*,'COMPUTED BIASES'
      WRITE(6,'(10F8.2)')(PRADB(JCH),JCH=1,NFMCH)
      PRINT*,'COMPUTED STDEV '
      WRITE(6,'(10F8.2)')(PRADS(JCH),JCH=1,NFMCH)
      ENDIF 
300   CONTINUE
C
C
C     4.0 Execute 1DVAR if required
C     =============================
      IF (IS.EQ.1) THEN
C
C
C     4.1 Select channels to be used 
C     ------------------------------
      IRETYP=P1DIN(12)
      XLAT=P1DIN(8)
      XLON=P1DIN(9)
      CALL SETCH(KSATID,IRETYP,NDVCH,KDVCH)
      CALL RTMOD(PROFB,NDVCH,KDVCH,KSATID,TBB)
C
      IF (LPRINT) THEN
      PRINT*,'CHANNELS SELECTED FOR 1DVAR:'
      WRITE(6,'(10I8)')NDVCH  
      WRITE(6,'(10I8)')(KDVCH(JCH),JCH=1,NDVCH)
      PRINT*,'BACKGROUND VALUES:'
      WRITE(6,'(10F8.2)')(TBB(JCH),JCH=1,NDVCH)
      ENDIF
C
C
C     4.2 Extract measurements for selected channels
C     ----------------------------------------------
      DO JCH=1,NDVCH
      TBM(JCH)=P1DIN(ITBOFF+KDVCH(JCH))
      END DO
      KSFTYP=P1DIN(20)
      IF (LPRINT) THEN
      PRINT*,'MEASURED VALUES:'
      WRITE(6,'(10F8.2)')(TBM(JCH),JCH=1,NDVCH)
      ENDIF
C
C     4.3 Apply bias correction to measured values
C     --------------------------------------------
      CALL GETBIAS1B(KSATID,KSCPOS,P1DIN,NDVCH,KDVCH,BCOR)
      IF (LPRINT) THEN
      PRINT*,'BIASES FOR THIS SOUNDING:'
      WRITE(6,'(10F8.2)')(BCOR(JCH),JCH=1,NDVCH)
      ENDIF
      DO JCH=1,NDVCH
      TBM(JCH)=TBM(JCH)-BCOR(JCH)
      END DO
      IF (LPRINT) THEN
      PRINT*,'BIAS CORRECTED MEASURED VALUES:'
      WRITE(6,'(10F8.2)')(TBM(JCH),JCH=1,NDVCH)
      ENDIF
C
C     4.4 Perform iterative adjustment
C     --------------------------------
      CALL VARAN1B(LPRINT,PROFB,TBM,NDVCH,KDVCH,IRETYP,KSATID,
     * KSFTYP,XLAT,XLON,PROFN,ICNV,IFAIL,COSTB,COSTM)
C
C     4.5 Check stability of final profile vs background
C     --------------------------------------------------
      CALL PPADVAR(PROFB,TVB,DZB,PWCB,TVBSTB)
      CALL PPADVAR(PROFN,TVN,DZN,PWCN,TVBSTN)
C     XSTABB=TVBSTB(1)-TVBSTB(3)
C     XSTABN=TVBSTN(1)-TVBSTN(3)
C     IF(ABS(XSTABN-XSTABB).GT.3.5) THEN
C     IFAIL=66
C     PRINT*,'STABILITY VIOLATION (not acted on):'
C    * ,(XSTABN-XSTABB),XLAT,XLON
C     ENDIF
C
C     4.6 Check scan position and reject extreme limb   
C     -----------------------------------------------
C     IF (KSCPOS.LE.2.OR.KSCPOS.GE.17) IFAIL=55
C
C     4.7 Diagnostic printing of results
C     ----------------------------------
      IF (IFAIL.NE.0) THEN
C     WRITE(6,471)XLAT,XLON,IFAIL,KSATID,ICNV,IRETYP,KSFTYP,KSCPOS
      ELSE 
C     WRITE(6,470)XLAT,XLON,IFAIL,KSATID,ICNV,IRETYP,KSFTYP,KSCPOS
      ENDIF
470   FORMAT('1DV GOOD:',2F7.1,6I6)
471   FORMAT('1DV FAIL:',2F7.1,6I6)
      IF (LPRINT) THEN
      WRITE(6,472)XLAT,XLON,IFAIL,KSATID,ICNV,IRETYP,KSFTYP,KSCPOS
472   FORMAT('1DV REPORT:',2F7.1,6I6)
      PRINT*,'BACKGROUND PROFILE:' 
      WRITE(6,'(10F7.2)')PROFB
      PRINT*,'BACKGROUND MEAN LAYER VIRTUAL TEMPERATURES'
      WRITE(6,'(10F7.2)')TVB  
      PRINT*,'BACKGROUND LAYER THICKNESSES'
      WRITE(6,'(10F8.1)')DZB  
      PRINT*,'BACKGROUND PWC' 
      WRITE(6,'(10F10.5)')PWCB 
      WRITE(6,*)'  ' 
      PRINT*,'RETRIEVED PROFILE:'
      WRITE(6,'(10F7.2)')PROFN
      PRINT*,'RETRIEVED MEAN LAYER VIRTUAL TEMPERATURES'
      WRITE(6,'(10F7.2)')TVN  
      PRINT*,'BACKGROUND LAYER THICKNESSES'
      WRITE(6,'(10F8.1)')DZN  
      PRINT*,'RETRIEVED PWC' 
      WRITE(6,'(10F10.5)')PWCN 
      WRITE(6,*)'  ' 
      PRINT*,'RETRIEVED INCREMENTS:'
      WRITE(6,'(10F7.2)')(PROFN(I)-PROFB(I),I=1,40)
      WRITE(6,'(10F7.2)')(EXP(PROFN(I))-EXP(PROFB(I)),I=41,55)
      PRINT*,'MEASUREMENT COST :'
      WRITE(6,'(10F7.2)')(COSTM(JCH),JCH=1,NDVCH)
      ENDIF

      ENDIF
C
400   CONTINUE
C
C
C     5.0 Construct output array containing model radiances
C     =====================================================
      IF(IS.NE.-1) THEN
      KNCHFM=NFMCH   
      DO JCHAN=1,NFMCH   
      KCHFM(JCHAN)=KFMCH(JCHAN)
      END DO  
      ENDIF
C
500   CONTINUE
C
C
C     6.0 Construct output array containing retrieved profiles
C     =========================================================
      IF (IS.EQ.1) THEN
C
      DO ILEV=1,NLEV
      P1DOUT( (ILEV-1)*5 + 1 )=PPSAT(ILEV)
      P1DOUT( (ILEV-1)*5 + 2 )=PROFB(ILEV)
      P1DOUT( (ILEV-1)*5 + 3 )=PROFN(ILEV)
      IF (ILEV.GT.25) THEN
      P1DOUT( (ILEV-1)*5 + 4 )=EXP(PROFB(ILEV+15))/1000.
      P1DOUT( (ILEV-1)*5 + 5 )=EXP(PROFN(ILEV+15))/1000.
      ELSE
      P1DOUT( (ILEV-1)*5 + 4 )=PHUSAT(ILEV)
      P1DOUT( (ILEV-1)*5 + 5 )=PHUSAT(ILEV)
      ENDIF
      END DO  
      P1DOUT( 201 )=PROFB(59)*100.
      P1DOUT( 202 )=PROFN(59)*100.
      P1DOUT( 203 )=PROFB(58)
      P1DOUT( 204 )=PROFN(58)
      P1DOUT( 205 )=PROFB(56)
      P1DOUT( 206 )=PROFN(56)
      P1DOUT( 207 )=EXP(PROFB(57))/1000.
      P1DOUT( 208 )=EXP(PROFN(57))/1000.
      P1DOUT( 209 )=PROFB(63)
      P1DOUT( 210 )=PROFN(63)
      P1DOUT( 211 )=PROFB(60)
      P1DOUT( 212 )=PROFN(60)
      P1DOUT( 213 )=PROFB(61)
      P1DOUT( 214 )=PROFN(61)
      P1DOUT( 215 )=PROFB(62)
      P1DOUT( 216 )=PROFN(62)
      P1DOUT( 217 )=ICNV
      P1DOUT( 218 )=IFAIL
      KNCH1D=NDVCH   
      DO JCHAN=1,NDVCH   
      KCH1D(JCHAN)=KDVCH(JCHAN)
      END DO  
      DO JCHAN=1,KNCH1D 
      P1DOUT( (KCH1D(JCHAN)+218) )=COSTM(JCHAN)
      END DO  
      ZDEP(:)=DZN(:)-DZB(:)
C
      ENDIF
C
600   CONTINUE
C
C     8.0  End of routine
C     ===================
      RETURN
      END
