      SUBROUTINE ADVAR(IS,DESCRIPTOR,P1DIN,NLEV,PPSAT,
     *                 PTSAT,PHUSAT,PCLASAT,PCLQSAT,
     *                 PU10SAT,PV10SAT,PPSSAT,PTSSAT,
     *                 PT2SAT,PHU2SAT,PORSAT,PLSSAT,
     *                 NFMCH,KFMCH,PRADM,PRADB,PRADS,
     *                 N1DCH,K1DCH,P1DOUT,ZDEP,LPRINT)

! ROUTINE.
! --------
!    ADVAR

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     PRODUCE RETRIEVED PROFILE ESTIMATES FROM A 1-DIMENSIONAL
!     VARIATIONAL ANALYSIS OF THE MEASURED RADIANCES.
!     SETTING THE SWITCH IS=0 DISABLES THE 1-D VAR AND JUST RETURNS
!     MODEL RADIANCES 
!     NEW OPTION IS=-1 DISABLES 1-D VAR AND EXTRAPOLATION AND ALSO ALLOWS 
!     REQUIRED CHANNELS TO BE INPUT VIA NFMCH AND KFMCH. THIS OPTION IS 
!     INTENDED ONLY FOR USE BY 3DVAR 

! INTERFACE.
! ----------
!     CALL ADVAR(IS,DESCRIPTOR,P1DIN,NLEV,PPSAT,PTSAT,PHUSAT,PCLASAT,
!    *   PCLQSAT,PU10SAT,PV10SAT,PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PORSAT,PLSSAT,
!    *   NFMCH,KFMCH,PRADM,PRADB,PRADS,N1DCH,K1DCH,P1DOUT,LPRINT)

! INPUT.
! ------
!    IS         - switch (1/0/-1 : on/off) for variational analysis
!    DESCRIPTOR - array containing series number, satellite id and sounder type
!    P1DIN      - array of satellite measured data (as BUFR) 
!    NLEV       - number of levels for supply of model profiles 
!    PPSAT      - array of model pressure levels (HPa)   
!    PTSAT      - array of model temperature profile (K)
!    PHUSAT     - array of model humidity profile (Kg/Kg)
!    PCLASAT    - array of model cloud amount profile
!    PCLQSAT    - array of model cloud liquid water profile
!    PU10SAT    - model 10m wind U component (m/s)
!    PV10SAT    - model 10m wind V component (m/s)
!    PPSSAT     - model surface pressure (Pa)
!    PTSSAT     - model surface skin temperature (K)
!    PT2SAT     - model 2m temperature (K)
!    PHU2SAT    - model 2m specific humidity (Kg/Kg)
!    PORSAT     - model orography (m)
!    PLSSAT     - model land sea flag (0=sea/1=land) note KSFTYP is opposite
!    LPRINT     - diagnostic print option 

! OUTPUT.
! -------
!    NFMCH   - number of TOVS channels processed by forward model
!    KFMCH   - array of TOVS channel indices processed
!    PRADM   - array of TOVS radiances computed from model profile (K)
!    PRADB   - estimate of radiance bias (K)                              
!    PRADS   - estimate of radiance standard deviation (K) 
!    N1DCH   - actual number of TOVS channels used in 1DVAR 
!    K1DCH   - flags indicating indices of channels used in 1DVAR
!    P1DOUT  - array containing results/diagnosis of 1DVAR analysis
!    word (1)  pressure (HPa)
!         (2)  background temperature (K)
!         (3)  1DVAR adjusted temperature (K)
!         (4)  background specific humidity (Kg/Kg)
!         (5)  1DVAR adjusted specific humidity ( Kg/Kg)
!              ... repeat 40 times ... add ozone here also==================
!       (201)  background surface pressure (HPa)          
!       (202)  1DVAR adjusted surface pressure (HPa)       
!       (203)  background surface skin temperature (K)
!       (204)  1DVAR adjusted surface skin temperature (K)
!       (205)  background surface 2m temperature (K)
!       (206)  1DVAR adjusted surface 2m temperature (K) 
!       (207)  background 2m specific humidity (Kg/Kg)
!       (208)  1DVAR adjusted 2m specific humidity (Kg/Kg) 
!       (209)  background microwave surface emissivity
!       (210)  1DVAR adjusted microwave surface emissivity 
!       (211)  background total column ozone (DU)
!       (212)  1DVAR adjusted total column ozone (DU) 
!       (213)  background cloud top pressure (HPa)    
!       (214)  1DVAR adjusted cloud top pressure (HPa) 
!       (215)  background cloud amount                
!       (216)  1DVAR adjusted cloud amount           
!       (217)  1DVAR number of iterations for convergence
!       (218)  1DVAR failure indicator 
!              nn = Measurement cost fn to high for channel nn (nn=1->27)
!              99 = Minimisation failed to converge
!              55 = At edge of swath
!              66 = Failed stability check (not applied at present)
!             100 = Window channel cloud check failed 
!             5nn = |Ob-Fg radiance| >sqrt[K.C.K+E] (nn=channel number 01-27)
!             6nn = |Ob-Fg radiance| >20K (nn=channel number 01-27)
!             7nn = Bad Fg radiance (nn=channel number 01-27)
!             887 = Fg profile outside RTTOV limits
!             888 = Bad fg profile
!             9nn = Bad TOVS radiance (nn=channel number 01-27)
!             999 = Bad scan angle or bias coeffs or no MSU
!      (219 to 219+N1DCH)  1DVAR radiance cost values                  
!    ZDEP - array containing obs-fg thickness departures        

! EXTERNALS.
! ----------
!       EXTRAP / NEXTRAP - extrapolates profile to 0.1 HPa
!       RTTOV - radiative transfer code interface
!       VARAN - 1DVAR iterative adjustment 
!       GENPRF - generates background profile from input
!       CHKPRF - checks physical bounds on profile
!       SETCH - sets channels to be used in 1DVAR adjustment

! AUTHOR.
! -------
! Tony McNally (July 95)
! Converted to F90 by B. Harris and added model bias predictors (Apr 97)
! Roger Saunders modified to use over land + RTOVS (Apr 97)
! Rose Munro (July 97) Modified for use of multiple satellite series, id's and subtypes
! Rose Munro (September 97) Modified to include RTOVS data and for use over land

      USE YOMLUN, ONLY : NULOUT

#include "param_1dvar.h"

!  Dummy Variables

      INTEGER, INTENT(IN)  :: IS, NLEV
      INTEGER, INTENT(IN)  :: DESCRIPTOR(3)

      LOGICAL, INTENT(IN)  :: LPRINT

      REAL,    INTENT(IN)  :: PPSSAT, PTSSAT, PORSAT, PLSSAT, PU10SAT
      REAL,    INTENT(IN)  :: PV10SAT, PT2SAT, PHU2SAT
      REAL,    INTENT(IN)  :: PTSAT(NLEV), PHUSAT(NLEV), P1DIN(N1DIN)
      REAL,    INTENT(IN)  :: PPSAT(NLEV), PCLASAT(NLEV), PCLQSAT(NLEV)

      INTEGER, INTENT(OUT) :: NFMCH, N1DCH
      INTEGER, INTENT(OUT) :: KFMCH(JPTCHAN_USED), K1DCH(JPTCHAN_USED)

      REAL, INTENT(OUT)    :: PRADM(JPTCHAN_USED), PRADB(JPTCHAN_USED)
      REAL, INTENT(OUT)    :: PRADS(JPTCHAN_USED), P1DOUT(N1DOUT), 
     *                        ZDEP(JPTNLAY)

!  Common Blocks (filled in SUADVAR)

#include "comidsat.h"
#include "combker.h"
#include "comtber.h"
#include "combcor.h"
#include "comauxrt.h"
#include "comauxdv.h"

!  Local Parameters

      ! Logical for extrapolation in genprf
      LOGICAL :: LEXT = .TRUE.

!  Local Variables

      ! Series, satid and subtype for this bufr data
      INTEGER :: SERIES, SATID, SUBTYPE
      ! Corresponding indices of series, satid and subtype in 
      ! allowed arrays
      INTEGER :: ISERIES, ISATID, ISUBTYPE
   
      REAL :: TBCOV(JPTCHAN_USED, JPTCHAN_USED), TBERR(JPTCHAN_USED)

      REAL :: PROFB(JPTLNPF), TBB(JPTCHAN_USED)
      REAL :: TBM(JPTCHAN_USED), COSTB(JPTLNPF), COSTM(JPTCHAN_USED)
      REAL :: PROFN(JPTLNPF), BCOR(JPTCHAN_USED), SCOR(JPTCHAN_USED)
      REAL :: TVB(JPTNLAY), TVN(JPTNLAY)
      REAL :: PWCB(JPTNPWC), PWCN(JPTNPWC), TVBSTB(3), TVBSTN(3)
      REAL :: DZB(JPTNLAY), DZN(JPTNLAY)

      INTEGER :: ITBOFF = 80
      REAL    :: SATLIM

      INTEGER :: I, IFAIL, IFAILPRF, ICNV, IRETYP, ILEV, IOF, ICH
      INTEGER :: JCH, JCHAN
      INTEGER :: KSCPOS, KSFTYP

      REAL    :: XLAT, XLON, MSU1OB, MSU1FG
      LOGICAL :: RTOVS 

! Start of Routine
! ----------------

! Initialize variables and arrays
! -------------------------------

      P1DOUT(:) = 0.0
      PRADM(:)  = 0.0
      PRADB(:)  = 0.0
      PRADS(:)  = 0.0
      PROFB(:)  = 0.0 
      PROFN(:)  = 0.0 
      TVB(:)    = 0.0 
      TBB(:)    = 0.0 
      TVN(:)    = 0.0 
      DZB(:)    = 0.0 
      DZN(:)    = 0.0 
      ZDEP(:)   = 0.0 
      PWCB(:)   = 0.0 
      PWCN(:)   = 0.0
      COSTM(:)  = 0.0
      K1DCH(:)  = 0 
      SATLIM    = 1.0
      IFAIL     = 0
      IFAILPRF  = 0
      ICNV      = 0
      N1DCH     = 0

      MSU1OB    = 0.0
      MSU1FG    = 0.0
      RTOVS     = .FALSE. 

      SERIES  = DESCRIPTOR(1)
      SATID   = DESCRIPTOR(2)
      SUBTYPE = DESCRIPTOR(3)

! Evaluate indices in available list associated with data type
! ------------------------------------------------------------

      DO I = 1, JPTSERIES_USED
        IF (KSERIES(I) == SERIES) THEN
          ISERIES = I
          EXIT
        END IF
      END DO
      DO I = 1, JPTSATID_USED
        IF (KSATID(ISERIES,I) == SATID) THEN
          ISATID = I
          EXIT
        END IF
      END DO
      DO I = 1, JPTSUBTYPE_USED
        IF (KSUBTYPE(ISERIES,I) == SUBTYPE) THEN
          ISUBTYPE = I
          EXIT
        END IF
      END DO

! Construct 1DVAR/RTTOV vector from ECMWF model input
! ---------------------------------------------------

      XLAT  = P1DIN(8)
      XLON  = P1DIN(9)

      ! Set PANGL from scan element in input vector if Meteosat or GOES
      SELECT CASE(SERIES)
      CASE(1)
        PANGL = 0.0
      CASE(3)
        PANGL = P1DIN(13)/100.0
      CASE(4)
        PANGL = P1DIN(13)/100.0
      CASE DEFAULT
        PANGL = 0.0
      END SELECT

      CALL GENPRF(LEXT,ISERIES,ISUBTYPE,P1DIN,NLEV,PTSAT,PHUSAT,
     *            PPSSAT,PTSSAT,PT2SAT,PHU2SAT,PLSSAT,PROFB)

      IF (LPRINT) THEN
        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'INPUT PROFILE AND MEASUREMENTS:'
        WRITE(NULOUT,101) PROFB
        WRITE(NULOUT,102) P1DIN 
        WRITE(NULOUT,*) '1DVAR MODE IS=', IS
        SELECT CASE(SERIES)
          CASE(1)
            IF (SUBTYPE == 2) THEN
              WRITE(NULOUT,104) 
     *        'DATA IS RTOVS ', XLAT, XLON, P1DIN(1)
            ELSE
              WRITE(NULOUT,104) 
     *        'DATA IS TOVS120 ', XLAT, XLON, P1DIN(1)
            ENDIF
          CASE(2)
            WRITE(NULOUT,104) 
     *      'DATA IS DMSP ', XLAT, XLON, P1DIN(1)
          CASE(3)
            WRITE(NULOUT,104) 
     *      'DATA IS METEOSAT ', XLAT, XLON, P1DIN(1)
          CASE(4)
            WRITE(NULOUT,104) 
     *      'DATA IS GOES ', XLAT, XLON, P1DIN(1)
        END SELECT
      ENDIF

 101  FORMAT(1X, / (1X,10F7.2))
 102  FORMAT(1X, / (1X,5F12.2))
 104  FORMAT(1X,A,3F8.2)

      CALL CHKPRF(PROFB,PPSSAT,SATLIM,IFAILPRF)

      IF (IFAILPRF == 888) THEN
        WRITE(NULOUT,103) 
     *  'BACKGROUND CHKPRF FAILURE LAT/LON ', XLAT, XLON
 103    FORMAT(1X, A, 2F8.2)
      ENDIF

      IF (LPRINT) THEN
        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'CHECKED INPUT PROFILE :'
        WRITE(NULOUT,101) PROFB
      ENDIF

! Perform background radiative transfer calculations
! --------------------------------------------------

      IRETYP = 4  
      CALL SETCH(ISERIES,ISATID,ISUBTYPE,IRETYP,NFMCH,KFMCH)

      IF (IFAILPRF /= 888) THEN !Throw away forward bias here 
        CALL RTMOD(PROFB,NFMCH,KFMCH,ISERIES,ISATID,ISUBTYPE,
     &  PRADM,BCOR,IFAIL)
      END IF

      CALL GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PROFB,
     &  NFMCH,KFMCH,PRADB,IFAIL) !If NX < 0 PRADB contains scan only

!     Check model and TOVS surface types agree if not assume land

      KSFTYP  = INT(P1DIN(20))
!  Check model and TOVS surface types agree if model has >10% land assume land
      IF ((KSFTYP == 1) .AND. (PLSSAT > 0.1))KSFTYP = 0
!  Apply MSU-1 gross check for RTOVS data and inflate errors if fails  
!  by setting surface type to land    

      IF ((DESCRIPTOR(1) == 1) .AND. (DESCRIPTOR(3) == 2)) THEN
        RTOVS = .TRUE.
        MSU1OB = P1DIN(ITBOFF+21)   
        DO ICH = 1 , NFMCH
          IF(KFMCH(ICH).EQ.21)MSU1FG = PRADM(ICH)
        ENDDO
        IF((MSU1FG.GT.0.) .AND. (ABS(MSU1OB-MSU1FG) > 20.))KSFTYP=0
      END IF
      IRETYP = INT(P1DIN(12))

!  Set O+F error covariance matrix for channels

      CALL SETE(ISERIES,ISATID,ISUBTYPE,PROFB,KSFTYP,IRETYP,
     *NFMCH,KFMCH,PRADS,TBCOV)

      IF (LPRINT) THEN

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 
     *  'CHANNELS MODELLED BY RTTOV FOR SERIES, SAT, SUBTYPE:',
     *  SERIES, SATID, SUBTYPE
        WRITE(NULOUT,201) KFMCH(1:NFMCH)

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'COMPUTED VALUES'
        WRITE(NULOUT,101) PRADM(1:NFMCH)

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'COMPUTED BIASES'
        WRITE(NULOUT,101) PRADB(1:NFMCH)

        WRITE(NULOUT,*) ' '
        WRITE(NULOUT,*) 'COMPUTED STDEV'
        WRITE(NULOUT,101) PRADS(1:NFMCH)

      ENDIF 

 201  FORMAT(1X, / (1X,10I7))

! Execute 1DVAR if required
! -------------------------

      IF ((IS == 1) .AND. (IFAIL < 990)) THEN

!     Select channels to be used 

        IRETYP = INT(P1DIN(12))

        CALL SETCH(ISERIES,ISATID,ISUBTYPE,IRETYP,N1DCH,K1DCH)

        IF (IFAILPRF /= 888)
     &  CALL RTMOD(PROFB,N1DCH,K1DCH,ISERIES,ISATID,ISUBTYPE,
     &  TBB,BCOR,IFAIL)

        IF (LPRINT) THEN

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'CHANNELS SELECTED FOR 1DVAR:', N1DCH  
          WRITE(NULOUT,201) K1DCH(1:N1DCH)

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND VALUES:'
          WRITE(NULOUT,101) TBB(1:N1DCH)

        ENDIF

!    Extract measurements for selected channels

        DO JCH=1, N1DCH
          TBM(JCH) = P1DIN(ITBOFF+K1DCH(JCH))
        ENDDO

        IF (LPRINT) THEN
          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'MEASURED VALUES:'
          WRITE(NULOUT,101) TBM(1:N1DCH)
        ENDIF

!    Apply bias correction to measured values

        CALL GETBIAS(ISERIES,ISATID,ISUBTYPE,KSCPOS,P1DIN,PROFB,
     *  N1DCH,K1DCH,SCOR,IFAIL)

        IF (LPRINT) THEN
          IF (NX(ISERIES,ISATID,ISUBTYPE) < 0) THEN
            WRITE(NULOUT,*) ' '
            WRITE(NULOUT,*) 'SCAN BIASES FOR THIS SOUNDING:'
            WRITE(NULOUT,101) SCOR(1:N1DCH)
            WRITE(NULOUT,*) ' '
            WRITE(NULOUT,*) 'FORWARD BIASES FOR THIS SOUNDING:'
            WRITE(NULOUT,101) BCOR(1:N1DCH)
          ELSE IF ((NX(ISERIES,ISATID,ISUBTYPE) > 0) .AND.
     *             (NX(ISERIES,ISATID,ISUBTYPE) /= 999)) THEN
            WRITE(NULOUT,*) ' '
            WRITE(NULOUT,*) 'BIASES FOR THIS SOUNDING:'
            WRITE(NULOUT,101) SCOR(1:N1DCH)
          ELSE IF (NX(ISERIES,ISATID,ISUBTYPE) == 999) THEN
            WRITE(NULOUT,*) ' '
            WRITE(NULOUT,*) 'NO BIASES FOR THIS SOUNDING:'
          ENDIF
        ENDIF

        TBM(1:N1DCH) = TBM(1:N1DCH) - SCOR(1:N1DCH)

        IF (LPRINT) THEN
          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BIAS CORRECTED MEASURED VALUES:'
          WRITE(NULOUT,101) TBM(1:N1DCH)
        ENDIF

!    Perform iterative adjustment

        IF (IFAILPRF /= 888) THEN
          CALL VARAN(LPRINT,RTOVS,PROFB,TBM,N1DCH,K1DCH,IRETYP,PPSSAT,
     *               ISERIES,ISATID,ISUBTYPE,KSFTYP,XLAT,XLON,PROFN,
     *               ICNV,IFAIL,COSTB,COSTM)
        ELSE
          PROFN(:) = PROFB(:)   
        ENDIF

!    Check stability of final profile vs background

        IF ((IFAILPRF /= 888) .AND. (IFAIL < 888)) THEN
           CALL PPADVAR(PROFB,TVB,DZB,PWCB,TVBSTB)
           CALL PPADVAR(PROFN,TVN,DZN,PWCN,TVBSTN)
        ENDIF

!       XSTABB = TVBSTB(1) - TVBSTB(3)
!       XSTABN = TVBSTN(1) - TVBSTN(3)
!       IF (ABS(XSTABN-XSTABB) > 3.5) THEN
!         IFAIL = 66
!         WRITE(NULOUT,*) 'STABILITY VIOLATION (not acted on):',
!     *            (XSTABN-XSTABB), XLAT, XLON
!       ENDIF

!    Check scan position and reject extreme limb   

        SELECT CASE(SERIES)
          CASE(1)       
            IF ((KSCPOS <= 2) .OR. (KSCPOS >= 17)) IFAIL = 55
        END SELECT

!    Diagnostic printing of results

        IF (IFAIL /= 0 .AND. IFAIL /= 55)
     *    WRITE(NULOUT,471) XLAT,XLON,IFAIL,SERIES,SATID,SUBTYPE,
     *    ICNV,IRETYP,KSFTYP,KSCPOS
 471      FORMAT(1X,'1DV FAIL:',2F7.1,8I6)

        IF (LPRINT) THEN

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,472) XLAT, XLON, IFAIL, SERIES, SATID, SUBTYPE, 
     *    ICNV, IRETYP,KSFTYP, KSCPOS
 472      FORMAT(1X, '1DV REPORT:', 2F7.1, 8I6)

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND PROFILE:' 
          WRITE(NULOUT,101) PROFB

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND MEAN LAYER VIRTUAL TEMPERATURES'
          WRITE(NULOUT,101) TVB  

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND LAYER THICKNESSES'
          WRITE(NULOUT,301) DZB  
 301      FORMAT(1X, / (1X,10F7.1))

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND PWC' 
          WRITE(NULOUT,302) PWCB 
 302      FORMAT(1X, / (1X,10F10.5))

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'RETRIEVED PROFILE:'
          WRITE(NULOUT,101) PROFN

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'RETRIEVED MEAN LAYER VIRTUAL TEMPERATURES'
          WRITE(NULOUT,101) TVN  

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'BACKGROUND LAYER THICKNESSES'
          WRITE(NULOUT,301) DZN  

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'RETRIEVED PWC' 
          WRITE(NULOUT,302) PWCN 

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'RETRIEVED INCREMENTS:'
          WRITE(NULOUT,101) PROFN(1:NLEV)-PROFB(1:NLEV)
          WRITE(NULOUT,101) EXP(PROFN(NLEV+1:NLEV+JPHUMLV)) 
     *               - EXP(PROFB(NLEV+1:NLEV+JPHUMLV))

          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) 'MEASUREMENT COST :'
          WRITE(NULOUT,101) COSTM(1:N1DCH)

        ENDIF

      ENDIF                   ! End of 1dvar branch

! Construct output array containing retrieved profiles
! ----------------------------------------------------

C      IF (IS == 1) THEN
        IF (IFAIL >= 990) PROFN(:) = PROFB(:)

        DO ILEV=1, NLEV

          P1DOUT( (ILEV-1)*5 + 1 ) = PPSAT(ILEV)

!       Fg and retrieved temp profiles

          P1DOUT( (ILEV-1)*5 + 2 ) = PROFB(ILEV)
          P1DOUT( (ILEV-1)*5 + 3 ) = PROFN(ILEV)

!       Fg and retrieved specific humidity profiles

          IF (ILEV > 25) THEN
            P1DOUT( (ILEV-1)*5 + 4 ) = EXP(PROFB(ILEV+JPHUMLV))/1000.0
            P1DOUT( (ILEV-1)*5 + 5 ) = EXP(PROFN(ILEV+JPHUMLV))/1000.0
          ELSE
            P1DOUT( (ILEV-1)*5 + 4 ) = PHUSAT(ILEV)
            P1DOUT( (ILEV-1)*5 + 5 ) = PHUSAT(ILEV)
          ENDIF

        ENDDO  

        IOF = NLEV + JPHUMLV

        P1DOUT( 201 ) = PROFB(IOF+4)*100.0
        P1DOUT( 202 ) = PROFN(IOF+4)*100.0
        P1DOUT( 203 ) = PROFB(IOF+3)
        P1DOUT( 204 ) = PROFN(IOF+3)
        P1DOUT( 205 ) = PROFB(IOF+1)
        P1DOUT( 206 ) = PROFN(IOF+1)
        P1DOUT( 207 ) = EXP(PROFB(IOF+2))/1000.0
        P1DOUT( 208 ) = EXP(PROFN(IOF+2))/1000.0
        P1DOUT( 209 ) = PROFB(IOF+8)
        P1DOUT( 210 ) = PROFN(IOF+8)
        P1DOUT( 211 ) = PROFB(IOF+5)
        P1DOUT( 212 ) = PROFN(IOF+5)
        P1DOUT( 213 ) = PROFB(IOF+6)
        P1DOUT( 214 ) = PROFN(IOF+6)
        P1DOUT( 215 ) = PROFB(IOF+7)
        P1DOUT( 216 ) = PROFN(IOF+7)
        P1DOUT( 217 ) = ICNV
        P1DOUT( 218 ) = MAX(IFAIL,IFAILPRF)

        N1DCH = N1DCH   

        K1DCH(1:N1DCH) = K1DCH(1:N1DCH)

        DO JCHAN=1, N1DCH 
          P1DOUT( (K1DCH(JCHAN)+218) ) = COSTM(JCHAN)
        END DO  

        ZDEP(:) = DZN(:) - DZB(:)

C      ENDIF

! End of Routine
! --------------

      RETURN
      END SUBROUTINE ADVAR
