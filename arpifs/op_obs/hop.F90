SUBROUTINE HOP(KDLEN,KDBDY,KSET,KHORIZ,YDGOM,LDOOPS,PHOFX)

!**** *HOP* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, UPPERAIR, SURFACEO and SATEM

!     PURPOSE
!     -------
!        Treats one set of observations, performing the following tasks:
!     1. Prepare for interpolation in vertical
!     2. Extract observed pressures and variable numbers
!     3. Perform post-processing for the required parameters
!     4. Compute departures
!     5. Calculate the cost function incorporating variational quality control

!     This routine can be used by FRENCH and ECMWF VAR.

!**   INTERFACE
!     ---------
!        *CALL* *HOP(...)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!                   task (INPUT/OUTPUT).
!           KHORIZ= Number of horizontal locations for 2D upper-air operators 

!     Also the contents of YOMMVO, YOMOBA, YOMOBSET are implicit inputs.

!     HOP is called from TASKOB

!**   METHOD
!     ------
!        The method employed in this routine is to let the content of the
!     observation file determine which observation operators to call. The
!     'variable numbers' and the 'vertcal postions' of all data belonging
!     to the current set (KSET) are extracted from the observation array.
!     A 'request' is built, consisting of IVNMRQ (variable numbers) and
!     ZVERTP, both dimensioned (1:KDLEN,1:KDBDY), where KDLEN is <= NMXLEN
!     (=511) and KDBDY <= MMXBDY(KSET) (maximum number of CMA bodies in
!     this set, determined in ecset.F90 and smtov.F90). Invalid requests
!     may be nullified by setting IVNMRQ(jobs,JBODY)=0.
!        All loops vectorize over the first dimension, 1:ILEN.
!        The PREINT routines are used to extract model information at
!     observation points, mostly from GOM-arrays.
!        The lists of known variable numbers, and the available obs-operators
!     are matched (in hvnmtlt.F90). There is a loop over all known variable
!     numbers (currently 79 of them). If the loop-variable-number has any
!     matching ocurrences in IVNMRQ, then the relevant vertical positions
!     are extracted (and contracted) from ZVERTP into ZVPOBS and the
!     appropriate PPOBSA-routine is called.
!        Some special treatment is necessary for two-level quantities (PWC,
!     DZ, layer-mean RH and integrated O3), for winds (U,V, U10,V10 and FF)
!     and radiances. The latter require interpolation of T, q and O3 to NLSAT
!     fix pressure levels.
!        The results from the PPOBSA-routines are accumulated in ZHOFX(:,:),
!     i.e. H(x). ZHOFX has the same layout as IVNMRQ(:,:) and ZVERTP(:,:).
!        The routine hdepart.F90 computes the departures H(x)-obs and stores
!     them in the observation array. It overwrites ZHOFX with the normalized
!     departures, [obs-H(x)]/sigma_o.
!        The routine hjo.F90 computes jo for each datum, and applies VarQC.
!     Any observation-error correlation will be taken care of inside hjo.F90,
!     when coded (not yet).

!**   EXTERNALS
!     ---------
!        HVNMTLT - Translate varaible numbers tables
!        PREINT  - Prepare interpolation
!        PREINTS - Prepare interpolation, surface
!        PREINTR - Prepare interpolation, radiances
!        QNEGLIM - Ensure positive humidity
!        HINTH   - Get interpolation height
!        GRG_AK_OP- Equivalents of observed values using averaging kernels
!        PPOBSA  - Equivalents of observed values
!        PPOBSAS - Equivalents of observed values, surface
!        PPOBSAZ - Equivalents of observed values, surface pressure
!        HRADP   - Radiance preparations
!        HRADP_ML - Radiance preparations (for RTTOV-based interpolation)
!        RADTR   - Interface to radiative transfer code.
!        RADTR_ML - Interface to radiative transfer code (RT on model levels)
!        HDEPART - Obs. departures, vectorized version
!        HJO     - Cost function calculation, with VarQC
!        MEANUV_WEIGHTS - Calculation of weights for AMV/SATOB obs operator
!        MEANUV_AVERAGE - Layer mean for AMV/SATOB obs operator

!**   AUTHOR
!     -------
!     Erik Andersson  99/04/01 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : Layer-mean operator for AMV/SATOBs  
!     A. Dethof       02/07/02 : Disable layer check for PWC from ozone bufr
!     D. Dee          03/10/22 : Variational bias correction
!     E. Andersson    04/11/02 : Introduce ground-based GPS
!     S. Healy        04/10/27 : Add call for GPSRO operator 
!     C. Payan        04/06/23 : use of MDBALT for fixing land/sea flag for AMV
!     P.Burton        14/10/04 : Added KSET arg to radtrb
!     A. Benedetti    05/03/31 : Add AEROSOL OPTICAL DEPTH dummy operator  
!     N. Bormann      04/12/23 : Call RTLIMB for limb rad.; RARAD becomes LIMB 
!        Y.Tremolet    18-Feb-2005 Jo for active data only in twin experiment
!     A. Benedetti    05/08/15 : AEROSOL OPTICAL DEPTH operator
!     C. Payan        05/02/22 : land/sea value in MDBALT for AMV and SCATT
!     Y. Bouteloup    05/01/13 : Introduction of cloud condensate liquid and ice
!                                  in the call to ppobsap (like ppobsa)
!     A. Dethof       20-Feb-06: USe of averaging kernels for reo3 data
!     T. Auligne      05/12/09 : Added nadir viewing angle in VarBC and special
!                                  handling of RMDI
!     S. Healy        05/12/08 : 2d operator for GPSRO
!     N. Bormann      05/12/08 : 2d operator for limb radiances
!     T. Auligne      10/01/07 : old scan correction no longer added to VarBC
!     R. El Khatib & NEC 01-Aug-2006 Vectorization
!     D. Tan          07/03/02 : Add HLoS wind, azimuth retrieved from Aux(1)@body
!     P. Poli         07/03/07 : Extra outputs for GPSRO obs operator at MF
!     K. Scipal       08/04/10 : introduced scat soil moisture (#4.5.12)
!     P. Bauer        08/01/03 : Add Envisat MERIS TCWV
!     N. Bormann      07/11/15 : RTTOV-9
!     V. Guidard      07/08/16 : Modify Call RADTR (after A. Collard)
!     R. Engelen      08/10/22 : Add prior profile to reo3 averaging kernel and 
!                                  generalize AK to GEMS
!     A. Geer         08/09/01 : Rainy radiance assimilation  
!     Y.Tremolet     29-May-2008 Print Jo table by bins
!     H. Hersbach     04/07/08 : Add ocean current and wave Charnock
!     D. Dee          10-Oct-2008 generalise VarBC
!     D. Dee          10-Oct-2008 generalise VarBC
!     P. Bauer        23/01/09 : Add VarBC for TCWV
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Benedetti    09/03/11 : Add AEROSOL REFLECTANCE OPERATOR (AER_REFL_OP)
!     D. Li         05-Dec-2008: Add mode-based VarBC in control variable 
!     A. Inness     19-Aug-2009: Add Varbc for CHEM
!     A.Inness    13-Oct-2009: Include apriori profile for CHEM
!     A.Inness    18-Nov-2009: Averaging kernel operator for MOPITT v4.
!     A. Geer       03-Dec-2008 Solar hour VarBC predictor for TMI
!     V. Guidard    2009/02/24 : CO2-slicing for AIRS  
!     A. Geer       10-Jun-2009 VarBC statistics by channel; All-sky flags change
!     H. Hersbach     04/12/09 : 10-m neutral wind
!     N. Bormann     09/10/09: Boxcar average for AMVs
!     A. Fouilloux   31/03/10: use new codetype for MERIS data
!     J. Munoz Sabater Apr-2010: Add SMOS to store bg departures
!     V. Guidard    02-Mar-2010: Clean up AIRS Neural Network
!     E. Wattrelot  2010/05/25 : Modify Zhofx if value below the radar's noise
!     A. Geer        26-Jul-2010 Separate varbc bias and histogram computation
!     A. Geer       21-Sep-2010: VarBC more flexible, separate all-sky block
!     P. Lopez      07-Oct-2010: Added ground-based radar precipitation composites
!     A. Geer       23-Mar-2011: FG bias correction archived universally 
!     A. Benedetti 23-Aug-2010  : Add LIDAR BACKSCATTERING operator for aerosol (AER_LIDSIMOP)
!     M. Rennie     21-Mar-2011: Use azimuth@sat rather than aux@body for Aeolus
!     P. Poli       03-Mar-2011 VarBC for surface observations (Ps and APD/ZTD)
!     J. Hague      21-Mar-2011: YDGOM Derived type added
!     N. Bormann    08-Mar-2011: RTTOV-10
!     V. Guidard    24-Aug-2011: Modify call to HRADP_ML
!     M. Rennie     03-Jun-2011: Changed DWL from NPILOT to NLIDAR
!     N. Bormann    20-Jul-2011: Update IFS/RTTOV interface
!     A.Inness      22-Sep-2011: Add new observation type (ISAC)
!     A. Geer       14-Dec-2011  All-sky runs here rather than in physics (CALLPAR)
!     A. Geer       30-Mar-2012  GOM modernisation
!     M. Rennie     17-Apr-2012  Write out Aeolus L2C info
!     A. Geer       09-Jul-2012  Reintroduce multipoint ("2D") GOM capability
!     A. Mary       23-Jul-2012: Add PREINTUV (moved from obshor)
!     P. Marguinaud 07-Nov-2012: Fix array bounds
!     A. Geer       13-Nov-2012  Increased GOM privacy (access methods) 
!     P. de Rosnay  24-oct-2012  Fix low values of SM first guess to fix ASCAT SM FG_depar
!     N. Bormann    19-Feb-2013  Screening for clear-sky MW-radiances
!     S. Massart    31-Oct-2012  Add new observation type (TANSO/ACOS)
!     A.Inness      02-Jan-2013: Call Averaging kernel operator for MOPITT v5.
!     A. Inness     09-Jan-2013  Add CHEM fields
!     P. Lopez      04-Feb-2013  Added rain gauge data (RAINGG)
!     R. Engelen/A. Geer 18-Mar-2014 Introduced global call to varbc_accum_stats
!     C. Lupu       19 Nov 2014 Updates to sensors and platform lists from rttov_consts
!     H. Lawrence   16 Jan 2014 Add variable AMSU-A observation errors 
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARCMA   , ONLY : JPMXVAR, JPMX_AK, JPMXFCDIAG
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDIMO  , ONLY : NPNAV
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, LTSCV, MUPTRA, LMONITOR_OBSTATFC, NUPTRA_RANGE
USE VARBC_SETUP,ONLY : YVARBC, NHSTBINS
USE VARBC_EVAL, ONLY : VARBC_BIAS, VARBC_HIST
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD, VARBC_PRED_TO3, VARBC_PRED_AIREP, &
                     & VARBC_PRED_GBRAD, VARBC_PRED_SFCOBS, VARBC_ACCUM_STATS
USE VARBC_AIREP, ONLY : LBC_AIREP
USE VARBC_GBRAD, ONLY : LBC_GBRAD
USE VARBC_SFCOBS,ONLY : LBC_SFCOBS_PS, LBC_SFCOBS_APD
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LECMWF, LCANARI, NCONF, LSCREEN, LIFSTRAJ, LELAM
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH  ,LMFSCREEN,LCACHMT, L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOSJO , ONLY : LQSCATT  ,NOTVAR, NPRTBINS
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSSMI, NGTHRB, NTCWC, NSCATT, &
 & NSYNOP, NDRIBU, NPAOB, NSTRESAT, NSATEM, NLIMB, NRADAR ,NSMOS ,NGBRAD, NLIDAR, &
 & NDWLPCD, NISAC, NALLSKY, NRAINGG
USE YOMLUN   , ONLY : NULERR   , NULOUT
USE YOMANCS  , ONLY : RMDI     ,NMDI     ,RDEGREES
USE YOMSATS  , ONLY : RADPRE, SATGRP_TABLE, SATOBGRP_TABLE, NSENSOR_MOPITT, &
 & MSENSOR_SCIAMACHY, MSENSOR_GOSAT, NSENSOR_MERIS, MSENSOR_CHANCOUNT
USE RTTOV_CONST, ONLY : INST_ID_AIRS, INST_ID_HIRS, INST_ID_IASI, &
 & INST_ID_AMSUA, INST_ID_ATMS, INST_ID_AMSUB, INST_ID_MHS, INST_ID_MWTS,&
 & INST_ID_MWTS2, INST_ID_MWHS, INST_ID_SAPHIR, INST_ID_SSMIS,INST_ID_MVIRI, INST_ID_SEVIRI, &
 & INST_ID_GOESIM, INST_ID_MTSATIM, NINST
USE SATS_MIX , ONLY : LRTTOV_INTERPOL, NLSAT, LCO2_DIAG_AIRS, LCO2_DIAG_IASI
USE YOMGEM   , ONLY : YRGEM
USE YOMLIMB,   ONLY : Y_LIMBGRP_TABLE
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC
USE YOMDB
USE ENKF_MIX , ONLY : LENKF
USE YOMGRIB  , ONLY : NENSFNB
USE TESTVAR_MIX  , ONLY : LTWINEXP
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOM_YGFL , ONLY : YGFL
USE YOMTS    , ONLY : TSCVX5
USE YOEPHY   , ONLY : YREPHY
USE YOMMWAVE , ONLY : MWAVE_OK, MWAVE_SERIOUS
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMGBRAD , ONLY : GBRAD_OK
USE YOMRAINGG, ONLY : RAINGG_OK
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE GOM_MOD  , ONLY : TYPE_GOM, GID, GOM_IS_INTERPOLATED
USE YOEAERLID, ONLY : YREAERLID
USE INTDYN_MOD,ONLY : YYTXYB
USE MW_CLEARSKY_OBERROR_MOD,ONLY: MW_CLEARSKY_OBERROR_CALC

!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN) :: KSET
INTEGER(KIND=JPIM),INTENT(IN) :: KHORIZ
TYPE(TYPE_GOM), INTENT(INOUT) :: YDGOM
LOGICAL,OPTIONAL,INTENT(IN)   :: LDOOPS
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PHOFX(KDLEN*KDBDY)

!     -------------------------------------------------------------------------

!   ZPRESH5,ZPRESF5 :   Half/Full level pressure values at obs points
!   ZGEOPH5,ZGEOPF5 :   Half/Full level geopotential values at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG), TARGET :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG)  , TARGET :: ZPRESF5,ZGEOPF5

!   ZPRESH5_2D,ZPRESF5_2D :   Half/Full level pressure values at obs points
!   ZGEOPH5_2D,ZGEOPF5_2D :   Half/Full level geopotential values at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,KHORIZ) :: ZPRESH5_2D,ZGEOPH5_2D
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ)   :: ZPRESF5_2D,ZGEOPF5_2D

!   ZPXP5,ZPXPD5 :   Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 :   Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZPXP5_2D,ZPXPD5_2D :   Intermediate variables (see PPINIT)
!   ZPXZ5_2D,ZPXZD5_2D :   Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM,KHORIZ) ::ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D

!For GPHPRE
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,YYTXYB%NDIM) :: ZXYB5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,YYTXYB%NDIM,KHORIZ) :: ZXYB5_2D 
!   ALPH  :   Coefficients of the hydrostatics
!   LNPR  :   LOG. of the ratio of pressure

! For KHORIZ >1
!   ZALPH5_2D  :   Coefficients of the hydrostatics
!   ZLNPR5_2D  :   LOG. of the ratio of pressure
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ) ::&
 & ZALPH5_2D,ZLNPR5_2D

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZSST5   :   Model's surface temperature over sea (duplicated obs).
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZCI5    :   Sea-ice fraction
!   ZAL5    :   Albedo
!   ZU05    :   U-comp ocean current
!   ZV05    :   V-comp ocean current
!   ZU10N5  :   U-comp 10m neutral wind
!   ZV10N5  :   V-comp 10m neutral wind
!   ZCHN5   :   Wave Charnock
!   ZTCC5   :   Total cloud cover

REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,&
 &                                   ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
 &                                   ZAL5,ZSST5,ZTCLS5,ZHUCLS5

!BEN - more variables related to cloud cover (total, convective, high, medium , low)
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZTCC5, ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5
!BEN - Auxiliary variables for routine CLDPP 
REAL(KIND=JPRB), ALLOCATABLE :: ZAUX1(:,:)    , ZAUX2(:,:)  , ZAUX3(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCLW15(:,:)   , ZCC15(:,:) , ZCIW15(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZT15(:,:)

!   ZT05_2D    :   Surface temperature (see CTSTAR)
!   ZTSTAR5_2D :   Surface temperature (see CTSTAR)
!   ZOROG5_2D  :   Model orography at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,KHORIZ) :: ZT05_2D,ZTSTAR5_2D,ZOROG5_2D

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05,ZZ0SCAT

!   ZINTH   :   Interpolation height
!   ZINTHUV :   Interpolation height, for surface wind data
!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG,ZAZIANG :   Nadir viewing, zenith and azimuth angle
!   ZSOLZENANG,ZSOLAZIANG : Solar zenith and azimuth angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTH,ZINTHUV,ZOROGOB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSOLZENANG,ZSOLAZIANG,ZSOLHOUR

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC/CRW/CSW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG), TARGET ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZCSWF5,ZCRWF5,ZCGWF5,ZQN5,&
 & ZRFL5,ZSFL5,ZCRFL5,ZCSFL5,ZPFRC5,ZCLWD5,ZCIWD5,ZCCD5
! AJGDB - dimension of 0:NFLEVG is stupid and position 0 remains uninitialised
!         and never used, as far as a quick glance reveals.  
! AJGDB - dimension of KDLEN is also stupid: there's an unintialised final column
!         since KDLEN = ILEN+1  !!!!

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,KHORIZ) ::&
 & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
 & ZCSWF5_2D, ZCRWF5_2D, ZCGWF5_2D


!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ) :: ZCP5_2D,ZRF5_2D,ZKAP5_2D


!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX
INTEGER(KIND=JPIM), DIMENSION(KDLEN)    :: IMLNKH2B_SAV

!   ZPRES_AK : Pressure levels for averaging kernel calculations
!   ZWEIGHT_AK: Weights for averaging kernel calculations
!   ZPRIOR_AK: Prior profile for averaging kernel calculations
!   ZPRIOR_TC: Prior total column for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZPRES_AK(:,:,:),ZWEIGHT_AK(:,:,:),ZPRIOR_AK(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRIOR_TC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INAK(:,:)

!   IVNM    : Variable number from observation array
!   IVAR    : Variable number from NVAR table
!   IPNLV   : Pointer to locations in ZHOFX
!   INAK     : Number of averaging kernel elements
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IVAR,IPNLV

!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICDTYP,ICMBDY,ICOUNT,ICOUNTX
REAL(KIND=JPRB) :: ZRELTIME(KDLEN)

!   IXVARBC  :  VarBC group index for bias correction
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:), IXVARBC_GLOBAL(:,:)
REAL(KIND=JPRB), DIMENSION(NHSTBINS) :: ZWPD_MODE

! For ozone bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:)
REAL(KIND=JPRB)    :: ZZLON, ZZLAT
INTEGER(KIND=JPIM) :: IOBDATE, IOBTIME, IYEAR, IMONTH, IDAY, IHOUR, ISCAN
! For airep flight rates
REAL(KIND=JPRB), ALLOCATABLE :: ZDpDt(:)

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPRED  : Bias predictor values
!   ZXPPE1  : Post-processed values (extra output 1 from obs operators)
!   ZXPPE2  : Post-processed values (extra output 2 from obs operators)
!   ZXPPE3  : Post-processed values (extra output 3 from obs operators)
!   IXPPE1  : Post-processed values (integer extra output from obs operators)
!   LLXPPE1 : Post-processed values (logical extra output 1 from obs operators)
!   LLXPPE2 : Post-processed values (logical extra output 2 from obs operators)
!   ZXPPB   : Bias estimates for post-processed values
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
!   ZPAK    : List of pressures for averaging kernel calculations
!   ZWAK    : List of weights for averaging kernel calculations
!   ZAPAK   : List of prior values for averaging kernel calculations
!   ZAPTC   : List of total column prior values for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:,:),ZXPRED(:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPPC(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:), ZAPTC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCH4COR(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPPE1(:,:,:),ZXPPE2(:,:,:),ZXPPE3(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXPPE1(:,:,:)
LOGICAL(KIND=JPIM), ALLOCATABLE :: LLXPPE1(:,:,:), LLXPPE2(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP_2D(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:),ZCTOP5(:),ZCAMT5(:), &
 & ZTQOPP5(:,:,:),ZPRES(:,:),ZTS5_REF(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)  ! Model total brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUSFC(:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:), ZBIAS_WK(:,:)
!   ZORDIF  : Difference (orography model) minus (orography observation)
REAL(KIND=JPRB), ALLOCATABLE :: ZORDIF(:)
REAL(KIND=JPRB)              :: ZOBALT


!   Solar elevation for ozone data
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLEL(:)

!   Sensor for reo3 data
INTEGER(KIND=JPIM), ALLOCATABLE :: IO3SENSOR(:)

!   ZUV  : U and V on model or RTTOV pressure levels
!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZUV(:,:,:), ZW(:,:), ztau(:,:,:),ZRADCLDLEV(:,:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

CHARACTER (LEN = 50)::  CL_OBSTATFC
CHARACTER (LEN = 10) ::  CLV(JPMXVAR)
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR)
INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IIVNM,IBODY,INFO(1),IRET,IMXCOUNT,ISLCT,IBDY,IDF,IDFS,ITOV,&
 & ICOEF,IDSTA_ACTIVE,ISENSOR,ITSLOT,IRETRTYPE
INTEGER(KIND=JPIM) :: ISENSOR_GETDB
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV,JLEV,JGHG, JCHEM
INTEGER(KIND=JPIM) :: IJB, JB1, JB2, JB3
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(JPMXVAR,2),ZCMALT,ZSPEED5
REAL(KIND=JPRB) :: ZOBSV
REAL(KIND=JPRB) :: ZHLS,ZAZIM,Zsin_azim,Zcos_azim,ZTIME,ZLEFTTM,ZRIGHTM
LOGICAL :: LLRAD1C,LLAPACH,LL_RAIN,LL_MWAVE,LL_MWAVE_DIAG,LL_GBRAD,LL_RAINGG,LL_LAYER,LL_WIND, &
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LL_SPEED,LL_MEAN_UV,LLREO3, LLREO3_AK, LL_VARBC_PRED_DONE, &
 & LL_HLS, LL_TCWV, LL_AIREP, LL_AK, LL_MODE, LL_MOPITT, LL_SMOS, LL_AEOLUS_SET, LL_ISAC, &
 & LL_SCIAMACHY, LL_GOSAT
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
LOGICAL, DIMENSION(YGFL%NCHEM) :: LLCHEM
REAL(KIND=JPRB) :: ZINFO(1)

! For radiances
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZLAT,ZLON

!BEN Extra variables for aerosol reflectance operator
!! REAL(KIND=JPRB), DIMENSION(KDLEN) ::    ZSOLANG5, ZVIEANG5, ZDIFFANG5

! BEN - Extra variables for total cloud cover computation (for VARBC AOD)
LOGICAL :: LLCLDCOVER

!BEN Extra variables for aerosol lidar backscattering
!   ZLIDPRES : Pressure levels for lidar backscattering calculations
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZLIDPRES
REAL(KIND=JPRB), ALLOCATABLE :: ZPRESLID(:)
INTEGER(KIND=JPIM)              :: IMXCNTLID, ICNTXLID(1)
LOGICAL :: LLIDSAT, LLOOPS
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID5(:,:), ZNO2LID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGAUX(:,:,:), ZGEOPLID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLISIS5(:,:,:), ZLISIT5(:,:,:)

! For ground-based radar precipitation bias correction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZPRECFG, ZPRECOBS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE (TYPE_GEMSPROF), DIMENSION(KDLEN,YGFL%NGEMS) :: YLGEMSPROF5
REAL(KIND=JPRB), TARGET :: Z_MODELPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
REAL(KIND=JPRB), TARGET :: Z_RTTOVPROF(KDLEN,YGFL%NGEMS,NLSAT)
REAL(KIND=JPRB), TARGET :: Z_AELIDPROF(KDLEN,YGFL%NGEMS,YREAERLID%NAELID)
REAL(KIND=JPRB), TARGET :: Z_QPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JLEN,JGEMS
INTEGER(KIND=JPIM) :: ix, ib, ibin_max, imax_loc, ihist_sum, imax_dist
INTEGER(KIND=JPIM) :: JHIST, I_nhist_avg_r, I_nhist_avg_l, ibinx, ibd, ICC
INTEGER(KIND=JPIM) :: IHORIZ
INTEGER(KIND=JPIM) :: ICHAN
REAL(KIND=JPRB)    :: zwpd

REAL(KIND=JPRB)    :: ZMWAVE_LWP, ZERR_FINAL, ZERR_SIT
REAL(KIND=JPRB), ALLOCATABLE  :: ZOBS_VEC(:)

REAL(KIND=JPRB), EXTERNAL :: MWAVE_LWP !  Function to compute LWP

!CHARACTER (LEN = 8) ::  CLSTATID

!     -------------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
#include "append_num.h"
#include "abortdb.h"

#include "abor1.intfb.h"
!#include "aer_refl_op.intfb.h"
#include "aer_lidsimop.intfb.h"
#include "acos_ak_op.intfb.h"
#include "aod_op.intfb.h"
#include "aod_dualcv_op.intfb.h"
#include "calver.intfb.h"
#include "ch4_tcmr.intfb.h"
#include "cldpp_simplified.intfb.h"
#include "co2_tcmr.intfb.h"
#include "cod_op.intfb.h"
#include "diurnal.intfb.h"
#include "fcobs.func.h"
#include "gpsro_op.intfb.h"
#include "ghg_ak_op.intfb.h"
#include "gpsro_2dop.intfb.h"
#include "gpszen_delay.intfb.h"
#include "grg_ak_op.intfb.h"
#include "hdepart.intfb.h"
#include "hinth.intfb.h"
#include "hjo.intfb.h"
#include "hqscatt.intfb.h"
#include "hradp.intfb.h"
#include "hradp_ml.intfb.h"
#include "hvnmtlt.intfb.h"
#include "isac_grg.intfb.h"
#include "meanuv_average.intfb.h"
#include "meanuv_weights.intfb.h"
#include "mopitt_ak_op.intfb.h"
#include "mw_clearsky_screen.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsac.intfb.h"
#include "ppobsap.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsaz.intfb.h"
#include "ppobsn.intfb.h"
#include "preint.intfb.h"
#include "preintr.intfb.h"
#include "preints.intfb.h"
#include "preintuv.intfb.h"
#include "qneglim.intfb.h"
#include "radtr.intfb.h"
#include "radtr_ml.intfb.h"
#include "rao_op.intfb.h"
#include "pppmer.intfb.h"
#include "reflsim.intfb.h"
#include "dopplsim.intfb.h"
#include "reflsim_2dop.intfb.h"
#include "rtl_hop_1d.intfb.h"
#include "rtl_hop_2d.intfb.h"
#include "timdif.intfb.h"
#include "mwave_wrapper.intfb.h"
#include "openmp_obs.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID, NWLID=>YREAERLID%NWLID, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAIN=>YREPHY%LERAIN, LERAINGG=>YREPHY%LERAINGG, &
 & LESMOS=>YREPHY%LESMOS, &
 & NSTTYP=>YRGEM%NSTTYP)
!     -------------------------------------------------------------------------

LLOOPS = .false.
IF (PRESENT(LDOOPS)) LLOOPS = LDOOPS

!*       1.       Introduction
!                 ------------

!*          1.1   Set length (=number of observations)

ICC=0
ILEN   = MLNSET(KSET)
ITSLOT = MTSLSET(KSET)
IF(ILEN > KDLEN) THEN
  WRITE(NULERR,*) 'HOP:ILEN > KDLEN ',ILEN,KDLEN,KSET
  CALL ABOR1('HOP:INCONSISTENCY 1')
ENDIF

DO JGEMS=1,NGEMS
  DO JLEN=1,KDLEN
    YLGEMSPROF5(JLEN,JGEMS)%MODELPROF => Z_MODELPROF(JLEN,JGEMS,:)
    YLGEMSPROF5(JLEN,JGEMS)%RTTOVPROF => Z_RTTOVPROF(JLEN,JGEMS,:)
    YLGEMSPROF5(JLEN,JGEMS)%QPROF     => Z_QPROF(JLEN,JGEMS,:)
    YLGEMSPROF5(JLEN,JGEMS)%AELIDPROF => Z_AELIDPROF(JLEN,JGEMS,:)
  ENDDO
ENDDO

!      -------------------------------------------------

!*          1.2   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)
IF (LLOOPS.AND.IOBSTYPE == NALLSKY) CALL ABOR1('HOP: OOPS not ready for allsky')
IGRP =MOD(MTYPOB(KSET)/100,100)
LL_MEAN_UV = .FALSE.
LL_MODE = .FALSE.
LL_VARBC_PRED_DONE = .FALSE.
ISENSOR_GETDB = -1
LL_AEOLUS_SET = ( IOBSTYPE == NLIDAR ) .AND. ( IGRP == 1 )
IF(.NOT. LCANARI .AND. (IOBSTYPE == NSATEM .OR. IOBSTYPE == NALLSKY)) THEN
  ICDTYP_TOVS=SATGRP_TABLE(IGRP)%codetype
  ISENSOR=SATGRP_TABLE(IGRP)%sensor
  IF (ICDTYP_TOVS == NSTRESAT) ISENSOR=1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB=ISENSOR
  IF (ICDTYP_TOVS == NSSMI ) ISENSOR_GETDB=ISENSOR
  IF (ICDTYP_TOVS == NTCWC ) ISENSOR_GETDB=ISENSOR

  IF (ISENSOR == NSENSOR_MERIS) ISENSOR = 1

ELSEIF(IOBSTYPE == NSATOB)THEN
  LL_MEAN_UV  = TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'Gauss average' &
   & .OR.TRIM(SATOBGRP_TABLE(IGRP)%obs_oper) == 'Boxcar average' 
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%codetype
  ISENSOR     = 1
ELSEIF(LL_AEOLUS_SET)THEN ! Aeolus DWL
  ICDTYP_TOVS = NDWLPCD  ! For ODB
  ISENSOR     = 1
ELSEIF(IOBSTYPE == NLIMB)THEN
  ICDTYP_TOVS = Y_LIMBGRP_TABLE(IGRP)%codetype  ! For ODB
  ISENSOR     = 1 
ELSE
  ICDTYP_TOVS=-1
  ISENSOR=1
ENDIF

IF (ISENSOR < 0 .OR. ISENSOR > NINST-1) THEN
  WRITE(NULERR,*)'*** ERROR IN HOP: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR KSET,IOBSTYPE,IGRP,ITSLOT=',&
   & KSET,IOBSTYPE,IGRP,ITSLOT
  CALL ABORTDB('HOP', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF
!*          1.3   Initialize ODB

IF (LCANARI) THEN
  CALL GETDB('HOP_CA',0,IRET, INFO, 0, ZINFO, 0, &
   & KSET, -1, -1, -1, -1, -1)
ELSE
  CALL GETDB('HOP', NUPTRA, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)
ENDIF

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HOP', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT(1:ILEN)=0.0_JPRB

!*          1.5   Switches

!*          1.5.1 Apach or not?

LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

!*          1.5.2 Types of TOVS/RAD1C and SSMI/MVIRI processing
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 MVIRI and SSMI radiances are LLRAD1C

LLRAD1C  = ICDTYP_TOVS == NGTHRB
LL_RAIN  = ICDTYP_TOVS == NSSMI .AND. LERAIN
LL_MWAVE = ICDTYP_TOVS == NSSMI 
LL_MWAVE_DIAG = LL_MWAVE .AND. (LSCREEN .OR. NUPTRA == MUPTRA)

LLREO3    = ICDTYP_TOVS == NSTRESAT
LL_AK     = .FALSE.
LL_TCWV  = ICDTYP_TOVS == NTCWC
LL_AIREP = IOBSTYPE    == NAIREP

!*          1.5.3 Are surface/cloud/radiance operators required or not

LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))
LL_RAD_OP=LLRAD1C

!           1.5.4 SMOS L1C brightness temperatures (L-band)
LL_SMOS = ICDTYP_TOVS == NSMOS .AND. LESMOS

!           1.5.5 Ground-based radar rain
LL_GBRAD = IOBSTYPE == NGBRAD .AND. LEGBRAD

!*          1.5.6 Are in-situ atmospheric composition obs available?
LL_ISAC   = IOBSTYPE == NISAC 

!           1.5.7 Rain gauge data
LL_RAINGG = IOBSTYPE == NRAINGG .AND. LERAINGG

!*          1.5.8 Make connection between CMA-variable number,
!*                NVAR and PPOBSA-variable codes.

CALL HVNMTLT(JPMXVAR,CLV,IVARL,ZLAYL)

!     ------------------------------------------------------------------
!*       2.       Interpolation preparation
!                 -------------------------

!*          2.0   Convert u and v in geographical axes

! Note: The call to PREINTUV is only necessary when the model winds are not 
! projected upon regular meridian and zonal directions (North,East).
! This happen on stretched grids (NSTTYP>1) or LAM grids (Stereo-Polar, Lambert
! or Rotated-Tilted-Mercator projections).

IF ( NSTTYP > 1 .OR. LELAM ) THEN
  IF (GOM_IS_INTERPOLATED(YDGOM,GID%U,IOBSTYPE) .OR. GOM_IS_INTERPOLATED(YDGOM,GID%UL,IOBSTYPE)) THEN
    CALL PREINTUV(ILEN,KHORIZ,YDGOM)
  ENDIF
ENDIF

!*          2.1   Upper-air, always required

IF (KHORIZ > 1) THEN 

  ! AJGDB to avoid making all arrays everywhere "2D", for the moment
  ! we will keep these special arrays.
  CALL PREINT(KDLEN,KHORIZ,ILEN,KSET,ZOROG5_2D,&
   & ZPRESH5_2D,ZPRESF5_2D,ZGEOPH5_2D,ZGEOPF5_2D,&
   & ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D,ZCP5_2D,ZRF5_2D,ZKAP5_2D,&
   & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
   & ZCSWF5_2D, ZCRWF5_2D, ZCGWF5_2D,&
   & ZTSTAR5_2D,ZT05_2D,&
   & ZXYB5_2D,YDGOM)

ELSE

  ! standard vertical profile routine

  CALL PREINT(KDLEN,KHORIZ,ILEN,KSET,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
   & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZCSWF5,ZCRWF5,ZCGWF5,&
   & ZTSTAR5,ZT05,&
   & ZXYB5,YDGOM,YDGEMSPROF5=YLGEMSPROF5,PAL=ZAL5,&
   & PCLWD5=ZCLWD5,PCIWD5=ZCIWD5,PCCD5=ZCCD5,PRFL5=ZRFL5,&
   & PSFL5=ZSFL5,PCRFL5=ZCRFL5,PCSFL5=ZCSFL5,PPFRC5=ZPFRC5)

ENDIF

!*          2.2   Surface

IF(LL_SFC_OP) THEN
  IF(KHORIZ>1) CALL ABOR1('HOP:2D GOMS DO NOT ALLOW THIS YET')
  CALL PREINTS(KDLEN,KHORIZ,ILEN,KSET,&
 & ZPRESH5,&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,&
 & ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
 & ZRF5,&
 & ZWS5,ZVEG5,ZCI5,ZWL5,&
 & ZSN5,ZSLM5,ZZ05,&
 & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
 & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,&
 & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
 & YDGOM,ZTCLS5,ZHUCLS5)
ENDIF

!       fill in the TSCVX5 arrays (contains the TS at observation points)
IF (.NOT.LSCREEN) THEN
  IF (LTSCV) THEN
    DO JOBS = 1,ILEN
      ITOV  = ROBHDR(JOBS,MDB_MAPTOVSCV_AT_INDEX)
      TSCVX5(ITOV)= ZTS5(JOBS)
    ENDDO
  ENDIF
ENDIF

!*          2.3   Radiance, and make q positive.

IF(LL_RAD_OP .OR. LL_MWAVE) THEN
  IF(KHORIZ>1) CALL ABOR1('HOP:2D GOMS DO NOT ALLOW THIS YET')
  CALL PREINTR(KDLEN,KHORIZ,ILEN,KSET,ZLS5,ZCI5,ZAL5,&
    & ZTS5,ZWS5,ZSN5,ZU10N5,ZV10N5,YDGOM)
ENDIF

IF(LL_RAD_OP) CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)

!*          2.4 Fill in solar elevation and sensor for ozone/GEMS data 
LL_SCIAMACHY=.false.
LL_GOSAT=.false.
LL_MOPITT=.false.
IF (LLREO3) THEN
  ALLOCATE(ZSOLEL(KDLEN))
  ALLOCATE(IO3SENSOR(KDLEN))
  DO JOBS = 1,ILEN
    ZSOLEL(JOBS)  = SATHDR(JOBS,MDBRESATSOE)
    IO3SENSOR(JOBS)= ROBHDR(JOBS,MDBSSIA)

!   only MOPITT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_MOPITT .AND. (IO3SENSOR(JOBS)==NSENSOR_MOPITT)) LL_MOPITT=.TRUE.
!   only ACOS GOSAT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.
    IF (.NOT.LL_SCIAMACHY .AND. (IO3SENSOR(JOBS)==MSENSOR_SCIAMACHY)) LL_SCIAMACHY=.TRUE.
  ENDDO
  DEALLOCATE(IO3SENSOR)
! Interpolation of surface quantities now required for AOD  and CO bias correction 
    CALL PREINTR(KDLEN,KHORIZ,ILEN,KSET,ZLS5,ZCI5,ZAL5,&
    & ZTS5,ZWS5,ZSN5,ZU10N5,ZV10N5,YDGOM)

ENDIF

!     ------------------------------------------------------------------
!*       3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 code-type (ICDTYP), 
!                 obs orography (ZOROGOB) from obs array.

ZLEFTTM = REAL(NTBMAR,JPRB)
ZRIGHTM = REAL(NTFMAR,JPRB)

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  ICDTYP(JOBS)=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
  ZCMALT=ROBHDR(JOBS,MDBALT)
  IF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
  ENDIF
ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

IF(IMXBDY > KDBDY) THEN
  WRITE(NULERR,*) 'HOP:IMXBDY > KDBDY',IMXBDY,KDBDY,KSET
  CALL ABOR1('HOP:INCONSISTENCY 2')
ENDIF

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will
!                 constitude the 'request' for PP-calculations, later.
!                 For reo3 data type extract averaging kernels, which will
!                 be used in the observation operator

IVNMRQ(1:ILEN,1:IMXBDY)=0
IPNLV(1:ILEN,1:IMXBDY)=0
ZVERTP(1:ILEN,1:IMXBDY)=RMDI
ZVERTP_L(1:ILEN,1:IMXBDY)=RMDI
IF(LLREO3) THEN
  ALLOCATE(ZPRES_AK(KDLEN,KDBDY,JPMX_AK),&
         & ZWEIGHT_AK(KDLEN,KDBDY,JPMX_AK),&
         & ZPRIOR_AK(KDLEN,KDBDY,JPMX_AK), &
         & INAK(KDLEN,KDBDY))
  INAK(1:ILEN,1:IMXBDY)=0
  ZPRES_AK(1:ILEN,1:IMXBDY,1:JPMX_AK)=RMDI
  ZWEIGHT_AK(1:ILEN,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
  ZPRIOR_AK(1:ILEN,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
  ZLIDPRES(1:ILEN,1:IMXBDY)=RMDI
  IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
    ALLOCATE(ZPRIOR_TC(KDLEN,KDBDY))
  ZPRIOR_TC(1:ILEN,1:IMXBDY)=0.0_JPRB
  ENDIF  
ENDIF

BODY_LOOP: DO JBODY=1,IMXBDY
  CMA_LOOP: DO JOBS = 1,ILEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE CMA_LOOP
    IBODY = MLNKH2B(JOBS)+(JBODY-1)

    IF(ROBODY(IBODY,MDBVAR) /= RMDI) &
     & IVNMRQ(JOBS,JBODY) = ROBODY(IBODY,MDBVNM)
    ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)
    ZVERTP_L(JOBS,JBODY)= ROBODY(IBODY,MDBPRL)

    IF(LLREO3) THEN
       LLREO3_AK = (SATHDR(JOBS, MDB_RETRTYPE_AT_HDR) == 1)
      IF (LLREO3_AK) THEN
        INAK(JOBS,JBODY)  = SATBODY(IBODY,MDB_NAK_AT_RESAT_AK)
        IF(INAK(JOBS,JBODY) > 0 .AND. ABS(INAK(JOBS,JBODY)) < 1000) THEN
          IF (.NOT.LL_AK) LL_AK=.TRUE.
          ZPRES_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
           & SATBODY(IBODY,MDB_PAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
          ZWEIGHT_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
           & SATBODY(IBODY,MDB_WAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
          ZPRIOR_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
           & SATBODY(IBODY,MDB_APAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
          IF (LENKF .AND. NUPTRA == 0) THEN
            ROBODY(IBODY,MDBPPP) = ZPRES_AK(JOBS,JBODY,(INAK(JOBS,JBODY)+1)/2)
            WRITE(NULOUT,*) 'O3 PRES RE-ASS ',ROBODY(IBODY,MDBPPP),&
             & INAK(JOBS,JBODY),ZPRES_AK(JOBS,JBODY,1), &
             & ZPRES_AK(JOBS,JBODY,INAK(JOBS,JBODY))
          ENDIF
        ENDIF
        IF (LL_GOSAT .AND.  L_ACOS_CO2) THEN
          IF (SATBODY(IBODY,MDB_OBS_AK_ERROR_AT_ERRSTAT) /= RMDI) &
             & ZPRIOR_TC(JOBS,JBODY)  = &
             & SATBODY(IBODY,MDB_OBS_AK_ERROR_AT_ERRSTAT)
        ENDIF
      ENDIF
! BEN - Aerosol lidar backscattering (LBS, NVNUMB(101), varno = 222)
      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(101) ) ZLIDPRES(JOBS,JBODY) = ROBODY(IBODY,MDBPPP)
    ENDIF

  ENDDO CMA_LOOP
ENDDO BODY_LOOP

!*          3.3   Nullify invalid requests, by setting IVNMRQ=0

DO JBODY=1,IMXBDY
  DO JOBS = 1,ILEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE

    !*          3.3.0 Surface analysis variables:
    !                 1. SNOW DEPTH (NVNUMB( 25)=71)
    !                 2. SNOWFALL (NVNUMB( 46)=92)
    !                 3. RAIN (NVNUMB( 34)=80)
    !                 4. Normalised soil moisture (NVNUMB(89)=179)

    IF(IVNMRQ(JOBS,JBODY) == NVNUMB(25) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(34) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(89) ) THEN
      IVNMRQ(JOBS,JBODY)=0
    ENDIF
    IF (.NOT.LCANARI.AND.IVNMRQ(JOBS,JBODY)==NVNUMB(46)) IVNMRQ(JOBS,JBODY)=0

    !*          3.3.1 Missing vertical position

    IF(ZVERTP(JOBS,JBODY) == RMDI) IVNMRQ(JOBS,JBODY)=0
    IF(ZVERTP(JOBS,JBODY) <= 0. .AND. IVNMRQ(JOBS,JBODY) /= NVNUMB(47) .AND. &
     & IVNMRQ(JOBS,JBODY) /= NVNUMB(100)) &
     & IVNMRQ(JOBS,JBODY)=0

    !*          3.3.2 Missing lower vertical position

    IF(IOBSTYPE /= NISAC) THEN
    IF(IVNMRQ(JOBS,JBODY) == NVNUMB( 4) .OR.&
     !     & IVNMRQ(JOBS,JBODY) == NVNUMB( 6) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(58) .OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(68).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(80).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(81).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(82).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(83).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(84).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(89).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(94).OR.&
     & IVNMRQ(JOBS,JBODY) == NVNUMB(95) ) THEN
      IF(ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0.) &
       & IVNMRQ(JOBS,JBODY)=0
    ENDIF
    ENDIF

    !*          3.3.3 Discard thickness data above model's top

    IF (IOBSTYPE == NRADAR .AND. KHORIZ > 1 ) THEN
       ZPRESF5(:,:) = ZPRESF5_2D(:,:,1)
    ENDIF
    IF(IVNMRQ(JOBS,JBODY) == NVNUMB( 4) .AND.&
     & ZVERTP(JOBS,JBODY) < ZPRESF5(JOBS,1)) IVNMRQ(JOBS,JBODY)=0
  ENDDO

  !*          3.3.5 For SCAT require at least two ambiguous winds
  IF( .NOT. LENKF) THEN
    IF(IOBSTYPE == NSCATT) &
     & WHERE(ICMBDY(1:ILEN) < 4) IVNMRQ(1:ILEN,JBODY)=0
  ENDIF
  !*          3.3.6a Only consider TCWV amongst SSMI 1D-Var
  !                 body entries (skipping radiances, for example).

  IF(LL_RAIN .OR. LL_TCWV) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) /= NVNUMB(6))  IVNMRQ(1:ILEN,JBODY)=0  

  !*          3.3.6b Only consider radiances for MWAVE 4D-Var

  IF(LL_MWAVE) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) /= NVNUMB(50)) IVNMRQ(1:ILEN,JBODY)=0  

  !*          3.3.7 To reproduce current operations we must not compute
  !*                R/S T2m departures, not to affect 'Combined flagging'

  IF (LECMWF) THEN
    IF(IOBSTYPE == NTEMP) &
     & WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(10)) IVNMRQ(1:ILEN,JBODY)=0
  ELSEIF(NCONF == 131) THEN
    IF(IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT) &
     & WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB( 7) .OR. &
     & IVNMRQ(1:ILEN,JBODY) == NVNUMB(10)) IVNMRQ(1:ILEN,JBODY)=0
  ENDIF

  !*          3.3.8 Discard radiances and ambiguous winds, in CANARI

  IF (LCANARI) THEN
    WHERE(IVNMRQ(1:ILEN,JBODY) == NVNUMB(50) .OR.&
     & IVNMRQ(1:ILEN,JBODY) == NVNUMB(61) .OR.&
     & IVNMRQ(1:ILEN,JBODY) == NVNUMB(62)) IVNMRQ(1:ILEN,JBODY)=0
  ENDIF

 !*          3.3.9 Discard SMOS radiances 

  IF(LL_SMOS) IVNMRQ(1:ILEN,JBODY)=0 

!*          3.3.10 Only consider rain rates for ground-based radar 4D-Var

  IF(LL_GBRAD) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) /= NVNUMB(100)) IVNMRQ(1:ILEN,JBODY)=0  


!*          3.3.11 Only consider rain rates for rain gauge 4D-Var

  IF(LL_RAINGG) &
   & WHERE(IVNMRQ(1:ILEN,JBODY) /= NVNUMB(100)) IVNMRQ(1:ILEN,JBODY)=0  

ENDDO

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
 & ZAPHI5(1,NFLEVG),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT .AND. NUPTRA /= NRESUPD) &
 & CALL HQSCATT(KDLEN,ILEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)

!*          3.7   Discard HIRS channel 20 (no RT coefficients available)

IF(LL_RAD_OP) THEN
  IF (ISENSOR == INST_ID_HIRS) THEN
    DO JBODY=1,IMXBDY
      WHERE(NINT(ZVERTP(1:ILEN,JBODY)) == 20) IVNMRQ(1:ILEN,JBODY)=0
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities
!                 --------------------------------------------

!*          4.0   Preset to missing

ZHOFX(1:ILEN,:)=RMDI
IVAR(1:ILEN,:) =NMDI

!*          4.1   Loop variables, skip empty ones

IF(LVARBC) THEN
  ALLOCATE(IXVARBC_GLOBAL(ILEN,IMXBDY))
  IXVARBC_GLOBAL(:,:)=0

  VARBC_INDEX_LOOP: DO JVNM=1,JPMXVAR
    IIVNM=NVNUMB(JVNM)
    IF(CLV(JVNM) == 'XXXXXXXXXX') CYCLE VARBC_INDEX_LOOP
    IF(CLV(JVNM) == 'V' .OR. CLV(JVNM) == 'V10') CYCLE VARBC_INDEX_LOOP
    IF(IVARL(JVNM) == 0) CYCLE VARBC_INDEX_LOOP
    IF(NOTVAR(IVARL(JVNM),IOBSTYPE) == -1) CYCLE VARBC_INDEX_LOOP
  
    !*          4.2   Extract positions in the volume JOBS*JBODY which
    !                 contain IIVNM. Positions are in IPNLV and counts in ICOUNT.
    !*          3.2   Extract positions in the volume JOBS*JBDY which
  
    DO JBODY=1,IMXBDY
      DO JOBS = 1,ILEN
        IBODY = MLNKH2B(JOBS) + JBODY - 1
        IF(IVNMRQ(JOBS,JBODY) == IIVNM) THEN
          IXVARBC_GLOBAL(JOBS,JBODY)=ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDIF
      ENDDO
    ENDDO
  ENDDO VARBC_INDEX_LOOP

  ALLOCATE(ZXPRED(0:JPMXNPRED,ILEN))
  ZXPRED(:,:) = RMDI
ENDIF

VNM_LOOP: DO JVNM=1,JPMXVAR

  IIVNM=NVNUMB(JVNM)
  IF(CLV(JVNM) == 'XXXXXXXXXX') CYCLE VNM_LOOP
  IF(CLV(JVNM) == 'V' .OR. CLV(JVNM) == 'V10') CYCLE VNM_LOOP
  IF(IVARL(JVNM) == 0) CYCLE VNM_LOOP
  IF(NOTVAR(IVARL(JVNM),IOBSTYPE) == -1) CYCLE VNM_LOOP
  ! SCAT and SSMI wind speeds require 10m surface-version of wind-speed
  IF((LL_RAIN .OR. IOBSTYPE == NSCATT) &
   & .AND. CLV(JVNM) == 'FF') CLV(JVNM) = 'FFS'

  !*          4.2   Extract positions in the volume JOBS*JBODY which
  !                 contain IIVNM. Positions are in IPNLV and counts in ICOUNT.
  !*          3.2   Extract positions in the volume JOBS*JBDY which

  ICOUNT(:)=0
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IF(IVNMRQ(JOBS,JBODY) == IIVNM) THEN
        ICOUNT(JOBS)=ICOUNT(JOBS)+1
        IPNLV(JOBS,ICOUNT(JOBS))=JBODY
        IVAR(JOBS,JBODY)=IVARL(JVNM)
      ENDIF
    ENDDO
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(1:ILEN))
  IF(IMXCOUNT == 0 ) CYCLE VNM_LOOP

  !*          4.3.1 Are GHG  or CHEM operators required or not
  LLGHG=.false.
  DO JGHG=1,NGHG
    LLGHG(JGHG)=CLV(JVNM) == TRIM(YGHG(JGHG)%CNAME)
  ENDDO

  LLCHEM=.false.
  DO JCHEM=1,NCHEM
    IF(YCHEM(JCHEM)%LASSIM) THEN 
      LLCHEM(JCHEM)=CLV(JVNM) == TRIM(YCHEM(JCHEM)%CNAME)
    ENDIF
  ENDDO

  !*          4.4   Layer quantities and winds need special treatment

  LL_LAYER=.NOT.(ZLAYL(JVNM,1) == 1.0_JPRB .AND. ZLAYL(JVNM,2) == 0.0_JPRB) &
   & .AND. (.NOT.LL_AK) .AND. (.NOT.LL_ISAC)
  LL_WIND =CLV(JVNM) == 'U'   .OR. CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'AUV'
  LL_SPEED=(CLV(JVNM) == 'FF' .OR. CLV(JVNM) == 'FFS')
  LL_HLS  =(CLV(JVNM) == 'HLS')

  !*          4.5   Now that we know the number of data, of this variable,
  !                 allocate the array to hold PP-values (ZXPP) and
  !                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)
  !                 TOVS may need emissivities (ZEM5) from the obs array.

  IDF=2
  ! adding allocation for statistic inversion of reflectivity
  ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))
  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  ALLOCATE(ZCH4COR(KDLEN,IMXCOUNT))
  ZVPOBS(:,:)=RMDI
  ZVPOBS(1:ILEN,:)=Z500HPA
  ALLOCATE(ZORDIF(KDLEN))
  ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  ZVPOBS_L(:,:)=RMDI
  ZVPOBS_L(1:ILEN,:)=Z500HPA
  ALLOCATE(ZTAUC(KDLEN,NFLEVG))
  IF(LL_RAD_OP) THEN
    ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
    ZEM5(1:ILEN,:)=1.0_JPRB
  ENDIF
  IF(LLREO3) THEN
    ALLOCATE(IAK(KDLEN,IMXCOUNT))
    IAK(:,:)=0.0_JPRB
    ALLOCATE(ZPAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZPAK(:,:,:)=Z500HPA
    ALLOCATE(ZWAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZWAK(:,:,:)=0.0_JPRB
    ALLOCATE(ZAPAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZAPAK(:,:,:)=0.0_JPRB
    IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
      ALLOCATE(ZAPTC(KDLEN,IMXCOUNT))
      ZAPTC(:,:)=0.0_JPRB
    ENDIF
  ENDIF

  IF (LMFSCREEN) THEN
    ALLOCATE(ZXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(ZXPPE2(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(ZXPPE3(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(IXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(LLXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(LLXPPE2(KDLEN,IMXCOUNT,IDF))
  ENDIF

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
        IF(LLREO3) THEN
          IAK(JOBS,JNLV)=INAK(JOBS,IBDY)
          IF(IAK(JOBS,JNLV) > 0) THEN
            ZPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
             &   ZPRES_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZWAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
             &   ZWEIGHT_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZAPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
             &   ZPRIOR_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            IF (LL_GOSAT .AND. (CLV(JVNM) =='CO2') .AND. L_ACOS_CO2) THEN
              ZAPTC(JOBS,JNLV) = &
              &   ZPRIOR_TC(JOBS,IBDY)
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  IF(LLRAD1C) THEN
    DO JNLV=1,IMXCOUNT
      DO IJB = 1, ILEN
        IF( JNLV <= ICOUNT(IJB) )THEN
          JB1 = MLNKH2B(IJB)
          JB2 = IPNLV(IJB,JNLV)
          JB3 = JB1 + JB2 - 1
          ZEM5(IJB,JNLV)=SATBODY(JB3,MDB_EMIS_RTIN)
          !* to avoid mismatch between preset emissivities and land/sea flag
          IF( ZEM5(IJB,JNLV) >  1.00_JPRB .AND. &
           &  ZLS5(IJB)      >= 0.01_JPRB         )THEN
            ZEM5(IJB,JNLV)  =   1.00_JPRB
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  !*          4.5   Call the appropriate PPOBSA routine

  !*          4.5.1 Upper air operators

  IF( (CLV(JVNM) == 'U' .AND. .NOT.LL_MEAN_UV)  .OR.&
     & CLV(JVNM) == 'HLS'.OR.&
     & CLV(JVNM) == 'T'  .OR. CLV(JVNM) == 'H'  .OR. CLV(JVNM) == 'FF' .OR.&
     & CLV(JVNM) == 'LH' .OR. CLV(JVNM) == 'PWC'.OR. CLV(JVNM) == 'Q'  .OR.&
     & CLV(JVNM) == 'Z'  .OR. CLV(JVNM) == 'DZ' .OR. CLV(JVNM) == 'TO3'.OR.&
     & CLV(JVNM) == 'CLW'.OR. CLV(JVNM) == 'CIW'.OR. CLV(JVNM) == 'CC' ) THEN

    ! fill 1D-arrays with GOM_2D in radar case for relative humidity
!    IF (CLV(JVNM) == 'H' .AND. IOBSTYPE == NRADAR .AND. KHORIZ > 1 ) THEN
     IF (IOBSTYPE == NRADAR .AND. KHORIZ > 1 ) THEN
      ZOROG5(:) = ZOROG5_2D(:,1)
      ZPRESH5(:,:) = ZPRESH5_2D(:,:,1)
      ZPRESF5(:,:) = ZPRESF5_2D(:,:,1)
      ZGEOPH5(:,:) = ZGEOPH5_2D(:,:,1)
      ZGEOPF5(:,:) = ZGEOPF5_2D(:,:,1)
      ZPXP5(:,:,:) = ZPXP5_2D(:,:,:,1)
      ZPXPD5(:,:,:) = ZPXPD5_2D(:,:,:,1)
      ZPXZ5(:,:,:) = ZPXZ5_2D(:,:,:,1)
      ZPXZD5(:,:,:) = ZPXZD5_2D(:,:,:,1)
      ZUF5(:,:) = ZUF5_2D(:,:,1)
      ZVF5(:,:) = ZVF5_2D(:,:,1)
      ZTF5(:,:) = ZTF5_2D(:,:,1)
      ZQF5(:,:) = ZQF5_2D(:,:,1)
      ZO3F5(:,:) = ZO3F5_2D(:,:,1)
      ZCLWF5(:,:) = ZCLWF5_2D(:,:,1)
      ZCIWF5(:,:) = ZCIWF5_2D(:,:,1)
      ZCCF5(:,:) = ZCCF5_2D(:,:,1)
      ZTSTAR5(:) = ZTSTAR5_2D(:,1)
      ZT05(:) = ZT05_2D(:,1)
      ZXYB5(:,:,:) = ZXYB5_2D(:,:,:,1)
    ENDIF
    ! end of filling the 1D arrays fields to compute fg of relative humidity

    IF (.NOT.LLAPACH) THEN
      CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT, &
       & NFLEVG,NPPM,&
       & ZVPOBS,ZOROG5,&
       & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
       & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
       & IDF,ZXPP)

      !*          4.5.1b Upper air operators, lower level

      IF(LL_LAYER) THEN
        CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,&
         & NFLEVG,NPPM,&
         & ZVPOBS_L,ZOROG5,&
         & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
         & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
         & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
         & IDF-1,ZXPP(1,1,2))
      ENDIF
    ELSE
      CALL PPOBSAP(KDLEN,KDBDY,ILEN,IMXCOUNT,IPNLV,CLV(JVNM),ICOUNT,&
       & NFLEVG,NPPM, &
       & ZVPOBS,ZTF5,ZQF5,ZCLWF5,ZCIWF5,ZUF5,ZVF5,ZTS5,ZPRESH5,ZOROGOB,ZOROG5,&
       & IDF,ZXPP)
    ENDIF

    !*          4.5.1c Variational bias correction for O3

    IF (LVARBC .AND. CLV(JVNM) == 'TO3') THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) &
           & ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) &         
           &          - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, ILEN
        ZZLAT   = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZZLON   = ROBHDR(JOBS,MDBLON) * RDEGREES
        IOBDATE = ROBHDR(JOBS,MDBDAT)
        IYEAR   = IOBDATE/10000
        IMONTH  = IOBDATE/100 - IYEAR*100
        IDAY    = IOBDATE - (IYEAR*10000+IMONTH*100)
        IOBTIME = ROBHDR(JOBS,MDBETM)
        IHOUR   = IOBTIME/10000
        CALL DIURNAL ( IMONTH, IDAY, IHOUR, ZZLAT, ZZLON, ZSOLAR(JOBS))
      ENDDO

      ZTCC5(:) = RMDI !Total cloud cover is not used for TO3 bias correction

      CALL VARBC_PRED_TO3 (KDLEN,ILEN, &
        & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
        & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG),ZLS5, ZCI5, ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)
    ENDIF

    !*          4.5.1d Variational bias correction for TCWV

    IF (LVARBC .AND. LL_TCWV .AND. CLV(JVNM) == 'PWC') THEN
      DO JOBS = 1,ILEN
        ZNVANG     (JOBS) = RMDI
        ZSOLZENANG (JOBS) = RMDI
        ZSOLHOUR   (JOBS) = 0.0_JPRB ! check this if ever solar hour is required
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) &
           & ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) &         
           &          - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, ILEN,  &
       & ZPRESF5, ZGEOPF5(:,1:NFLEVG), ZQF5(:,1:NFLEVG), ZLS5(:), ZCI5(:), ZTF5(:,NFLEVG) , &
       & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZOMF, IXVARBC)
    ENDIF

    !*          4.5.1e Variational bias correction for AIREP T

    IF (LBC_AIREP .AND. LVARBC .AND. LL_AIREP .AND. CLV(JVNM) == 'T') THEN

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT),ZDpDt(KDLEN))
      IXVARBC(:,:)=0
!     ZDpDt(:) = 1.0_JPRB
      ZOMF(:,:)=RMDI
!*
!     WRITE(NULOUT,'('' hop print '')')
      DO JOBS = 1,ILEN
!       CLSTATID = TRANSFER(ROBHDR(JOBS,MDBSID),CLSTATID)
!       WRITE(NULOUT,'('' STATID, DATE, TIME, DP/DT: '',A,X,2(f12.0,X),F10.4)') CLSTATID,& 
!      &                                                                      ROBHDR(JOBS,MDBDAT),ROBHDR(JOBS,MDBETM),&
!      &                                                                      ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
        ZDpDt(JOBS) = ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
      ENDDO
!     CALL FLUSH(NULOUT)
!*
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_AIREP(ILEN,  &
        & ZDpDt(1:ILEN), &
        & JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))
 
      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN 
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZOMF, IXVARBC, ZDpDt)
    ENDIF

    !*          4.5.2 Surface operators

  ELSEIF(CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'T2' .OR. &
   &     CLV(JVNM) == 'H2'  .OR. CLV(JVNM) == 'AUV'.OR. &
   &     CLV(JVNM) == 'FFS' .OR. CLV(JVNM) == 'TS' ) THEN  
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(1:ILEN)=ZINTHUV(1:ILEN)
    ELSE
      ZINTH(1:ILEN)=2.0_JPRB*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOP: PPOBSAS requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSAS(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,&
       & ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,ZU05,ZV05,&
       & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,IDF,ZXPP)
    ELSE
      CALL PPOBSAC(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
       & ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,ZQF5,&
       & ZTS5,ZSST5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,YDGOM,IDF,ZXPP,ZTCLS5,ZHUCLS5)
    ENDIF

    !*          4.5.2.2 Surface operators CANARI

  ELSEIF(CLV(JVNM) == 'RR' .OR. CLV(JVNM) == 'SN' ) THEN

    CALL PPOBSN(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,NFLEVG,&
     & ZOROGOB,ZOROG5,ZTF5,ZTS5,IDF,ZXPP,YDGOM)

    !*          4.5.3 Surface pressure, with height as vertical coordinate
    !                 ZVPOBS is height

  ELSEIF(CLV(JVNM) == 'PS') THEN
    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZ(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,&
     & NFLEVG,NPPM,&
     & ZVPOBS,ZOROG5,ISLCT,LLEXTLI,&
     & ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,IDF,ZXPP)

    !*          4.5.3.1 VarBC for Ps observations
      
    IF (LVARBC .AND. LBC_SFCOBS_PS) THEN

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
             & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
         DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI .AND. ROBODY(IBODY,MDBVAR) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
            IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
          ENDIF
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, ILEN,   &
       & JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO

      DEALLOCATE(ZXPPB,ZOMF,IXVARBC)

    ENDIF    ! VarBC for Ps observations

    !*          4.5.4 All-sky radiances

  ELSEIF(CLV(JVNM) == 'RAD' .AND. LL_MWAVE) THEN

    CALL MWAVE_WRAPPER(KDLEN, ILEN, NFLEVG, ZPRESF5, ZPRESH5, ZTF5, ZGEOPF5, &
     & ZQF5, ZRFL5, ZSFL5, ZCRFL5, ZCSFL5, ZPFRC5, ZCLWD5, ZCIWD5, &
     & ZCCD5, ZUF5(:,NFLEVG),ZVF5(:,NFLEVG), ZTF5(:,NFLEVG), ZQF5(:,NFLEVG), ZTS5, &
     & ZLS5, ZCI5, ZOROG5)
    LL_VARBC_PRED_DONE = .TRUE.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,ILEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1

        ! TB already computed for all-sky observations in mwave_obsop.F90
        ! If observation is OK, and also, in screening or final traj, 
        ! just if no serious errors, calculate a departure.
        IF(LENKF) THEN
          IF(  .NOT. MWAVE_SERIOUS(INT(SATBODY(IBODY,MDB_DATUM_TBFLAG),JPIM))) THEN
            ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_TBVALUE)
          ELSE
            ZXPP(JOBS,JNLV,1)=RMDI
          ENDIF
        ELSE
          IF( (LL_MWAVE_DIAG .AND. .NOT. MWAVE_SERIOUS(INT(SATBODY(IBODY,MDB_DATUM_TBFLAG),JPIM))) &
           & .OR. MWAVE_OK(INT(SATBODY(IBODY,MDB_DATUM_TBFLAG),JPIM)))THEN
            ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_TBVALUE)
          ELSE
            ZXPP(JOBS,JNLV,1)=RMDI
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    !*          4.5.5 Radiances

  ELSEIF(CLV(JVNM) == 'RAD' .AND. .NOT. LL_MWAVE) THEN

    !*          4.5.5a Allocates and fill lat/lon, angles

    IF(.NOT.LL_RAD_OP) CALL ABOR1('HOP: RADTR requires LL_RAD_OP=.T.')
    ALLOCATE(ZPS5(KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))
    ALLOCATE(ZCTOP5(KDLEN))
    ALLOCATE(ZCAMT5(KDLEN))
    ALLOCATE(ZTS5_REF(KDLEN))
    ALLOCATE(ZTBTOT(KDLEN,IMXCOUNT))
    ALLOCATE(ZTAUSFC(KDLEN,IMXCOUNT))

    ZTS5_REF(:)=ZTS5(:)
    DO JOBS = 1,ILEN
      ZLAT(JOBS) = ROBHDR(JOBS,MDBLAT) * RDEGREES 
      ZLON(JOBS) = ROBHDR(JOBS,MDBLON) * RDEGREES
      IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
        ZAZIANG(JOBS)    = SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
        ZSOLZENANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_ZENITH_AT_SAT)
        ZSOLAZIANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_AZIMUTH_AT_SAT)
      IOBTIME = ROBHDR(JOBS,MDBETM)
      ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB &
       &             + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
    ENDDO

    !*          4.5.5b Preparations if RTTOV-internal interpolation is used
    IF( LRTTOV_INTERPOL )THEN
      CALL HRADP_ML(2,KDLEN,ILEN,KSET,ZNVANG,ZZEANG,ICOEF,&
       & ZPRESH5,ZTF5,ZQF5,&
       & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,ZO3F5,YDGOM)  
      ALLOCATE(ZTAU(KDLEN,IMXCOUNT,NFLEVG+1))
      ALLOCATE(ZRADCLDLEV(KDLEN,IMXCOUNT,NFLEVG+1))
    ELSE

      !*          4.5.5c Interpolate T, q and O3 to fix pressure levels

      ICOUNTX(1:ILEN)=NLSAT

      IDFS=NPNAV+3
      ALLOCATE(ZPRES(KDLEN,NLSAT))
      ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
      ALLOCATE(ZTAU(KDLEN,IMXCOUNT,NLSAT))
      ALLOCATE(ZRADCLDLEV(KDLEN,IMXCOUNT,NLSAT))

      !     List of fix pressure levels to interpolate to
      DO JLEV=1,NLSAT
        ZPRES(1:ILEN,JLEV) = RADPRE(JLEV)
      ENDDO

      CALL PPOBSA(KDLEN,ILEN,NLSAT,'TV1',IOBSTYPE,ICOUNTX,&
       & NFLEVG,NPPM,&
       & ZPRES,ZOROG5,&
       & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
       & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
       & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5)

      !*          4.5.5d Preparations if IFS-based interpolation is used

      CALL HRADP(2,KDLEN,ILEN,IDFS,KSET,ZOROG5,ZOROGOB,&
       & ZNVANG,ZZEANG,ICOEF,&
       & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
       & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,YDGOM)

    ENDIF

    IF (((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
       &((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
      ZCTOP5(:)=500.0_JPRB
      ZCAMT5(:)=0.0_JPRB
      DO JOBS=1, ILEN
        ZCTOP5(JOBS)=SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)
        ZCAMT5(JOBS)=SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)
      ENDDO
    ENDIF

    !*          4.5.5d Call radiative transfer model, RTTOV
    IF( LRTTOV_INTERPOL )THEN

        ZTBTOT=RMDI
        CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,ILEN,IMXCOUNT,ICOUNT,&
         & SATGRP_TABLE(IGRP)%ntoplevels,ZVPOBS,&
         & SATGRP_TABLE(IGRP)%cld_rtcalc_assim,&
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZPRESF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
         & ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5 ,&
         & ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
         & ZXPP, ZTBTOT, ZTAU,ZRADCLDLEV, &
         & PTAUSFC=ZTAUSFC, YDGEMSPROF=YLGEMSPROF5 )
      IF (LECMWF .OR. &
        & ((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) .OR. &
        & ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
        ZXPP(:,:,1) = ZTBTOT
      ENDIF
    ELSE
        CALL RADTR(ICOEF,ISENSOR,KDLEN,ILEN,IDFS,IMXCOUNT,ICOUNT,ZVPOBS,&
         & .FALSE.,&
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5 ,&
         & ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,ZXPP,ZTBTOT,ZTAU,ZRADCLDLEV,&
         & PTAUSFC = ZTAUSFC , YDGEMSPROF=YLGEMSPROF5 )
        IF((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) ZXPP(:,:,1) = ZTBTOT
        IF((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI) ZXPP(:,:,1) = ZTBTOT
    ENDIF

    IF(LSCREEN)THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          SATBODY(IBODY,MDB_TAUSFC) = ZTAUSFC(JOBS,JNLV)
          SATBODY(IBODY,MDB_EMIS_FG) = ZEM5(JOBS,JNLV)
        ENDDO
      ENDDO
    ENDIF

    !*          4.5.5f Variational bias correction

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      ALLOCATE(ZXPPC(KDLEN,IMXCOUNT,1))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      ZXPPC(:,:,1)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
            ZXPPC(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
          ix = IXVARBC(JOBS,JNLV)
          IF (ix /= 0) LL_MODE = (LL_MODE .OR. YVARBC(ix)%llmode)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, ILEN,  &
       & ZPRESF5, ZGEOPF5(:,1:NFLEVG), ZQF5(:,1:NFLEVG), ZLS5(:), ZCI5(:), ZTS5_REF(:), &
       & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
          IF(LSCREEN) ROBODY(IBODY,MDB_BIASCORR_FG_AT_BODY) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      IF ( .NOT. LL_MODE ) DEALLOCATE(ZXPPC)
      DEALLOCATE(ZXPPB, ZOMF, IXVARBC)
    ENDIF

    !*          4.5.5h Deallocate radiance arrays

    DEALLOCATE(ZPS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,ZTAU,ZRADCLDLEV,ZTS5_REF,ZTBTOT ,&
      &        ZTAUSFC)
    IF( .NOT. LRTTOV_INTERPOL )THEN
      DEALLOCATE(ZPRES,ZTQOPP5)
    ENDIF

    !*          4.5.5i SMOS Level-1C brightness temperatures
    !      **** Deactivate temporally in hop ****
  ! ELSEIF(CLV(JVNM) == 'SFR' .AND. LL_SMOS) THEN  
  !       DO JNLV=1,IMXCOUNT
  !         DO JOBS=1,ILEN
  !           IF (JNLV>ICOUNT(JOBS)) CYCLE
  !           IF(SATHDR(JOBS,MDB_TB_FLAG_SMOS) == 1 .OR. &
  !            & SATHDR(JOBS,MDB_TB_FLAG_SMOS) == 8 ) THEN
  !             !ZXPP(JOBS,JNLV,1)=(MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1,MDB_TB_SMOS)
  !             ZXPP(JOBS,JNLV,1)=SATHDR(JOBS,MDB_TB_SMOS)
  !           ELSE
  !             ZXPP(JOBS,JNLV,1)=RMDI
  !           ENDIF
  !         ENDDO
  !       ENDDO

    !*          4.5.6 Mean layer wind (for SATOB/AMVs)
  ELSEIF(CLV(JVNM) == 'U' .AND. LL_MEAN_UV) THEN
    SELECT CASE (TRIM(SATOBGRP_TABLE(IGRP)%obs_oper))
      !*           4.5.6a Function averaging
    CASE ('Gauss average','Boxcar average')
      ALLOCATE(ZUV(KDLEN,NFLEVG,2))
      ALLOCATE(ZW(KDLEN,NFLEVG))
      ALLOCATE(ZTAU(KDLEN,IMXCOUNT,NFLEVG))
      CALL MEANUV_WEIGHTS(KDLEN,ILEN,IMXCOUNT,NFLEVG,&
       & SATOBGRP_TABLE(IGRP)%obs_oper,ZTAU,ZVPOBS,&
       & ZPRESF5,SATOBGRP_TABLE(IGRP)%SIGMA,ZW)
      ZUV(1:ILEN,1:NFLEVG,1) = ZUF5(1:ILEN,1:NFLEVG)
      ZUV(1:ILEN,1:NFLEVG,2) = ZVF5(1:ILEN,1:NFLEVG)
      CALL MEANUV_AVERAGE(KDLEN,ILEN,IMXCOUNT,NFLEVG,ZUV,&
       & ZW,ZXPP)
      DEALLOCATE(ZUV,ZW,ZTAU)
    CASE DEFAULT
      CALL ABOR1("Unimplemented observation operator choice for AMVs")
    END SELECT

    !*           4.5.7 Radar reflectivity

  ELSEIF(CLV(JVNM) == 'RFL') THEN

    IF (KHORIZ == 1) THEN

      CALL REFLSIM(KDLEN,KDBDY,ILEN,IMXCOUNT,ICOUNT,IPNLV,ZTF5,ZQF5,ZCLWF5,&
       & ZCIWF5,ZCSWF5,ZCRWF5,ZCGWF5,ZGEOPF5,IDF,ZXPP)

    ELSE

      ! call to the 2d_operator in order to inverse reflectivities

      ZXPP(:,:,:)=0.0_JPRB
      CALL REFLSIM_2DOP(KDLEN,KDBDY,ILEN,KHORIZ,IMXCOUNT,ICOUNT,&
       &  IPNLV,ZTF5_2D,ZQF5_2D,&
       &  ZCLWF5_2D, ZCIWF5_2D,ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D,&
       &  ZGEOPF5_2D,IDF,ZXPP_2D)

      ZXPP(:,:,:)=ZXPP_2D(:,:,:,1)
    ENDIF

    !*           4.5.7 bis Radar doppler wind

  ELSEIF(CLV(JVNM) == 'DOW') THEN
    IF (IOBSTYPE == NRADAR .AND. KHORIZ > 1 ) THEN
      ZOROG5(:) = ZOROG5_2D(:,1)
      ZPRESH5(:,:) = ZPRESH5_2D(:,:,1)
      ZPRESF5(:,:) = ZPRESF5_2D(:,:,1)
      ZGEOPH5(:,:) = ZGEOPH5_2D(:,:,1)
      ZGEOPF5(:,:) = ZGEOPF5_2D(:,:,1)
      ZPXP5(:,:,:) = ZPXP5_2D(:,:,:,1)
      ZPXPD5(:,:,:) = ZPXPD5_2D(:,:,:,1)
      ZPXZ5(:,:,:) = ZPXZ5_2D(:,:,:,1)
      ZPXZD5(:,:,:) = ZPXZD5_2D(:,:,:,1)
      ZUF5(:,:) = ZUF5_2D(:,:,1)
      ZVF5(:,:) = ZVF5_2D(:,:,1)
      ZTF5(:,:) = ZTF5_2D(:,:,1)
      ZQF5(:,:) = ZQF5_2D(:,:,1)
      ZO3F5(:,:) = ZO3F5_2D(:,:,1)
      ZCLWF5(:,:) = ZCLWF5_2D(:,:,1)
      ZCIWF5(:,:) = ZCIWF5_2D(:,:,1)
      ZCCF5(:,:) = ZCCF5_2D(:,:,1)
      ZTSTAR5(:) = ZTSTAR5_2D(:,1)
      ZT05(:) = ZT05_2D(:,1)
      ZXYB5(:,:,:) = ZXYB5_2D(:,:,:,1)
    ENDIF
    CALL DOPPLSIM(KDLEN,KDBDY,ILEN,IMXCOUNT,ICOUNT,IPNLV,ZUF5,ZVF5,&
     &   ZGEOPH5,IDF,ZXPP)

    !*          4.5.8 GPS Atmospheric Path Delay
  ELSEIF(CLV(JVNM) == 'APD') THEN
    DO JOBS = 1,ILEN
      ZOBALT=ROBHDR(JOBS,MDBALT)
      IF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
        ZORDIF(JOBS) = 0.0_JPRB
      ELSE
        ZORDIF(JOBS) = ZOROG5(JOBS)-ZOBALT*RG
      ENDIF
    ENDDO
    CALL PPPMER(KDLEN,1,ILEN,ZPRESH5(1,NFLEVG),ZORDIF,ZTSTAR5,ZT05,ZVPOBS)
    IF (LMFSCREEN) THEN
      CALL GPSZEN_DELAY(KDLEN,ILEN,IMXCOUNT,ICOUNT,&
       &                 ZPRESH5,ZGEOPH5,ZTF5,ZQF5,ZOROGOB,ZVPOBS,&
       &                 IDF,ZXPP,PZHD_DELAY=ZXPPE1,PZWD_DELAY=ZXPPE2)
!*AF You cannot used csr_pclear or src_pcloudy (were removed in CY36R4...)
!*AF      DO JNLV = 1,IMXCOUNT
!*AF        DO JOBS = 1,ILEN
!*AF          IF (JNLV>ICOUNT(JOBS)) CYCLE
!*AF          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
!*AF          ROBODY(IBODY,MDB_CSR_PCLEAR_AT_BODY) = ZXPPE1(JOBS,JNLV,1)
!*AF          ROBODY(IBODY,MDB_CSR_PCLOUDY_AT_BODY) = ZXPPE2(JOBS,JNLV,1)
!*AF          ROBODY(IBODY,MDB_SURFEMISS_AT_BODY) = ZORDIF(JOBS)/RG
!*AF to be replaced by
!*AF          ROBODY(IBODY,MDB_ZHD_AT_GBGPS_BODY) = ZXPPE1(JOBS,JNLV,1)
!*AF          ROBODY(IBODY,MDB_ZWD_AT_GBGPS_BODY) = ZXPPE2(JOBS,JNLV,1)
!*AF          ROBODY(IBODY,MDBPRL) = ZORDIF(JOBS)/RG
!*AF with new tables gbgps + gbgps_body
!*AF        ENDDO
!*AF      ENDDO
    ELSE
      CALL GPSZEN_DELAY(KDLEN,ILEN,IMXCOUNT,ICOUNT,&
       &                 ZPRESH5,ZGEOPH5,ZTF5,ZQF5,ZOROGOB,ZVPOBS,&
       &                 IDF,ZXPP)
    ENDIF

    !*          4.5.8.1 VarBC for GPS APD/ZTD observations
      
    IF (LVARBC .AND. LBC_SFCOBS_APD) THEN

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
             & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI

      DO JNLV=1,IMXCOUNT
         DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI .AND. ROBODY(IBODY,MDBVAR) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
            IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
          ENDIF
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, ILEN,  &
       & JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO

      DEALLOCATE(ZXPPB,ZOMF,IXVARBC)

    ENDIF    ! VarBC for GPS APD/ZTD observations

    !*          4.5.9 Radio occultation
  ELSEIF(CLV(JVNM) =='RO ') THEN


    IF (KHORIZ == 1) THEN

      IF (LMFSCREEN) THEN
        CALL GPSRO_OP(KDLEN,KDBDY,IMXCOUNT,ILEN,IVNMRQ,&
         &             ZPRESF5,ZTF5,ZQF5,ZGEOPF5,ZXPP, &
         &             P_ZXPP_N=ZXPPE1,P_ZXPP_DNDZ=ZXPPE2,P_ZXPP_T=ZXPPE3, &
         &             K_LEVM=IXPPE1,LD_QC_DNDZ=LLXPPE1,LD_QC_D2NDZ2=LLXPPE2)
        DO JNLV = 1,IMXCOUNT
          DO JOBS = 1,ILEN
            IF (JNLV>ICOUNT(JOBS)) CYCLE
            IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
            SATBODY(IBODY,MDB_BG_REFRACTIVITY_AT_ROBODY) = ZXPPE1(JOBS,JNLV,1)
            SATBODY(IBODY,MDB_BG_DNDZ_AT_ROBODY) = ZXPPE2(JOBS,JNLV,1)
            SATBODY(IBODY,MDB_BG_LAYERNO_AT_ROBODY) = REAL(IXPPE1(JOBS,JNLV,1))
            IRETRTYPE=ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR)
            IF (.NOT.LLXPPE1(JOBS,JNLV,1)) IRETRTYPE=IBSET(IRETRTYPE,19)
            IF (.NOT.LLXPPE2(JOBS,JNLV,1)) IRETRTYPE=IBSET(IRETRTYPE,20)
            ROBHDR(JOBS,MDB_RETRTYPE_AT_HDR)=IRETRTYPE
            SATBODY(IBODY,MDB_BG_TVALUE_AT_ROBODY) = ZXPPE3(JOBS,JNLV,1)
          ENDDO
        ENDDO
      ELSE
        CALL GPSRO_OP(KDLEN,KDBDY,IMXCOUNT,ILEN,IVNMRQ,&
         &             ZPRESF5,ZTF5,ZQF5,ZGEOPF5,ZXPP)  
      ENDIF

    ELSE

      ! call the 2d routine

      CALL &
       & GPSRO_2DOP(KDLEN,KDBDY,KHORIZ,IMXCOUNT,ILEN,IVNMRQ, &
       & ZPRESF5_2D,ZTF5_2D,ZQF5_2D,ZGEOPF5_2D,ZXPP)  

    ENDIF

    !*          4.5.9 Aerosol optical depth 
  ELSEIF(CLV(JVNM) =='AOD') THEN
   IF(L_AOD_DUALCV_OP) THEN
    CALL AOD_DUALCV_OP(KDLEN,ILEN,IMXCOUNT,ZQF5, ZTF5, ZPRESH5, ZPRESF5, YLGEMSPROF5, ZXPP)
   ELSE
    CALL AOD_OP(KDLEN,ILEN,IMXCOUNT,ZQF5, ZTF5, ZPRESH5, ZPRESF5, YLGEMSPROF5, ZXPP)
   ENDIF 

!*          4.5.9a Variational bias correction for AOD

!BEN - Add variational bias correction for aerosol. Use TO3 template, but without solar elevation 
! as bias predictor (set it to RMDI). For now bias model for aerosol consists only of a global constant.

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) &
           & ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI

! BEN calculate total cloud cover from ZCLWF5,ZCIWF5,ZCCF5 using subroutine phys_ec/cdlpp.F90
    LLCLDCOVER=.TRUE.

    ALLOCATE(ZAUX1(KDLEN,NFLEVG), ZAUX2(KDLEN,NFLEVG), ZAUX3(KDLEN,NFLEVG))
    ALLOCATE(ZCLW15(KDLEN,NFLEVG), ZCIW15(KDLEN,NFLEVG), ZCC15(KDLEN,NFLEVG))
    ALLOCATE(ZT15(KDLEN,NFLEVG))

    ZCLW15(:,:)= ZCLWF5(:,1:NFLEVG) ! redimension cloud arrays
    ZCIW15(:,:)= ZCIWF5(:,1:NFLEVG)
    ZCC15(:,:) = ZCCF5(:,1:NFLEVG)
    ZT15(:,:)  = ZTF5(:,1:NFLEVG)

     CALL  CLDPP_SIMPLIFIED &
         & ( 1 , ILEN  , KDLEN   , NFLEVG,&
         & ZPRESH5   , ZPRESF5 ,  ZCC15   , ZCLW15, ZCIW15, ZT15,&
         & ZLAT  , ZLON , &
         & LLCLDCOVER  , ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5  , ZTCC5,&
         & ZAUX1    , ZAUX2  , ZAUX3 )

      CALL VARBC_PRED_TO3 (KDLEN,ILEN,  &
        & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
        & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG),ZLS5, ZCI5, ZTCC5, &
        & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)
      DEALLOCATE(ZAUX1,ZAUX2,ZAUX3)
      DEALLOCATE(ZCLW15,ZCIW15,ZCC15)
      DEALLOCATE(ZT15)

    ENDIF

    !*          4.5.9.b Cloud optical depth
  ELSEIF(CLV(JVNM) =='COD') THEN
    CALL COD_OP(KDLEN,ILEN,IMXCOUNT,ZQF5, ZTF5, ZPRESH5, ZPRESF5, ZLS5,ZCLWF5,ZCIWF5,ZXPP,ZTAUC)

    !*          4.5.9.c Ratio fine mode to total aerosol optical depth at 0.55 microns
    ! BEN - for now no operator
  ELSEIF(CLV(JVNM) =='RAO') THEN

    CALL RAO_OP(KDLEN,ILEN,IMXCOUNT,ZQF5, ZTF5, ZPRESH5, ZPRESF5, YLGEMSPROF5, ZXPP)

!*          4.5.9c Variational bias correction for fine mode AOD (RAO)
!
!BEN - Add variational bias correction for fine model aerosol.
! Use TO3 template, but without solar elevation as bias predictor (set it to RMDI).
! For now bias model for aerosol consists only of a global constant.

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) &
           & ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI
      ZTCC5(:)  = RMDI

      CALL VARBC_PRED_TO3 (KDLEN,ILEN,  &
        & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
        & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZLS5, ZCI5, ZTCC5, &
        & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)
    ENDIF

    !*          4.5.9.d Aerosol reflectance (multi-channel)
  ELSEIF(CLV(JVNM) =='RFA') THEN

    ! BEN - for now do not call the operator
    ZXPP(:,:,1) = 0.0_JPRB

!    ! For now define ZSOLANG5, ZVIEANG5 and ZDIFFANG5 here - in the future they have to come from ODB!!!

!    ZSOLANG5(:) = 0.2
!    ZVIEANG5(:) = 0.3
!    ZDIFFANG5(:) = ACOS(-1.0)/2.

!    CALL AER_REFL_OP( KDLEN  , ILEN  , IMXCOUNT, ZQF5, ZTF5, ZPRESH5, ZPRESF5, YLGEMSPROF5, &
!     &   ZSOLANG5, ZVIEANG5, ZDIFFANG5, &
!     &   ZXPP )

    !*          4.5.9.e Aerosol optical depth (multi-channel)
  ELSEIF(CLV(JVNM) =='ODA') THEN
    ZXPP(:,:,1) = 0.0_JPRB

    !*          4.5.9.f Aerosol lidar backscattering
  ELSEIF(CLV(JVNM) =='LBS') THEN 
 
! BEN - For now it only works with SINGLE AEROSOL CV abort if otherwise
   IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOP: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOP: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ELSE
! Initialize model equivalent of observations to RMDI
      ZXPP(:,:,1) = RMDI

! BEN - Check that IMXBDY is not greater than NAELID
      IF(IMXBDY > NAELID) THEN
       WRITE(NULOUT,*) 'HOP: IMXBDY = ', IMXBDY, ' NAELID = ', NAELID
       CALL ABOR1('HOP: IMXBDY > NAELID')
      ENDIF

      DO JLEN=1,ILEN  ! Loop over horizontal points

! Only use levels with no missing data
        IMXCNTLID=ICOUNT(JLEN)

        ICNTXLID(1) = ICOUNT(JLEN)

        ALLOCATE(ZPRESLID(IMXCNTLID))
        ZPRESLID(1:IMXCNTLID)= ZLIDPRES(JLEN,1:IMXCNTLID)

! BEN - interpolate model inputs to the lidar pressure levels (height to pressure conversion in hretr.F90)
! Interpolate Geopotential
      IDFS=2
      ALLOCATE(ZGAUX(1,IMXCNTLID,IDFS))
      ALLOCATE(ZGEOPLID5(1,IMXCNTLID))

      CALL PPOBSA(1,1,IMXCNTLID,'Z',IOBSTYPE,ICNTXLID,&
       & NFLEVG,NPPM,&
       & ZPRESLID,ZOROG5(JLEN),&
       & ZPRESH5(JLEN,:),ZPRESF5(JLEN,:),ZPXP5(JLEN,:,:),ZPXPD5(JLEN,:,:),&
       & ZUF5(JLEN,:),ZVF5(JLEN,:),ZTF5(JLEN,:),ZQF5(JLEN,:),ZO3F5(JLEN,:),&
       & ZCLWF5(JLEN,:),ZCIWF5(JLEN,:),ZCCF5(JLEN,:),ZTSTAR5(JLEN),ZT05(JLEN),&
       & ZXYB5(JLEN,:,YYTXYB%M_LNPR),ZXYB5(JLEN,:,YYTXYB%M_ALPH),&
       & IDFS,ZGAUX)

! Save geopotential to lidar-specific geopotential array
       ZGEOPLID5(:,:) = ZGAUX(:,:,1)

      DEALLOCATE(ZGAUX)

      IDFS=6
      ALLOCATE(ZTQOPP5(1,IMXCNTLID,IDFS))
      ALLOCATE(ZCO2LID5(1,IMXCNTLID))
      ALLOCATE(ZNO2LID5(1,IMXCNTLID))
      ALLOCATE(ZLISIS5(1,NWLID,0:IMXCNTLID))
      ALLOCATE(ZLISIT5(1,NWLID,0:IMXCNTLID))

! Interpolate TPQ and GEMS profiles

      CALL PPOBSA(1,1,IMXCNTLID,'TV1',IOBSTYPE,ICNTXLID,&
       & NFLEVG,NPPM,&
       & ZPRESLID,ZOROG5(JLEN),&
       & ZPRESH5(JLEN,:),ZPRESF5(JLEN,:),ZPXP5(JLEN,:,:),ZPXPD5(JLEN,:,:),&
       & ZUF5(JLEN,:),ZVF5(JLEN,:),ZTF5(JLEN,:),ZQF5(JLEN,:),ZO3F5(JLEN,:),&
       & ZCLWF5(JLEN,:),ZCIWF5(JLEN,:),ZCCF5(JLEN,:),ZTSTAR5(JLEN),ZT05(JLEN),&
       & ZXYB5(JLEN,:,YYTXYB%M_LNPR),ZXYB5(JLEN,:,YYTXYB%M_ALPH),&
       & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5(JLEN,:))

      ZNO2LID5(1,:) = 0.0_JPRB
! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg

! BEN - now call the lidar operator
      CALL AER_LIDSIMOP ( 1, 1, IMXCNTLID, IDFS, ZPRESLID,  &
  &                     ZCO2LID5, ZNO2LID5, ZGEOPLID5, ZTQOPP5  ,YLGEMSPROF5(JLEN,:), &
  &                     ZLISIS5, ZLISIT5)

! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.true. ! true if lidar data are from satellite, false if from ground-based stations

      IF(LLIDSAT) THEN
        ZXPP(JLEN,1:IMXCNTLID,1) = ZLISIT5(1,2,1:IMXCNTLID) ! 2 corresponds to 532 nm -
                                                              !again this info will have to come from ODB
      ELSE
        ZXPP(JLEN,1:IMXCNTLID,1) = ZLISIS5(1,2,1:IMXCNTLID)
      ENDIF

      DEALLOCATE(ZTQOPP5,ZCO2LID5,ZNO2LID5)
      DEALLOCATE(ZGEOPLID5)
      DEALLOCATE(ZLISIS5,ZLISIT5)
      DEALLOCATE(ZPRESLID)

    ENDDO ! End loop over horizontal points

! BEN - Variational bias correction for LBS

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),&
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) &
           & ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI ! Solar elevation not used for LBS VARBC
      ZTCC5(:)  = RMDI ! For now total cloud cover is only used for total aod
     CALL VARBC_PRED_TO3 (KDLEN,ILEN,  &
        & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
        & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZLS5, ZCI5,ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)
    ENDIF !endif on VARBC for LBS

  ENDIF !BEN On AER DUAL CV

    !*           4.5.10  Limb radiances
  ELSEIF (CLV(JVNM) =='LRA') THEN

    IF (KHORIZ == 1) THEN

      CALL RTL_HOP_1D(KDLEN,ILEN,IMXCOUNT,ICOUNT,IOBSTYPE,         &
       & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,ZOROG5,             &
       & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,   &
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
       & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
       & ZXPP)

    ELSE

      DO IHORIZ=1,KHORIZ
        ZALPH5_2D(:,:,IHORIZ)=ZXYB5_2D(:,:,YYTXYB%M_ALPH,IHORIZ)
        ZLNPR5_2D(:,:,IHORIZ)=ZXYB5_2D(:,:,YYTXYB%M_LNPR,IHORIZ)
      ENDDO

      CALL RTL_HOP_2D(KDLEN,ILEN,KHORIZ,IMXCOUNT,ICOUNT,IOBSTYPE,  &
       & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,ZOROG5_2D,          &
       & ZPRESH5_2D,ZPRESF5_2D,ZPXP5_2D,ZPXPD5_2D,ZUF5_2D,ZVF5_2D, &
       & ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,    &
       & ZTSTAR5_2D,ZT05_2D,&
       & ZLNPR5_2D,ZALPH5_2D,&
       & ZXPP)

    ENDIF

    !*           4.5.11  Greenhouse gases (GHG) operator
  ELSEIF(ANY(LLGHG)) THEN

    !*          4.5.11b GEMS operators using averaging kernels
    IF (LL_AK) THEN

      IF (LL_GOSAT .AND. (CLV(JVNM) =='CO2') .AND. L_ACOS_CO2) THEN
        CALL ACOS_AK_OP(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZAPTC,ZPAK,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
         & YLGEMSPROF5,IDF,ZXPP)
      ELSE
        CALL GHG_AK_OP(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
         & YLGEMSPROF5,IDF,ZXPP)
      ENDIF

      !*          4.5.11c GHG operators without averaging kernels
    ELSE

      !*          Mean Total Column CO2 Mixing Ratio
      IF(CLV(JVNM) =='CO2') THEN

        ZSOLEL(1:ILEN)  = SATHDR(1:ILEN,MDBRESATSOE)
        CALL CO2_TCMR(KDLEN,ILEN,IMXCOUNT,ICOUNT,ZPRESH5, ZPRESF5, ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

      !*          Mean Total Column CH4 Mixing Ratio
      IF(CLV(JVNM) =='CH4') THEN

        ZSOLEL(1:ILEN)  = SATHDR(1:ILEN,MDBRESATSOE)
        CALL CH4_TCMR(KDLEN,ILEN,IMXCOUNT,ICOUNT,ZPRESH5, ZPRESF5, ZSOLEL, YLGEMSPROF5, ZXPP, ZCH4COR)
        SATHDR(1:ILEN,MDB_CH4COR_AT_RESAT) = ZCH4COR(1:ILEN,1)

      ENDIF
    ENDIF

    !*          4.5.12d Variational bias correction for GHG

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
            IF (LL_AK) THEN
              ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
            ELSE
              ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) &
             &          - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
            ENDIF
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, ILEN
        ZZLAT   = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZZLON   = ROBHDR(JOBS,MDBLON) * RDEGREES
        IOBDATE = ROBHDR(JOBS,MDBDAT)
        IYEAR   = IOBDATE/10000
        IMONTH  = IOBDATE/100 - IYEAR*100
        IDAY    = IOBDATE - (IYEAR*10000+IMONTH*100)
        IOBTIME = ROBHDR(JOBS,MDBETM)
        IHOUR   = IOBTIME/10000
        CALL DIURNAL ( IMONTH, IDAY, IHOUR, ZZLAT, ZZLON, ZSOLAR(JOBS))
      ENDDO

      ZTCC5(:)=RMDI ! Total cloud cover not used in GHG VARBC

      CALL VARBC_PRED_TO3 (KDLEN,ILEN,  &
          & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
          & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG),ZLS5, ZCI5, ZTCC5, &
          & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)

    ENDIF

    !*           4.5.12  CHEM operator
  ELSEIF(ANY(LLCHEM) ) THEN

    IF (LL_ISAC) THEN
    !*          4.5.12b CHEM mixing ratio

      CALL ISAC_GRG(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
             & ZVPOBS,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
             & YLGEMSPROF5,IDF,ZXPP)

    ELSE
      !*          4.5.12c CHEM columns
    IF (LL_AK) THEN
      !*          4.5.12c1 GEMS operators using averaging kernels

      IF(LL_MOPITT) THEN
        CALL MOPITT_AK_OP(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
         & YLGEMSPROF5,IDF,ZXPP)
      ELSE
        CALL GRG_AK_OP(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
         & YLGEMSPROF5,IDF,ZXPP)
      ENDIF

    ELSE
      !*          4.5.12c2 CHEM operators without averaging kernels

      CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT, &
       & NFLEVG,NPPM, &
       & ZVPOBS,&
       & ZOROG5,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
       & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
       & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
       & IDF,ZXPP,&
       & YDGEMSPROF5=YLGEMSPROF5)

      IF(LL_LAYER) THEN
        CALL PPOBSA(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT, &
         & NFLEVG,NPPM, &
         & ZVPOBS_L,ZOROG5,&
         & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
         & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
         & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
         & IDF-1,ZXPP(1,1,2),YDGEMSPROF5=YLGEMSPROF5)
      ENDIF
  
    ENDIF

    !*          4.5.12d Variational bias correction for CHEM

    IF (LVARBC) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
       & ZSOLAR(ILEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
            IF (LL_AK) THEN
              ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
            ELSE
              ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) &
             &          - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
            ENDIF
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, ILEN
        ZZLAT   = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZZLON   = ROBHDR(JOBS,MDBLON) * RDEGREES
        IOBDATE = ROBHDR(JOBS,MDBDAT)
        IYEAR   = IOBDATE/10000
        IMONTH  = IOBDATE/100 - IYEAR*100
        IDAY    = IOBDATE - (IYEAR*10000+IMONTH*100)
        IOBTIME = ROBHDR(JOBS,MDBETM)
        IHOUR   = IOBTIME/10000
        CALL DIURNAL ( IMONTH, IDAY, IHOUR, ZZLAT, ZZLON, ZSOLAR(JOBS))
      ENDDO

      ZTCC5(:)=RMDI !total cloud cover not used in CHEM VARBC

      CALL VARBC_PRED_TO3 (KDLEN,ILEN,  &
        & ZPRESF5, ZGEOPF5(:,1:NFLEVG),ZTS5,ZTF5(:,NFLEVG),ZSOLAR, &
        & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZLS5, ZCI5, ZTCC5, &
        & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
      IF (.NOT. LMONITOR_OBSTATFC) THEN
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)
    ENDIF
    ENDIF

    !*           4.5.13  ASCAT Soil Moisture
  ELSEIF(CLV(JVNM) == 'SM ') THEN
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,ILEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        ! nullify soil moisture if Temperature is below 0 or snow is present
        ! under these conditions soil moisture is not correct
        IF ((ZTF5(JOBS,1) > 273.15).AND.(ZSN5(JOBS) < 0.1)) then
          !ZXPP(JOBS,JNLV,1)=ZWS5(JOBS)
          ZXPP(JOBS,JNLV,1)=MAX(1.E-10_JPRB,ZWS5(JOBS))
        ELSE
          ZXPP(JOBS,JNLV,1)=RMDI
        ENDIF
      ENDDO
    ENDDO

!*          4.5.14 Case of ground-based radar rain 
  ELSEIF(CLV(JVNM) == 'LRR' .AND. LL_GBRAD) THEN
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,ILEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (GBRAD_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_RRVALUE)
        ELSE
          ZXPP(JOBS,JNLV,1)=RMDI
        ENDIF
      ENDDO
    ENDDO

    !*  Variational bias correction for ground-based radar precipitation

    IF (LVARBC .AND. LBC_GBRAD) THEN
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1), &
             & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=0
      ZOMF(:,:)=RMDI
      ZPRECFG(:)=RMDI
      ZPRECOBS(:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (LIFSTRAJ) THEN
            IF (ZXPP(JOBS,JNLV,1) /= RMDI) ZPRECFG(JOBS) = ZXPP(JOBS,JNLV,1)
          ELSE
            IF (ROBODY(IBODY,MDBVAR) /= RMDI .AND. ROBODY(IBODY,MDBIFC1(NUPTRA+1)) /= RMDI) THEN
              ZPRECFG(JOBS) = ROBODY(IBODY,MDBVAR) - ROBODY(IBODY,MDBIFC1(NUPTRA+1)) &
                          & - ROBODY(IBODY,MDBTORB)
            ENDIF
          ENDIF
          ZPRECOBS(JOBS)=ROBODY(IBODY,MDBVAR)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_GBRAD (KDLEN, ILEN,  &
       & ZPRECFG, ZPRECOBS, &
       & JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)
  
      CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, &
       & JPMXNPRED, ZXPRED, ZXPPB(:,:,1))

      CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, ILEN, ZOMF)
  
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,ILEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB,ZOMF,IXVARBC)
    ENDIF

!*          4.5.15 Case of rain gauge data
  ELSEIF(CLV(JVNM) == 'LRR' .AND. LL_RAINGG) THEN
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,ILEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (RAINGG_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_RRVALUE)
        ELSE
          ZXPP(JOBS,JNLV,1)=RMDI
        ENDIF
      ENDDO
    ENDDO

  ENDIF

  !*          4.6   Transfer PP-values (i.e. the model equivalents of
  !*                the observations) to their location in ZHOFX

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,ILEN
      IF(JNLV > ICOUNT(JOBS)) CYCLE
      IBDY=IPNLV(JOBS,JNLV)

      IF(LL_WIND) THEN
        ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
        ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
        IVAR( JOBS,IBDY+1)=IVAR(JOBS,IBDY)
      ELSEIF(LL_SPEED) THEN
        ZSPEED5=SQRT(ZXPP(JOBS,JNLV,1)**2+ZXPP(JOBS,JNLV,2)**2)
        ZHOFX(JOBS,IBDY)=MAX(ZSPEED5,1.E-10_JPRB)
      ELSEIF(LL_HLS) THEN
        ! Horizontal line-of-sight wind operator
        ! Used for Aeolus Doppler Wind Lidar
        IBODY = MLNKH2B(JOBS)+(IBDY-1)
        ZAZIM=SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
        Zsin_azim=SIN(ZAZIM)
        Zcos_azim=COS(ZAZIM)
        ZHLS=-ZXPP(JOBS,JNLV,1)*Zsin_azim-ZXPP(JOBS,JNLV,2)*Zcos_azim
        ZHOFX(JOBS,IBDY)=ZHLS

        ! Fill in the Aeolus L2C product information
        IF (NUPTRA == 0) THEN  !first trajectory
          SATHDR(JOBS,MDB_U_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
          SATHDR(JOBS,MDB_V_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
          SATHDR(JOBS,MDB_HLOS_FG_AT_AEOLUS_L2C)=ZHLS !HLOS
        ENDIF

        IF (NUPTRA == MUPTRA) THEN  !final trajectory
          SATHDR(JOBS,MDB_U_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
          SATHDR(JOBS,MDB_V_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
          SATHDR(JOBS,MDB_HLOS_AN_AT_AEOLUS_L2C)=ZHLS !HLOS
        ENDIF

      ELSEIF(LL_LAYER) THEN
        ZHOFX(JOBS,IBDY)=ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1) &
         & +ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2)
      ELSE
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDIF
! Modify simulated reflectivity if simulation below threshold (in case of signal below the noise)
      IF (CLV(JVNM) == 'RFL') THEN
       IBODY = MLNKH2B(JOBS)+(IBDY-1)
       ZOBSV = ROBODY (IBODY,MDBVAR)

       IF ( (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) == 0 ) .AND. (ZHOFX(JOBS,IBDY)<ZOBSV) ) THEN
         ZHOFX(JOBS,IBDY) = ZOBSV
       ENDIF
      ENDIF

    ENDDO
  ENDDO

  !*          4.7   CANARI CALLS CALVER

  IF(LCANARI) THEN
    IF(CLV(JVNM) == 'U'  .OR. CLV(JVNM) == 'T'  .OR. CLV(JVNM) == 'H'  .OR.&
     & CLV(JVNM) == 'U10'.OR. CLV(JVNM) == 'T2' .OR. CLV(JVNM) == 'H2' .OR.&
     & CLV(JVNM) == 'Z'  .OR. CLV(JVNM) == 'TS' .OR. CLV(JVNM) == 'SN' .OR.&
     & CLV(JVNM) == 'RR' .OR. CLV(JVNM) == 'Q'  .OR. CLV(JVNM) == 'PWC' ) THEN

      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
       & ICOUNT,ZPRESF5,MDBFGE,YDGOM)

    ENDIF
  ENDIF

  IF ( LCANARI .OR. LMFSCREEN ) THEN
    IF(CLV(JVNM) == 'DZ' ) THEN
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
       & ICOUNT,ZPRESF5,MDBFGE,YDGOM)
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS_L,&
       & ICOUNT,ZPRESF5,MDBRBOE,YDGOM)
    ENDIF
  ENDIF

  !*          4.8   DEALLOCATE

  DEALLOCATE(ZXPP_2D,ZXPP,ZVPOBS,ZVPOBS_L,ZORDIF,ZTAUC)
  DEALLOCATE(ZCH4COR)
  IF(LL_RAD_OP) DEALLOCATE(ZEM5)
  IF(LLREO3) THEN 
    DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)
    IF (LL_GOSAT .AND. L_ACOS_CO2) DEALLOCATE(ZPRIOR_TC,ZAPTC)
  ENDIF  
  IF(LMFSCREEN) DEALLOCATE(ZXPPE1,ZXPPE2,ZXPPE3,IXPPE1,LLXPPE1,LLXPPE2)

ENDDO VNM_LOOP

IF (LIFSTRAJ .AND. LVARBC .AND. .NOT. LL_MWAVE) THEN
  CALL VARBC_ACCUM_STATS ( ZXPRED, IXVARBC_GLOBAL, JPMXNPRED, ILEN, IMXBDY )
  LL_VARBC_PRED_DONE=.TRUE.
ENDIF

IF (.NOT. LL_VARBC_PRED_DONE) THEN
!$OMP ORDERED
      ICC=ICC+1
!$OMP END ORDERED
ENDIF

IF(LVARBC) DEALLOCATE(ZXPRED,IXVARBC_GLOBAL)
IF(LLREO3) DEALLOCATE(ZSOLEL)
IF(LLREO3) DEALLOCATE(ZPRES_AK,ZWEIGHT_AK,ZPRIOR_AK,INAK)

IF (PRESENT(PHOFX)) THEN
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IF (JBODY>ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      PHOFX(IBODY)=ZHOFX(JOBS,JBODY)
    ENDDO
  ENDDO
ENDIF

IF(LLOOPS)THEN
  CALL PUTDB('HOP', NUPTRA, IRET, INFO, 0, ZINFO, 0)
  IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)
  RETURN
ENDIF

! 4.9 Calculate situation-dependent observation errors for AMSU-A channels 5 - 8
!     and screen for high observation errors over land

IF(LECMWF .AND. LSCREEN .AND. LLRAD1C .AND. ISENSOR == INST_ID_AMSUA)THEN
  ALLOCATE(ZOBS_VEC(IMXBDY))
  DO JOBS = 1,ILEN

    ZOBS_VEC(:) = RMDI

    DO JBODY=1,IMXBDY
      IF (JBODY>ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IF(ROBODY(IBODY,MDBVNM) /= NVNUMB(50)) CYCLE
      ICHAN=NINT(ROBODY(IBODY,MDBPPP))  ! Channel number
      IF (ICHAN <= IMXBDY) ZOBS_VEC(ICHAN) = ROBODY(IBODY,MDBVAR)
    ENDDO

    IF(ZLS5(JOBS) < 0.01_JPRB .AND. ZCI5(JOBS) < 0.01_JPRB .AND. &
     & MSENSOR_CHANCOUNT(ISENSOR) <= IMXBDY)THEN
      ZMWAVE_LWP = MWAVE_LWP(MSENSOR_CHANCOUNT(ISENSOR), &
        & ZOBS_VEC(1:MSENSOR_CHANCOUNT(ISENSOR)), ZZEANG(JOBS), ISENSOR, .FALSE., .FALSE.)
    ELSE
      ZMWAVE_LWP = RMDI
    ENDIF

    DO JBODY=1,IMXBDY
      IF (JBODY>ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IF(ROBODY(IBODY,MDBVNM) /= NVNUMB(50)) CYCLE
      ICHAN=NINT(ROBODY(IBODY,MDBPPP))  ! Channel number

      ! calculate situation-dependent observation error terms for channels 5 - 8 and combine with noise terms
        ! noise terms have been read from files for channels 5 - 13 in surad.F90 
      CALL MW_CLEARSKY_OBERROR_CALC(ICHAN, SATGRP_TABLE(IGRP)%iobserr_ix, &
        & ZLS5(JOBS),ZCI5(JOBS),ZTS5(JOBS),ZMWAVE_LWP, SATBODY(IBODY,MDB_TAUSFC), ROBHDR(JOBS,MDB_SNOW_DEPTH), &
        & ZERR_FINAL,ZERR_SIT)

      ROBODY(IBODY,MDBOER) = ZERR_FINAL
      ROBODY(IBODY,MDBFOE) = ROBODY(IBODY,MDBOER)

      ! screen for high observation errors over land (as a pseudo orography screen)
      ! if the situation-dependent term is large then do not use
      IF(ZCI5(JOBS) < 0.01_JPRB .AND. ZLS5(JOBS) >= 0.01_JPRB) THEN
        IF(ICHAN == 5 .AND. ZERR_SIT /= RMDI .AND. ZERR_SIT >= 0.25_JPRB) THEN           
          ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%OBS_ERROR2BIG)
        ELSEIF(ICHAN == 6 .AND. ZERR_SIT /= RMDI .AND. ZERR_SIT >= 0.20_JPRB) THEN
          ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%OBS_ERROR2BIG)
        ENDIF
      ENDIF

    ENDDO

  ENDDO
  DEALLOCATE(ZOBS_VEC)
ENDIF

!     ------------------------------------------------------------------
!*       5.       Departures (obs-model)
!                 ----------------------

IF(IOBSTYPE == NAIREP .OR. IOBSTYPE == NISAC) THEN
  CALL HDEPART(KDLEN,ILEN,KDBDY,IMXBDY,IOBSTYPE,ICMBDY,IVNMRQ,ZHOFX)
ELSE
  CALL HDEPART(KDLEN,ILEN,KDBDY,IMXBDY,ICDTYP_TOVS,ICMBDY,IVNMRQ,ZHOFX)
ENDIF

!*          5.1   In verification mode vi only want Jo for active data

IF (NUPTRA==NRESUPD.OR.LTWINEXP) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IDSTA_ACTIVE=IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDACBP, NCMDACOC)
      IF(IDSTA_ACTIVE /= 1) ZHOFX(JOBS,JBODY)=RMDI
    ENDDO
  ENDDO
ENDIF

!*           5.2  Mode based var bias correction

IF ( LL_MODE .AND. (.NOT. LSCREEN) ) THEN
  ICOUNT(:)=0
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IF(IVNMRQ(JOBS,JBODY) == NVNUMB(50)) THEN  !BT count
        ICOUNT(JOBS)=ICOUNT(JOBS)+1
      ENDIF
    ENDDO
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(1:ILEN))

  ALLOCATE( ZOMF(KDLEN,IMXBDY),IXVARBC(KDLEN,IMXBDY))
  ALLOCATE( ZBIAS_WK(KDLEN,IMXBDY) )
  IXVARBC(:,:)=0
  ZOMF(:,:)=RMDI
  ZBIAS_WK(:,:)=RMDI
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IIVNM=IVNMRQ(JOBS,JBODY)
      IF( IIVNM /= NVNUMB(50) ) CYCLE
      IF(JBODY > ICMBDY(JOBS) .OR. JBODY > ICOUNT(JOBS) ) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IF (ZXPPC(JOBS,JBODY,1) == RMDI .OR. ROBODY(IBODY,MDBVAR) == RMDI  &
       & .OR. ZXPPC(JOBS,JBODY,1) <= 0.5 ) THEN
        ZOMF(JOBS,JBODY) = RMDI
      ELSE
        ZOMF(JOBS,JBODY) = ROBODY(IBODY,MDBVAR) - ZXPPC(JOBS,JBODY,1)         
        ZBIAS_WK(JOBS,JBODY)=ROBODY(IBODY,MDBTORB)
      ENDIF
      IXVARBC(JOBS,JBODY) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
    ENDDO
  ENDDO
  DO JBODY=1,IMXBDY
    DO JOBS = 1,ILEN
      IIVNM=IVNMRQ(JOBS,JBODY)
      IF( IIVNM /= NVNUMB(50)) CYCLE
      IF(JBODY > ICMBDY(JOBS) .OR. JBODY > ICOUNT(JOBS) ) CYCLE
      IF (ZHOFX(JOBS,JBODY) == RMDI .OR. ZOMF(JOBS,JBODY) == RMDI ) CYCLE 
      ix = IXVARBC(JOBS,JBODY)
      IF (ix == 0) CYCLE
      IF( YVARBC(ix)%llmode ) THEN 
        ZWPD_MODE(:) = 0.0_JPRB
        IF ( SUM(yvarbc(ix)%nhstfgdep(:)) /= 0 ) THEN
          ibin_max = maxval( yvarbc(ix)%nhstfgdep(:) )
          imax_loc = maxloc( yvarbc(ix)%nhstfgdep(:), dim=1 )
          imax_dist = imax_loc
          if (imax_dist > NHSTBINS/2)imax_dist = NHSTBINS - imax_dist
          ibinx=imax_dist - 1
          if (ibinx < 0) ibinx = 0
          ihist_sum=SUM(yvarbc(ix)%nhstfgdep(imax_loc-ibinx:imax_loc+ibinx))
          if ( imax_dist > 2 .AND. ihist_sum /= 0  ) then
            ZWPD_MODE(imax_loc) = REAL(ibin_max)/REAL(ihist_sum)
            DO JHIST = 1, imax_dist - 1
              if(JHIST <= ibinx )then
                 I_nhist_avg_r = yvarbc(ix)%nhstfgdep(imax_loc + JHIST)
                 I_nhist_avg_l = yvarbc(ix)%nhstfgdep(imax_loc - JHIST)
              else
                I_nhist_avg_r = 0
                I_nhist_avg_l = 0
              endif
              ZWPD_MODE(imax_loc + JHIST) = REAL(I_nhist_avg_l)/REAL(ihist_sum)
              ZWPD_MODE(imax_loc - JHIST) = REAL(I_nhist_avg_r)/REAL(ihist_sum)
            ENDDO
          endif
        ENDIF
        IF ( ABS(ZOMF(JOBS,JBODY)) < YVARBC(ix)%DFGDEP) THEN
          ib = NINT(REAL(NHSTBINS)*(0.5 + ZOMF(JOBS,JBODY)/YVARBC(ix)%DFGDEP))
          ibd = NINT(REAL(NHSTBINS)*(ZBIAS_WK(JOBS,JBODY)/     &
          &                               YVARBC(ix)%DFGDEP))
        ELSE
          ib=0
        ENDIF

        IF ( ((ib>1).AND.(ib<NHSTBINS)) .AND.   &
        &    ((ib+ibd)>(imax_loc-ibinx).AND.(ib+ibd)<(imax_loc+ibinx)) .AND. &
        &     ZWPD_MODE(ib+ibd) >= 0.0_JPRB ) THEN
           zwpd = ZWPD_MODE(ib + ibd) * REAL(yvarbc(ix)%ncount)
           zwpd = SQRT(zwpd)
         ELSE
           zwpd =  0.0_JPRB
         ENDIF
         ZHOFX(JOBS,JBODY) = ZHOFX(JOBS,JBODY) * zwpd
      ENDIF
    ENDDO
  ENDDO
  DEALLOCATE(ZOMF, ZBIAS_WK, IXVARBC, ZXPPC)
  DEALLOCATE(ZOMF, ZBIAS_WK, ZXPPC)
ENDIF

IF ( .NOT.LCANARI ) THEN
  DO JOBS = 1,ILEN
    IOBDATE= ROBHDR(JOBS,MDBDAT)
    IOBTIME= ROBHDR(JOBS,MDBETM)
    CALL TIMDIF(IOBDATE,IOBTIME,ZTIME)
    ZRELTIME(JOBS) = (ZTIME-ZLEFTTM)/(ZRIGHTM-ZLEFTTM)
  ENDDO
ENDIF

!*           5.3  Archive bias correction used in FG
IF(LSCREEN) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,ILEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      ROBODY(IBODY,MDB_BIASCORR_FG_AT_BODY) = ROBODY(IBODY,MDBTORB)
    ENDDO
  ENDDO
ENDIF

IF(LSCREEN .AND. LLRAD1C)THEN
  IF(     ISENSOR == INST_ID_AMSUA .OR. ISENSOR == INST_ID_ATMS &
   & .OR. ISENSOR == INST_ID_AMSUB .OR. ISENSOR == INST_ID_MHS  &
   & .OR. ISENSOR == INST_ID_MWTS  .OR. ISENSOR == INST_ID_MWHS &
   & .OR. ISENSOR == INST_ID_MWTS2 .OR. ISENSOR == INST_ID_SSMIS &
   & .OR. ISENSOR == INST_ID_SAPHIR) THEN
    DO JOBS = 1,ILEN
      CALL MW_CLEARSKY_SCREEN(JOBS,ISENSOR,ZZEANG(JOBS),       &
                                 &  ZLAT(JOBS),ZLS5(JOBS),ZCI5(JOBS),ZTS5(JOBS))
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       6.       Cost function
!                 -------------

!*           6.1  Cost-function, with or without VarQC.

ISCAN=1
IF(.NOT.LCANARI) CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
 & IVAR,IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,ISCAN)


!     ------------------------------------------------------------------
!*       7.       Update ODB
!                 ----------

IF (LENKF .AND. NUPTRA == 1) THEN
  IMLNKH2B_SAV(1:ILEN) = MLNKH2B(1:ILEN)
ENDIF
IF (LCANARI) THEN
  CALL PUTDB('HOP_CA', 0, IRET, INFO, 0, ZINFO, 0)
ELSE
  CALL PUTDB('HOP', NUPTRA, IRET, INFO, 0, ZINFO, 0)
ENDIF

IF (LENKF .AND. NUPTRA == 1) THEN
  
  CALL GETDB('UPDATE_HPRIOR', 0, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)
  DO JOBS=1, IRET
    ROBODY(JOBS,MDB_HPRIOR_AT_ENKF(NENSFNB))= &
   &  ROBODY(JOBS, MDBVAR) - ROBODY(JOBS, MDBOMN)
  ENDDO
  CALL PUTDB('UPDATE_HPRIOR', 0, IRET, INFO, 0, ZINFO, 0)
ENDIF

IF (LMONITOR_OBSTATFC) THEN
  IF (NUPTRA_RANGE<1 .OR. NUPTRA_RANGE>JPMXFCDIAG) CALL ABOR1('HOP: NUPTRA_RANGE OUT OF RANGE')  
  CALL APPEND_NUM(CL_OBSTATFC, 'OBSTATFC_', NUPTRA_RANGE)
  CALL GETDB(CL_OBSTATFC, 0, IRET, INFO, 0, ZINFO, 0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)
  DO JOBS=1, IRET
    ROBODY(JOBS,MDB_FC_DEPAR_AT_FCDIAG_BODY(NUPTRA_RANGE))=ROBODY(JOBS,MDBOMN)
  ENDDO
  CALL PUTDB(CL_OBSTATFC, 0, IRET, INFO, 0, ZINFO, 0)   
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HOP
