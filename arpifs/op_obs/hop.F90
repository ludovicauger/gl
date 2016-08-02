SUBROUTINE HOP(YDGP5,YDODB,YDVARBC,YDSET,PHOFX,PBIAS,PNDBIAS,YDPHY,YDGP_TL,YDGP_AD,PHOFX_FLAT,NOTVAR,YDHOP_RESULTS)

!**** *HOP* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, UPPERAIR, SURFACEO and SATEM

!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : Layer-mean operator for AMV/SATOBs  
!     A. Dethof       02/07/02 : Disable layer check for PWC from ozone bufr
!     D. Dee          03/10/22 : Variational bias correction
!     E. Andersson    04/11/02 : Introduce ground-based GPS
!     S. Healy        04/10/27 : Add call for GPSRO operator 
!     C. Payan        04/06/23 : use of MDBALT for fixing land/sea flag for AMV
!     P.Burton        14/10/04 : Added YDSET%ID arg to radtrb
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
!     E. Wattrelot  2010/05/25 : Modify PHOFX if value below the radar's noise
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
!     A. Geer       16 Apr 2015 Pre-OOPS cleaning and restructuring
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer       27 Jul 2015 More OOPS cleaning: YDVARBC, extracted obsop_composition
!     P. Lean       21 Aug 2015 Introduce new ODB view objects
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     A. Geer       02-Oct-2015 Conventional data removed and obsop_conv created; other obsops too.
!     A. Geer       08-Oct-2015 Move out all "non-HOP" things like departure and Jo calculation
!     T. Montmerle  20 Oct 2015 New versions of HOPTL and HOPAD based on A. Geer's new HOP
!     A. Geer       08-Dec-2015 Combine TL and adjoint into an all-purpose HOP
!     P. Lean       19 Sep 2015 Make use of new odb interface features
!     A. Geer       11-Apr-2016 Improved results output for hop_driver offline test harness + its TL
!     P. Lean       14 Apr 2016 Further updates to odb interface and argument list cleaning
!     N. Bormann     1 Aug 2016 CVarBC
!     -------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB, JPRD
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
<<<<<<< HEAD
USE YOMVAR   , ONLY : NUPTRA, LVARBC, MUPTRA, LMONITOR_OBSTATFC
<<<<<<< HEAD
USE YOMCT0   , ONLY : LCANARI, LSCREEN, L_OOPS, LECMWF
=======
USE YOMCT0   , ONLY : LCANARI, LSCREEN
=======
USE PARCMA   , ONLY : JPMXVAR, JPMX_AK, JPMXFCDIAG
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDIMO  , ONLY : NPNAV
USE YOMDPHY  , ONLY : YRDPHY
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
>>>>>>> modifs pour assim globale surfex
>>>>>>> modifs pour assim globale surfex
USE YOMCST   , ONLY : RG
USE YOMCOCTP , ONLY : NTEMP, NSSMI, NAIREP, NGBRAD
USE YOMDB
USE YOMLUN   , ONLY : NULERR 
USE YOMANCS  , ONLY : NMDI, RMDI 
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS,IH
USE VARNO_MODULE, ONLY : VARNO
USE VARBC_CLASS, ONLY : CLASS_VARBC
#ifdef __INTEL_COMPILER
USE DBASE_MOD
#else
USE DBASE_MOD, ONLY : DBASE
#endif
USE DBASE_VIEW_MOD, ONLY : DBASE_VIEW
USE LL_MOD,         ONLY : LL
USE VARBC_PRED, ONLY : TYPE_VARBC_PRED
USE YOEPHY   , ONLY : YREPHY ! AJGDB not OOPS compliant - simplest solution may be just not to check LEGBRAD
USE YOMSATS  , ONLY : SATGRP_TABLE
USE OBSOP_SETS, ONLY : TYPE_SET_INFO
USE YOMHOP_RESULTS, ONLY : THOP_RESULTS
USE VARNO_MODULE  , ONLY : NVNUMAX
USE YOMPHY   , ONLY : TPHY
!     -------------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YDGP5 ! Model trajectory
CLASS(DBASE),        INTENT(INOUT) :: YDODB ! Observation database object
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC ! Access to VarBC
TYPE(TYPE_SET_INFO),INTENT(IN) :: YDSET     ! Information on this set of NDLEN observations
REAL(KIND=JPRB),INTENT(INOUT) :: PHOFX(YDGP5%NDLEN,YDSET%MXBDY) ! Obs equivalent (direct/TL/AD)
REAL(KIND=JPRB),INTENT(INOUT) :: PBIAS(YDGP5%NDLEN,YDSET%MXBDY)   ! Bias correction
REAL(KIND=JPRB),INTENT(INOUT) :: PNDBIAS(YDGP5%NDLEN,YDSET%MXBDY) ! Normalised departure of bias correction from pre-scribed values (CVarBC)
TYPE(TPHY), INTENT(IN) :: YDPHY
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PHOFX_FLAT(:)         ! Obs equivalent as contiguous 1D array
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: NOTVAR(:,:)    
TYPE(TYPE_GOM_PLUS), INTENT(IN), OPTIONAL :: YDGP_TL         ! Model pertubation (TL only)
TYPE(TYPE_GOM_PLUS), INTENT(INOUT), OPTIONAL :: YDGP_AD      ! Model gradient (adjoint only)
TYPE(THOP_RESULTS), INTENT(INOUT), OPTIONAL :: YDHOP_RESULTS ! For offline test harness use only, basic results

REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN) :: ZZEANG
REAL(KIND=JPRB), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: ZVERTP,ZOBSVAL
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN,YDSET%MXBDY) :: VARNOS_TO_PROCESS
INTEGER(KIND=JPIM), DIMENSION(YDGP5%NDLEN) :: ICMBDY

INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY
INTEGER(KIND=JPIM) :: IBODY,IRET
INTEGER(KIND=JPIM) :: ITSLOT
=======
TYPE(TSURF), INTENT(INOUT) :: YDSURF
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
REAL(KIND=JPRB), EXTERNAL :: MWAVE_LWP !  Function to compute LWP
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
                                   & ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
                                   & ZAL5,ZSST5,ZTCLS5,ZHUCLS5,ZUCLS5,ZVCLS5,&
                                   & ZNUCLS5,ZNVCLS5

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
REAL(KIND=JPRB), ALLOCATABLE :: ZDPDT(:)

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
REAL(KIND=JPRB), ALLOCATABLE :: ZUV(:,:,:), ZW(:,:), ZTAU(:,:,:),ZRADCLDLEV(:,:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

CHARACTER (LEN = 50)::  CL_OBSTATFC
CHARACTER (LEN = 10) ::  CLV(JPMXVAR)
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR)
INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IIVNM,IBODY,INFO(1),IRET,IMXCOUNT,ISLCT,IBDY,IDF,IDFS,ITOV,&
 & ICOEF,IDSTA_ACTIVE,ISENSOR,ITSLOT,IRETRTYPE
>>>>>>> modifs pour assim globale surfex
INTEGER(KIND=JPIM) :: ISENSOR_GETDB
INTEGER(KIND=JPIM) :: IX
INTEGER(KIND=JPIM) :: JOBS,JBODY
LOGICAL :: LL_MWAVE
TYPE(TYPE_VARBC_PRED) :: YLVARBC_EXTRA_PRED

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: IU

TYPE(DBASE_VIEW)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(LL)              :: WHERE_CONDS
LOGICAL               :: LL_ROBHDR,LL_ROBODY,LL_SATHDR,LL_SATBODY,LL_ROBSU
LOGICAL               :: LLSCREEN
CHARACTER(LEN=128)    :: CL_ROBHDR_SQL,CL_ROBODY_SQL,CL_SATHDR_SQL,CL_SATBODY_SQL,CL_ROBSU_SQL

INTEGER(KIND=JPIM)    :: IRC, JVNM, IVARL
CHARACTER (LEN = 10)  :: CLV

LOGICAL :: LLTL, LLAD, LLDIRECT, LLFINAL_TRAJ
LOGICAL :: LL_GBRAD, LL_AIREP

!     -------------------------------------------------------------------------

#include "append_num.h"
#include "abortdb.h"

#include "abor1.intfb.h"
!#include "calver.intfb.h"
#include "fcobs.func.h"
#include "getactivedb.h"
#include "hsatang.intfb.h"
#include "hop_decide_required_sqls.intfb.h"
#include "obsop_rad.intfb.h"
#include "obsop_composition.intfb.h"
#include "obsop_conv.intfb.h"
#include "obsop_radar.intfb.h"
#include "obsop_gpsro.intfb.h"
#include "obsop_limb_rad.intfb.h"
#include "obsop_precip_accum.intfb.h"
#include "obsop_gps_surface.intfb.h"
#include "obsop_varbc.intfb.h"
#include "map_varno_to_nvar.intfb.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP',0,ZHOOK_HANDLE)
<<<<<<< HEAD
=======
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, LDIRCLSMOD=>YRDPHY%LDIRCLSMOD, &
 & NAELID=>YREAERLID%NAELID, NWLID=>YREAERLID%NWLID, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAIN=>YREPHY%LERAIN, LERAINGG=>YREPHY%LERAINGG, &
 & LESMOS=>YREPHY%LESMOS, &
 & NSTTYP=>YRGEM%NSTTYP)
!     -------------------------------------------------------------------------
>>>>>>> modifs pour assim globale surfex

LLSCREEN= LSCREEN .AND. .NOT.LMONITOR_OBSTATFC

LLTL=PRESENT(YDGP_TL)
LLAD=PRESENT(YDGP_AD)
LLDIRECT=.NOT.(LLTL.OR.LLAD)

LLFINAL_TRAJ=NUPTRA==MUPTRA.AND.MUPTRA/=0_JPIM !CP LLFINAL_TRAJ no sense in 3DVar (MUPTRA=0 setting)
IF((LSCREEN.OR.LLFINAL_TRAJ).AND.(LLTL.OR.LLAD)) &
  CALL ABOR1('Unexpected options in HOP')

ITSLOT      = YDSET%TSLOT
IOBSTYPE    = YDSET%OBSTYPE
IGRP        = YDSET%GROUP
ICDTYP_TOVS = YDSET%CODETYPE_SAT
ISENSOR_GETDB = YDSET%SENSOR

! Needed only for special VarBC predictors here
LL_AIREP = IOBSTYPE == NAIREP
LL_MWAVE = ICDTYP_TOVS == NSSMI
LL_GBRAD = IOBSTYPE == NGBRAD .AND. YREPHY%LEGBRAD

IF (LCANARI) THEN
    CALL WHERE_CONDS%APPEND('$kset', REAL(YDSET%ID,JPRD))
    CALL WHERE_CONDS%APPEND('$tslot', -1.0_JPRD)
    CALL WHERE_CONDS%APPEND('$obstype', -1.0_JPRD)
    CALL WHERE_CONDS%APPEND('$codetype', -1.0_JPRD)
    CALL WHERE_CONDS%APPEND('$sensor',  -1.0_JPRD)

    IRC = YDODB%SELECT('hop_canari_robhdr', ROBHDR, PARAMS_LL=WHERE_CONDS)
    IRC = YDODB%SELECT('hop_canari_robody', ROBODY, PARAMS_LL=WHERE_CONDS)
    IRC = YDODB%SELECT('hop_canari_conv',   ROBSU,  PARAMS_LL=WHERE_CONDS)
ELSE
    CALL WHERE_CONDS%APPEND('$kset',     REAL(YDSET%ID,JPRD))
    CALL WHERE_CONDS%APPEND('$tslot',    REAL(ITSLOT,JPRD))
    CALL WHERE_CONDS%APPEND('$obstype',  REAL(IOBSTYPE,JPRD))
    CALL WHERE_CONDS%APPEND('$codetype', REAL(ICDTYP_TOVS,JPRD))
    CALL WHERE_CONDS%APPEND('$sensor',   REAL(ISENSOR_GETDB,JPRD))

    ! Different SQLs are called for different obstype and codetypes;
    !  -decide which SQLs need to be run here (code shared with hopad.F90 and hoptl.F90)
    CALL HOP_DECIDE_REQUIRED_SQLS(IOBSTYPE, ICDTYP_TOVS, YDODB%FILENAME,&
       & LL_ROBHDR, LL_ROBODY, LL_SATHDR, LL_SATBODY, LL_ROBSU,&
       & CL_ROBHDR_SQL, CL_ROBODY_SQL, CL_SATHDR_SQL, CL_SATBODY_SQL, CL_ROBSU_SQL)

    ! Run the required SQLs in ODB and fill the results into ODB view objects
    IF (LL_ROBHDR)  IRC = YDODB%SELECT(TRIM(CL_ROBHDR_SQL),  ROBHDR,  PARAMS_LL=WHERE_CONDS)
    IF (LL_ROBODY)  IRC = YDODB%SELECT(TRIM(CL_ROBODY_SQL),  ROBODY,  PARAMS_LL=WHERE_CONDS)
    IF (LL_SATHDR)  IRC = YDODB%SELECT(TRIM(CL_SATHDR_SQL),  SATHDR,  PARAMS_LL=WHERE_CONDS)
    IF (LL_SATBODY) IRC = YDODB%SELECT(TRIM(CL_SATBODY_SQL), SATBODY, PARAMS_LL=WHERE_CONDS)
    IF (LL_ROBSU)   IRC = YDODB%SELECT(TRIM(CL_ROBSU_SQL),   ROBSU,   PARAMS_LL=WHERE_CONDS)

ENDIF

! Make new interface compatible with old interface for now... can be turned off once the odb interface upgrade is complete
CALL ROBHDR%COMPATIBILITY_MODE()
CALL ROBODY%COMPATIBILITY_MODE()
CALL SATHDR%COMPATIBILITY_MODE()
CALL SATBODY%COMPATIBILITY_MODE()
CALL ROBSU%COMPATIBILITY_MODE()

<<<<<<< HEAD
IRET = ROBHDR%NROWS
=======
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
  IF (GOM_IS_INTERPOLATED(YDGOM,GID%U,IOBSTYPE) .OR. &
   & GOM_IS_INTERPOLATED(YDGOM,GID%UL,IOBSTYPE) .OR. &
   & GOM_IS_INTERPOLATED(YDGOM,GID%CL_UCLS,IOBSTYPE) .OR. &
   & GOM_IS_INTERPOLATED(YDGOM,GID%CL_NUCLS,IOBSTYPE)) THEN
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
  IF (LDIRCLSMOD) THEN
    CALL PREINTS(KDLEN,KHORIZ,ILEN,KSET,&
   & ZPRESH5,ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,&
   & ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
   & ZRF5,ZWS5,ZVEG5,ZCI5,ZWL5,&
   & ZSN5,ZSLM5,ZZ05,&
   & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
   & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),YDGOM,&
   & ZTCLS5,ZHUCLS5,ZUCLS5,ZVCLS5,ZNUCLS5,ZNVCLS5)
  ELSE
    CALL PREINTS(KDLEN,KHORIZ,ILEN,KSET,&
   & ZPRESH5,ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,&
   & ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
   & ZRF5,ZWS5,ZVEG5,ZCI5,ZWL5,&
   & ZSN5,ZSLM5,ZZ05,&
   & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
   & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),YDGOM)
  ENDIF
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
LL_SCIAMACHY=.FALSE.
LL_GOSAT=.FALSE.
LL_MOPITT=.FALSE.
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
>>>>>>> modifs pour assim globale surfex

IF (IRET /= YDGP5%NDLEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',YDGP5%NDLEN,', but got =',IRET
  CALL ABORTDB('HOP', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

DO JOBS = 1,YDGP5%NDLEN
  ICMBDY(JOBS)=ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)
ENDDO
IMXBDY=MAXVAL(ICMBDY)

IF(IMXBDY > YDSET%MXBDY) THEN
  WRITE(NULERR,*) 'HOP:IMXBDY > YDSET%MXBDY',IMXBDY,YDSET%MXBDY,YDSET%ID
  CALL ABOR1('HOP:INCONSISTENCY 2')
ENDIF

! Store basic model surface variables in ODB for diagnostic use
IF(LSCREEN) THEN
  DO JOBS= 1, YDGP5%NDLEN
    ROBHDR%DATA(JOBS,ROBHDR%OROGRAPHY_AT_MODSURF)  = YDGP5%OROG(JOBS,IH)/RG
    ROBHDR%DATA(JOBS,ROBHDR%LSM_AT_MODSURF)        = YDGP5%LS(JOBS,IH)     
    ROBHDR%DATA(JOBS,ROBHDR%TSFC_AT_MODSURF)       = YDGP5%TS(JOBS,IH)
    ROBHDR%DATA(JOBS,ROBHDR%ALBEDO_AT_MODSURF)     = YDGP5%AL(JOBS,IH)
    ROBHDR%DATA(JOBS,ROBHDR%SEAICE_AT_MODSURF)     = YDGP5%CI(JOBS,IH)
    ROBHDR%DATA(JOBS,ROBHDR%SNOW_DEPTH_AT_MODSURF) = MIN(YDGP5%SN(JOBS,IH),10._JPRB) !AJGDB should remove min()
    ROBHDR%DATA(JOBS,ROBHDR%U10M_AT_MODSURF)       = YDGP5%UF(JOBS,YDGP5%NFLEVG,IH)
    ROBHDR%DATA(JOBS,ROBHDR%V10M_AT_MODSURF)       = YDGP5%VF(JOBS,YDGP5%NFLEVG,IH)
    ROBHDR%DATA(JOBS,ROBHDR%WINDSPEED10M_AT_MODSURF)&
      & = SQRT(YDGP5%UF(JOBS,YDGP5%NFLEVG,IH)**2 + YDGP5%VF(JOBS,YDGP5%NFLEVG,IH)**2)    
    ROBHDR%DATA(JOBS,ROBHDR%T2M_AT_MODSURF)        = YDGP5%TF(JOBS,YDGP5%NFLEVG,IH)
  ENDDO
ENDIF

! Extract pressure level at obs location (ZVERTP)
!       and variable number (VARNOS_TO_PROCESS)
VARNOS_TO_PROCESS(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI

CALL ROBODY%FILL_2D(ZVERTP,"vertco_reference_1@body",RMDI=RMDI)
CALL ROBODY%FILL_2D(VARNOS_TO_PROCESS,"varno@body",KMDI=0_JPIM)
CALL ROBODY%FILL_2D(ZOBSVAL,"obsvalue@body",RMDI=RMDI)
WHERE(ZOBSVAL == RMDI) VARNOS_TO_PROCESS = 0

IF (.NOT. LECMWF) THEN
  IF(PRESENT(NOTVAR))THEN
    DO JVNM=1,NVNUMAX
      CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
      IF(IVARL/=NMDI)THEN
        IF(NOTVAR(IVARL,IOBSTYPE)==-1)THEN
          WHERE(VARNOS_TO_PROCESS==JVNM) VARNOS_TO_PROCESS=0
        ENDIF
      ENDIF
    ENDDO
  ENDIF
ELSE
  !! MAP_VARNO_TO_NVAR was not initialising KVARL, leading to problems
  IF(PRESENT(NOTVAR))THEN
    DO JVNM=1,NVNUMAX
      IF(NOTVAR(JVNM,IOBSTYPE)==-1)THEN
        WHERE(VARNOS_TO_PROCESS==JVNM) VARNOS_TO_PROCESS=0
      ENDIF
    ENDDO
  ENDIF
ENDIF

IF(LLAD) THEN

  ! Expand flat observation equivalents for OOPS (adjoint only)
  IF (PRESENT(PHOFX_FLAT)) THEN
    DO JBODY=1,IMXBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF (JBODY>ICMBDY(JOBS)) CYCLE
        IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
        PHOFX(JOBS,JBODY) = PHOFX_FLAT(IBODY)
      ENDDO
    ENDDO
<<<<<<< HEAD
  ENDIF 
  
  ! Bias correction adjoint
  IF(LVARBC) THEN
=======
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
  LLGHG=.FALSE.
  DO JGHG=1,NGHG
    LLGHG(JGHG)=CLV(JVNM) == TRIM(YGHG(JGHG)%CNAME)
  ENDDO

  LLCHEM=.FALSE.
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
               & ZPRES_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZWAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
               & ZWEIGHT_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZAPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
               & ZPRIOR_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            IF (LL_GOSAT .AND. (CLV(JVNM) =='CO2') .AND. L_ACOS_CO2) THEN
              ZAPTC(JOBS,JNLV) = &
                & ZPRIOR_TC(JOBS,IBDY)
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
            & ZLS5(IJB)      >= 0.01_JPRB         )THEN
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
                    & - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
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
                    & - (ZLAYL(JVNM,1)*ZXPP(JOBS,JNLV,1)+ZLAYL(JVNM,2)*ZXPP(JOBS,JNLV,2))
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
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT),ZDPDT(KDLEN))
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
        ZDPDT(JOBS) = ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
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
        & ZDPDT(1:ILEN), &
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
      DEALLOCATE(ZXPPB, ZOMF, IXVARBC, ZDPDT)
    ENDIF

    !*          4.5.2 Surface operators

  ELSEIF(CLV(JVNM) == 'U10' .OR. CLV(JVNM) == 'T2' .OR. &
       & CLV(JVNM) == 'H2'  .OR. CLV(JVNM) == 'AUV'.OR. &
       & CLV(JVNM) == 'FFS' .OR. CLV(JVNM) == 'TS' ) THEN  
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(1:ILEN)=ZINTHUV(1:ILEN)
    ELSE
      ZINTH(1:ILEN)=2.0_JPRB*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOP: PPOBSAS requires LL_SFC_OP=.T.')
    IF(LCACHMT) THEN
      IF(LDIRCLSMOD) THEN
        CALL PPOBSAC(YDSURF,KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
         & ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,&
         & ZQF5,ZTS5,ZSST5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,YDGOM,IDF,ZXPP,&
         & ZTCLS5,ZHUCLS5,ZUCLS5,ZVCLS5,ZNUCLS5,ZNVCLS5)
      ELSE
        CALL PPOBSAC(YDSURF,KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
         & ZOROGOB,ZOROG5,ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,ZCP5,ZRF5,ZUF5,ZVF5,ZTF5,&
         & ZQF5,ZTS5,ZSST5,ZWS5,ZVEG5,ZSN5,ZSLM5,ZZ05,YDGOM,IDF,ZXPP)
      ENDIF
    ELSE
      CALL PPOBSAS(KDLEN,ILEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,ZPRESF5,ZUF5,ZVF5,ZTF5,ZQN5,ZU05,ZV05,&
       & ZCPTGZ5,ZCPTS5,ZAPHI5,ZES5,ZRI5,ZBN5,ZBM5,ZBH5,IDF,ZXPP)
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

      CALL VARBC_PRED_SFCOBS (KDLEN, ILEN, ZPRESF5, ZGEOPF5(:,1:YRDIMV%NFLEVG), ZQF5(:,1:YRDIMV%NFLEVG), &
       & YRDIMV%NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=LIFSTRAJ)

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
                   & + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
    ENDDO

    !*          4.5.5b Preparations if RTTOV-internal interpolation is used
    IF( LRTTOV_INTERPOL )THEN
      CALL HRADP_ML(2,KDLEN,ILEN,KSET,ZNVANG,ZZEANG,ICOEF,&
       & ZPRESF5,ZPRESH5,ZTF5,ZQF5,&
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

    IF (((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.((&
      & ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
      ZCTOP5(:)=500.0_JPRB
      ZCAMT5(:)=0.0_JPRB
      DO JOBS=1, ILEN
        ZCTOP5(JOBS)=SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)
        ZCAMT5(JOBS)=SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)
      ENDDO
    ENDIF
>>>>>>> modifs pour assim globale surfex

    IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAWBT) ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%NVANG,YLVARBC_EXTRA_PRED%SOLZEANG/))
      CALL HSATANG(SATHDR,YDGP5%NDLEN,YDSET%OBSTYPE,YDSET%GROUP,YLVARBC_EXTRA_PRED%VALUE(:,1),ZZEANG)
      DO JOBS = 1,YDGP5%NDLEN
        YLVARBC_EXTRA_PRED%VALUE(JOBS,2) = SATHDR%DATA(JOBS,SATHDR%SOLAR_ZENITH_AT_SAT)
      ENDDO

    ELSEIF( LL_AIREP ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%DPDT/))
      DO JOBS = 1,YDGP5%NDLEN
        YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBSU%DATA(JOBS,ROBSU%FLIGHT_DP_O_DT_AT_CONV)
      ENDDO

    ELSEIF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LNPRC) .AND. LL_GBRAD ) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YDGP5%NDLEN,(/YLVARBC_EXTRA_PRED%PREC_FG,YLVARBC_EXTRA_PRED%PREC_OB/))
      YLVARBC_EXTRA_PRED%VALUE(:,:)=RMDI
      DO JBODY=1,YDSET%MXBDY
        DO JOBS = 1,YDGP5%NDLEN
          IF(JBODY > ICMBDY(JOBS)) CYCLE
          IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1
          IF(VARNOS_TO_PROCESS(JOBS,JBODY) == VARNO%LNPRC) THEN
            IF (ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI .AND. &
              & ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1)) /= RMDI) THEN
              YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)&
                & - ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1))&
                & - ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)
            ENDIF
            YLVARBC_EXTRA_PRED%VALUE(JOBS,2)=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
          ENDIF
        ENDDO
      ENDDO

    ENDIF

    WHERE(PHOFX /= RMDI) PBIAS = PHOFX
    WHERE(PHOFX == RMDI) PBIAS = 0.0_JPRB

    ! Adjoint bias correction (triggered by presence of KSET)
    CALL OBSOP_VARBC(ROBHDR,ROBODY,&
      & YDVARBC,YDGP5,YDSET%MXBDY,PHOFX,YLVARBC_EXTRA_PRED,&
      & LDRSONDE_BODY = (IOBSTYPE==NTEMP) .AND. ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T),&
      & LD_MWAVE=LL_MWAVE,PVERTP=ZVERTP,PBIAS=PBIAS,PNDBIAS=PNDBIAS,KSET=YDSET%ID)

  ENDIF 
ENDIF

! (New) observation operators
! ===========================

! Basic principles:
!   Input  YDGP5 is a gom_plus containing the model state x interpolated to obs locations
!          YDGP_TL (present TL only) is another gom_plus with perturbation around this model state delta(x)
!   In/out  are ODB views 
!   PHOFX is output in nonlinear and TL; input in adjoint 
!   Out     is YDGP_AD (present adjoint only), the gradient of the cost function around state x

! Note for PHOFX: any lower-level operator must allow for the fact that some positions here may be filled by other 
! operators - do not initialise it inside an observation operator, as it is done right here:

IF(LLDIRECT.OR.LLTL) THEN
  ! Preset observation equivalent to missing
  PHOFX(:,:)=RMDI
ENDIF

IF(ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAWBT) .AND. .NOT. LCANARI) THEN

  ! Radiance observations
  CALL OBSOP_RAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
    & YDGP5,VARNOS_TO_PROCESS,LLSCREEN,LLFINAL_TRAJ,YDSET,PHOFX,YDVARBC,&
    & YLVARBC_EXTRA_PRED,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%REFL) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%DOPP) ) THEN

  CALL OBSOP_RADAR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
     & YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%U)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LOS)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RH)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%FF)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RHLAY)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%PWC)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RR)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%Q)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%Z)      .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%DZ)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%O3LAY)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SATCL)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%U10M)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SCATU) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T2M)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RH2M)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SCATWS) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%TS)     .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SFALL)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%SOILM)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%PS) ) THEN

  ! Conventional observations and satellite retrievals
  CALL OBSOP_CONV(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & LLFINAL_TRAJ,YDPHY,YDSET,PHOFX,YDVARBC,YLVARBC_EXTRA_PRED, &
    & YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%BEND_ANGLE) ) THEN

  ! Radio occultation
  CALL OBSOP_GPSRO(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & YDSET%MXBDY,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LIMB_RADIANCE) ) THEN

  CALL OBSOP_LIMB_RAD(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,YDGP5,VARNOS_TO_PROCESS,LLSCREEN,&
    & YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LNPRC) ) THEN

  CALL OBSOP_PRECIP_ACCUM(ROBODY,SATHDR,SATBODY,YDGP5,VARNOS_TO_PROCESS,&
    & YDSET,PHOFX,YLVARBC_EXTRA_PRED,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%APDSS) ) THEN

  CALL OBSOP_GPS_SURFACE(ROBHDR,ROBODY,YDGP5,VARNOS_TO_PROCESS,&
    & LLSCREEN,YDSET%MXBDY,ZVERTP,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF( ANY(VARNOS_TO_PROCESS(:,:) == VARNO%AEROD) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%COD)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RFLTNC).OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%OD)    .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%RAO)   .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%LIBKSC).OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM1) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM2) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM3) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM4) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%CHEM5) .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%GHG1)  .OR.&
  & ANY(VARNOS_TO_PROCESS(:,:) == VARNO%GHG2) ) THEN

  ! Composition observations
  CALL OBSOP_COMPOSITION(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
     & YDGP5,LLSCREEN,LLFINAL_TRAJ,YDSET,PHOFX,YDGP_TL=YDGP_TL,YDGP_AD=YDGP_AD)

ENDIF

IF(.NOT.LLAD) THEN

  ! Generic VarBC bias correction 
  PBIAS(:,:)=0.0_JPRB
  PNDBIAS(:,:)=0.0_JPRB
  IF(LVARBC) THEN
  
    CALL OBSOP_VARBC(ROBHDR,ROBODY,&
      & YDVARBC,YDGP5,YDSET%MXBDY,PHOFX,YLVARBC_EXTRA_PRED,&
      & LDRSONDE_BODY = (IOBSTYPE==NTEMP) .AND. ANY(VARNOS_TO_PROCESS(:,:) == VARNO%T),&
      & LD_MWAVE=LL_MWAVE,PVERTP=ZVERTP,PBIAS=PBIAS,PNDBIAS=PNDBIAS,LDTL=LLTL)

  ENDIF

ENDIF

! AJGDB There follow 4 different ways of getting basic output from hop (apart from 
! standard ZHOFX!). Some rationalisation might be in order.
IF(.NOT.LLAD) THEN

  ! Support for HOP_DRIVER external test harness: you can run hop offline, outside IFS, by 
  ! taking just the ODBs and this GOM_PLUS_DUMP as input. The "hop_results" files based on
  ! this output enable you to compare offline to online results. 
  IF(PRESENT(YDHOP_RESULTS)) THEN
    IF(ASSOCIATED(YDHOP_RESULTS%SET)) THEN
      DO JOBS = 1,YDGP5%NDLEN
        DO JBODY=1,IMXBDY
          IF (JBODY>ICMBDY(JOBS)) CYCLE
          IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
          ASSOCIATE(R=>YDHOP_RESULTS%SET(YDSET%ID)%OBS(IBODY))
          R%IOBS   = JOBS
          R%IBODY  = JBODY
          R%ISEQNO = NINT(ROBHDR%DATA(JOBS,ROBHDR%SEQNO_AT_HDR))
          R%ZVERTCO= ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
          R%IVARNO = NINT(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY))
          R%ZOBS   = PHOFX(JOBS,JBODY)
          R%ZBIAS  = PBIAS(JOBS,JBODY)
          END ASSOCIATE
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF(LVARBC .AND. (LLTL .OR. (LLDIRECT .AND. L_OOPS))) THEN
    WHERE(PHOFX /= RMDI) PHOFX = PHOFX + PBIAS
  ENDIF

  IF(LLDIRECT) THEN  

    ! Store bias correction
    DO JBODY=1,YDSET%MXBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE

        IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1

        ! Special case for non-VarBC bias corrected obs
        ! Copy into original biascorr value into biascorr_fg to be used later
        IF((ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%PS).OR. &
         & (IOBSTYPE == NTEMP))THEN 
           IF(LSCREEN) ROBODY%DATA(IBODY,ROBODY%BIASCORR_FG_AT_BODY) = ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)
        ELSE
           ! Archive bias correction used in FG
           IF(LSCREEN) ROBODY%DATA(IBODY,ROBODY%BIASCORR_FG_AT_BODY) = PBIAS(JOBS,JBODY)
        ENDIF

        IF (.NOT. LMONITOR_OBSTATFC) THEN
          ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY) = PBIAS(JOBS,JBODY)
        ENDIF
      ENDDO
    ENDDO

  ENDIF
  
  ! Flatten observation equivalents for OOPS
  IF (PRESENT(PHOFX_FLAT)) THEN
    DO JBODY=1,IMXBDY
      DO JOBS = 1,YDGP5%NDLEN
        IF (JBODY>ICMBDY(JOBS)) CYCLE
        IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
        PHOFX_FLAT(IBODY)=PHOFX(JOBS,JBODY)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!* Fill ODB arrays
IF (LCANARI) THEN
   IRET = YDODB%PUT(ROBHDR)
   IRET = YDODB%PUT(ROBODY)
   IRET = YDODB%PUT(ROBSU)
ELSE
   IF(ALLOCATED(ROBHDR%DATA))  IRET = YDODB%PUT(ROBHDR)
   IF(ALLOCATED(ROBODY%DATA))  IRET = YDODB%PUT(ROBODY)
   IF(ALLOCATED(SATHDR%DATA))  IRET = YDODB%PUT(SATHDR)
   IF(ALLOCATED(SATBODY%DATA)) IRET = YDODB%PUT(SATBODY)
   IF(ALLOCATED(ROBSU%DATA))   IRET = YDODB%PUT(ROBSU)
ENDIF

CALL WHERE_CONDS%DESTROY()

IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)

END SUBROUTINE HOP
