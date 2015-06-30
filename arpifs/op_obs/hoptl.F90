SUBROUTINE HOPTL(YDSURF,KDLEN,KDBDY,KSET,KHORIZ,KSCAN,YDGOM,YDGOM5,LDOOPS,PHOFX)

!**** *HOPTL* - Operator routine for all types of observations.

!     E. ANDERSSON            ECMWF          03/05/99
!     Based on sections of TOVCLR, UPPERAIR, SURFACEO and SATEM

!     PURPOSE
!     -------

!     Treats one set of observations, performing the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Extract observed pressures and variable numbers
!   3. Perform post-processing for the required parameters
!   4. Compute departures
!   5. Calculate the cost function incorporating variational quality control

!     This routine can be used by FRENCH and ECMWF VAR.

!**   INTERFACE
!     ---------
!     *CALL* *HOPTL(...)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY= Second dimension: Max number od bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!           KHORIZ= Number of horizontal locations for 2D upper-air operators 
!           KSCAN= 1 or 2 for  computing and saving departure(1) or computing Jo(2)
!                  double scan is only if LOBSCOR
!        Also the contents of YOMMVO, YOMOBA, YOMOBSET are implicit
!     inputs.

!        HOPTL is called from TASKOB/TASKOBTL

!**   METHOD
!     ------
!        The method employed in this routine is to let the content of the
!     observation file determine which observation operators to call. The
!     'variable numbers' and the 'vertcal postions' of all data belonging
!     to the current set (KSET) are extracted from the observation array.
!     A 'request' is built, consisting of IVNMRQ (variable numbers) and
!     ZVERTP, both dimensioned (1:KDLEN,1:KDBDY), where KDLEN is <= NMXLEN
!     (=511) and KDBDY <= MMXBDY(KSET) (maximum number of CMA bodies in
!     this set, determined in ecset.F90 and smtov.F90). It is assumed that
!     all data in the observation array will be used.
!        All loops vectorize over the first dimension
!        The lists of known variable numbers, and the available obs-operators
!     are matched (in hvnmtlt.F90). There is a loop over all known variable
!     numbers (currently 68 of them). If the loop-variable-number has any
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

!        QNEGLIM/TL - Ensure positive humidity
!        HINTH      - Get interpolation height
!        GRG_AK_OP/TL- Equivalents of observed values using averaging kernels
!        PPOBSA/TL  - Equivalents of observed values
!        PPOBSAS/TL - Equivalents of observed values, surface
!        PPOBSAZTL  - Equivalents of observed values, surface pressure
!        HRADPTL    - Radiance preparations
!        HRADP_ML_TL - Radiance preparations (for RTTOV-based interpolation)
!        RADTRTL    - Interface to radiative transfer code.
!        RADTR_ML_TL - Interface to radiative transfer code (RT on model levels)
!        HDEPART    - Obs. departures, vectorized version
!        HJO        - Cost function calculation, with VarQC
!        MEANUV_WEIGHTSTL - Calculation of weights for AMV/SATOB obs operator
!        MEANUV_AVERAGETL - Layer mean for AMV/SATOB obs operator

!**   AUTHOR
!     -------
!     Erik Andersson  99/04/01 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : Layer-mean operator for AMV/SATOBs  
!     A. Dethof       02/07/02 : Remove check on summing up of DZ and PWC layers
!     D. Dee          03/10/22 : Support variational bias correction
!     C. Cardinali    03/12/03 : Analysis Sensitivity To Observations 
!     P. Burton       14/10/04 : Added kset arg to radtrbtl
!     S. Healy        2004/10/27 : Call to GPSRO operator
!     A. Benedetti    2005/03/31 : Call to AEROD TL operator
!     N. Bormann      2004/12/23 : Call RTLIMB for limb rad.; RARAD becomes LIMB 
!     A. Dethof       22-Feb-06: USe of averaging kernels for reo3 data
!     T. Auligne      2005/12/14 : Second metric for VarBC parameters update
!     S. Healy        2005/03/14 : 2d operator changes
!     N. Bormann      2005/12/08 : 2d operator for limb radiances
!     S.Saarinen      16/08/06 : More vectorization by use of MBODYJOBS
!     D. Salmond      06/01/08 : 4D-Var rain assimilation
!     T. Auligne      06/12/07 : Do not compute RT for passive radiances
!     R. El Khatib & NEC 01-Aug-2006 Vectorization
!     C. Payan        2006/03/23 : status passive for bodies not used (if .not.lecmwf)
!     D. Tan          2007/03/02 : Add HLoS wind, azimuth retrieved from Aux(1)@body
!     G. Radnoti      2006/02/21 : double scan because of correlated obs error model
!     P. Bauer        08/01/03 : Add Envisat MERIS TCWV
!     N. Bormann      2007/11/15 : RTTOV-9
!     V. Guidard      07/08/16 : Modify Call RADTRTL & RADTRK (after A. Collard)
!     Y.Tremolet     29-May-2008 Print Jo table by bins
!     H. Hersbach     2008/07/04 : Add ocean current and wave Charnock
!     A. Geer         03-Oct-2008 Pass zolar zenith angle to VarBC 
!     A. Geer         03-Dec-2008 Solar hour VarBC predictor for TMI
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Benedetti    09/03/11 :  Aerosol reflectance TL operator  (AER_REFL_TL) 
!     D. Li         15-Jan-2009: Add mode-based VarBC in control variable 
!     D. Dee        10-Oct-2008 generalise VarBC
!     P. Bauer        23/01/09 : Add VarBC for TCWV
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Inness     19-Aug-2009: Add Varbc for CHEM
!     V. Guidard      2009/02/24 : CO2-slicing for AIRS
!     A.Inness    13-Oct-2009: Include apriori profile for CHEM
!     A.Inness    18-Nov-2009: Averaging kernel operator for MOPITT v4.
!     A. Geer       10-Jun-2009 VarBC statistics by channel; All-sky flags change
!     H.Hersbach      2009/12/04 : 10-m neutral wind
!     N. Bormann     09/10/09: Boxcar average for AMVs with effects of variable P
!     A. Fouilloux   31/03/10: use new codetype for MERIS data
!     V. Guidard      2009/07/31 : Prepare cloud information for RADTRBTL
!     E. Sevault      2009/10/07 : Remove NGEDSTA call / explicit bit mask calculation (vector)
!     V. Guidard      2009/12/08 : Add ZTBTOT to RADTRTL arguments
!     A. Geer        26-Jul-2010 Separate varbc bias and histogram computation
!     A. Geer       21-Sep-2010: VarBC more flexible, separate all-sky block
!     A.Benedetti 06-Sep-2010: Aerosol lidar backscatting tangent linear
!     P. Lopez       07-Oct-2010: Added ground-based radar precipitation composites
!     P. Poli        03-Mar-2011: VarBC for surface observations (Ps and APD/ZTD)
!     M. Rennie     21-Mar-2011: Use azimuth@sat rather than aux@body for Aeolus
!     J. Hague       21-Mar-2011: YDGOM Derived type added
!     N. Bormann     08-Mar-2011: RTTOV-10
!     C. Payan        2011/08/23 : Fix passive status for Vcomponent
!                       (if NOTVAR==-1 and not LECMWF), base 37t1_bf.01
!     V. Guidard      2011/08/24 : Modify call to HRADP_ML_TL
!     M. Rennie     03-Jun-2011: Changed DWL from NPILOT to NLIDAR
!     N. Bormann     20-Jul-2011: Update IFS/RTTOV interface
!     A. Inness      22-Sep-2011: Add new observation type (ISAC)
!     A. Geer        03-Jan-2012 All-sky runs here rather than in physics (CALLPAR)
!     J Hague        02-May-2012 Updated for new_gom
!     S. Massart    31-Oct-2012  Add new observation type (TANSO/ACOS)
!     A.Inness       02-Jan-2013: Averaging kernel operator for MOPITT v5.
!     A Inness       09-Jan-2013 Introduce CHEM fields
!     A. Mary       23-Jul-2012: Add PREINTUV/TL (moved from obshortl)
!     A. Geer       13-Nov-2012  Increased GOM privacy (access methods) 
!     P. Lopez       04-Feb-2013 Added rain gauge data (RAINGG)
!     C. Lupu       19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!     A. Geer        27-Apr-2015 Pre-OOPS restructuring of observations
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE PARCMA   , ONLY : JPMX_AK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMVAR   , ONLY : NUPTRA   ,LGCVJO   ,LVARBC   ,NBGVECS  ,&
 & NSSBGV_COUNT, NSSHEV_COUNT, LANOBS, NHEVECS, LFCOBS
USE VARBC_EVAL, ONLY : VARBC_BIASTL
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD, VARBC_PRED_TO3, VARBC_PRED_AIREP, &
                     & VARBC_PRED_GBRAD, VARBC_PRED_SFCOBS, &
                     & VARBC_PRED_RSONDE
USE VARBC_AIREP, ONLY : LBC_AIREP
USE VARBC_GBRAD, ONLY : LBC_GBRAD
USE VARBC_RSONDE,ONLY : LBC_RSONDE
USE VARBC_SFCOBS,ONLY : LBC_SFCOBS_PS, LBC_SFCOBS_APD
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH  ,LCACHMT, L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMVNMB  , ONLY : NVNUMB, NVNUMAX
USE YOMOBSET , ONLY : MTYPOB,MTSLSET
USE YOMCOSJO , ONLY : LQSCATT  , LOBSCOR, NBCORBLK,&
 & OBSCOR_AUX, ALLOCATE_OBSCOR_AUX
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSSMI, NGTHRB, NTCWC, NSCATT, &
 & NSYNOP, NDRIBU, NPAOB, NSATEM, NSTRESAT, NLIMB, NGBRAD, NLIDAR, NDWLPCD, NISAC, &
 & NALLSKY, NRAINGG
USE YOMLUN   , ONLY : NULERR, NULOUT
USE YOMANCS  , ONLY : RMDI     ,NMDI     ,RDEGREES
USE YOMSATS  , ONLY : SATGRP_TABLE, SATOBGRP_TABLE, &
 & NSENSOR_MERIS, NSENSOR_MOPITT, &
 & MSENSOR_SCIAMACHY, MSENSOR_GOSAT
USE RTTOV_CONST, ONLY : INST_ID_AIRS, INST_ID_IASI, NINST
USE SATS_MIX , ONLY : LCO2_DIAG_AIRS, LCO2_DIAG_IASI
USE YOMLIMB,   ONLY : Y_LIMBGRP_TABLE
USE RANDOM_NUMBERS_MIX
USE YOMDB
USE GOM_MOD    , ONLY : TYPE_GOM, GOM_GET, GID, GOM_IS_INTERPOLATED
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY,IH
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOM_YGFL , ONLY : YGFL
USE YOEPHY   ,ONLY  : YREPHY
USE YOMCMBDY , ONLY : NCMDPABP ,NCMDPAOC
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE YOMMWAVE , ONLY : MWAVE_OK
USE YOMGBRAD , ONLY : GBRAD_OK
USE YOMRAINGG, ONLY : RAINGG_OK
USE YOEAERLID, ONLY : YREAERLID
USE YOMNMEV  , ONLY : ND1EVENT
USE VARNO_MODULE, ONLY : VARNO
USE INTDYN_MOD,ONLY : YYTXYB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCAN
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM5
LOGICAL,OPTIONAL,INTENT(IN)      :: LDOOPS
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PHOFX(KDLEN*KDBDY)
!     ------------------------------------------------------------------
! For KHORIZ >1
!   ZALPH5_2D, ZALPH_2D  :   Coefficients of the hydrostatics
!   ZLNPR5_2D, ZLNPR_2D  :   LOG. of the ratio of pressure
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ) ::&
 & ZALPH5_2D,ZLNPR5_2D,ZALPH_2D,ZLNPR_2D

!BEN - variables related to cloud cover (total, convective, high, medium , low)
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZTCC5, ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5
!BEN - Auxiliary variables for routine CLDPP 
REAL(KIND=JPRB), ALLOCATABLE :: ZAUX1(:,:)    , ZAUX2(:,:)  , ZAUX3(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCLW15(:,:)    ,ZCIW15(:,:) , ZCC15(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZT15(:,:)
! BEN - Extra variables for total cloud cover computation (for VARBC AOD)
LOGICAL :: LLCLDCOVER

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZZ0SCAT


!   ZINTH   :   Interpolation height
!   ZINTHUV :   Interpolation height, for surface wind data
!   ZOROGOB :   Elevation*RG of observation
!   ZNVANG,ZZEANG,ZAZIANG :   Nadir viewing, zenith and azimuth angle
!   ZSOLZENANG,ZSOLAZIANG : Solar zenith and azimuth angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTH,ZINTHUV,ZOROGOB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSOLZENANG,ZSOLAZIANG,ZSOLHOUR

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
!   ZRANDOM : Random numbers for GCV calculation
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX
REAL(KIND=JPRB), DIMENSION(KDBDY) :: ZRANDOM

!   ZPRES_AK : Pressure levels for averaging kernel calculations
!   ZWEIGHT_AK: Weights for averaging kernel calculations
!   ZPRIOR_AK: Prior profile for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZPRES_AK(:,:,:),ZWEIGHT_AK(:,:,:),ZPRIOR_AK(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INAK(:,:)

!   IVNM    : Variable number from observation array
!   IPNLV   : Pointer to locations in ZHOFX
!   INAK     : Number of averaging kernel elements
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IPNLV

!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
!   ICOUNTA :  Number of non-passive data per obs, for call to RADTRAD
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICDTYP,ICMBDY,ICOUNT,ICOUNTA,ICOUNTX
INTEGER(KIND=JPIM) :: IDSTA
REAL(KIND=JPRB) :: ZRELTIME(KDLEN)

!   IXVARBC  :  VarBC group index for bias correction
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)

! For ozone and radiosonde bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:),  ZPRESRAD(:)
REAL(KIND=JPRB)    :: ZZLON, ZZLAT
INTEGER(KIND=JPIM) :: IOBDATE, IOBTIME, IYEAR, IMONTH, IDAY, IHOUR

! For Airep T bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZDPDT(:)

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPRED  : Bias predictor values
!   ZXPPB   : Bias estimates for post-processed values
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
!   ZPAK    : List of pressures for averaging kernel calculations
!   ZWAK    : List of weights for averaging kernel calculations
!   ZAPAK   : List of prior values for averaging kernel calculations
!   LLACTIVE : Mask for non-passive data
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:,:),ZXPRED(:,:),&
 & ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC5(:,:),ZTAUC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM (:,:),ZPS (:),ZT2M (:),ZQ2M (:),ZCTOP(:),ZCAMT(:),&
 & ZTQOPP (:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:),ZCTOP5(:),ZCAMT5(:),&
 & ZTQOPP5(:,:,:),ZTS5_UPDATED(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:), ZCLD(:,:), ZBIAS_WK(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEMIS(:,:), ZEMIS5(:,:),ZRCH(:,:)

! LLACTIVE : Mask for non-passive data
LOGICAL, ALLOCATABLE         :: LLACTIVE(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVPOBSA(:,:),ZVPOBS5A(:,:)

!   Solar elevation for ozone data
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLEL(:)
!   Sensor for reo3 data
INTEGER(KIND=JPIM), ALLOCATABLE :: IO3SENSOR(:)
!   ZORDIF  : Difference (orography model) minus (orography observation)
REAL(KIND=JPRB), ALLOCATABLE :: ZVPOBS5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZORDIF(:)
REAL(KIND=JPRB)              :: ZOBALT

!   ZUV5  : U and V on model or RTTOV pressure levels
!   ZUV  : U and V on model or RTTOV pressure levels
!   ZW5   : Weights used for mean layer winds
!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZUV5(:,:,:),ZUV(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZW5(:,:), ZW(:,:), ZTAU(:,:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

CHARACTER (LEN = 10) ::  CLV
INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IMXCOUNT,ISLCT,IBDY,IBODY,&
 & ICOEF,IDF,IDFS,IRET,INFO(1),ISENSOR,ITSLOT,ISENSOR_GETDB
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV,JCHEM
INTEGER(KIND=JPIM) :: IJB, JB1, JB2, JB3
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(2),ZCMALT,ZSPEED5,ZINFO(1),ZPERT2
REAL(KIND=JPRB) :: ZHLS,ZAZIM,ZSIN_AZIM,ZCOS_AZIM,ZTIME,ZLEFTTM,ZRIGHTM,ZMAX_CLD
LOGICAL :: LL_RAIN,LL_MWAVE,LL_GBRAD,LL_RAINGG,LLAPACH,LL_LAYER,LL_WIND,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LL_SPEED,LL_AEOLUS_SET,LL_RSONDE,&
 & LL_NONLINEAR,LL_MEAN_UV,LL_TCWV,LL_AIREP,LLREO3,LLREO3_AK, &
 & LL_AK,LL_MOPITT, LL_ISAC, LL_SCIAMACHY, LL_GOSAT
REAL(KIND=JPRB), DIMENSION(KDLEN)    :: ZLAT,ZLON

INTEGER(KIND=JPIM) :: IVARL

LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
LOGICAL, DIMENSION(YGFL%NCHEM) :: LLCHEM
! For correlated observation errors
INTEGER(KIND=JPIM), ALLOCATABLE      :: IOBSCOR_COUNT(:)
INTEGER(KIND=JPIM) :: IMASK, JBLK,JGHG
! For AIRS radiances
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: IVISNIR

!BEN Extra variables for aerosol reflectance operator
!REAL(KIND=JPRB), DIMENSION(KDLEN) ::    ZSOLANG5, ZVIEANG5, ZDIFFANG5

! For ground-based radar precipitation bias correction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZPRECFG, ZPRECOBS

!BEN Extra variables for aerosol lidar backscattering
!   ZLIDPRES : Pressure levels for lidar backscattering calculations
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZLIDPRES
REAL(KIND=JPRB), ALLOCATABLE :: ZPRESLID(:)
INTEGER(KIND=JPIM)              :: IMXCNTLID, ICNTXLID(1)
LOGICAL :: LLIDSAT, LLOOPS
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID5(:,:), ZNO2LID5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCO2LID(:,:) , ZNO2LID(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGAUX(:,:,:), ZGEOPLID5(:,:), ZGEOPLID(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLISIS (:,:,:), ZLISIT (:,:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

TYPE (TYPE_GEMSPROF), ALLOCATABLE :: YLGEMSPROF(:,:), YLGEMSPROF5(:,:)

INTEGER(KIND=JPIM) :: JLEN
INTEGER(KIND=JPIM) :: IX

INTEGER(KIND=JPIM) :: IHORIZ
TYPE(RANDOMNUMBERSTREAM) :: YL_RANDOM_STREAM
INTEGER(KIND=JPIM) :: IPOSM(KDLEN)

TYPE(TYPE_GOM_PLUS) :: YGP, YGP5

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "abor1.intfb.h"
#include "acos_ak_tl.intfb.h"
#include "aer_lidsimtl.intfb.h"
#include "aod_tl.intfb.h"
#include "aod_dualcv_tl.intfb.h"
#include "ch4_tcmr_tl.intfb.h"
#include "cldpp_simplified.intfb.h"
#include "co2_tcmr_tl.intfb.h"
#include "cod_optl.intfb.h"
#include "ghg_ak_tl.intfb.h"
#include "diurnal.intfb.h"
#include "gpsro_tl.intfb.h"
#include "grg_ak_tl.intfb.h"
#include "gpsro_2dtl.intfb.h"
#include "hdepart.intfb.h"
#include "hinth.intfb.h"
#include "hjo.intfb.h"
#include "hqscatt.intfb.h"
#include "hradp_ml_tl.intfb.h"
#include "isac_grgtl.intfb.h"
#include "meanuv_averagetl.intfb.h"
#include "mopitt_ak_tl.intfb.h"
#include "meanuv_weightstl.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsac.intfb.h"
#include "ppobsactl.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsastl.intfb.h"
#include "ppobsatl.intfb.h"
#include "ppobsaztl.intfb.h"
#include "pppmertl.intfb.h"
#include "gpszen_delaytl.intfb.h"
#include "qneglim.intfb.h"
#include "qneglimtl.intfb.h"
#include "radtr_ml_tl.intfb.h"
#include "rao_tl.intfb.h"
#include "rtl_hop_1d_tl.intfb.h"
#include "rtl_hop_2d_tl.intfb.h"
#include "setran.intfb.h"
#include "dopplsim_tl.intfb.h"
#include "timdif.intfb.h"
#include "fcobs.func.h"
#include "mwave_wrapper.intfb.h"
#include "gems_profs.intfb.h"
#include "gems_profs_dealloc.intfb.h"
#include "map_varno_to_nvar.intfb.h"
#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOPTL',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID, NWLID=>YREAERLID%NWLID, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAIN=>YREPHY%LERAIN, LERAINGG=>YREPHY%LERAINGG)
!     ------------------------------------------------------------------

LLOOPS = .FALSE.
IF (PRESENT(LDOOPS)) LLOOPS = LDOOPS

!        1.       Introduction
!                 ------------

!*          1.1   Set length (=number of observations)

IF(KSCAN /=1 .AND. KSCAN /=2  ) CALL ABOR1('HOPTL: KSCAN must be 1 or 2')
IF(KSCAN /=1 .AND. .NOT. LOBSCOR  ) CALL ABOR1('HOPTL: KSCAN must be 1 if LOBSCOR=F')
ITSLOT = MTSLSET(KSET)

!*          1.2   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)
IF (LLOOPS.AND.IOBSTYPE == NALLSKY) CALL ABOR1('HOPTL: OOPS not ready for allsky')
IGRP =MOD(MTYPOB(KSET)/100,100)
LL_MEAN_UV  = .FALSE.
ISENSOR_GETDB = -1
LL_AEOLUS_SET = ( IOBSTYPE == NLIDAR ) .AND. ( IGRP == 1 )
IF(IOBSTYPE == NSATEM .OR. IOBSTYPE == NALLSKY) THEN
  ICDTYP_TOVS=SATGRP_TABLE(IGRP)%CODETYPE
  ISENSOR=SATGRP_TABLE(IGRP)%SENSOR
  IF (ICDTYP_TOVS == NSTRESAT) ISENSOR = 1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB = ISENSOR
  IF (ICDTYP_TOVS == NSSMI ) ISENSOR_GETDB = ISENSOR
  IF (ICDTYP_TOVS == NTCWC ) ISENSOR_GETDB = ISENSOR

  IF (ISENSOR == NSENSOR_MERIS) ISENSOR = 1
ELSEIF(IOBSTYPE == NSATOB)THEN
  LL_MEAN_UV  = SATOBGRP_TABLE(IGRP)%OBS_OPER == 'Gauss average' &
   & .OR.SATOBGRP_TABLE(IGRP)%OBS_OPER == 'Boxcar average' &
   & .OR.SATOBGRP_TABLE(IGRP)%OBS_OPER == 'RT average'
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%CODETYPE
  ISENSOR     = 1
ELSEIF(LL_AEOLUS_SET)THEN ! Aeolus DWL
  ICDTYP_TOVS = NDWLPCD  ! For ODB
  ISENSOR     = 1 
ELSEIF(IOBSTYPE == NLIMB)THEN
  ICDTYP_TOVS = Y_LIMBGRP_TABLE(IGRP)%CODETYPE  ! For ODB
  ISENSOR     = 1                             ! Not used
ELSE
  ICDTYP_TOVS=-1
  ISENSOR=1
ENDIF

IF (ISENSOR < 0 .OR. ISENSOR > NINST-1) THEN
  WRITE(NULERR,*)'*** ERROR IN HOPTL: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR &
   & KSET,IOBSTYPE,IGRP,ITSLOT=',KSET,IOBSTYPE,IGRP,ITSLOT
  CALL ABORTDB('HOPTL', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF

!*          1.3   Initialize ODB

CALL GETDB('HOPTL', NUPTRA, IRET, INFO, 0, ZINFO,0,&
 & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)
IF (IRET /= KDLEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',KDLEN,', but got =',IRET
  CALL ABORTDB('HOPTL', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT(:)=0.0_JPRB

!*          1.5   Switches

!*          1.5.1 Apach or not?

LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

!*          1.5.2 Types of TOVS/RAD1C and SSMI/METEOSAT processing
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var (obsolete)
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

LL_RAIN  = ICDTYP_TOVS == NSSMI .AND. LERAIN 
LL_MWAVE = ICDTYP_TOVS == NSSMI
LL_TCWV  = ICDTYP_TOVS == NTCWC
LL_AIREP = IOBSTYPE    == NAIREP
LL_RSONDE= IOBSTYPE    == NTEMP

LLREO3    = ICDTYP_TOVS == NSTRESAT
LL_AK     = .FALSE.

!                 Ground-based radar rain
LL_GBRAD = IOBSTYPE == NGBRAD .AND. LEGBRAD

!*                In-situ atmospheric composition 
LL_ISAC   = IOBSTYPE == NISAC

!                 Rain gauge data
LL_RAINGG = IOBSTYPE == NRAINGG .AND. LERAINGG

!*          1.5.3 Are surface/cloud/radiance operators required or not

LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/)) .OR. LL_RAIN 
LL_RAD_OP=ICDTYP_TOVS == NGTHRB

! ------------------------------------------------------------------
! Extract model profiles from GOMS, reconstruct other model variables
! and make interpolation preparations
DO JOBS = 1,KDLEN
  IPOSM(JOBS) = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
ENDDO
CALL GOM_PLUS_CREATE(YGP5,YDGOM5,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP)
CALL GOM_PLUS_CREATE(YGP,YDGOM,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP,GP5=YGP5,G5=YDGOM5)

! AJGDB ultimately we will remove the gemsprofs but for now, this translates out of gom_plus:
CALL GEMS_PROFS(KDLEN,KHORIZ,YGP5,YLGEMSPROF5)
CALL GEMS_PROFS(KDLEN,KHORIZ,YGP,YLGEMSPROF)

IF(LL_RAD_OP) THEN
  CALL QNEGLIMTL(YGP%QF(:,1:NFLEVG,IH),YGP5%QF(:,1:NFLEVG,IH),1,KDLEN,1,NFLEVG,1,KDLEN,1,NFLEVG)
  CALL QNEGLIM(YGP5%QF(:,1:NFLEVG,IH),1,KDLEN,1,NFLEVG,1,KDLEN,1,NFLEVG)
ENDIF

!*          2.4 Fill in solar elevation for ozone/GEMS data
LL_SCIAMACHY=.FALSE.
LL_GOSAT=.FALSE.
LL_MOPITT=.FALSE.
IF (LLREO3) THEN
  ALLOCATE(ZSOLEL(KDLEN))
  ALLOCATE(IO3SENSOR(KDLEN))
  DO JOBS = 1,KDLEN
    ZSOLEL(JOBS)  = SATHDR(JOBS,MDBRESATSOE)
    IO3SENSOR(JOBS)= ROBHDR(JOBS,MDBSSIA)
!   only MOPITT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_MOPITT .AND. (IO3SENSOR(JOBS)==NSENSOR_MOPITT)) LL_MOPITT=.TRUE.
!   only ACOS MOPITT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.
    IF (.NOT.LL_SCIAMACHY .AND. (IO3SENSOR(JOBS)==MSENSOR_SCIAMACHY)) LL_SCIAMACHY=.TRUE.
  ENDDO
  DEALLOCATE(IO3SENSOR)
ENDIF

!     ------------------------------------------------------------------
!        3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 code-type (ICDTYP), 
!                 obs orography (ZOROGOB) from obs array.

ZLEFTTM = REAL(NTBMAR,JPRB)
ZRIGHTM = REAL(NTFMAR,JPRB)

DO JOBS = 1,KDLEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

  ICDTYP(JOBS)=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)

  ZCMALT=ROBHDR(JOBS,MDBALT)
  IF(ZCMALT == RMDI .OR. ABS(ZCMALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
  ELSE
    ZOROGOB(JOBS) = ZCMALT*RG
  ENDIF
ENDDO
IMXBDY=MAXVAL(ICMBDY(:))

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will constitude
!                 the 'request' for PP-calculations, later.

IVNMRQ(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI
ZVERTP_L(:,1:IMXBDY)=RMDI
IF(LLREO3) THEN
  ALLOCATE(ZPRES_AK(KDLEN,KDBDY,JPMX_AK),&
         & ZWEIGHT_AK(KDLEN,KDBDY,JPMX_AK),&
         & ZPRIOR_AK(KDLEN,KDBDY,JPMX_AK), &
         & INAK(KDLEN,KDBDY))
  INAK(:,1:IMXBDY)=0
  ZPRES_AK(:,1:IMXBDY,1:JPMX_AK)=RMDI
  ZWEIGHT_AK(:,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
  ZPRIOR_AK(:,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
  ZLIDPRES(:,1:IMXBDY)=RMDI
ENDIF

!OCL NOVREC
NEW_BODY_LOOP: DO IBODY=1,MLNKH2B(KDLEN+1)-1
  JOBS = MBODYJOBS(IBODY)
  JBODY = IBODY + 1 - MLNKH2B(JOBS)

  IVNMRQ(JOBS,JBODY) = ROBODY(IBODY,MDBVNM)

  !*          3.3.0 Surface analysis variables:
  !                 1. SNOW DEPTH (VARNO%SDEPTH=71)
  !                 2. SNOWFALL (VARNO%SFALL=92)
  !                 3. RAIN (VARNO%RR=80)

  IF(ROBODY(IBODY,MDBVNM) == VARNO%SDEPTH .OR.&
   & ROBODY(IBODY,MDBVNM) == VARNO%SFALL .OR.&
   & ROBODY(IBODY,MDBVNM) == VARNO%RR      ) THEN  
    IVNMRQ(JOBS,JBODY) = 0
  ELSE
    IVNMRQ(JOBS,JBODY) = ROBODY(IBODY,MDBVNM)
  ENDIF

  ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)
  ZVERTP_L(JOBS,JBODY)= ROBODY(IBODY,MDBPRL)

  IF(LL_RAIN .OR. LL_TCWV)THEN
    ZVERTP   (JOBS,JBODY) = YGP5%PRESF(JOBS,1,IH)
    ZVERTP_L (JOBS,JBODY) = YGP5%PRESF(JOBS,NFLEVG,IH)
  ENDIF

  IF(LLREO3) THEN
    LLREO3_AK = (SATHDR(JOBS, MDB_RETRTYPE_AT_HDR) == 1)
    IF (LLREO3_AK) THEN
      INAK(JOBS,JBODY)  = SATBODY(IBODY,MDB_NAK_AT_RESAT_AK)
      IF(INAK(JOBS,JBODY) > 0) THEN
        IF (.NOT.LL_AK) LL_AK=.TRUE.
        ZPRES_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
         & SATBODY(IBODY,MDB_PAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
        ZWEIGHT_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
         & SATBODY(IBODY,MDB_WAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
        ZPRIOR_AK(JOBS,JBODY,1:INAK(JOBS,JBODY))  = &
         & SATBODY(IBODY,MDB_APAK_AT_RESAT_AK(1:INAK(JOBS,JBODY)))
      ENDIF
    ENDIF
! BEN - Aerosol lidar backscattering (LBS, VARNO%LIBKSC, varno = 222)
    IF(IVNMRQ(JOBS,JBODY) == VARNO%LIBKSC ) ZLIDPRES(JOBS,JBODY) = ROBODY(IBODY,MDBPPP)
  ENDIF

ENDDO NEW_BODY_LOOP

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
  & YGP5%APHI(:,NFLEVG,IH),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two 
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT) &
 & CALL HQSCATT(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)

!     ------------------------------------------------------------------
!        4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities 
!                 --------------------------------------------

!*          4.0   Preset to missing

ZHOFX(:,:)=RMDI

! AJGDB section for old observation operators
! Note that crucially this is now a loop over true ODB varnos, rather than over 
! the implicit variable index x used in NVNUMB(x)
! ==============================================
VNM_LOOP: DO JVNM=1,NVNUMAX

  CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
  IF(CLV == 'XXXXXXXXXX') CYCLE VNM_LOOP

  !*          4.2   Extract positions in the volume JOBS*JBODY which
  !                 contain IIVNM. Positions are in INPLV and counts in ICOUNT.
  ! AJGDB these loops in HOPTL are subtly different to HOP (Tl=MBODYJOBS loops) and obsop_varno_subset does not work here!
  ICOUNT(:)=0
  DO IBODY=1,MLNKH2B(KDLEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(IVNMRQ(JOBS,JBODY) == JVNM) THEN
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(1:KDLEN))
  IF(IMXCOUNT == 0) CYCLE VNM_LOOP

  ! AJGDB this needs to stay until filling ZHOFX becomes the job of lower-level obsops:
  IF(JVNM==VARNO%V .OR. (JVNM==VARNO%V10M .OR. JVNM==VARNO%SCATDD)) CYCLE VNM_LOOP

  !*          4.3.1 Are GHG  and CHEM operators required or not
  LLGHG=.FALSE.
  DO JGHG=1,NGHG
    LLGHG(JGHG)=CLV == TRIM(YGHG(JGHG)%CNAME)
  ENDDO

  LLCHEM=.FALSE.
  DO JCHEM=1,NCHEM
    IF(YCHEM(JCHEM)%LASSIM) THEN
      LLCHEM(JCHEM)=CLV == TRIM(YCHEM(JCHEM)%CNAME)
    ENDIF
  ENDDO

  !*          4.4   winds need special treatment
  LL_LAYER=.FALSE. ! AJGDB set later where needed
  LL_WIND =JVNM==VARNO%U   .OR. (JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF) 
  LL_SPEED=(JVNM==VARNO%FF .OR. JVNM==VARNO%SCATWS)
  LL_NONLINEAR=JVNM==VARNO%RH2M .OR. LL_SPEED

  !*          4.5   Now that we know the number of data, of this variable,
  !                 allocate the array to hold PP-values (ZXPP) and
  !                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)
  !                 TOVS may need emissivities (ZEM5) from obs arry.

  IDF=2
  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
  ALLOCATE(ZXPP5(KDLEN,IMXCOUNT,IDF))
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  ALLOCATE(ZRCH(KDLEN,IMXCOUNT))
  ALLOCATE(LLACTIVE(KDLEN,IMXCOUNT))  
  ALLOCATE(ZVPOBSA(KDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS5A(KDLEN,IMXCOUNT))
  ZVPOBS(:,:)=RMDI
  ZVPOBS(:,:)=Z500HPA
  ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  ZVPOBS_L(:,:)=Z500HPA
  ALLOCATE(ZVPOBS5(KDLEN,IMXCOUNT))
  ALLOCATE(ZORDIF(KDLEN))
  IF(LL_RAD_OP) THEN
    ALLOCATE(ZEM (KDLEN,IMXCOUNT))
    ZEM (:,:)=0.0_JPRB
    ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
    ZEM5(:,:)=1.0_JPRB
    ALLOCATE(ZEMIS (KDLEN,IMXCOUNT))
    ALLOCATE(ZEMIS5 (KDLEN,IMXCOUNT))
  ENDIF
  ALLOCATE(ZTAUC5(KDLEN,NFLEVG))
  ALLOCATE(ZTAUC(KDLEN,NFLEVG))

  IF(LLREO3) THEN
    ALLOCATE(IAK(KDLEN,IMXCOUNT))
    IAK(:,:)=0.0_JPRB
    ALLOCATE(ZPAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZPAK(:,:,:)=Z500HPA
    ALLOCATE(ZWAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZWAK(:,:,:)=0.0_JPRB
    ALLOCATE(ZAPAK(KDLEN,IMXCOUNT,JPMX_AK))
    ZAPAK(:,:,:)=0.0_JPRB
  ENDIF

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,KDLEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
        IF(LLREO3) THEN
          LLREO3_AK = (SATHDR(JOBS, MDB_RETRTYPE_AT_HDR) == 1)
          IF (LLREO3_AK) THEN
            IAK(JOBS,JNLV)=INAK(JOBS,IBDY)
            IF(IAK(JOBS,JNLV) > 0) THEN
              ZPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                 & ZPRES_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
              ZWAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                 & ZWEIGHT_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
              ZAPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                 & ZPRIOR_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
           ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  IF(LL_RAD_OP) THEN
    DO JNLV=1,IMXCOUNT
      DO IJB = 1, KDLEN
        IF( JNLV <= ICOUNT(IJB) )THEN
          JB1 = MLNKH2B(IJB)
          JB2 = IPNLV(IJB,JNLV)
          JB3 = JB1 + JB2 - 1
          ZEM5(IJB,JNLV)=SATBODY(JB3,MDB_EMIS_RTIN)
          !* to avoid mismatch between preset emissivities and land/sea flag
          IF( ZEM5(IJB,JNLV) >  1.00_JPRB .AND. &
            & YGP5%LS(IJB,IH)      >= 0.01_JPRB         )THEN
            ZEM5(IJB,JNLV)=1.0
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  !*          4.6   Call the appropriate PPOBSA routine

  !*          4.6.1 Upper air operators
  IF( (JVNM==VARNO%U .AND. .NOT.LL_MEAN_UV)  .OR.                       &
   & JVNM==VARNO%LOS.OR.&
   & JVNM==VARNO%T  .OR. JVNM==VARNO%RH  .OR. (&
   & JVNM==VARNO%FF .AND. IOBSTYPE /= NSCATT) .OR.&
   & JVNM==VARNO%RHLAY .OR. JVNM==VARNO%PWC.OR. JVNM==VARNO%Q  .OR.&
   & JVNM==VARNO%Z  .OR. JVNM==VARNO%DZ .OR. JVNM==VARNO%O3LAY.OR.&
   & JVNM==VARNO%SATCL ) THEN

    ! Identify and deal with layer quantities
    ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
    LL_LAYER = ( JVNM == VARNO%DZ  .OR. JVNM == VARNO%PWC .OR. &
               & JVNM == VARNO%RHLAY .OR. JVNM == VARNO%O3LAY )
    IF(LL_LAYER) THEN
      IF (JVNM == VARNO%RHLAY) THEN
        ZLAYL(1:2)=(/0.5_JPRB,0.5_JPRB/)
      ELSE
        ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
      ENDIF
    ENDIF

    CALL PPOBSATL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,NFLEVG,NPPM, &
     & ZVPOBS,YGP5%OROG(:,IH),&
     & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
     & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
     & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
     & IDF,ZXPP,&
     & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
     & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
     & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
     & YDGOM)

    !*          4.6.1b Upper air operators, lower level

    IF(LL_LAYER) THEN
      CALL PPOBSATL(KDLEN,KDLEN,&
       & IMXCOUNT,CLV,ICOUNT,NFLEVG,NPPM, &
       & ZVPOBS_L,YGP5%OROG(:,IH),&
       & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
       & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF-1,ZXPP(1,1,2),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YDGOM)
    ENDIF

    !*          4.6.1c Variational bias correction for O3

    IF (LVARBC .AND. JVNM==VARNO%O3LAY) THEN
      DO JOBS=1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), &
       & IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, KDLEN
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

      CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH),ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,2)/=RMDI) &
           & ZXPP(JOBS,JNLV,2) = ZXPP(JOBS,JNLV,2) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
    ENDIF

    !*          4.6.1d Variational bias correction for TCWV

    IF (LVARBC .AND. LL_TCWV .AND. JVNM==VARNO%PWC) THEN
      DO JOBS = 1,KDLEN
        ZLAT (JOBS) = ROBHDR (JOBS,MDBLAT) * RDEGREES
        ZLON (JOBS) = ROBHDR (JOBS,MDBLON) * RDEGREES
        IF (ZLON (JOBS) < 0.0) ZLON (JOBS) = ZLON (JOBS) + 360.0

        ZNVANG     (JOBS) = RMDI
        ZSOLZENANG (JOBS) = RMDI
        ZSOLHOUR   (JOBS) = 0.0_JPRB !check this if solar hour is required
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & IXVARBC(KDLEN,IMXCOUNT))

      ZXPRED(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, KDLEN, &
       & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH), YGP5%QF(:,1:NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), YGP5%TF(:,NFLEVG,IH), &
       & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,2)/=RMDI) &
           & ZXPP(JOBS,JNLV,2) = ZXPP(JOBS,JNLV,2) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC) 
    ENDIF

    !*          4.6.1e Variational bias correction for AIREP T

     IF (LBC_AIREP .AND. LVARBC .AND. LL_AIREP .AND. JVNM==VARNO%T) THEN
       DO JOBS = 1,KDLEN
         ZLAT (JOBS) = ROBHDR (JOBS,MDBLAT) * RDEGREES
         ZLON (JOBS) = ROBHDR (JOBS,MDBLON) * RDEGREES
         IF (ZLON (JOBS) < 0.0) ZLON (JOBS) = ZLON (JOBS) + 360.0

       ENDDO

       ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
        & IXVARBC(KDLEN,IMXCOUNT),ZDPDT(KDLEN))

      ZXPRED(:,:)=RMDI
!      ZDpDt(:) = 1.0_JPRB
!*
      DO JOBS = 1,KDLEN
        ZDPDT(JOBS) = ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
      ENDDO
!*
       DO JNLV=1,IMXCOUNT
         DO JOBS = 1,KDLEN
           IF (JNLV > ICOUNT(JOBS)) CYCLE
           IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
           IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
         ENDDO
       ENDDO

       CALL VARBC_PRED_AIREP (KDLEN, ZDPDT(:), &
          & JPMXNPRED, ZXPRED)

       CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
        & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))
 
       DO JNLV = 1,IMXCOUNT
         DO JOBS = 1,KDLEN
           IF (JNLV>ICOUNT(JOBS)) CYCLE
           IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
            & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
         ENDDO
       ENDDO
       DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)
     ENDIF

    !*          4.6.1f Variational bias correction for RADIOSONDE T

     IF (LBC_RSONDE .AND. LVARBC .AND. LL_RSONDE .AND. JVNM == VARNO%T) THEN

       ALLOCATE(ZXPPB(KDLEN,1,1),ZXPRED(0:JPMXNPRED,KDLEN), &
        & IXVARBC(KDLEN,1),ZPRESRAD(KDLEN),ZSOLAR(KDLEN))

      ZXPRED(:,:)=RMDI
      DO JOBS= 1, KDLEN
         ZLAT (JOBS) = ROBHDR (JOBS,MDBLAT) * RDEGREES
         ZLON (JOBS) = ROBHDR (JOBS,MDBLON) * RDEGREES
         IF (ZLON (JOBS) < 0.0) ZLON (JOBS) = ZLON (JOBS) + 360.0

         ZZLAT   = ROBHDR(JOBS,MDBLAT) * RDEGREES
         ZZLON   = ROBHDR(JOBS,MDBLON) * RDEGREES
         IOBDATE = ROBHDR(JOBS,MDBDAT)
         IYEAR   = IOBDATE/10000
         IMONTH  = IOBDATE/100 - IYEAR*100
         IDAY    = IOBDATE - (IYEAR*10000+IMONTH*100)
         IOBTIME = ROBHDR(JOBS,MDBETM)
         IHOUR   = IOBTIME/10000
         CALL DIURNAL ( IMONTH, IDAY, IHOUR, ZZLAT, ZZLON, ZSOLAR(JOBS))
!        ZSOLAR(JOBS)= ROBHDR(JOBS,MDB_SOLAREL_AT_CONV)
       ENDDO
!*
       DO JNLV=1,IMXCOUNT
         ICOUNTX(:)=0
         IXVARBC(:,1)=0
         DO JOBS = 1,KDLEN
           IF (JNLV > ICOUNT(JOBS)) CYCLE
           IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
           ICOUNTX (JOBS  ) = 1
           ZPRESRAD(JOBS  ) = ROBODY(IBODY,MDBPPP              )
           IXVARBC (JOBS,1) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
         ENDDO
         CALL VARBC_PRED_RSONDE (KDLEN, ZPRESRAD, ZSOLAR, JPMXNPRED, ZXPRED)

         CALL VARBC_BIASTL (IXVARBC, 1, ICOUNTX, KDLEN, KDLEN, &
          & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

         DO JOBS = 1,KDLEN
           IF (JNLV>ICOUNT(JOBS)) CYCLE
           IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
            & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,1,1)
         ENDDO
       ENDDO
       DEALLOCATE(ZXPPB, ZXPRED, IXVARBC, ZPRESRAD, ZSOLAR)

     ENDIF
    !*          4.6.2 Surface operators

  ELSEIF((JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF) .OR. JVNM==VARNO%T2M .OR.&
     & JVNM==VARNO%RH2M .OR.(&
     & JVNM==VARNO%FF .AND. IOBSTYPE == NSCATT) .OR.&
     & JVNM==VARNO%SCATWS  .OR. JVNM==VARNO%TS) THEN

    ! Hack to get scatterometer windspeeds treated right
    IF(JVNM==VARNO%FF) CLV='FFS'

    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(:)=ZINTHUV(:)
    ELSE
      ZINTH(:)=2.0_JPRB*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOPTL: PPOBSAS requires LL_SFC_OP=.T.')
    !     ZXPP5 to contain ZRH2M5, needed as H2-operator is non-linear.
    IF(.NOT.LCACHMT) THEN
      IF(LL_NONLINEAR) CALL PPOBSAS(KDLEN,KDLEN,&
       & IMXCOUNT,CLV,ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,&
         & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
         & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),YGP5%ES(:,:,IH),YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),&
         & IDF,ZXPP5)
      CALL PPOBSASTL(KDLEN,KDLEN,IMXCOUNT,CLV,ZINTH,IOBSTYPE,ICOUNT, &
       & NFLEVG,&
       & ZZ0SCAT,&
       & YGP%PRESF(:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QN(:,1:NFLEVG,IH),&
       & YGP%CPTGZ(:,IH),YGP%CPTS(:,IH),YGP%APHI(:,:,IH),YGP%BN(:,IH),YGP%BM(:,IH),YGP%BH(:,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
       & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),YGP5%ES(:,:,IH),YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),ZXPP5)
      IF(IOBSTYPE == NSCATT .AND. .NOT.LQSCATT) &
       & ZXPP(:,2,1:2)=ZXPP(:,1,1:2)      ! U/V-comp, 2nd ambig wind  
! U/V-comp, 2nd ambig wind  
! U/V-comp, 2nd ambig wind  
    ELSE
      IF(LL_NONLINEAR) CALL PPOBSAC(YDSURF,KDLEN,KDLEN,IMXCOUNT,&
       & CLV,ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZOROGOB,YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%SST(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),YDGOM5,&
       & IDF,ZXPP5)
      CALL PPOBSACTL(YDSURF,KDLEN,KDLEN,IMXCOUNT,CLV,ZINTH,&
       & IOBSTYPE,ICOUNT,NFLEVG,&
       & YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%GEOPH(:,:,IH),YGP%GEOPF(:,:,IH),&
       & YGP%CP(:,:,IH),YGP%RF(:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),&
       & YGP%TS(:,IH),YGP%WS(:,IH),YGP%SN(:,IH),YGP%Z0(:,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),ZXPP5,YDGOM5)
    ENDIF

    !*          4.6.3 Surface pressure, with height as vertical coordinate
    !                 ZVPOBS is height

  ELSEIF(JVNM==VARNO%PS) THEN

    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZTL(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZVPOBS,&
     & YGP5%OROG(:,IH),ISLCT,LLEXTLI,&
     & YGP%PXZ(:,:,:,IH),YGP%PXZD(:,:,:,IH),YGP%GEOPH(:,:,IH),YGP%GEOPF(:,:,IH),YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%TSTAR(:,IH),&
     & IDF,ZXPP,&
     & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%TSTAR(:,IH))

    !*          4.6.3.1 Variational bias correction for Ps

    IF (LVARBC .AND. LBC_SFCOBS_PS) THEN

      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
             & IXVARBC(KDLEN,IMXCOUNT))
      IXVARBC(:,:)=NMDI
      ZXPRED(:,:)=RMDI

      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO

      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)

    ENDIF  ! VarBC for Ps

    !*          4.6.5 All-sky radiances

  ELSEIF(JVNM==VARNO%RAWBT .AND. LL_MWAVE) THEN

    CALL MWAVE_WRAPPER(YGP5, YDGP=YGP, LDTL = .TRUE.)

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF(MWAVE_OK(INT(SATBODY(IBODY,MDB_DATUM_TBFLAG),JPIM)))THEN
          ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_TBVALUETL)
        ELSE
          ZXPP(JOBS,JNLV,1)= RMDI
        ENDIF
      ENDDO
    ENDDO

    !*          4.6.5 Radiances

  ELSEIF(JVNM==VARNO%RAWBT .AND. .NOT. LL_MWAVE) THEN

    !*          4.5.5a Allocates and fill lat/lon, angles

    IF(.NOT.LL_RAD_OP) CALL ABOR1('HOPTL: RADTR requires LL_RAD_OP=.T.')
    ALLOCATE(ZPS (KDLEN))
    ALLOCATE(ZT2M (KDLEN))
    ALLOCATE(ZQ2M (KDLEN))
    ALLOCATE(ZCTOP (KDLEN))
    ALLOCATE(ZCAMT (KDLEN))
    ALLOCATE(ZPS5(KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))
    ALLOCATE(ZCTOP5(KDLEN))
    ALLOCATE(ZCAMT5(KDLEN))
    ALLOCATE(ZTS5_UPDATED(KDLEN))
    DO JOBS = 1,KDLEN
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
    ZTS5_UPDATED=YGP5%TS(:,IH)
    ALLOCATE(ZTBTOT(KDLEN,IMXCOUNT))

    !*          4.5.5b Preparations if RTTOV-internal interpolation is used

    CALL HRADP_ML_TL(KDLEN,KDLEN,KSET,ZNVANG,ZZEANG,ICOEF,&
      & YGP%PRESH(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),&
      & ZPS,YGP%TS(:,IH),ZT2M,ZQ2M,ZCTOP,ZCAMT ,&
      & YGP5%PRESF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
      & ZPS5,ZTS5_UPDATED,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,YGP%O3F(:,1:NFLEVG,IH),YGP5%O3F(:,:,IH),YDGOM) 

    !*          4.6.5d Call radiative transfer model, RTTOV5

    IF (((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.((&
      & ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
      ZCTOP5(:)=500.0_JPRB
      ZCAMT5(:)=0.0_JPRB
      DO JOBS=1,KDLEN
        ZCTOP5(JOBS) = SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)
        ZCAMT5(JOBS) = SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)
      ENDDO
    ENDIF

      ! Do not compute TL/AD of the radiative transfer for passive data !
      ICOUNTA(:) = 0                                                   !
      LLACTIVE(:,:) = .FALSE.                                           !
      DO JNLV=1,IMXCOUNT                                               !
        DO JOBS=1,KDLEN                                                 !
          IF (JNLV>ICOUNT(JOBS)) CYCLE                                 !
          IBDY=IPNLV(JOBS,JNLV)                                        !
          IBODY = MLNKH2B(JOBS)+(IBDY-1)                               !
          ! Get status of data                                         !
        IDSTA = IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDPABP, NCMDPAOC)
        IF (IDSTA /= 1) THEN
          ICOUNTA(JOBS) = ICOUNTA(JOBS) + 1                            !
          LLACTIVE(JOBS,JNLV) = .TRUE.                                  !
          ! New arrays for non-passive channels only                   !
          ZRCH(JOBS,ICOUNTA(JOBS))  = ZVPOBS(JOBS,JNLV)                !
          ZEMIS(JOBS,ICOUNTA(JOBS)) = ZEM(JOBS,JNLV)                   !
          ZEMIS5(JOBS,ICOUNTA(JOBS))= ZEM5(JOBS,JNLV)                  !
        ENDIF
        ENDDO                                                          !
      ENDDO                                                            !
      !------------------------------------------------------------------!
      ZTBTOT=RMDI
      CALL RADTR_ML_TL(ICOEF,ISENSOR,KDLEN,KDLEN,IMXCOUNT,ICOUNTA,&
        & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZRCH,&
        & SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM,&
        & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,YGP5%OROG(:,IH),       &
        & YGP%PRESF(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YLGEMSPROF,&
        & ZPS,YGP%TS(:,IH),ZT2M,ZQ2M,ZCTOP,ZCAMT ,YGP%UF(:,NFLEVG,IH),YGP%VF(:,NFLEVG,IH),ZEMIS,&
        & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YLGEMSPROF5,&
        & ZPS5,ZTS5_UPDATED,YGP5%LS(:,IH),ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5 ,YGP5%UF(:,NFLEVG,IH),YGP5%VF(:,NFLEVG,IH),ZEMIS5,&
        & ZXPP,ZTBTOT)
      IF (LECMWF) THEN
        IF(SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM) ZXPP(:,:,1) = ZTBTOT
        ZXPP(:,:,1) = ZTBTOT
      ENDIF

      IF((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) ZXPP(:,:,1) = ZTBTOT
      IF((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI) ZXPP(:,:,1) = ZTBTOT

      !------------------------------------------------------------------!
      DO JOBS=1,KDLEN                                                   !
        ZXPP(JOBS,:,1) = UNPACK(ZXPP(JOBS,1:ICOUNTA(JOBS),1), &!
         & MASK=LLACTIVE(JOBS,:), FIELD=0.0_JPRB)       !
      ENDDO                                                            !
      !------------------------------------------------------------------!  


    !*          4.6.5e Variational bias correction

    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        IVISNIR(JOBS) = SATHDR(JOBS,MDB_CLDCOVER_AT_RADIANCE)
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & IXVARBC(KDLEN,IMXCOUNT), ZCLD(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      ! For quite all sensor, we don't want to use the cloud information in VarBC:
      ZMAX_CLD=0.0_JPRB
      ! ... exception for IASI and AIRS at Meteo-F:
      IF (.NOT.LECMWF .AND. (ISENSOR == INST_ID_AIRS .OR. &
                           & ISENSOR == INST_ID_IASI)) THEN
        ZMAX_CLD=1.0_JPRB
      ENDIF
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZCLD(JOBS,JNLV)=MIN(ZMAX_CLD, REAL(IBITS( &
                              & INT(ROBODY(MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1,MDBDEV1)), &
                              & ND1EVENT%CONTAM_CLD_FLAG-1, 1), JPRB))
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, KDLEN, &
       & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH), YGP5%QF(:,1:NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), YGP5%TS(:,IH), &
       & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1), PCLD=ZCLD, KVISNIR=IVISNIR)

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZCLD, IXVARBC)
    ENDIF

    !*          4.6.5f Deallocate radiance arrays

    DEALLOCATE(ZPS,ZT2M,ZQ2M,ZPS5,ZT2M5,ZQ2M5,ZCTOP,ZCAMT,ZCTOP5,ZCAMT5,ZTBTOT,ZTS5_UPDATED)

    !*          4.6.6 Mean layer wind (for SATOB/AMVs)

  ELSEIF(JVNM==VARNO%U .AND. LL_MEAN_UV) THEN

    SELECT CASE (TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER))   
      !*           4.6.6a Function averaging
    CASE ('Gauss average','Boxcar average')
      ALLOCATE(ZUV5(KDLEN,NFLEVG,2))
      ALLOCATE(ZUV(KDLEN,NFLEVG,2))
      ALLOCATE(ZW5(KDLEN,NFLEVG))
      ALLOCATE(ZW(KDLEN,NFLEVG))
      ALLOCATE(ZTAU(KDLEN,IMXBDY,NFLEVG))

      CALL MEANUV_WEIGHTSTL(KDLEN,KDLEN,IMXCOUNT,NFLEVG,  &
       & SATOBGRP_TABLE(IGRP)%OBS_OPER,ZTAU,ZVPOBS,&
       & YGP5%PRESF(:,:,IH),YGP%PRESF(:,:,IH),SATOBGRP_TABLE(IGRP)%SIGMA,ZW5,ZW)  

      ZUV5(:,1:NFLEVG,1) = YGP5%UF(:,1:NFLEVG,IH)
      ZUV5(:,1:NFLEVG,2) = YGP5%VF(:,1:NFLEVG,IH)
      ZUV(:,1:NFLEVG,1) = YGP%UF(:,1:NFLEVG,IH)
      ZUV(:,1:NFLEVG,2) = YGP%VF(:,1:NFLEVG,IH)

      CALL MEANUV_AVERAGETL(KDLEN,KDLEN,IMXCOUNT,NFLEVG,ZUV5,ZUV,&
       & ZW5,ZW,ZXPP)

      DEALLOCATE(ZUV5,ZUV,ZW5,ZW,ZTAU)

    END SELECT

    !*           4.6.7  Call the GPSRO forward model

  ELSEIF (JVNM==VARNO%BEND_ANGLE) THEN

    IF (KHORIZ == 1) THEN

      CALL GPSRO_TL(KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,YGP5%PRESF(:,:,IH),YGP%PRESF(:,:,IH),&
       & YGP5%TF(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP5%QF(:,:,IH),YGP%QF(:,1:NFLEVG,IH),YGP5%GEOPF(:,:,IH),YGP%GEOPF(:,:,IH),ZXPP)  

    ELSE 

      CALL GPSRO_2DTL(KDLEN,KDBDY,KHORIZ,IMXCOUNT,KDLEN,IVNMRQ,YGP5%PRESF,YGP%PRESF,&
       & YGP5%TF,YGP%TF(:,1:NFLEVG,:),YGP5%QF,YGP%QF(:,1:NFLEVG,:),YGP5%GEOPF,YGP%GEOPF,ZXPP)  


    ENDIF


    !*           4.5.8  Call the AOD tangent linear model
  ELSEIF (JVNM==VARNO%AEROD) THEN

  IF(L_AOD_DUALCV_OP) THEN
    CALL AOD_DUALCV_TL(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                 & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
  ELSE
    CALL AOD_TL(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                 & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
  ENDIF
!BEN - Variational bias correction for aerosol optical depth
    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

     ZSOLAR(:) = RMDI ! Not used for calculation of AOD bias correction

! BEN calculate total cloud cover using subroutine phys_ec/cdlpp.F90
     LLCLDCOVER=.TRUE.

    ALLOCATE(ZAUX1(KDLEN,NFLEVG), ZAUX2(KDLEN,NFLEVG), ZAUX3(KDLEN,NFLEVG))
    ALLOCATE(ZCLW15(KDLEN,NFLEVG), ZCIW15(KDLEN,NFLEVG), ZCC15(KDLEN,NFLEVG))
    ALLOCATE(ZT15(KDLEN,NFLEVG))

    ZCLW15(:,:)= YGP5%CLWF(:,1:NFLEVG,IH) ! redimension cloud arrays
    ZCIW15(:,:)= YGP5%CIWF(:,1:NFLEVG,IH)
    ZCC15(:,:) = YGP5%CCF(:,1:NFLEVG,IH)
    ZT15(:,:)  = YGP5%TF(:,1:NFLEVG,IH)

     CALL  CLDPP_SIMPLIFIED (&
         & 1 , KDLEN  , KDLEN   , NFLEVG,&
         & YGP5%PRESH(:,:,IH)   , YGP5%PRESF(:,:,IH) ,  ZCC15   , ZCLW15, ZCIW15, ZT15,&
         & ZLAT  , ZLON , &
         & LLCLDCOVER  , ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5  , ZTCC5,&
         & ZAUX1    , ZAUX2  , ZAUX3 )

     CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)


      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
      DEALLOCATE(ZAUX1,ZAUX2,ZAUX3)
      DEALLOCATE(ZCLW15,ZCIW15,ZCC15)
      DEALLOCATE(ZT15)

    ENDIF

    !*           4.5.11  Call the Cloud Optical Depth tangent linear model
  ELSEIF (JVNM==VARNO%COD) THEN

    CALL COD_OPTL(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH), &
                 & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YGP5%LS(:,IH), YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH), ZXPP,ZTAUC)

    !*           4.5.12  Call the tangent linear model for the fine mode aerosol optical depth (RAO)
  ELSEIF (JVNM==VARNO%RAO) THEN

    CALL RAO_TL(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                 & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)

!BEN - Variational bias correction for fne mode aerosol optical depth (RAO)
    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        IVISNIR(JOBS) = 0.0_JPRB
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBOMF)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI
      ZTCC5(:)  = RMDI

      CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH), ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))


      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, ZOMF, IXVARBC)
    ENDIF

    !!*           4.5.14  Call the tangent linear model for multi-channel aerosol optical depth 
    !  ELSEIF (JVNM==VARNO%OD) THEN
    !!  No obs operator yet

!*           4.5.15  Call the tangent linear model for the lidar backscattering
  ELSEIF (JVNM==VARNO%LIBKSC) THEN

! BEN - For now it only works with SINGLE AEROSOL CV - abort if otherwise
   IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOPTL: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOPTL: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ELSE

     DO JLEN=1,KDLEN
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
      ALLOCATE(ZGEOPLID(1,IMXCNTLID))
      CALL PPOBSA(1,1,IMXCNTLID,'Z',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZGAUX)

! Save geopotential from traj to lidar-specific geopotential array
       ZGEOPLID5(:,:) = ZGAUX(:,:,1)

       ZGAUX(:,:,:) = 0.0_JPRB
      CALL PPOBSATL(1,1,IMXCNTLID,'Z',ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP%PXP(JLEN,:,:,IH),YGP%PXPD(JLEN,:,:,IH),&
       & YGP%UF(JLEN,1:NFLEVG,IH),YGP%VF(JLEN,1:NFLEVG,IH),YGP%TF(JLEN,1:NFLEVG,IH),YGP%QF(JLEN,1:NFLEVG,IH),YGP%O3F(JLEN,1:NFLEVG,IH),&
       & YGP%CLWF(JLEN,1:NFLEVG,IH),YGP%CIWF(JLEN,1:NFLEVG,IH),YGP%CCF(JLEN,1:NFLEVG,IH),YGP%TSTAR(JLEN:JLEN,IH),YGP%T0(JLEN:JLEN,IH),&
       & YGP%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZGAUX,&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & YDGOM)

! Save geopotential perturbation to lidar-specific geopotential array
       ZGEOPLID(:,:) = ZGAUX(:,:,1)
      DEALLOCATE(ZGAUX)

      IDFS=6
      ALLOCATE(ZTQOPP5(1,IMXCNTLID,IDFS))
      ALLOCATE(ZTQOPP (1,IMXCNTLID,IDFS))
      ALLOCATE(ZCO2LID5(1,IMXCNTLID))
      ALLOCATE(ZCO2LID (1,IMXCNTLID))
      ALLOCATE(ZNO2LID5(1,IMXCNTLID))
      ALLOCATE(ZNO2LID (1,IMXCNTLID))
      ALLOCATE(ZLISIS (1,NWLID,0:IMXCNTLID))
      ALLOCATE(ZLISIT (1,NWLID,0:IMXCNTLID))

      CALL PPOBSA(1,1,IMXCNTLID,'TV1',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5(JLEN,:))
      CALL PPOBSATL(1,1,IMXCNTLID,'TV1',ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP%PXP(JLEN,:,:,IH),YGP%PXPD(JLEN,:,:,IH),&
       & YGP%UF(JLEN,1:NFLEVG,IH),YGP%VF(JLEN,1:NFLEVG,IH),YGP%TF(JLEN,1:NFLEVG,IH),YGP%QF(JLEN,1:NFLEVG,IH),YGP%O3F(JLEN,1:NFLEVG,IH),&
       & YGP%CLWF(JLEN,1:NFLEVG,IH),YGP%CIWF(JLEN,1:NFLEVG,IH),YGP%CCF(JLEN,1:NFLEVG,IH),YGP%TSTAR(JLEN:JLEN,IH),YGP%T0(JLEN:JLEN,IH),&
       & YGP%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZTQOPP,&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & YDGOM,&
       & YDGEMSPROF=YLGEMSPROF(JLEN,:),YDGEMSPROF5=YLGEMSPROF5(JLEN,:))


! For now, contribution from NO2 is neglected
      ZNO2LID5(1,:) = 0.0_JPRB
      ZNO2LID (1,:) = 0.0_JPRB
! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg
      ZCO2LID (1,:) = 0.0_JPRB ! perturbations in CO2 are not considered

! BEN - now call the tangent linear of the lidar operator
      CALL AER_LIDSIMTL ( 1, 1, IMXCNTLID , IDFS,  ZPRESLID ,  &
                      & ZCO2LID5, ZNO2LID5 , ZGEOPLID5, ZTQOPP5  ,YLGEMSPROF5(JLEN,:), &
                      & ZCO2LID , ZNO2LID  , ZGEOPLID , ZTQOPP   ,YLGEMSPROF(JLEN,:) , &
                      & ZLISIS , ZLISIT  )

! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.TRUE. ! true if lidar data are from satellite, false if from ground-based stations

      IF(LLIDSAT) THEN
        ZXPP(JLEN,1:IMXCNTLID,1) = ZLISIT (1,2,1:IMXCNTLID) ! 2 corresponds to 532 nm -
                                                  !again this info will have to come from ODB
      ELSE
         ZXPP(JLEN,1:IMXCNTLID,1) = ZLISIS (1,2,1:IMXCNTLID)
      ENDIF

      DEALLOCATE(ZTQOPP5,ZCO2LID5,ZNO2LID5)
      DEALLOCATE(ZTQOPP ,ZCO2LID ,ZNO2LID )
      DEALLOCATE(ZGEOPLID5)
      DEALLOCATE(ZGEOPLID )
      DEALLOCATE(ZLISIS,ZLISIT)
      DEALLOCATE(ZPRESLID)

    ENDDO ! End loop over horizontal points

!BEN - Variational bias correction for lidar aerosol backscatter (LBS) 
    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        IVISNIR(JOBS) = 0.0_JPRB
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBOMF)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI
      ZTCC5(:)  = RMDI ! For now total cloud cover is only used for total aod
      CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH), ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH),ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, ZOMF, IXVARBC)
    ENDIF

  ENDIF ! BEN - end loop on AER DUAL CV

    !*           4.5.9  Limb radiances
  ELSEIF (JVNM==VARNO%LIMB_RADIANCE) THEN

    IF (KHORIZ == 1) THEN

      CALL RTL_HOP_1D_TL(&
       & KDLEN,KDLEN,IMXCOUNT,ICOUNT,IOBSTYPE,Y_LIMBGRP_TABLE(IGRP),        &
       & ZVPOBS,ZVPOBS_L,YGP5%OROG(:,IH),                                           &
       & YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YGP%PXP(:,:,:,IH), YGP%PXPD(:,:,:,IH),  YGP%UF(:,1:NFLEVG,IH), YGP%VF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%QF(:,1:NFLEVG,IH), YGP%O3F(:,1:NFLEVG,IH), &
       & YGP%CLWF(:,1:NFLEVG,IH),  YGP%CIWF(:,1:NFLEVG,IH),  YGP%CCF(:,1:NFLEVG,IH), YGP%TSTAR(:,IH), YGP%T0(:,IH), &
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH), YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),  YGP5%TF(:,:,IH),  YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),      &
       & YGP5%CLWF(:,:,IH), YGP5%CIWF(:,:,IH), YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & ZXPP,YDGOM)

    ELSE         

      DO IHORIZ=1,KHORIZ
        ZALPH5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_ALPH,IHORIZ)
        ZLNPR5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_LNPR,IHORIZ)
        ZALPH_2D(:,:,IHORIZ)=YGP%PXYB(:,:,YYTXYB%M_ALPH,IHORIZ)
        ZLNPR_2D(:,:,IHORIZ)=YGP%PXYB(:,:,YYTXYB%M_LNPR,IHORIZ)
      ENDDO

      CALL RTL_HOP_2D_TL(&
       & KDLEN,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,IOBSTYPE,Y_LIMBGRP_TABLE(IGRP),  &
       & ZVPOBS,ZVPOBS_L,YGP5%OROG,                                         &
       & YGP%PRESH, YGP%PRESF, YGP%PXP,  YGP%PXPD, YGP%UF(:,1:NFLEVG,:), YGP%VF(:,1:NFLEVG,:), &
       & YGP%TF(:,1:NFLEVG,:), YGP%QF(:,1:NFLEVG,:), YGP%O3F(:,1:NFLEVG,:), YGP%CLWF(:,1:NFLEVG,:), YGP%CIWF(:,1:NFLEVG,:), YGP%CCF(:,1:NFLEVG,:), &
       & YGP%TSTAR, YGP%T0,    &
       & ZLNPR_2D,ZALPH_2D,&
       & YGP5%PRESH,YGP5%PRESF,YGP5%PXP, YGP5%PXPD,YGP5%UF,  YGP5%VF,       &
       & YGP5%TF,   YGP5%QF,   YGP5%O3F, YGP5%CLWF,YGP5%CIWF,YGP5%CCF,      &
       & YGP5%TSTAR,YGP5%T0,   &
       & ZLNPR5_2D,ZALPH5_2D,&
       & ZXPP, YDGOM)

    ENDIF
    !*           4.6.10  Greenhouse gases
  ELSEIF (ANY(LLGHG)) THEN

    ! Identify and deal with layer quantities
    ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
    LL_LAYER = ( (.NOT.LL_AK) .AND. (.NOT.LL_ISAC) .AND. ((&
                 & JVNM == VARNO%CHEM1) .OR. (JVNM == VARNO%CHEM2) .OR. (&
                 & JVNM == VARNO%CHEM3) .OR. (JVNM == VARNO%CHEM4) .OR. (&
                 & JVNM == VARNO%CHEM5) ))
    IF(LL_LAYER) THEN
      ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
    ENDIF

    !*          4.5.11a GHG operators using averaging kernels
    IF (LL_AK) THEN
      IF(LL_GOSAT .AND. L_ACOS_CO2 .AND. JVNM==VARNO%GHG1) THEN
        CALL ACOS_AK_TL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),&
         & YLGEMSPROF,IDF,ZXPP,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ELSE
        CALL GHG_AK_TL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),&
         & YLGEMSPROF,IDF,ZXPP,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ENDIF

      !*          4.5.11b GHG operators without averaging kernels
    ELSE

      !*           Call the CO2 tangent linear model
      IF (JVNM==VARNO%GHG1) THEN

        ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
        CALL CO2_TCMR_TL(KDLEN,KDLEN,IMXCOUNT, ICOUNT, YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                & YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

      !*           Call the CH4 tangent linear model
      IF (JVNM==VARNO%GHG2) THEN

        ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
        CALL CH4_TCMR_TL(KDLEN,KDLEN,IMXCOUNT, ICOUNT, YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                 & YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

    ENDIF

    !*          4.6.1c Variational bias correction for GHG

    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, KDLEN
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

      ZTCC5(:)=RMDI

      CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH), ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (LL_AK) THEN
            IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
             & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
          ELSE
            IF (ZXPP(JOBS,JNLV,2)/=RMDI) &
             & ZXPP(JOBS,JNLV,2) = ZXPP(JOBS,JNLV,2) + ZXPPB(JOBS,JNLV,1)
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
    ENDIF

    !*           4.5.12  Reactive gases
  ELSEIF ( ANY(LLCHEM) ) THEN

    ! Identify and deal with layer quantities
    ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
    LL_LAYER = ( (.NOT.LL_AK) .AND. (.NOT.LL_ISAC) .AND. ((&
                 & JVNM == VARNO%CHEM1) .OR. (JVNM == VARNO%CHEM2) .OR. (&
                 & JVNM == VARNO%CHEM3) .OR. (JVNM == VARNO%CHEM4) .OR. (&
                 & JVNM == VARNO%CHEM5) ))
    IF(LL_LAYER) THEN
      ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
    ENDIF

    IF (LL_ISAC) THEN
      !*          4.5.12b CHEM mixing ratios
      CALL ISAC_GRGTL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
       & ZVPOBS,YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),&
       & YLGEMSPROF,IDF,ZXPP,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
    ELSE
      !*          4.5.12c CHEM columns
    IF (LL_AK) THEN
    !*            4.5.12c1 GRG operators using averaging kernels
      IF(LL_MOPITT) THEN
        CALL MOPITT_AK_TL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),&
         & YLGEMSPROF,IDF,ZXPP,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ELSE
        CALL GRG_AK_TL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),&
         & YLGEMSPROF,IDF,ZXPP,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ENDIF

    ELSE
      !*          4.5.12c2 CHEM operators without averaging kernels

      CALL PPOBSATL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,NFLEVG,NPPM, &
       & ZVPOBS,YGP5%OROG(:,IH),&
       & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
       & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YDGOM,&
       & YDGEMSPROF=YLGEMSPROF,YDGEMSPROF5=YLGEMSPROF5)

        !*          Upper air operators, lower level

      IF(LL_LAYER) THEN

        CALL PPOBSATL(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,NFLEVG,NPPM, &
         & ZVPOBS_L,YGP5%OROG(:,IH),&
         & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
         & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
         & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
         & IDF-1,ZXPP(1,1,2),&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
         & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
         & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
         & YDGOM,&
         & YDGEMSPROF=YLGEMSPROF,YDGEMSPROF5=YLGEMSPROF5)
      ENDIF
    ENDIF

      !*          4.5.12.d Variational bias correction for CHEM
    IF (LVARBC) THEN
      DO JOBS=1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      DO JOBS= 1, KDLEN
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

      ZTCC5(:)=RMDI
 
      CALL VARBC_PRED_TO3 (KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR,YGP5%UF(:,NFLEVG,IH),YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
        & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (LL_AK) THEN
            IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
             & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
          ELSE
            IF (ZXPP(JOBS,JNLV,2)/=RMDI) &
             & ZXPP(JOBS,JNLV,2) = ZXPP(JOBS,JNLV,2) + ZXPPB(JOBS,JNLV,1)
          ENDIF
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
    ENDIF
    ENDIF

    !*          4.5.9 GPS Atmospheric Path Delay
  ELSEIF(JVNM==VARNO%APDSS) THEN

    DO JOBS = 1,KDLEN
      ZOBALT=ROBHDR(JOBS,MDBALT)
      IF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
        ZORDIF(JOBS) = 0.0_JPRB
      ELSE
        ZORDIF(JOBS) = YGP5%OROG(JOBS,IH)-ZOBALT*RG
      ENDIF
    ENDDO
    CALL PPPMERTL(KDLEN,1,KDLEN,YGP%PRESH(:,NFLEVG,IH),ZORDIF,YGP%TSTAR(:,IH),YGP%T0(:,IH),ZVPOBS5,&
                 & YGP5%PRESH(:,NFLEVG,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH))

    ! Do not compute TL for passive APD data
    ICOUNTA(:) = 0
    LLACTIVE(:,:) = .FALSE.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+(IBDY-1)
        ! Get status of data
        IDSTA = IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDPABP, NCMDPAOC)
        IF (IDSTA /= 1) THEN
          ICOUNTA(JOBS) = ICOUNTA(JOBS) + 1
          LLACTIVE(JOBS,JNLV) = .TRUE.
          ! New arrays for non-passive data only
          ZVPOBSA(JOBS,ICOUNTA(JOBS))  = ZVPOBS(JOBS,JNLV)
          ZVPOBS5A(JOBS,ICOUNTA(JOBS)) = ZVPOBS5(JOBS,JNLV)
        ENDIF
      ENDDO
    ENDDO

    CALL GPSZEN_DELAYTL(KDLEN,KDLEN,IMXCOUNT,ICOUNTA,&
                       & YGP%PRESH(:,:,IH),YGP%GEOPH(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),ZOROGOB,ZVPOBS5A,&
                       & IDF,ZXPP,&
                       & YGP5%PRESH(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),ZVPOBSA)

    ! Unpack TL computed only for non-passive data, zero otherwise
    DO JOBS=1,KDLEN
      ZXPP(JOBS,:,1) = UNPACK(ZXPP(JOBS,1:ICOUNTA(JOBS),1), &
       & MASK=LLACTIVE(JOBS,:), FIELD=0.0_JPRB)
    ENDDO
    DEALLOCATE(ZVPOBSA,ZVPOBS5A)

    !*          4.5.9.1 Variational bias correction for GPS APD/ZTD

    IF (LVARBC .AND. LBC_SFCOBS_APD) THEN

      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
             & IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      IXVARBC(:,:)=NMDI

      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO

      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)

    ENDIF   ! VarBC for APD/ZTD

    !*           4.5.10 Radar doppler wind
  ELSEIF(JVNM==VARNO%DOPP) THEN

    CALL DOPPLSIM_TL(KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),&
       & YGP5%GEOPH(:,:,IH),IDF,ZXPP)

    !*           4.5.11 Case of ground-based radar rain 
  ELSEIF(JVNM==VARNO%LNPRC .AND. LL_GBRAD)THEN

      DO JNLV=1,IMXCOUNT
        DO JOBS=1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
          IF (GBRAD_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
            ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_RRVALUETL)
          ELSE
            ZXPP(JOBS,JNLV,1)=RMDI
          ENDIF
        ENDDO
      ENDDO

    !*  Variational bias correction for ground-based radar precipitation

    IF (LVARBC .AND. LBC_GBRAD) THEN
      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
             & IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      ZPRECFG(:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZPRECOBS(JOBS) = ROBODY(IBODY,MDBVAR)
          IF (ROBODY(IBODY,MDBVAR) /= RMDI .AND. ROBODY(IBODY,MDBIFC1(NUPTRA+1)) /= RMDI) THEN
            ZPRECFG (JOBS) = ROBODY(IBODY,MDBVAR) - ROBODY(IBODY,MDBIFC1(NUPTRA+1)) &
                         & - ROBODY(IBODY,MDBTORB)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
          IX = IXVARBC(JOBS,JNLV)
        ENDDO
      ENDDO

      CALL VARBC_PRED_GBRAD (KDLEN, KDLEN, &
       & ZPRECFG, ZPRECOBS, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASTL (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI) &
           & ZXPP(JOBS,JNLV,1) = ZXPP(JOBS,JNLV,1) + ZXPPB(JOBS,JNLV,1)
        ENDDO
      ENDDO
      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)
    ENDIF

    !*           4.5.12 Case of rain gauge data
  ELSEIF(JVNM==VARNO%LNPRC .AND. LL_RAINGG)THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (RAINGG_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          ZXPP(JOBS,JNLV,1)=SATBODY(IBODY,MDB_RRVALUETL)
        ELSE
          ZXPP(JOBS,JNLV,1)=RMDI
        ENDIF
      ENDDO
    ENDDO

  ENDIF

  !*          4.7   Transfer PP-values to their location in ZHOFX

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,KDLEN
      IF(JNLV > ICOUNT(JOBS)) CYCLE
      IBDY=IPNLV(JOBS,JNLV)
      IBODY = MLNKH2B(JOBS)+(IBDY-1)

      IF(LL_WIND) THEN
        ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
        ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
      ELSEIF(LL_SPEED) THEN
        ZSPEED5 = SQRT(ZXPP5(JOBS,JNLV,1)**2+ZXPP5(JOBS,JNLV,2)**2)
        IF(ZSPEED5 < 1.E-10_JPRB) THEN
          ZHOFX(JOBS,IBDY) = 0.0_JPRB
        ELSE
          ZHOFX(JOBS,IBDY) = (&
           & ZXPP5(JOBS,JNLV,1)*ZXPP(JOBS,JNLV,1) + &
           & ZXPP5(JOBS,JNLV,2)*ZXPP(JOBS,JNLV,2)   )/ZSPEED5
        ENDIF
      ELSEIF(JVNM==VARNO%LOS) THEN
        ! Horizontal line-of-sight wind operator TL
        ! Used for Aeolus Doppler Wind Lidar
        IBODY = MLNKH2B(JOBS)+(IBDY-1)
        ZAZIM=SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
        ZSIN_AZIM=SIN(ZAZIM)
        ZCOS_AZIM=COS(ZAZIM)
        ZHLS=-ZXPP(JOBS,JNLV,1)*ZSIN_AZIM-ZXPP(JOBS,JNLV,2)*ZCOS_AZIM
        ZHOFX(JOBS,IBDY)=ZHLS
      ELSEIF(LL_LAYER) THEN
        ZHOFX(JOBS,IBDY)=ZLAYL(1)*ZXPP(JOBS,JNLV,1)&
         & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
      ELSE
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDIF

    ENDDO
  ENDDO

  !*          4.8   DEALLOCATE

  DEALLOCATE(ZXPP,ZVPOBS,ZVPOBS_L,ZVPOBS5,ZORDIF,ZRCH,LLACTIVE,ZTAUC5,ZTAUC)
  IF(LL_RAD_OP) DEALLOCATE(ZEM,ZEM5,ZEMIS,ZEMIS5)
  DEALLOCATE(ZXPP5)
  IF(LLREO3) DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)

  IF(PRESENT(PHOFX))THEN
    DO IBODY=1,MLNKH2B(KDLEN+1)-1
      JOBS=MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)
      IF(ROBODY(IBODY,MDBFOE) > 33.0_JPRB)ZHOFX(JOBS,JBODY)=RMDI
      PHOFX(IBODY)=ZHOFX(JOBS,JBODY)
      ENDDO
  ENDIF

ENDDO VNM_LOOP

IF(LLREO3) DEALLOCATE(ZSOLEL)
IF(LLREO3) DEALLOCATE(ZPRES_AK,ZWEIGHT_AK,ZPRIOR_AK,INAK)

IF(LLOOPS)THEN
  CALL PUTDB('HOPTL', NUPTRA, IRET, INFO, 0,ZINFO,0)
  IF (LHOOK) CALL DR_HOOK('HOPTL',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     ------------------------------------------------------------------
!        5.       Departures (obs-model)
!                 ----------------------

!*          5.1 Compute and store the analysis sensitivity to observations

IF(LANOBS .AND. KSCAN == 1) THEN
  IF(NSSBGV_COUNT > 0 .OR. NSSHEV_COUNT > 0) THEN
    !OCL NOVREC
    DO IBODY=1,MLNKH2B(KDLEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)
      IF(ZHOFX(JOBS,JBODY) == RMDI .OR. IVNMRQ(JOBS,JBODY) == 0) CYCLE

      ZPERT2=0.0_JPRB
      ZPERT2=ZHOFX(JOBS,JBODY)**2

      IF(NSSBGV_COUNT == 1) THEN
        ROBODY(IBODY,MDBASO) = ZPERT2/NBGVECS
      ELSEIF(NSSBGV_COUNT > 1) THEN
        ROBODY(IBODY,MDBASO) = ROBODY(IBODY,MDBASO) + ZPERT2/NBGVECS
      ENDIF

      IF(NSSHEV_COUNT >= 1) THEN
        ROBODY(IBODY,MDBASO) = ROBODY(IBODY,MDBASO) - ZPERT2
        IF(NSSHEV_COUNT == NHEVECS) THEN
          ROBODY(IBODY,MDBASO)=ROBODY(IBODY,MDBASO)/(ROBODY(IBODY,MDBFOE)**2)
        ENDIF
      ENDIF

    ENDDO
  ENDIF
ENDIF

!* 5.1.1  Compute Forecast sensitivity to Observation: dJ=dJ/dy*dy


IF(LFCOBS) THEN
  WRITE (NULOUT,*) 'arrived in HOPTL LFCOBS= ',LFCOBS
  DO JBODY=1,IMXBDY
    DO JOBS = 1,KDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IF(ZHOFX(JOBS,JBODY) == RMDI .OR. IVNMRQ(JOBS,JBODY) == 0) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)

      ROBODY(IBODY,MDBFSO)=ZHOFX(JOBS,JBODY)/ROBODY(IBODY,MDBFOE)**2&
                         & *ROBODY(IBODY,MDBOMF)
    ENDDO
  ENDDO
ENDIF

DO JOBS = 1,KDLEN
  IOBDATE= ROBHDR(JOBS,MDBDAT)
  IOBTIME= ROBHDR(JOBS,MDBETM)
  CALL TIMDIF(IOBDATE,IOBTIME,ZTIME)
  ZRELTIME(JOBS) = (ZTIME-ZLEFTTM)/(ZRIGHTM-ZLEFTTM)
ENDDO


IF (KSCAN == 1) THEN
  IF (IOBSTYPE == NAIREP) THEN
    CALL HDEPART(KDLEN,KDBDY,IMXBDY,IOBSTYPE,&
     & ICMBDY,IVNMRQ,ZHOFX)
  ELSE
    CALL HDEPART(KDLEN,KDBDY,IMXBDY,ICDTYP_TOVS,&
     & ICMBDY,IVNMRQ,ZHOFX)
  ENDIF

  !*          5.1   LGCVJO, calculate Jo gradient for random departures
  IF(LGCVJO) THEN
    DO JOBS=1,KDLEN
      CALL SETRAN(INT(ROBHDR(JOBS,MDBONM)),YL_RANDOM_STREAM)
      CALL UNIFORM_DISTRIBUTION (ZRANDOM(1:ICMBDY(JOBS)),YL_RANDOM_STREAM)

      WHERE (ZRANDOM(1:ICMBDY(JOBS)) > 0.5_JPRB)
        ZRANDOM(1:ICMBDY(JOBS)) =  1.0_JPRB
      ELSEWHERE
        ZRANDOM(1:ICMBDY(JOBS)) = -1.0_JPRB
      ENDWHERE

      WHERE (ZHOFX(JOBS,1:ICMBDY(JOBS)) /= RMDI)
        ZHOFX(JOBS,1:ICMBDY(JOBS)) = ZRANDOM(1:ICMBDY(JOBS))
      ENDWHERE
    ENDDO
  ENDIF


  !*         5.2 Correlated observations
  IF (LOBSCOR) THEN
    IF (NBCORBLK > 0) THEN
      ALLOCATE(IOBSCOR_COUNT(NBCORBLK))
      IOBSCOR_COUNT(1:NBCORBLK)=0
    ENDIF
    DO IBODY=1,MLNKH2B(KDLEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)
      IF (ZHOFX(JOBS,JBODY) == RMDI) CYCLE
      ROBODY(IBODY,MDB_ACTUAL_DEPAR)=ZHOFX(JOBS,JBODY)
      IMASK=ROBODY(IBODY,MDB_OBSCORMASK_AT_ERRSTAT)
      IF (IMASK == NMDI) CYCLE
      IF (IMASK < 1 .OR. IMASK > NBCORBLK) CALL ABORTDB('HOPTL', 'IMASK OUT OF RANGE', IMASK)
      IOBSCOR_COUNT(IMASK)=IOBSCOR_COUNT(IMASK) + 1
    ENDDO
    DO JBLK=1,NBCORBLK
      CALL ALLOCATE_OBSCOR_AUX(OBSCOR_AUX(KSET,JBLK),IOBSCOR_COUNT(JBLK))
    ENDDO
    CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
     & IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,KSCAN) 
  ELSE
    CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
     & IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,KSCAN)
  ENDIF
ELSE

  !     ------------------------------------------------------------------
  !        6.       Cost function
  !                 -------------
  DO IBODY=1,MLNKH2B(KDLEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    ZHOFX(JOBS,JBODY)=ROBODY(IBODY,MDB_ACTUAL_DEPAR)
    ROBODY(IBODY,MDB_ACTUAL_DEPAR)=RMDI
  ENDDO

  CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
   & IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,KSCAN)
ENDIF !KSCAN

IF(ALLOCATED(IOBSCOR_COUNT))DEALLOCATE(IOBSCOR_COUNT)

CALL GOM_PLUS_DESTROY(YGP5)
CALL GOM_PLUS_DESTROY(YGP)

CALL GEMS_PROFS_DEALLOC(YLGEMSPROF5)
CALL GEMS_PROFS_DEALLOC(YLGEMSPROF)

CALL PUTDB('HOPTL', NUPTRA, IRET, INFO, 0,ZINFO,0)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HOPTL',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HOPTL
