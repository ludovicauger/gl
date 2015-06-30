SUBROUTINE HOPAD(YDSURF,KDLEN,KDBDY,KSET,KHORIZ,YDGOM,YDGOM5,LDOOPS,PHOFX)

!**** *HOPAD* - Operator routine for all types of observations.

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
!     *CALL* *HOPAD(...)*
!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY= Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!           KHORIZ= Number of horizontal locations for 2D upper-air operators 

!        Also the contents of YOMMVO, YOMOBA, YOMOBSET are implicit
!     inputs.

!        HOPAD is called from TASKOB/TASKOBTL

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
!     all data found in the observation array are used.
!        All loops vectorize over the first dimension, :.
!        The PREINT routines are used to extract model information at
!     observation points, mostly from GOM-arrays.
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
!        The adjoint 'forcing' is the gradient with respect to H(x). It is
!     kept in the array ZHOFX(:,:). ZHOFX has the same layout as IVNMRQ(:,:)
!     and ZVERTP(:,:). It is passed as input to the adjoints of the
!     PPOBSA-routines. The output is gradients with respect to model level
!     quantities. They are summed and stored in the GOM-arrays.

!**   EXTERNALS
!     ---------
!        HVNMTLT    - Translate varaible numbers tables
!        PREINT/AD  - Prepare interpolation
!        PREINTS/AD - Prepare interpolation, surface
!        PREINTR/AD - Prepare interpolation, radiances
!        QNEGLIM/TL - Ensure positive humidity
!        HINTH      - Get interpolation height
!        GRG_AK_OP/TL- Equivalents of observed values using averaging kernels
!        PPOBSA/AD  - Equivalents of observed values
!        PPOBSAS/AD - Equivalents of observed values, surface
!        PPOBSAZA   - Equivalents of observed values, surface pressure
!        HRADP/AD   - Radiance preparations
!        HRADP_ML/_AD  - Radiance preparations (for RTTOV-based interpolation)
!        RADTRAD    - Interface to radiative transfer code.
!        RADTR_ML_AD- Interface to radiative transfer code (RT on model levels)
!        MEANUV_WEIGHTS - Calculation of weights for AMV/SATOB obs operator
!        MEANUV_AVERAGEAD - Vertical integration for AMV/SATOB obs operator

!     AUTHOR
!     ------
!     Erik Andersson  99/04/01 : Original

!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : Layer-mean operator for AMV/SATOBs  
!     A. Dethof       02/07/02 : Remove check on summing up of DZ and PWC layers
!     D. Dee          03/10/22 : Variational bias correction
!     P.Burton        04/09/09 : Fix reproducibility of sat. bias correction
!     S. Healy        04/10/27 : Call for GPSRO operator
!     A. Benedetti    05/03/31 : Call for AEROD adjoint operator
!     N. Bormann      04/12/23 : Call RTLIMB for limb rad.; RARAD becomes LIMB 
!     A. Dethof       22-Feb-06: Use of averaging kernels for reo3 data
!     T. Auligne      2005/12/14 : Second metric for VarBC parameters update
!     S. Healy        05/03/14 : Changes for 2d operators
!     N. Bormann      05/12/08 : 2d operator for limb radiances
!     S.Saarinen      16/08/06 : More vectorization by use of MBODYJOBS
!     D. Salmond      06/01/08 : 4D-Var rain assimilation
!     T. Auligne      06/12/07 : Do not compute RT for passive radiances
!     R. El Khatib & NEC 01-Aug-2006 Vectorization
!     V. Guidard      07/02/23 : Modify Call RADTRAD (after A. Collard)
!     D. Tan          07/03/02 : Add HLoS wind, azimuth retrieved from Aux(1)@body
!     N. Bormann      07/11/14 : Make obs error adjustment in coastal areas consistent with TL
!     D. Tan          08/02/15 : Align HLoS with Meteo-France contributions to CY33
!     P. Bauer        08/01/03 : Add Envisat MERIS TCWV
!     N. Bormann      2007/11/15 : RTTOV-9
!     Y.Tremolet    22-Feb-2008 Obs space adjoint test
!     H. Hersbach     08/07/04 : Add ocean current and wave Charnock
!     A. Geer        03-Oct-2008 Pass solar zenith angle to VarBC
!     A. Geer        03-Dec-2008 Solar hour VarBC predictor for TMI
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Benedetti    09/03/11 : Aerosol reflectance ADJOINT operator (AER_REFL_AD)
!     D. Li         15-Jan-2009: Add mode-based VarBC in control variable
!     D. Dee        10-Oct-2008 generalise VarBC
!     P. Bauer        23/01/09 : Add VarBC for TCWV
!     D. Dee        10-Oct-2008 generalise VarBC
!     A. Inness     19-Aug-2009: Add Varbc for CHEM
!     V. Guidard      2009/02/24 : CO2-slicing for AIRS
!     A.Inness    13-Oct-2009: Include apriori profile for CHEM
!     A.Inness    18-Nov-2009: Averaging kernel operator for MOPITT v4.
!     A. Geer       10-Jun-2009 VarBC statistics by channel; All-sky flags change
!     H. Hersbach     2009/12/04 : 10-m neutral wind
!     N. Bormann     09/10/09: Boxcar average for AMVs with effects of variable P
!     A. Fouilloux   31/03/10: use new codetype for MERIS data
!     V. Guidard      2009/07/31 : Prepare cloud information for RADTRBAD
!     E. Sevault      2009/10/07 : Remove NGEDSTA call / explicit bit mask calculation (vector)
!     A. Geer       26-Jul-2010 Separate varbc bias and histogram computation
!     A. Geer       21-Sep-2010: VarBC more flexible, separate all-sky block
!     P. Lopez       07-Oct-2010: Added handling of ground-based radar precip data (GBRAD)       
!     A. Benedetti 06-Sep-2010: Aerosol lidar backscattering adjoint
!     P. Poli        03-Mar-2011: VarBC for surface observations (Ps and APD/ZTD)
!     M. Rennie     21-Mar-2011: Use azimuth@sat rather than aux@body for Aeolus  
!     J. Hague       21-Mar-2011: YDGOM Derived type added
!     N. Bormann     08-Mar-2011: RTTOV-10
!     V. Guidard      2011/08/24 : Modify call to HRADP_ML
!     M. Rennie     03-Jun-2011: Changed DWL from NPILOT to NLIDAR
!     N. Bormann     20-Jul-2011: Update IFS/RTTOV interface
!     A. Inness      22-Sep-2011: Add new observation type (ISAC)
!     A. Geer        03-Jan-2012 All-sky runs here rather than in physics (CALLPAR)
!     A.Geer/J.Hague 13-Jun-2012 GOM modernisation
!     S. Massart    31-Oct-2012  Add new observation type (TANSO/ACOS)
!     A. Geer        20-Nov-2012 Allsky adjoint test bugfix: ignore adjoint when status not OK
!     A.Inness       02-Jan-2013: Averaging kernel operator for MOPITT v5.  
!     A.Inness       09-Jan-2013 Introduce CHEM fields
!     A. Mary       23-Jul-2012: Add PREINTUVAD (moved from obshorad)
!     A. Geer       13-Nov-2012  Increased GOM privacy (access methods) 
!     P. Lopez       04-Feb-2013 Added rain gauge data (RAINGG)
!     C. Lupu       Updates to sensors and platform lists from rttov_consts
!     A. Geer        27-Apr-2015 Pre-OOPS restructuring of observations
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF
USE PARCMA   , ONLY : JPMXVAR, JPMX_AK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMVAR   , ONLY : NUPTRA  ,LVARBC 
USE VARBC_EVAL, ONLY : VARBC_BIASAD
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD, VARBC_PRED_TO3, VARBC_PRED_AIREP, &
 & VARBC_PRED_GBRAD, VARBC_PRED_SFCOBS, &
 & VARBC_PRED_RSONDE
USE VARBC_AIREP, ONLY : LBC_AIREP
USE VARBC_GBRAD, ONLY : LBC_GBRAD
USE VARBC_RSONDE,ONLY : LBC_RSONDE
USE VARBC_SFCOBS,ONLY : LBC_SFCOBS_PS, LBC_SFCOBS_APD
USE YOMCST   , ONLY : RG
USE YOMGEM   , ONLY : YRGEM
USE YOMOBS   , ONLY : LCAPACH  ,LCACHMT, L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB, MTSLSET
USE YOMCOSJO , ONLY : LQSCATT, LADJOBS, MOBSENS, FJOADJ, TIMEADJ
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSSMI, NGTHRB, NTCWC, NSCATT, &
 & NSYNOP, NDRIBU, NPAOB, NSATEM, NSTRESAT, NLIMB, NGBRAD, NLIDAR, NDWLPCD, NISAC, &
 & NALLSKY, NRAINGG, NRALT
USE YOMLUN   , ONLY : NULERR
USE YOMANCS  , ONLY : RMDI, NMDI, RDEGREES
USE YOMSATS  , ONLY : SATGRP_TABLE, SATOBGRP_TABLE, &
 & NSENSOR_MERIS, NSENSOR_MOPITT, MSENSOR_SCIAMACHY,MSENSOR_GOSAT
USE RTTOV_CONST, ONLY : INST_ID_AIRS, INST_ID_IASI, NINST 
USE SATS_MIX , ONLY : NLSAT, LCO2_DIAG_AIRS, LCO2_DIAG_IASI
USE YOMLIMB  , ONLY : Y_LIMBGRP_TABLE
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_GET, GID, GOM_IS_INTERPOLATED
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY, IH
USE YOMDB
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOM_YGFL , ONLY : YGFL
USE YOEPHY   , ONLY : YREPHY
USE YOMCMBDY , ONLY : NCMDPABP ,NCMDPAOC
USE TESTVAR_MIX, ONLY : LTESTADJM
USE YOMMWAVE , ONLY : MWAVE_OK
USE YOMGBRAD , ONLY : GBRAD_OK
USE YOMRAINGG, ONLY : RAINGG_OK
USE YOEAERLID, ONLY : YREAERLID
USE YOMNMEV  , ONLY : ND1EVENT
USE INTDYN_MOD,ONLY : YYTXYB
USE VARNO_MODULE, ONLY : VARNO
USE YOMMKODB , ONLY : NTBMAR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ 
TYPE(TYPE_GOM)    , INTENT(INOUT) :: YDGOM
TYPE(TYPE_GOM)    , INTENT(INOUT) :: YDGOM5
LOGICAL,OPTIONAL,INTENT(IN)      :: LDOOPS
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT)        :: PHOFX(KDLEN*KDBDY)
!     ------------------------------------------------------------------
!   ALPH  :   Coefficients of the hydrostatics
!   LNPR  :   LOG. of the ratio of pressure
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

REAL(KIND=JPRB), ALLOCATABLE :: ZQF5_REF(:,:)

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX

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

!   IXVARBC  :  VarBC group index for bias correction
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)

! For ozone and radiosonde bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:),  ZPRESRAD(:)
REAL(KIND=JPRB)    :: ZZLON, ZZLAT
INTEGER(KIND=JPIM) :: IOBDATE, IOBTIME, IYEAR, IMONTH, IDAY, IHOUR

! For Airep T bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZDPDT(:)

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPPB   : Bias estimates for post-processed values
!   ZXPRED  : Bias predictor values
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
!   ZPAK    : List of pressures for averaging kernel calculations
!   ZWAK    : List of weights for averaging kernel calculations
!   ZAPAK   : List of prior values for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:,:),ZXPRED(:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:),ZTAUC5(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP5(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM (:,:),ZPS (:),ZT2M (:),ZQ2M (:), ZCTOP(:), ZCAMT(:),&
 & ZTQOPP (:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:),ZPS5(:),ZT2M5(:),ZQ2M5(:), ZCTOP5(:), ZCAMT5(:),&
 & ZTQOPP5(:,:,:),ZTPP5_REF(:,:),ZTS5_UPDATED(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:), ZBIAS_WK(:,:), ZCLD(:,:)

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
!   ZTAU : Transmittances
REAL(KIND=JPRB), ALLOCATABLE :: ZUV5(:,:,:), ZUV(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZW5(:,:), ZW(:,:), ZTAU(:,:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

CHARACTER (LEN = 10) ::  CLV(JPMXVAR)
INTEGER(KIND=JPIM) :: IVARL(JPMXVAR)
INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IIVNM,IMXCOUNT,ISLCT,IBDY,IBODY,INFO(1),IRET,&
 & ICOEF,IPOSM(KDLEN),IP,IDF,IDFS,ISENSOR,ITSLOT,ISENSOR_GETDB,&
 & IABNOB
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV,JGHG, JCHEM
INTEGER(KIND=JPIM) :: IJB, JB1, JB2, JB3
INTEGER(KIND=JPIM) :: IGEMS
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(JPMXVAR,2),ZCMALT,ZDEP,ZOBERR,ZSPEED5,ZDPU,ZDPV,&
 & ZDEP1,ZDEP2,ZDEP3,ZDEP4,ZJ1,ZJ2,ZJ1P,ZJ2P,ZJ,ZDJ1U,ZDJ1V,ZDJ2U,ZDJ2V,ZMAX_CLD
REAL(KIND=JPRB) :: ZAZIM,ZSIN_AZIM,ZCOS_AZIM,ZOBSTEST,ZTIME,ZLEFTTM
LOGICAL :: LLRAD1C,LL_RAIN,LL_MWAVE,LL_GBRAD,LL_RAINGG,LLAPACH,LL_LAYER,LL_WIND,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP, LL_SPEED,LL_AEOLUS_SET,&
 & LL_NONLINEAR,LL_MEAN_UV,LL_HLS,LL_TCWV,LL_AIREP,LLREO3,LLREO3_AK, &
 & LL_AK,LL_MOPITT, LL_ISAC, LL_SCIAMACHY, LL_GOSAT, LL_RSONDE
LOGICAL, DIMENSION(YGFL%NGHG) :: LLGHG
LOGICAL, DIMENSION(YGFL%NCHEM) :: LLCHEM
REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB), DIMENSION(KDLEN)    :: ZLAT,ZLON

! For AIRS radiances
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: IVISNIR

!BEN Extra variables for aerosol reflectance operator
!REAL(KIND=JPRB), DIMENSION(KDLEN) ::    ZSOLANG5, ZVIEANG5, ZDIFFANG5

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

! For ground-based radar precipitation bias correction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZPRECFG, ZPRECOBS


REAL(KIND=JPRB) :: ZHOOK_HANDLE
!  Model GEMS fields at observation points, model levels
TYPE (TYPE_GEMSPROF), ALLOCATABLE :: YLGEMSPROF5(:,:), YLGEMSPROF(:,:)

INTEGER(KIND=JPIM) :: JLEN
INTEGER(KIND=JPIM) :: IX

INTEGER(KIND=JPIM) :: IHORIZ

TYPE(TYPE_GOM_PLUS) :: YGP, YGP5

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "abor1.intfb.h"
#include "acos_ak_ad.intfb.h"
#include "aer_lidsimad.intfb.h"
#include "aod_ad.intfb.h"
#include "aod_dualcv_ad.intfb.h"
#include "ch4_tcmr_ad.intfb.h"
#include "cldpp_simplified.intfb.h"
#include "co2_tcmr_ad.intfb.h"
#include "cod_opad.intfb.h"
#include "ghg_ak_ad.intfb.h"
#include "diurnal.intfb.h"
#include "gpsro_ad.intfb.h"
#include "grg_ak_ad.intfb.h"
#include "gpsro_2dad.intfb.h"
#include "hinth.intfb.h"
#include "hqscatt.intfb.h"
#include "hradp_ml.intfb.h"
#include "hradp_ml_ad.intfb.h"
#include "hvnmtlt.intfb.h"
#include "isac_grgad.intfb.h"
#include "meanuv_averagead.intfb.h"
#include "meanuv_weights.intfb.h"
#include "mopitt_ak_ad.intfb.h"
#include "meanuv_weightsad.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsaad.intfb.h"
#include "ppobsac.intfb.h"
#include "ppobsacad.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsasad.intfb.h"
#include "ppobsaza.intfb.h"
#include "pppmerad.intfb.h"
#include "gpszen_delayad.intfb.h"
#include "qneglim.intfb.h"
#include "qneglimtl.intfb.h"
#include "radtr_ml_ad.intfb.h"
#include "rao_ad.intfb.h"
#include "rtl_hop_1d_ad.intfb.h"
#include "rtl_hop_2d_ad.intfb.h"
#include "dopplsim_ad.intfb.h"
#include "fcobs.func.h"
#include "mwave_wrapper.intfb.h"
#include "gems_profs.intfb.h"
#include "gems_profs_dealloc.intfb.h"
#include "timdif.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOPAD',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID, NWLID=>YREAERLID%NWLID, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAIN=>YREPHY%LERAIN, LERAINGG=>YREPHY%LERAINGG, &
 & NSTTYP=>YRGEM%NSTTYP)
!     ------------------------------------------------------------------

LLOOPS = .FALSE.
IF (PRESENT(LDOOPS)) LLOOPS = LDOOPS

!        1.       Introduction
!                 ------------

!*          1.1   Set length (=number of observations)

ITSLOT = MTSLSET(KSET)

!*          1.2   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)

IF(IOBSTYPE /= NRALT) THEN
!          RALT:  No need to do anything is case of ralt

IF (LLOOPS.AND.IOBSTYPE == NALLSKY) CALL ABOR1('HOPAD: OOPS not ready for allsky')
IGRP =MOD(MTYPOB(KSET)/100,100)
LL_MEAN_UV = .FALSE.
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
  LL_MEAN_UV = SATOBGRP_TABLE(IGRP)%OBS_OPER == 'Gauss average' &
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
  WRITE(NULERR,*)'*** ERROR IN HOPAD: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR &
   & KSET,IOBSTYPE,IGRP,ITSLOT=',KSET,IOBSTYPE,IGRP,ITSLOT
  CALL ABORTDB('HOPAD', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF

!*          1.3   Initialize ODB

CALL GETDB('HOPAD', NUPTRA, IRET, INFO, 0, ZINFO,0, &
 & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB)

IF (IRET /= KDLEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',KDLEN,', but got =',IRET
  CALL ABORTDB('HOPAD', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT(:)=0.0_JPRB
!AJGDB this is bound to catch me out but how can it be necessary? ZQF5(:,:)=0.0_JPRB
!AJGDB this is bound to catch me out but how can it be necessary? ZTS5(:)=0.0_JPRB

!*          1.5   Switches

!*          1.5.1 Apach or not?

LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

!*          1.5.2 Types of TOVS/RAD1C and SSMI/METEOSAT processing
!                 LLTOVCC=Cloud cleared radiances, with 1D-Var (obsolete)
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

LLRAD1C  = ICDTYP_TOVS == NGTHRB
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
LL_RAD_OP=LLRAD1C

!*          1.5.4 Make connection between CMA-variable number,
!*                NVAR and FJO-tables and PPOBSA-variable codes.

CALL HVNMTLT(JPMXVAR,CLV,IVARL,ZLAYL)

! ------------------------------------------------------------------
! Extract model profiles from GOMS, reconstruct other model variables
! and make interpolation preparations
DO JOBS = 1,KDLEN
  IPOSM(JOBS) = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
ENDDO
CALL GOM_PLUS_CREATE(YGP5,YDGOM5,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP)
CALL GOM_PLUS_CREATE(YGP,YDGOM,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP,GP5=YGP5,G5=YDGOM5,LD_AD=.TRUE.,LD_ALLOC_ONLY=.TRUE.)

! AJGDB ultimately we will remove the gemsprofs but for now, this translates out of gom_plus:
CALL GEMS_PROFS(KDLEN,KHORIZ,YGP5,YLGEMSPROF5)
CALL GEMS_PROFS(KDLEN,KHORIZ,YGP,YLGEMSPROF,LD_AD_INIT=.TRUE.)

IF(LL_RAD_OP) THEN
  ALLOCATE(ZQF5_REF(KDLEN,0:NFLEVG))
  ZQF5_REF(:,:) = YGP5%QF(:,:,IH)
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
!   only ACOS GOSAT data should be in this set sorted by ecset.F90
    IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.
    IF (.NOT.LL_SCIAMACHY .AND. (IO3SENSOR(JOBS)==MSENSOR_SCIAMACHY)) LL_SCIAMACHY=.TRUE.
  ENDDO
  DEALLOCATE(IO3SENSOR)
ENDIF

!*
!     ------------------------------------------------------------------
!        3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 code-type (ICDTYP), obs orography (ZOROGOB)
!                 from obs array.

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

!*          3.1.1  Retrieve and adjust emissivities and observations
!                  errors to avoid mismatch between preset emissivities 
!                  and land/sea flag (in coastal areas). 
IF(LLRAD1C)THEN
  ICOUNT(:)=0
  DO IBODY=1,MLNKH2B(KDLEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(ROBODY(IBODY,MDBVNM) == VARNO%RAWBT) THEN
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(:))

  ALLOCATE(ZEM (KDLEN,IMXCOUNT))
  ZEM (:,:)=0.0_JPRB
  ALLOCATE(ZEM5(KDLEN,IMXCOUNT))
  ZEM5(:,:)=1.0_JPRB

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
          ZEM5(IJB,JNLV)=1.0_JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO
ENDIF

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will constitude
!                 the 'request' for PP-calculations, later.

ZLEFTTM = REAL(NTBMAR,JPRB)

IVNMRQ(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI
ZVERTP_L(:,1:IMXBDY)=RMDI
ZHOFX(:,1:IMXBDY)=RMDI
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
  ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)
  ZVERTP_L(JOBS,JBODY)= ROBODY(IBODY,MDBPRL)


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

  IF(LL_RAIN .OR. LL_TCWV)THEN
    ZVERTP  (JOBS,JBODY) = YGP5%PRESF(JOBS,1,IH)
    ZVERTP_L(JOBS,JBODY) = YGP5%PRESF(JOBS,NFLEVG,IH)
  ENDIF

  !*          3.2.1 ZHOFX to contain gradient with respect to H(x)


  IF(.NOT.LLOOPS)THEN

  ZDEP = ROBODY(IBODY,MDB_ACTUAL_DEPAR)
  ZOBERR=ROBODY(IBODY,MDBFOE)

  IF (ZDEP==RMDI.OR.ZOBERR==RMDI) THEN
    ZHOFX(JOBS,JBODY) = RMDI
  ELSE
    IF (LTESTADJM) THEN
      ZHOFX(JOBS,JBODY) = 0.0_JPRB
    ELSE
      ZHOFX(JOBS,JBODY) = -ZDEP/ZOBERR
    ENDIF
  ENDIF

  ! minus signs below because we want ZDEP/ZOBERR ie -ZHOFX
  IF (LADJOBS) THEN
    !   Save R^{-1}.H
    ROBODY(IBODY,MDB_OBS_DIAGS(MOBSENS,NUPTRA+1)) = -ZHOFX(JOBS,JBODY)

    !   Obs space scalar product for adjoint test
    IF (ZHOFX(JOBS,JBODY)/=RMDI) THEN
      IABNOB = ROBHDR(JOBS,MDB_ABNOB_AT_INDEX)
      ZOBSTEST = ROBODY(IBODY,MDBIFC1(NUPTRA+1))
      FJOADJ(IABNOB) = FJOADJ(IABNOB) - ZHOFX(JOBS,JBODY) * ZOBSTEST

      IOBDATE= ROBHDR(JOBS,MDBDAT)
      IOBTIME= ROBHDR(JOBS,MDBETM)
      CALL TIMDIF(IOBDATE,IOBTIME,ZTIME)
      TIMEADJ(IABNOB) = (ZTIME-ZLEFTTM)/60.0_JPRB
    ENDIF
  ENDIF

  !*          1.7   Add Jo to the actual JO-table

  !*          3.2.2 Reset the actual departure to RMDI

  ROBODY(IBODY,MDB_ACTUAL_DEPAR) = RMDI

  ELSE !FOR OOPS

  IF(PHOFX(IBODY)/=RMDI)THEN
    ZHOFX(JOBS,JBODY)=PHOFX(IBODY)
  ELSE
    ZHOFX(JOBS,JBODY)=0.0_JPRB
  ENDIF

ENDIF !NOT FOR OOPS

ENDDO NEW_BODY_LOOP

!*          3.2.3  Modify departure by mode 
IF ( LVARBC ) THEN
  ICOUNT(:)=0
  DO IBODY=1,MLNKH2B(KDLEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(IVNMRQ(JOBS,JBODY) == VARNO%RAWBT) THEN 
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(:))

  ALLOCATE( ZOMF(KDLEN,IMXBDY),IXVARBC(KDLEN,IMXBDY))
  ALLOCATE( ZBIAS_WK(KDLEN,IMXBDY) )
  ZOMF(:,:)=RMDI
  ZBIAS_WK(:,:)=RMDI
  DO JNLV=1,IMXCOUNT
    DO JOBS = 1,KDLEN
      IIVNM=IVNMRQ(JOBS,JNLV)
      IF( IIVNM /= VARNO%RAWBT ) CYCLE
      IF( JNLV > ICOUNT(JOBS) ) CYCLE
      IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
      ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBOMF)
      ZBIAS_WK(JOBS,JNLV)=ROBODY(IBODY,MDBTORB)
      IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
    ENDDO
  ENDDO
  DEALLOCATE(ZOMF, ZBIAS_WK, IXVARBC)
ENDIF

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
 & YGP5%APHI(:,NFLEVG,IH),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT) THEN
  IF(LQSCATT) THEN
    CALL HQSCATT(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)
  ELSE
    IP=4
    !OCL NOVREC
    DO JOBS=1,KDLEN
      IF(ICMBDY(JOBS) < 4) CYCLE
      IBODY = MLNKH2B(JOBS)

      ZDEP1=ROBODY(IBODY  ,MDBOMN)/ROBODY(IBODY  ,MDBFOE)
      ZDEP2=ROBODY(IBODY+1,MDBOMN)/ROBODY(IBODY+1,MDBFOE)
      ZDEP3=ROBODY(IBODY+2,MDBOMN)/ROBODY(IBODY+2,MDBFOE)
      ZDEP4=ROBODY(IBODY+3,MDBOMN)/ROBODY(IBODY+3,MDBFOE)
      ZJ1 = ZDEP1**2 + ZDEP2**2
      ZJ2 = ZDEP3**2 + ZDEP4**2
      ZJ1P= ZJ1**IP
      ZJ2P= ZJ2**IP
      ZJ=((ZJ1P*ZJ2P)/(ZJ1P+ZJ2P))

      ZDJ1U=ZJ1**(IP-1)*ZHOFX(JOBS,1)
      ZDJ1V=ZJ1**(IP-1)*ZHOFX(JOBS,2)
      ZDJ2U=ZJ2**(IP-1)*ZHOFX(JOBS,3)
      ZDJ2V=ZJ2**(IP-1)*ZHOFX(JOBS,4)

      ZDPU=( (ZDJ1U*ZJ2P+ZJ1P*ZDJ2U)*(ZJ1P+ZJ2P)-(&
       & ZDJ1U+ZDJ2U)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
      ZDPV=( (ZDJ1V*ZJ2P+ZJ1P*ZDJ2V)*(ZJ1P+ZJ2P)-(&
       & ZDJ1V+ZDJ2V)*(ZJ1P*ZJ2P) )/((ZJ1P+ZJ2P)**2)
      ZHOFX(JOBS,1) = ZJ**((1.0_JPRB-IP)/IP) * ZDPU
      ZHOFX(JOBS,2) = ZJ**((1.0_JPRB-IP)/IP) * ZDPV
      ! -- These will not be used
      ZHOFX(JOBS,3) = 0.0_JPRB
      ZHOFX(JOBS,4) = 0.0_JPRB
      IVNMRQ(JOBS,3) = 0
      IVNMRQ(JOBS,4) = 0
    ENDDO
  ENDIF
ENDIF

!*
!     ------------------------------------------------------------------

!        4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities 
!                 --------------------------------------------

!*          4.1   Loop variables, skip empty ones

VNM_LOOP: DO JVNM=1,JPMXVAR

  IIVNM=NVNUMB(JVNM)
  IF(CLV(JVNM) == 'XXXXXXXXXX') CYCLE VNM_LOOP
  IF(IIVNM==VARNO%V .OR. IIVNM==VARNO%V10M .OR. IIVNM==VARNO%SCATDD) CYCLE VNM_LOOP
  IF(IVARL(JVNM) == 0) CYCLE VNM_LOOP

  !*          4.2   Extract posotions in the volume JOBS*JBODY which
  !                 contain IIVNM, and count

  ICOUNT(:)=0
  DO IBODY=1,MLNKH2B(KDLEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(IVNMRQ(JOBS,JBODY) == IIVNM) THEN
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO
  IMXCOUNT=MAXVAL(ICOUNT(:))
  IF(IMXCOUNT == 0 ) CYCLE VNM_LOOP

  !*          4.3.1 Are GHG and CHEM operators required or not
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
   & .AND. (.NOT.LL_AK).AND. (.NOT.LL_ISAC)
  LL_WIND =IIVNM==VARNO%U   .OR. (IIVNM==VARNO%U10M .OR. IIVNM==VARNO%SCATFF) 
  LL_SPEED=(IIVNM==VARNO%FF .OR. IIVNM==VARNO%SCATWS)
  LL_NONLINEAR=IIVNM==VARNO%RH2M .OR. LL_SPEED
  LL_HLS  =(IIVNM==VARNO%LOS)

  !*          4.5   Now that we know the number of data, of this variable,
  !                 allocate the array to hold PP-values (ZXPP) and
  !                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)

  !*          4.5.1 Allocate with length IMXCOUNT

  IDF=2
  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
  ZXPP(:,:,:)=0.0_JPRB
  ALLOCATE(ZXPP5(KDLEN,IMXCOUNT,IDF))
  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  ZVPOBS(:,:)=RMDI
  ZVPOBS(:,:)=Z500HPA
  ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  ZVPOBS_L(:,:)=Z500HPA
  ALLOCATE(ZVPOBS5(KDLEN,IMXCOUNT))
  ALLOCATE(ZORDIF(KDLEN))
  ALLOCATE(ZTAUC5(KDLEN,NFLEVG))
  ALLOCATE(ZTAUC(KDLEN,NFLEVG))
  ZTAUC(:,:)=0.0_JPRB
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

  !*          4.5.2 Contract from 'bodies' to 'levels'. Set emissivity.

  DO JNLV=1,IMXCOUNT
    DO JOBS=1,KDLEN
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
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDDO

  !*          4.5.3 Some non-linear operators require PP5

  IF(LL_NONLINEAR) THEN
    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(:)=ZINTHUV(:)
    ELSE
      ZINTH(:)=2.0_JPRB*RG
    ENDIF
    !   ZXPP5 to contain ZRH2M5, needed as H2-operator is non-linear.
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSAS(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,&
       & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
       & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),YGP5%ES(:,:,IH),YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),&
       & IDF,ZXPP5)
    ELSE
      CALL PPOBSAC(YDSURF,KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZOROGOB,YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%SST(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),YDGOM5,&
       & IDF,ZXPP5)  
    ENDIF
  ENDIF

  !*          4.6   Transfer PP-values to their location in ZHOFX-Adjoint

  DO JNLV=1,IMXCOUNT
    IF(LL_WIND) THEN
      DO JOBS=1,KDLEN
        IF(ICOUNT(JOBS) < JNLV) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZXPP(JOBS,JNLV,1) = ZHOFX(JOBS,IBDY)
        ZXPP(JOBS,JNLV,2) = ZHOFX(JOBS,IBDY+1)
        ZHOFX(JOBS,IBDY)=0.0_JPRB
      ENDDO
    ELSEIF(LL_SPEED) THEN
      DO JOBS=1,KDLEN
        IF(ICOUNT(JOBS) < JNLV) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZSPEED5 = SQRT(ZXPP5(JOBS,JNLV,1)**2+ZXPP5(JOBS,JNLV,2)**2)
        IF (ZSPEED5 >= 1.E-10_JPRB) THEN
          ZXPP(JOBS,JNLV,1) = ZXPP5(JOBS,JNLV,1)/ZSPEED5*ZHOFX(JOBS,IBDY)
          ZXPP(JOBS,JNLV,2) = ZXPP5(JOBS,JNLV,2)/ZSPEED5*ZHOFX(JOBS,IBDY)
        ENDIF
      ENDDO
    ELSEIF(LL_HLS) THEN
      ! Horizontal line-of-sight wind operator adjoint
      ! Used for Aeolus Doppler Wind Lidar
      DO JOBS=1,KDLEN
        IF(ICOUNT(JOBS) < JNLV) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+(IBDY-1)
        ZAZIM=SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
        ZSIN_AZIM=SIN(ZAZIM)
        ZCOS_AZIM=COS(ZAZIM)
        ZXPP(JOBS,JNLV,1) = -ZHOFX(JOBS,IBDY)*ZSIN_AZIM
        ZXPP(JOBS,JNLV,2) = -ZHOFX(JOBS,IBDY)*ZCOS_AZIM
        ZHOFX(JOBS,IBDY)=0.0_JPRB
      ENDDO
    ELSEIF(LL_LAYER) THEN
      DO JOBS=1,KDLEN
        IF(ICOUNT(JOBS) < JNLV) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZXPP(JOBS,JNLV,1) = ZLAYL(JVNM,1)*ZHOFX(JOBS,IBDY)
        ZXPP(JOBS,JNLV,2) = ZLAYL(JVNM,2)*ZHOFX(JOBS,IBDY)
        ZHOFX(JOBS,IBDY)=0.0_JPRB
      ENDDO
    ELSE
      DO JOBS=1,KDLEN
        IF(ICOUNT(JOBS) < JNLV) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZXPP (JOBS,JNLV,1) = ZHOFX(JOBS,IBDY)
        ZHOFX(JOBS,IBDY)=0.0_JPRB
      ENDDO
    ENDIF

  ENDDO

  !*          4.5   Call the appropriate PPOBSA routine

  !*          4.5.1 Upper air operators


  IF( (IIVNM==VARNO%U .AND. .NOT.LL_MEAN_UV)  .OR.&
   & IIVNM==VARNO%LOS.OR.&
   & IIVNM==VARNO%T  .OR. IIVNM==VARNO%RH .OR.(&
   & IIVNM==VARNO%FF .AND. IOBSTYPE /= NSCATT) .OR.&
   & IIVNM==VARNO%RHLAY .OR. IIVNM==VARNO%PWC.OR. IIVNM==VARNO%Q  .OR.&
   & IIVNM==VARNO%Z  .OR. IIVNM==VARNO%DZ .OR. IIVNM==VARNO%O3LAY.OR.&
   & IIVNM==VARNO%SATCL) THEN

    !*          4.5.2 Bias correction - adjoint
    !*          4.5.2b Variational bias correction for AIREP T

    IF (LBC_AIREP .AND. LVARBC .AND. LL_AIREP .AND. IIVNM==VARNO%T) THEN
      DO JOBS = 1,KDLEN
        ZLAT (JOBS) = ROBHDR (JOBS,MDBLAT) * RDEGREES
        ZLON (JOBS) = ROBHDR (JOBS,MDBLON) * RDEGREES
        IF (ZLON (JOBS) < 0.0) ZLON (JOBS) = ZLON (JOBS) + 360.0
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & IXVARBC(KDLEN,IMXCOUNT),ZDPDT(KDLEN))

      ZXPRED(:,:)=RMDI
!     ZDpDt(:) = 1.0_JPRB
!*
      DO JOBS = 1,KDLEN
        ZDPDT(JOBS) = ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
      ENDDO
!*
!
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO
 
      CALL VARBC_PRED_AIREP (KDLEN, ZDPDT(:), &
         & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))
 
      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)
    ENDIF

    !*          4.5.2b Variational bias correction for TCWV

    IF (LVARBC .AND. LL_TCWV .AND. IIVNM==VARNO%PWC) THEN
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
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,2)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,2)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, KDLEN, &
       & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH), YGP5%QF(:,1:NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), YGP5%TF(:,NFLEVG,IH), &
       & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))
      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)
    ENDIF

    !*          4.5.2c Variational bias correction for O3

    IF (LVARBC .AND. IIVNM==VARNO%O3LAY) THEN
      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,2)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,2)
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

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
     & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
     & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
     & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
    ENDIF

    !*          4.5.2c Variational bias correction for RADIOSONDE T

    IF (LBC_RSONDE .AND. LVARBC .AND. LL_RSONDE .AND. JVNM == VARNO%T) THEN

      ALLOCATE(ZXPPB(KDLEN,1,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), ZPRESRAD(KDLEN), IXVARBC(KDLEN,1))
      ZXPRED(:,:)=RMDI

      DO JOBS= 1, KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0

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

      DO JNLV = 1,IMXCOUNT
        ICOUNTX(:)=0
        IXVARBC(:,1)=0
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ICOUNTX (JOBS  ) = 1
          ZPRESRAD(JOBS  ) = ROBODY(IBODY,MDBPPP              )
          IXVARBC (JOBS,1) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
        CALL VARBC_PRED_RSONDE (KDLEN,ZPRESRAD, ZSOLAR, JPMXNPRED, ZXPRED)

        ZXPPB(:,:,:) = 0.0_JPRB
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,1,1) = ZXPPB(JOBS,1,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
        CALL VARBC_BIASAD (KSET, IXVARBC, 1, ICOUNTX, KDLEN, KDLEN, &
         & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      ENDDO

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, ZPRESRAD, IXVARBC)
    ENDIF
    CALL PPOBSAAD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZVPOBS,YGP5%OROG(:,IH),&
     & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
     & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
     & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
      & IDF,ZXPP,&
     & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
     & YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
     & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
     & YDGOM)

    !*          4.5.1b Upper air operators, lower level

    IF(LL_LAYER) CALL PPOBSAAD(KDLEN,KDLEN,&
     & IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZVPOBS_L,YGP5%OROG(:,IH),&
     & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
     & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
     & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
     & IDF-1,ZXPP(1,1,2),&
     & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
     & YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
     & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
     & YDGOM)

    !*          4.5.2 Surface operators

  ELSEIF((IIVNM==VARNO%U10M .OR. IIVNM==VARNO%SCATFF) .OR. IIVNM==VARNO%T2M .OR.&
     & IIVNM==VARNO%RH2M  .OR.(&
     & IIVNM==VARNO%FF .AND. IOBSTYPE == NSCATT) .OR.&
     & IIVNM==VARNO%SCATWS  .OR. IIVNM==VARNO%TS) THEN

    ! Hack to get scatterometer windspeeds treated right
    IF(JVNM==VARNO%FF) CLV='FFS'

    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH(:)=ZINTHUV(:)
    ELSE
      ZINTH(:)=2.0_JPRB*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOPAD: PPOBSAS requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSASAD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ZINTH,IOBSTYPE,&
       & ICOUNT,NFLEVG,ZZ0SCAT,&
       & YGP%PRESF(:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QN(:,1:NFLEVG,IH),&
       & YGP%CPTGZ(:,IH),YGP%CPTS(:,IH),YGP%APHI(:,:,IH),YGP%BN(:,IH),YGP%BM(:,IH),YGP%BH(:,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
       & YGP5%APHI(:,:,IH),YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),ZXPP5,YGP5%ES(:,:,IH),&
       & YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH))
    ELSE
      CALL PPOBSACAD(YDSURF,KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ZINTH,&
       & IOBSTYPE,ICOUNT,NFLEVG,&
       & YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%GEOPH(:,:,IH),YGP%GEOPF(:,:,IH),&
       & YGP%CP(:,:,IH),YGP%RF(:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),&
       & YGP%TS(:,IH),YGP%WS(:,IH),YGP%SN(:,IH),YGP%Z0(:,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),ZXPP5,YDGOM5)
    ENDIF

    !*          4.5.3 Surface pressure, with height as vertical coordinate
    !                 ZVPOBS is height

  ELSEIF(IIVNM==VARNO%PS) THEN

    !*          4.5.3.1 Variational bias correction for Ps

    IF (LVARBC .AND. LBC_SFCOBS_PS) THEN

      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
      ENDDO

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
             & IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      IXVARBC(:,:)=NMDI

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)

    ENDIF  ! VarBC for Ps

    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZA(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZVPOBS,&
     & YGP5%OROG(:,IH),ISLCT,LLEXTLI,&
     & YGP%PXZ(:,:,:,IH),YGP%PXZD(:,:,:,IH),YGP%GEOPH(:,:,IH),YGP%GEOPF(:,:,IH),YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%TSTAR(:,IH),&
     & IDF,ZXPP,&
     & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%TSTAR(:,IH))

    !*          4.5.4 All-sky radiances

  ELSEIF(IIVNM==VARNO%RAWBT .AND. LL_MWAVE) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF(MWAVE_OK(INT(SATBODY(IBODY,MDB_DATUM_TBFLAG),JPIM)))THEN
          SATBODY(IBODY,MDB_TBVALUEAD) = ZXPP(JOBS,JNLV,1)
        ELSE
          SATBODY(IBODY,MDB_TBVALUEAD) = 0.0_JPRB
        ENDIF
      ENDDO
    ENDDO

    CALL MWAVE_WRAPPER(YGP5, YDGP=YGP, LDAD=.TRUE., KSET=KSET)

    !*          4.5.5 Radiances

  ELSEIF(IIVNM==VARNO%RAWBT .AND. .NOT. LL_MWAVE) THEN

    !*          4.5.5a Allocates and fill lat/lon, angles

    IF(.NOT.LL_RAD_OP) CALL ABOR1('HOPAD: RADTR requires LL_RAD_OP=.T.')
    ALLOCATE(ZPS  (KDLEN))
    ALLOCATE(ZT2M (KDLEN))
    ALLOCATE(ZQ2M (KDLEN))
    ALLOCATE(ZCTOP (KDLEN))
    ALLOCATE(ZCAMT (KDLEN))
    ALLOCATE(ZPS5 (KDLEN))
    ALLOCATE(ZT2M5(KDLEN))
    ALLOCATE(ZQ2M5(KDLEN))
    ALLOCATE(ZCTOP5 (KDLEN))
    ALLOCATE(ZCAMT5 (KDLEN))
    ALLOCATE(ZTPP5_REF(KDLEN,NLSAT))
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
    ZPS(:) = 0.0_JPRB
    ZT2M(:)= 0.0_JPRB
    ZQ2M(:)= 0.0_JPRB
    ZCTOP(:)= 0.0_JPRB
    ZCAMT(:)= 0.0_JPRB
    ZTS5_UPDATED(:)=YGP5%TS(:,IH)

    !*          4.5.5b Preparations if RTTOV-internal interpolation is used

    CALL HRADP_ML(4,KDLEN,IOBSTYPE,IGRP,ZNVANG,ZZEANG,ICOEF,&
      & YGP5%PRESF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
      & YGP5%LS(:,IH),YGP5%CI(:,IH),ZPS5,ZTS5_UPDATED,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,YGP5%O3F(:,:,IH))  

    !*          4.5.5d Bias correction - adjoint

    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
        IVISNIR(JOBS) = SATHDR(JOBS,MDB_CLDCOVER_AT_RADIANCE)
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & IXVARBC(KDLEN,IMXCOUNT),ZCLD(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      ! ... exception for IASI and AIRS at Meteo-F:
      IF (.NOT.LECMWF .AND. (ISENSOR==INST_ID_IASI .OR. &
                           & ISENSOR==INST_ID_AIRS)) THEN
        ZMAX_CLD=1.0_JPRB
      ENDIF
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZCLD(JOBS,JNLV)=MIN(ZMAX_CLD, REAL(IBITS( &
                              & INT(ROBODY(MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1,MDBDEV1)), &
                              & ND1EVENT%CONTAM_CLD_FLAG-1, 1), JPRB))
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      CALL VARBC_PRED_RAD (KDLEN, KDLEN, &
       & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH), YGP5%QF(:,1:NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), YGP5%TS(:,IH), &
       & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
       & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1), PCLD=ZCLD, KVISNIR=IVISNIR)

      DEALLOCATE(ZXPPB, ZXPRED, ZCLD, IXVARBC)
    ENDIF

    !*          4.5.5e Call radiative transfer model, RTTOV5-Adjoint

    ! Do not compute TL/AD of the radiative transfer for passive data 
    ICOUNTA(:) = 0                                                   
    DO JNLV=1,IMXCOUNT                                               
      DO JOBS=1,KDLEN                                                 
        IF (JNLV>ICOUNT(JOBS)) CYCLE                                 
        IBDY=IPNLV(JOBS,JNLV)                                        
        IBODY = MLNKH2B(JOBS)+(IBDY-1)                               
        ! Get status of data                                         
        IDSTA = IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDPABP, NCMDPAOC)
        IF ( IDSTA /= 1 ) THEN
          ICOUNTA(JOBS) = ICOUNTA(JOBS) + 1                          
          ! Overwrite arrays for non-passive channels only           
          ZVPOBS(JOBS,ICOUNTA(JOBS)) = ZVPOBS(JOBS,JNLV)             
          ZXPP(JOBS,ICOUNTA(JOBS),1) = ZXPP(JOBS,JNLV,1)             
          ZEM(JOBS,ICOUNTA(JOBS))    = ZEM(JOBS,JNLV)                
          ZEM5(JOBS,ICOUNTA(JOBS))   = ZEM5(JOBS,JNLV)               
        ENDIF
      ENDDO                                                          
    ENDDO                                                            
    !------------------------------------------------------------------

    IF (((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.((&
       & ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN 
        ZCTOP5(:)=500.0_JPRB
        ZCAMT5(:)=0.0_JPRB
        DO JOBS=1,KDLEN
          ZCTOP5(JOBS) = SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)
          ZCAMT5(JOBS) = SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)
        ENDDO
    ENDIF

    CALL RADTR_ML_AD(ICOEF,ISENSOR,KDLEN,KDLEN,IMXCOUNT,ICOUNTA,&
      & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS,&
      & SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM,&
      & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,YGP5%OROG(:,IH),         &
      & YGP%PRESF(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YLGEMSPROF,&
      & ZPS,YGP%TS(:,IH),ZT2M,ZQ2M,ZCTOP,ZCAMT,YGP%UF(:,NFLEVG,IH),YGP%VF(:,NFLEVG,IH),ZEM,&
      & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YLGEMSPROF5,&
      & ZPS5,ZTS5_UPDATED,YGP5%LS(:,IH),ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,YGP5%UF(:,NFLEVG,IH),YGP5%VF(:,NFLEVG,IH),ZEM5,&
      & ZXPP)  

    !*          4.5.5f Preparations if RTTOV-internal interpolation is used

    CALL HRADP_ML_AD(KDLEN,KDLEN,KSET,&
      & YGP%PRESH(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),&
      & ZPS,YGP%TS(:,IH),ZT2M,ZQ2M,ZCTOP,ZCAMT,&
      & YGP5%TS(:,IH),YGP5%TS(:,IH),YDGOM)

    DEALLOCATE(ZPS,ZT2M,ZQ2M,ZCTOP,ZCAMT,ZPS5,ZT2M5,ZQ2M5,ZCTOP5,ZCAMT5,ZTPP5_REF,ZTS5_UPDATED)

    !*          4.5.6 Mean layer wind (for SATOB/AMVs)

  ELSEIF(IIVNM==VARNO%U .AND. LL_MEAN_UV) THEN
    SELECT CASE (TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER))

      !*           4.5.6a Gaussian averaging

    CASE ('Gauss average','Boxcar average')
      ALLOCATE(ZUV5(KDLEN,NFLEVG,2))
      ALLOCATE(ZUV(KDLEN,NFLEVG,2))
      ALLOCATE(ZW5(KDLEN,NFLEVG))
      ALLOCATE(ZW(KDLEN,NFLEVG))
      ALLOCATE(ZTAU(KDLEN,IMXBDY,NFLEVG))
      ZUV = 0.0_JPRB
      ZW = 0.0_JPRB

      CALL MEANUV_WEIGHTS(KDLEN,IMXCOUNT,NFLEVG,&
       & SATOBGRP_TABLE(IGRP)%OBS_OPER,ZTAU,ZVPOBS,&
       & YGP5%PRESF(:,:,IH),SATOBGRP_TABLE(IGRP)%SIGMA,ZW5)

      ZUV5(:,1:NFLEVG,1) = YGP5%UF(:,1:NFLEVG,IH)
      ZUV5(:,1:NFLEVG,2) = YGP5%VF(:,1:NFLEVG,IH)

      CALL MEANUV_AVERAGEAD(KDLEN,KDLEN,IMXCOUNT,NFLEVG,ZUV5,ZUV,&
       & ZW5,ZW,ZXPP)

      YGP%UF(:,1:NFLEVG,IH) = ZUV(:,1:NFLEVG,1)
      YGP%VF(:,1:NFLEVG,IH) = ZUV(:,1:NFLEVG,2)

      CALL MEANUV_WEIGHTSAD(KDLEN,KDLEN,IMXCOUNT,NFLEVG,  &
       & SATOBGRP_TABLE(IGRP)%OBS_OPER,ZTAU,ZVPOBS,&
       & YGP5%PRESF(:,:,IH),YGP%PRESF(:,:,IH),SATOBGRP_TABLE(IGRP)%SIGMA,ZW5,ZW)  

      DEALLOCATE(ZUV5,ZUV,ZW5,ZW,ZTAU)

    END SELECT

    !*           4.5.7  Call the GPSRO forward model

  ELSEIF (IIVNM==VARNO%BEND_ANGLE) THEN

    IF (KHORIZ == 1) THEN 

      CALL GPSRO_AD(KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,YGP5%PRESF(:,:,IH),YGP%PRESF(:,:,IH),&
       & YGP5%TF(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP5%QF(:,:,IH),YGP%QF(:,1:NFLEVG,IH),YGP5%GEOPF(:,:,IH),YGP%GEOPF(:,:,IH),ZXPP)  

    ELSE

      CALL GPSRO_2DAD(KDLEN,KDBDY,KHORIZ,IMXCOUNT,KDLEN,IVNMRQ,&
       & YGP5%PRESF,YGP%PRESF,&
       & YGP5%TF,YGP%TF(:,1:NFLEVG,:),YGP5%QF,YGP%QF(:,1:NFLEVG,:),YGP5%GEOPF,YGP%GEOPF,ZXPP)

    ENDIF

    !*           4.5.8  Aerosol optical depth at 0.55 microns (adjoint) 

  ELSEIF (IIVNM==VARNO%AEROD) THEN

! BEN - Variational bias correction for aerosol optical depth
    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI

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

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
        & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
        & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, IXVARBC)
      DEALLOCATE(ZAUX1,ZAUX2,ZAUX3)
      DEALLOCATE(ZCLW15,ZCIW15,ZCC15)
      DEALLOCATE(ZT15)


    ENDIF

    IF(L_AOD_DUALCV_OP) THEN
        CALL AOD_DUALCV_AD(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                  & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
    ELSE
    CALL AOD_AD(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                  & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)
    ENDIF

    !*           4.5.11 Cloud optical depth adjoint

  ELSEIF (IIVNM==VARNO%COD) THEN
    CALL COD_OPAD(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH), &
                  & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YGP5%LS(:,IH), YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH), ZXPP,ZTAUC)

    !!*           4.5.12  Call the tangent linear model for the ratio fine mode to total aerosol optical depth
  ELSEIF (IIVNM==VARNO%RAO) THEN

! BEN - Variational bias correction for fine mode aerosol optical depth (RAO)
    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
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
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZOMF(JOBS,JNLV)=ROBODY(IBODY,MDBOMF)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI
      ZTCC5(:)  = RMDI

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
     & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
     & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, ZOMF, IXVARBC)
    ENDIF

    CALL RAO_AD(KDLEN,KDLEN,IMXCOUNT,YGP%QF(:,1:NFLEVG,IH), YGP%TF(:,1:NFLEVG,IH), YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                  & YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5, ZXPP)

    !!*           4.5.14  Call the tangent linear model for multi-channel aerosol optical depth
    !  ELSEIF (IIVNM==VARNO%OD) THEN
    !! No obs operator yet

!*           4.5.15  Call the adjoint model for lidar backscattering
   ELSEIF (IIVNM==VARNO%LIBKSC) THEN

   IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOPAD: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOPAD: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ELSE

! BEN - Variational bias correction lidar backscatter (LBS) 
    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
        IVISNIR(JOBS) = 0.0_JPRB
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), &
       & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))
      ZOMF(:,:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZOMF(JOBS,JNLV)=ROBODY(IBODY,MDBOMF)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      ZSOLAR(:) = RMDI
      ZTCC5(:)  = RMDI ! For now total cloud cover is only used for total aod

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
     & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH),ZTCC5,&
     & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR, ZOMF, IXVARBC)
    ENDIF



     DO JLEN=1,KDLEN  ! Loop over horizontal points

! Only use levels with no missing data
      IMXCNTLID=ICOUNT(JLEN)

      ICNTXLID(1) = ICOUNT(JLEN)

      ALLOCATE(ZPRESLID(IMXCNTLID))
      ZPRESLID(1:IMXCNTLID)= ZLIDPRES(JLEN,1:IMXCNTLID)

      IDFS=2
      ALLOCATE(ZGAUX(1,IMXCNTLID,IDFS))
      ALLOCATE(ZGEOPLID5(1,IMXCNTLID))
      CALL PPOBSA(1,1,IMXCNTLID,'Z',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZGAUX)

! Save geopotential to lidar-specific geopotential array
       ZGEOPLID5(:,:) = ZGAUX(:,:,1)
       DEALLOCATE(ZGAUX)

      IDFS=6
      ALLOCATE(ZTQOPP5(1,IMXCNTLID,IDFS))

      CALL PPOBSA(1,1,IMXCNTLID,'TV1',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CLWF(JLEN,:,IH),YGP5%CIWF(JLEN,:,IH),YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5(JLEN,:))


! Allocate (constant) trajectory variables and set them to their values

       ALLOCATE(ZCO2LID5(1,IMXCNTLID))
       ALLOCATE(ZNO2LID5(1,IMXCNTLID))

! For now, contribution from NO2 is neglected
      ZNO2LID5(1,:) = 0.0_JPRB
! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg

! Allocate of adjoint variables and set them to zero
      ALLOCATE(ZGEOPLID(1,IMXCNTLID))
      ALLOCATE(ZTQOPP (1,IMXCNTLID,IDFS))
      ALLOCATE(ZCO2LID (1,IMXCNTLID))
      ALLOCATE(ZNO2LID (1,IMXCNTLID))
      ALLOCATE(ZLISIS (1,NWLID,0:IMXCNTLID))
      ALLOCATE(ZLISIT (1,NWLID,0:IMXCNTLID))

      ZGEOPLID(:,:) = 0.0_JPRB
      ZTQOPP (:,:,:)  = 0.0_JPRB
      ZCO2LID(:,:) = 0.0_JPRB
      ZNO2LID(:,:) = 0.0_JPRB
      ZLISIS(:,:,:) = 0.0_JPRB
      ZLISIT(:,:,:) = 0.0_JPRB

! Adjoint statements

! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.TRUE. ! true if lidar data are from satellite, false if from ground-based stations

      IF(LLIDSAT) THEN
        ZLISIT (1,2,1:IMXCNTLID) = ZXPP(JLEN,1:IMXCNTLID,1) ! 2 corresponds to 532 nm -
                                                               !again this info will have to come from ODB
      ELSE
        ZLISIS (1,2,1:IMXCNTLID) = ZXPP(JLEN,1:IMXCNTLID,1)
      ENDIF

! BEN - now call the adjoint of the lidar operator
      CALL AER_LIDSIMAD ( 1, 1, IMXCNTLID , IDFS, ZPRESLID ,  &
                      & ZCO2LID5, ZNO2LID5 , ZGEOPLID5, ZTQOPP5  ,YLGEMSPROF5(JLEN,:), &
                      & ZCO2LID , ZNO2LID  , ZGEOPLID , ZTQOPP   ,YLGEMSPROF(JLEN,:) , &
                      & ZLISIS , ZLISIT  )

      CALL PPOBSAAD(1,1,IMXCNTLID,'TV1',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP%PXP(JLEN,:,:,IH),YGP%PXPD(JLEN,:,:,IH),&
       & YGP%UF(JLEN,1:NFLEVG,IH),YGP%VF(JLEN,1:NFLEVG,IH),YGP%TF(JLEN,1:NFLEVG,IH),YGP%QF(JLEN,1:NFLEVG,IH),YGP%O3F(JLEN,1:NFLEVG,IH),&
       & YGP%CLWF(JLEN,1:NFLEVG,IH),YGP%CIWF(JLEN,1:NFLEVG,IH),YGP%CCF(JLEN,1:NFLEVG,IH),YGP%TSTAR(JLEN:JLEN,IH),YGP%T0(JLEN:JLEN,IH),&
       & YGP%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZTQOPP,&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & YDGOM,&
       & YDGEMSPROF=YLGEMSPROF(JLEN,:),YDGEMSPROF5=YLGEMSPROF5(JLEN,:))

     IDFS=2
     ALLOCATE(ZGAUX(1,IMXCNTLID,IDFS))

      ZGAUX(:,:,1) = ZGEOPLID(:,:)
      CALL PPOBSAAD(1,1,IMXCNTLID,'Z',IOBSTYPE,ICNTXLID,NFLEVG,NPPM,ZPRESLID,YGP5%OROG(JLEN:JLEN,IH),&
       & YGP%PXP(JLEN,:,:,IH),YGP%PXPD(JLEN,:,:,IH),&
       & YGP%UF(JLEN,1:NFLEVG,IH),YGP%VF(JLEN,1:NFLEVG,IH),YGP%TF(JLEN,1:NFLEVG,IH),YGP%QF(JLEN,1:NFLEVG,IH),YGP%O3F(JLEN,1:NFLEVG,IH),&
       & YGP%CLWF(JLEN,1:NFLEVG,IH),YGP%CIWF(JLEN,1:NFLEVG,IH),YGP%CCF(JLEN,1:NFLEVG,IH),YGP%TSTAR(JLEN:JLEN,IH),YGP%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & IDFS,ZGAUX,&
       & YGP5%PRESH(JLEN,:,IH),YGP5%PRESF(JLEN,:,IH),YGP5%PXP(JLEN,:,:,IH),YGP5%PXPD(JLEN,:,:,IH),&
       & YGP5%UF(JLEN,:,IH),YGP5%VF(JLEN,:,IH),YGP5%TF(JLEN,:,IH),YGP5%QF(JLEN,:,IH),YGP5%O3F(JLEN,:,IH),&
       & YGP5%CCF(JLEN,:,IH),YGP5%TSTAR(JLEN:JLEN,IH),YGP5%T0(JLEN:JLEN,IH),&
       & YGP5%PXYB(JLEN,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JLEN,:,YYTXYB%M_ALPH,IH),&
       & YDGOM)

! BEN - deallocate lidar backscattering arrays
     DEALLOCATE(ZGAUX)
     DEALLOCATE(ZTQOPP5,ZCO2LID5,ZNO2LID5, ZTQOPP ,ZCO2LID ,ZNO2LID,ZGEOPLID5,ZGEOPLID)
     DEALLOCATE(ZLISIS,ZLISIT)
     DEALLOCATE(ZPRESLID)

    ENDDO ! End loop over horizontal points
  ENDIF ! End loop on AER DUAL CV
    !*           4.5.9  Limb radiances
  ELSEIF (IIVNM==VARNO%LIMB_RADIANCE) THEN

    IF (KHORIZ == 1) THEN 

      CALL RTL_HOP_1D_AD(&
       & KDLEN,KDLEN,IMXCOUNT,ICOUNT,IOBSTYPE,Y_LIMBGRP_TABLE(IGRP),       &
       & ZVPOBS,ZVPOBS_L,YGP5%OROG(:,IH),                                          &
       & YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YGP%PXP(:,:,:,IH), YGP%PXPD(:,:,:,IH),  YGP%UF(:,1:NFLEVG,IH), YGP%VF(:,1:NFLEVG,IH),   YGP%TF(:,1:NFLEVG,IH),   YGP%QF(:,1:NFLEVG,IH), YGP%O3F(:,1:NFLEVG,IH),      &
       & YGP%CLWF(:,1:NFLEVG,IH),  YGP%CIWF(:,1:NFLEVG,IH),  YGP%CCF(:,1:NFLEVG,IH), YGP%TSTAR(:,IH), YGP%T0(:,IH), &
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH), YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),  YGP5%TF(:,:,IH),  YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),     &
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

      CALL RTL_HOP_2D_AD(&
       & KDLEN,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,IOBSTYPE,Y_LIMBGRP_TABLE(IGRP),&
       & ZVPOBS,ZVPOBS_L,YGP5%OROG,                                       &
       & YGP%PRESH, YGP%PRESF, YGP%PXP,  YGP%PXPD, YGP%UF(:,1:NFLEVG,:), YGP%VF(:,1:NFLEVG,:),      &
       & YGP%TF(:,1:NFLEVG,:),YGP%QF(:,1:NFLEVG,:), YGP%O3F(:,1:NFLEVG,:), YGP%CLWF(:,1:NFLEVG,:), YGP%CIWF(:,1:NFLEVG,:), YGP%CCF(:,1:NFLEVG,:),     &
       & YGP%TSTAR, YGP%T0,    &
       & ZLNPR_2D,ZALPH_2D,&
       & YGP5%PRESH,YGP5%PRESF,YGP5%PXP,YGP5%PXPD,YGP5%UF,YGP5%VF,     &
       & YGP5%TF,YGP5%QF,YGP5%O3F,YGP5%CLWF,YGP5%CIWF,YGP5%CCF,    &
       & YGP5%TSTAR,YGP5%T0,   &
       & ZLNPR5_2D,ZALPH5_2D,&
       & ZXPP, YDGOM)

      DO IHORIZ=1,KHORIZ
        YGP%PXYB(:,:,YYTXYB%M_ALPH,IHORIZ)=ZALPH_2D(:,:,IHORIZ)
        YGP%PXYB(:,:,YYTXYB%M_LNPR,IHORIZ)=ZLNPR_2D(:,:,IHORIZ)
      ENDDO

    ENDIF

    !*           4.5.12 Reactive gases
  ELSEIF( ANY(LLCHEM) ) THEN

    IF (LL_ISAC) THEN
      !*          4.5.12b CHEM mixing ratio

      CALL ISAC_GRGAD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
       & ZVPOBS,YGP%PRESH(:,:,IH),YGP%PRESF(:,:,IH),YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YLGEMSPROF,&
       & IDF,ZXPP,&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
    ELSE
      !*          4.5.12d Variational bias correction for CHEM

    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF(LL_AK) THEN
            IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
             & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
          ELSE
            IF (ZXPP(JOBS,JNLV,2)/=RMDI ) &
             & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,2)
          ENDIF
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

      ZTCC5(:)  = RMDI 

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
     & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
     & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR,  IXVARBC)
    ENDIF

      !*          4.5.12c CHEM columns

    IF (LL_AK) THEN
      !*          4.5.12c1 GEMS operators using averaging kernels
      IF(LL_MOPITT) THEN
        CALL MOPITT_AK_AD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YLGEMSPROF,&
         & IDF,ZXPP,&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ELSE
        CALL GRG_AK_AD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YLGEMSPROF,&
         & IDF,ZXPP,&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ENDIF

      !*          4.5.12c2 GRG operators without averaging kernels
    ELSE
      CALL PPOBSAAD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),IOBSTYPE,ICOUNT,&
       & NFLEVG,NPPM, &
       & ZVPOBS,YGP5%OROG(:,IH),&
       & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
       & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF,ZXPP,&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YDGOM,&
       & YDGEMSPROF=YLGEMSPROF,YDGEMSPROF5=YLGEMSPROF5)

      !*          Upper air operators, lower level

      IF(LL_LAYER) CALL PPOBSAAD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),&
       & IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
       & ZVPOBS_L,YGP5%OROG(:,IH),&
       & YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),YGP%O3F(:,1:NFLEVG,IH),&
       & YGP%CLWF(:,1:NFLEVG,IH),YGP%CIWF(:,1:NFLEVG,IH),YGP%CCF(:,1:NFLEVG,IH),YGP%TSTAR(:,IH),YGP%T0(:,IH),&
       & YGP%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF-1,ZXPP(1,1,2),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & YDGOM,&
       & YDGEMSPROF=YLGEMSPROF,YDGEMSPROF5=YLGEMSPROF5)
    ENDIF

    ENDIF

    !*           4.5.10 Greenhouse gases
  ELSEIF(ANY(LLGHG)) THEN

    !*          4.5.2b Variational bias correction for GHG

    IF (LVARBC) THEN
      DO JOBS = 1,KDLEN
        ZLAT(JOBS)    = ROBHDR(JOBS,MDBLAT) * RDEGREES
        ZLON(JOBS)    = ROBHDR(JOBS,MDBLON) * RDEGREES
        IF (ZLON(JOBS)< 0.0) ZLON(JOBS) =ZLON(JOBS) + 360.0
      ENDDO
      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT,1),ZXPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), IXVARBC(KDLEN,IMXCOUNT))
      ZXPRED(:,:)=RMDI
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF(LL_AK) THEN
            IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
             & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
          ELSE
            IF (ZXPP(JOBS,JNLV,2)/=RMDI ) &
             & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,2)
          ENDIF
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

      ZTCC5(:)  = RMDI

      CALL VARBC_PRED_TO3(KDLEN,KDLEN, &
     & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,1:NFLEVG,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5,&
     & NFLEVG, JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, ZSOLAR,  IXVARBC)
    ENDIF

    !*          4.5.10a GHG operators using averaging kernels

    IF (LL_AK) THEN
      IF(LL_GOSAT .AND. L_ACOS_CO2 .AND. IIVNM==VARNO%GHG1) THEN
        CALL ACOS_AK_AD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YLGEMSPROF,&
         & IDF,ZXPP,&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ELSE
        CALL GHG_AK_AD(KDLEN,KDLEN,IMXCOUNT,CLV(JVNM),ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP%PXP(:,:,:,IH),YGP%PXPD(:,:,:,IH),YLGEMSPROF,&
         & IDF,ZXPP,&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YLGEMSPROF5)
      ENDIF

      !*          4.5.10b GHG operators without averaging kernels
    ELSE

      !*           CO2 mean column mixing ratio (adjoint)

      IF (IIVNM==VARNO%GHG1) THEN

        ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
        CALL CO2_TCMR_AD(KDLEN,KDLEN,IMXCOUNT, ICOUNT, YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                  & YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

      !*           CH4 mean column mixing ratio (adjoint)

      IF (IIVNM==VARNO%GHG2) THEN

        ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
        CALL CH4_TCMR_AD(KDLEN,KDLEN,IMXCOUNT, ICOUNT, YGP%PRESH(:,:,IH), YGP%PRESF(:,:,IH), YLGEMSPROF, &
                  & YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

    ENDIF

    !*           4.5.9 GPS Atmospheric Path Delay
  ELSEIF(IIVNM==VARNO%APDSS) THEN

    !*          4.5.3.1 Variational bias correction for GPS APD/ZTD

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

      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      CALL VARBC_PRED_SFCOBS (KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)

    ENDIF  ! VarBC for GPS APD/ZTD

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+(IBDY-1)
        ! Get datum_status.passive
        IDSTA = IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDPABP, NCMDPAOC)
        IF ( IDSTA /= 1 ) THEN
          ICOUNTA(JOBS) = ICOUNTA(JOBS) + 1
          ZVPOBS(JOBS,ICOUNTA(JOBS))  = ZVPOBS(JOBS,JNLV)
          ZXPP(JOBS,ICOUNTA(JOBS),1)  = ZXPP(JOBS,JNLV,1)
        ENDIF
      ENDDO
    ENDDO

    ZVPOBS5(:,:)=0.0_JPRB
    CALL GPSZEN_DELAYAD(KDLEN,KDLEN,IMXCOUNT,ICOUNTA,&
                       & YGP%PRESH(:,:,IH),YGP%GEOPH(:,:,IH),YGP%TF(:,1:NFLEVG,IH),YGP%QF(:,1:NFLEVG,IH),ZOROGOB,ZVPOBS5,&
                       & IDF,ZXPP,&
                       & YGP5%PRESH(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),ZVPOBS)
    DO JOBS = 1,KDLEN
      ZOBALT=ROBHDR(JOBS,MDBALT)
      IF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
        ZORDIF(JOBS) = 0.0_JPRB
      ELSE
        ZORDIF(JOBS) = YGP5%OROG(JOBS,IH)-ZOBALT*RG
      ENDIF
    ENDDO
    CALL PPPMERAD(KDLEN,1,KDLEN,YGP%PRESH(:,NFLEVG,IH),ZORDIF,YGP%TSTAR(:,IH),YGP%T0(:,IH),ZVPOBS5,&
                 & YGP5%PRESH(:,NFLEVG,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH))


    !*           4.5.10 Radar doppler wind
  ELSEIF(IIVNM==VARNO%DOPP) THEN
    CALL DOPPLSIM_AD(KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP%UF(:,1:NFLEVG,IH),YGP%VF(:,1:NFLEVG,IH),&
       & YGP5%GEOPH(:,:,IH),IDF,ZXPP)

    !*          4.5.11 Case of ground-based radar rain (adjoint)
  ELSEIF(IIVNM==VARNO%LNPRC .AND. LL_GBRAD) THEN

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
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          ZPRECOBS(JOBS) = ROBODY(IBODY,MDBVAR)
          IF (ROBODY(IBODY,MDBVAR) /= RMDI .AND. ROBODY(IBODY,MDBIFC1(NUPTRA+1)) /= RMDI) THEN
            ZPRECFG (JOBS) = ROBODY(IBODY,MDBVAR) - ROBODY(IBODY,MDBIFC1(NUPTRA+1)) &
                         & - ROBODY(IBODY,MDBTORB)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO
      ZXPPB(:,:,:) = 0.0_JPRB
      DO JNLV = 1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
          IF (ZXPP(JOBS,JNLV,1)/=RMDI ) &
           & ZXPPB(JOBS,JNLV,1) = ZXPPB(JOBS,JNLV,1) + ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

      CALL VARBC_PRED_GBRAD (KDLEN, KDLEN, &
       & ZPRECFG, ZPRECOBS, &
       & JPMXNPRED, ZXPRED)

      CALL VARBC_BIASAD (KSET, IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
       & JPMXNPRED, ZXPRED, ZLAT, ZLON, ZXPPB(:,:,1))

      DEALLOCATE(ZXPPB, ZXPRED, IXVARBC)
    ENDIF

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (GBRAD_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          SATBODY(IBODY,MDB_RRVALUEAD)= ZXPP(JOBS,JNLV,1)
        ENDIF
      ENDDO
    ENDDO

    !*          4.5.12 Case of rain gauge data (adjoint)
  ELSEIF(IIVNM==VARNO%LNPRC .AND. LL_RAINGG) THEN
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (RAINGG_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          SATBODY(IBODY,MDB_RRVALUEAD)= ZXPP(JOBS,JNLV,1)
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  !*          4.7   Deallocate

  DEALLOCATE(ZXPP,ZVPOBS,ZVPOBS_L,ZVPOBS5,ZORDIF,ZTAUC5,ZTAUC)
  DEALLOCATE(ZXPP5)
  IF(LLREO3) DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)

ENDDO VNM_LOOP

IF(LLRAD1C) DEALLOCATE(ZEM,ZEM5)

IF(LLREO3) DEALLOCATE(ZSOLEL)
IF(LLREO3) DEALLOCATE(ZPRES_AK,ZWEIGHT_AK,ZPRIOR_AK,INAK)

IF(LL_RAD_OP) THEN
  CALL QNEGLIMTL(YGP%QF(:,1:NFLEVG,IH),ZQF5_REF(:,1:NFLEVG),1,KDLEN,1,NFLEVG,1,KDLEN,1,NFLEVG)
  DEALLOCATE(ZQF5_REF)
ENDIF

! Adjoint of gems_profs - only needed once, here (this code will eventually disappear as
! part of the OOPS cleaning)
DO JOBS = 1,KDLEN
  DO IGEMS=1,YGP%NGEMS
    YGP%GEMS(JOBS,1:NFLEVG,IH,IGEMS) = YLGEMSPROF(JOBS,IGEMS)%MODELPROF(:) 
    YGP%QF(JOBS,1:NFLEVG,IH)         = YGP%QF(JOBS,1:NFLEVG,IH) + YLGEMSPROF(JOBS,IGEMS)%QPROF(:)  
  ENDDO
ENDDO

CALL GOM_PLUS_CREATE(YGP,YDGOM,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP,GP5=YGP5,G5=YDGOM5,LD_AD=.TRUE.)

CALL PUTDB('HOPAD', NUPTRA, IRET, INFO, 0,ZINFO,0)

CALL GOM_PLUS_DESTROY(YGP5)
CALL GOM_PLUS_DESTROY(YGP)

CALL GEMS_PROFS_DEALLOC(YLGEMSPROF)
CALL GEMS_PROFS_DEALLOC(YLGEMSPROF5)

!     Terminate the IF block for RALT - ralt
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HOPAD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HOPAD
