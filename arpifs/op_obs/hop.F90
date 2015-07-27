SUBROUTINE HOP(YDSURF,KDLEN,KDBDY,KSET,KHORIZ,YDGOM,LDOOPS,PHOFX)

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
!        All loops vectorize over the first dimension, 1:KDLEN.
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

!        QNEGLIM - Ensure positive humidity
!        HINTH   - Get interpolation height
!        GRG_AK_OP- Equivalents of observed values using averaging kernels
!        PPOBSA  - Equivalents of observed values
!        PPOBSAS - Equivalents of observed values, surface
!        PPOBSAZ - Equivalents of observed values, surface pressure
!        HRADP_ML - Radiance preparations (for RTTOV-based interpolation)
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
!     A. Geer       16 Apr 2015 Pre-OOPS cleaning and restructuring
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARCMA   , ONLY : JPMX_AK, JPMXFCDIAG
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, MUPTRA, LMONITOR_OBSTATFC, NUPTRA_RANGE
USE VARBC_EVAL, ONLY : VARBC_BIAS, VARBC_HIST
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD, VARBC_PRED_TO3, VARBC_PRED_AIREP, &
                     & VARBC_PRED_GBRAD, VARBC_PRED_SFCOBS, VARBC_ACCUM_STATS, &
                     & VARBC_PRED_RSONDE
USE VARBC_AIREP, ONLY : LBC_AIREP
USE VARBC_GBRAD, ONLY : LBC_GBRAD
USE VARBC_RSONDE,ONLY : LBC_RSONDE
USE VARBC_SFCOBS,ONLY : LBC_SFCOBS_PS, LBC_SFCOBS_APD
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LECMWF, LCANARI, NCONF, LSCREEN, LIFSTRAJ
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH  ,LMFSCREEN,LCACHMT, L_AOD_DUALCV_OP, L_ACOS_CO2
USE YOMVNMB  , ONLY : NVNUMB, NVNUMAX
USE YOMOBSET , ONLY : MTYPOB   ,MTSLSET
USE YOMCOSJO , ONLY : LQSCATT  
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSSMI, NGTHRB, NTCWC, NSCATT, &
 & NSYNOP, NDRIBU, NPAOB, NSTRESAT, NSATEM, NLIMB, NSMOS ,NGBRAD, NLIDAR, &
 & NDWLPCD, NISAC, NALLSKY, NRAINGG
USE YOMLUN   , ONLY : NULERR   , NULOUT
USE YOMANCS  , ONLY : RMDI ,RDEGREES ,NMDI
USE YOMSATS  , ONLY : SATGRP_TABLE, SATOBGRP_TABLE, NSENSOR_MOPITT, &
 & MSENSOR_GOSAT, MSENSOR_OCO2, NSENSOR_MERIS
USE RTTOV_CONST, ONLY : &
 & INST_ID_AMSUA, INST_ID_ATMS, INST_ID_AMSUB, INST_ID_MHS, INST_ID_MWTS,&
 & INST_ID_MWTS2, INST_ID_MWHS, INST_ID_SAPHIR, INST_ID_SSMIS, &
 & NINST
USE YOMLIMB,   ONLY : Y_LIMBGRP_TABLE
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC
USE YOMDB
USE ENKF_MIX , ONLY : LENKF
USE YOMGRIB  , ONLY : NENSFNB
USE TESTVAR_MIX  , ONLY : LTWINEXP
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOM_YGFL , ONLY : YGFL
USE YOEPHY   , ONLY : YREPHY
USE YOMGBRAD , ONLY : GBRAD_OK
USE YOMRAINGG, ONLY : RAINGG_OK
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE GOM_MOD  , ONLY : TYPE_GOM, GID
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, GOM_PLUS_CREATE, GOM_PLUS_DESTROY,GOM_PLUS_DUMP,IH
USE YOEAERLID, ONLY : YREAERLID
USE VARNO_MODULE, ONLY : VARNO
USE INTDYN_MOD,ONLY : YYTXYB

!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN) :: KSET
INTEGER(KIND=JPIM),INTENT(IN) :: KHORIZ
TYPE(TYPE_GOM), INTENT(INOUT) :: YDGOM
LOGICAL,OPTIONAL,INTENT(IN)   :: LDOOPS
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PHOFX(KDLEN*KDBDY)
!     -------------------------------------------------------------------------
! For KHORIZ >1
!   ZALPH5_2D  :   Coefficients of the hydrostatics
!   ZLNPR5_2D  :   LOG. of the ratio of pressure
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ) ::&
 & ZALPH5_2D,ZLNPR5_2D

!BEN - more variables related to cloud cover (total, convective, high, medium , low)
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZTCC5, ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5
!BEN - Auxiliary variables for routine CLDPP 
REAL(KIND=JPRB), ALLOCATABLE :: ZAUX1(:,:)    , ZAUX2(:,:)  , ZAUX3(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCLW15(:,:)   , ZCC15(:,:) , ZCIW15(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZT15(:,:)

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
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX
INTEGER(KIND=JPIM), DIMENSION(KDLEN)    :: IMLNKH2B_SAV

!   ZPRES_AK : Pressure levels for averaging kernel calculations
!   ZWEIGHT_AK: Weights for averaging kernel calculations
!   ZPRIOR_AK: Prior profile for averaging kernel calculations
!   ZPRIOR_TC: Prior total column for averaging kernel calculations
REAL(KIND=JPRB), ALLOCATABLE :: ZPRES_AK(:,:,:),ZWEIGHT_AK(:,:,:),ZPRIOR_AK(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPRIOR_TC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZDIF_SP(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: INAK(:,:)

!   IVNM    : Variable number from observation array
!   IPNLV   : Pointer to locations in ZHOFX
!   INAK     : Number of averaging kernel elements
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IPNLV

!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICDTYP,ICMBDY,ICOUNT,ICOUNTX
REAL(KIND=JPRB) :: ZRELTIME(KDLEN)

!   IXVARBC  :  VarBC group index for bias correction
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:), IXVARBC_GLOBAL(:,:)
INTEGER(KIND=JPIM) :: IVLEN,IVMXBDY,JVOBS,JVBODY

! For ozone and radiosonde bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:), ZPRESRAD(:)
REAL(KIND=JPRB)    :: ZZLON, ZZLAT
INTEGER(KIND=JPIM) :: IOBDATE, IOBTIME, IYEAR, IMONTH, IDAY, IHOUR, ISCAN
! For airep flight rates
REAL(KIND=JPRB), ALLOCATABLE :: ZDPDT(:)

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPRED  : Global Bias predictor values
!   ZYPRED  : Bias predictor values restricted to one varno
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
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZXPPB(:,:),ZXPRED(:,:),ZYPRED(:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPAK(:,:,:),ZWAK(:,:,:),ZAPAK(:,:,:), ZAPTC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZCH4COR(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPPE1(:,:,:),ZXPPE2(:,:,:),ZXPPE3(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXPPE1(:,:,:)
LOGICAL(KIND=JPIM), ALLOCATABLE :: LLXPPE1(:,:,:), LLXPPE2(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP_2D(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTQOPP5(:,:,:)

REAL(KIND=JPRB), ALLOCATABLE :: ZOMF(:,:)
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
REAL(KIND=JPRB), ALLOCATABLE :: ZUV(:,:,:), ZW(:,:), ZTAU(:,:,:)

!   IAK    : number of elements for averaging kernel calculations
INTEGER(KIND=JPIM), ALLOCATABLE :: IAK(:,:)

CHARACTER (LEN = 50)::  CL_OBSTATFC
CHARACTER (LEN = 10) ::  CLV
INTEGER(KIND=JPIM) :: IVARL
INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IBODY,INFO(1),IRET,IMXCOUNT,ISLCT,IBDY,IDF,IDFS,&
 & IDSTA_ACTIVE,ISENSOR,ITSLOT,IRETRTYPE
INTEGER(KIND=JPIM) :: ISENSOR_GETDB
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(2),ZCMALT,ZSPEED5
REAL(KIND=JPRB) :: ZOBSV
REAL(KIND=JPRB) :: ZHLS,ZAZIM,ZSIN_AZIM,ZCOS_AZIM,ZTIME,ZLEFTTM,ZRIGHTM
LOGICAL :: LLAPACH,LL_MWAVE,LL_GBRAD,LL_RAINGG,LL_LAYER,LL_WIND, &
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LL_SPEED,LL_MEAN_UV,LLREO3, LLREO3_AK, LL_VARBC_PRED_DONE, &
 & LL_TCWV, LL_AIREP, LL_AK, LL_MOPITT, LL_SMOS, LL_AEOLUS_SET, LL_ISAC, &
 & LL_GOSAT, LL_OCO2, LL_RSONDE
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

TYPE (TYPE_GEMSPROF), ALLOCATABLE :: YLGEMSPROF5(:,:)

INTEGER(KIND=JPIM) :: ICC
INTEGER(KIND=JPIM) :: IHORIZ

INTEGER(KIND=JPIM) :: IPOSM(KDLEN)

TYPE(TYPE_GOM_PLUS) :: YGP5

!CHARACTER (LEN = 8) ::  CLSTATID

!     -------------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
#include "append_num.h"
#include "abortdb.h"

#include "abor1.intfb.h"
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
#include "qneglim.intfb.h"
#include "rao_op.intfb.h"
#include "pppmer.intfb.h"
#include "reflsim.intfb.h"
#include "dopplsim.intfb.h"
#include "reflsim_2dop.intfb.h"
#include "rtl_hop_1d.intfb.h"
#include "rtl_hop_2d.intfb.h"
#include "timdif.intfb.h"
#include "gems_profs.intfb.h"
#include "gems_profs_dealloc.intfb.h"
#include "map_varno_to_nvar.intfb.h"
#include "obsop_varno_subset.intfb.h"
#include "obsop_rad.intfb.h"
#include "hsatang.intfb.h"
#include "openmp_obs.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGEMS=>YGFL%NGEMS, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID, NWLID=>YREAERLID%NWLID, &
 & LEGBRAD=>YREPHY%LEGBRAD, LERAINGG=>YREPHY%LERAINGG, &
 & LESMOS=>YREPHY%LESMOS)
!     -------------------------------------------------------------------------

LLOOPS = .FALSE.
IF (PRESENT(LDOOPS)) LLOOPS = LDOOPS

!*       1.       Introduction
!                 ------------

!*          1.1   Set length (=number of observations)

ICC=0
ITSLOT = MTSLSET(KSET)

!      -------------------------------------------------

!*          1.2   Observation type and code type for TOVS data

IOBSTYPE = MOD(MTYPOB(KSET),100)
IF (LLOOPS.AND.IOBSTYPE == NALLSKY) CALL ABOR1('HOP: OOPS not ready for allsky')
IGRP =MOD(MTYPOB(KSET)/100,100)
LL_MEAN_UV = .FALSE.
LL_VARBC_PRED_DONE = .FALSE.
ISENSOR_GETDB = -1
LL_AEOLUS_SET = ( IOBSTYPE == NLIDAR ) .AND. ( IGRP == 1 )
IF(.NOT. LCANARI .AND. (IOBSTYPE == NSATEM .OR. IOBSTYPE == NALLSKY)) THEN
  ICDTYP_TOVS=SATGRP_TABLE(IGRP)%CODETYPE
  ISENSOR=SATGRP_TABLE(IGRP)%SENSOR
  IF (ICDTYP_TOVS == NSTRESAT) ISENSOR=1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB=ISENSOR
  IF (ICDTYP_TOVS == NSSMI ) ISENSOR_GETDB=ISENSOR
  IF (ICDTYP_TOVS == NTCWC ) ISENSOR_GETDB=ISENSOR

  IF (ISENSOR == NSENSOR_MERIS) ISENSOR = 1

ELSEIF(IOBSTYPE == NSATOB)THEN
  LL_MEAN_UV  = TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER) == 'Gauss average' &
   & .OR.TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER) == 'Boxcar average' 
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%CODETYPE
  ISENSOR     = 1
ELSEIF(LL_AEOLUS_SET)THEN ! Aeolus DWL
  ICDTYP_TOVS = NDWLPCD  ! For ODB
  ISENSOR     = 1
ELSEIF(IOBSTYPE == NLIMB)THEN
  ICDTYP_TOVS = Y_LIMBGRP_TABLE(IGRP)%CODETYPE  ! For ODB
  ISENSOR     = 1 
ELSE
  ICDTYP_TOVS=-1
  ISENSOR=1
ENDIF

IF (ISENSOR < 0 .OR. ISENSOR > NINST-1) THEN
  WRITE(NULERR,*)'*** ERROR IN HOP: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR &
   & KSET,IOBSTYPE,IGRP,ITSLOT=',KSET,IOBSTYPE,IGRP,ITSLOT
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

IF (IRET /= KDLEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',KDLEN,', but got =',IRET
  CALL ABORTDB('HOP', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.4   Other

Z500HPA=50000._JPRB
ZZ0SCAT=0.0_JPRB

!*          1.5   Switches

!*          1.5.1 Apach or not?

LLAPACH=LCAPACH .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)

LL_RAD_OP = ICDTYP_TOVS == NGTHRB
LL_MWAVE = ICDTYP_TOVS == NSSMI 

LLREO3    = ICDTYP_TOVS == NSTRESAT
LL_AK     = .FALSE.
LL_TCWV  = ICDTYP_TOVS == NTCWC
LL_AIREP = IOBSTYPE    == NAIREP
LL_RSONDE= IOBSTYPE    == NTEMP

!*          1.5.3 Are surface/cloud/radiance operators required or not

LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))

!           1.5.4 SMOS L1C brightness temperatures (L-band)
LL_SMOS = ICDTYP_TOVS == NSMOS .AND. LESMOS

!           1.5.5 Ground-based radar rain
LL_GBRAD = IOBSTYPE == NGBRAD .AND. LEGBRAD

!*          1.5.6 Are in-situ atmospheric composition obs available?
LL_ISAC   = IOBSTYPE == NISAC 

!           1.5.7 Rain gauge data
LL_RAINGG = IOBSTYPE == NRAINGG .AND. LERAINGG

!     ------------------------------------------------------------------
! Extract model profiles from GOMS, reconstruct other model variables
! and make interpolation preparations
DO JOBS = 1,KDLEN
  IPOSM(JOBS) = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
ENDDO
CALL GOM_PLUS_CREATE(YGP5,YDGOM,KDLEN,IPOSM,IOBSTYPE,LL_SFC_OP)

! AJGDB for single obs test harness, dump
!IF(ISENSOR == INST_ID_AMSUA) CALL GOM_PLUS_DUMP(YGP5)

! AJGDB ultimately we will remove the gemsprofs but for now, this translates out of gom_plus
CALL GEMS_PROFS(KDLEN,KHORIZ,YGP5,YLGEMSPROF5)

!     ------------------------------------------------------------------
!*       3.       Look in CMA to see what data is there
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
IMXBDY=MAXVAL(ICMBDY)

IF(IMXBDY > KDBDY) THEN
  WRITE(NULERR,*) 'HOP:IMXBDY > KDBDY',IMXBDY,KDBDY,KSET
  CALL ABOR1('HOP:INCONSISTENCY 2')
ENDIF

!*          3.2   Extract vertical positions i.e. pressure/height/channel
!                 (ZVERTP) and variable numbers (IVNMRQ). These will
!                 constitude the 'request' for PP-calculations, later.

IVNMRQ(:,1:IMXBDY)=0
IPNLV(:,1:IMXBDY)=0
ZVERTP(:,1:IMXBDY)=RMDI
ZVERTP_L(:,1:IMXBDY)=RMDI

DO JBODY=1,IMXBDY
  DO JOBS = 1,KDLEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE 
    IBODY = MLNKH2B(JOBS)+(JBODY-1)

    IF(ROBODY(IBODY,MDBVAR) /= RMDI) &
     & IVNMRQ(JOBS,JBODY) = ROBODY(IBODY,MDBVNM)
    ZVERTP(JOBS,JBODY)  = ROBODY(IBODY,MDBPPP)
    ZVERTP_L(JOBS,JBODY)= ROBODY(IBODY,MDBPRL)

  ENDDO 
ENDDO 

!*          3.3   Nullify invalid requests, by setting IVNMRQ=0

DO JBODY=1,IMXBDY
  DO JOBS = 1,KDLEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE

    !*          3.3.0 Surface analysis variables:
    !                 1. SNOW DEPTH (VARNO%SDEPTH=71)
    !                 2. SNOWFALL (VARNO%SFALL=92)
    !                 3. RAIN (VARNO%RR=80)
    !                 4. Normalised soil moisture (VARNO%NSOILM=179)

    IF(IVNMRQ(JOBS,JBODY) == VARNO%SDEPTH .OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%RR .OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%NSOILM ) THEN
      IVNMRQ(JOBS,JBODY)=0
    ENDIF
    IF (.NOT.LCANARI.AND.IVNMRQ(JOBS,JBODY)==VARNO%SFALL) IVNMRQ(JOBS,JBODY)=0

    !*          3.3.1 Missing vertical position

    IF(ZVERTP(JOBS,JBODY) == RMDI) IVNMRQ(JOBS,JBODY)=0
    IF(ZVERTP(JOBS,JBODY) <= 0. .AND. IVNMRQ(JOBS,JBODY) /= VARNO%PS .AND. &
     & IVNMRQ(JOBS,JBODY) /= VARNO%LNPRC) &
     & IVNMRQ(JOBS,JBODY)=0

    !*          3.3.2 Missing lower vertical position

    IF(IOBSTYPE /= NISAC) THEN
    IF(IVNMRQ(JOBS,JBODY) == VARNO%DZ .OR.&
     !     & IVNMRQ(JOBS,JBODY) == VARNO%PWC .OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%RHLAY .OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%O3LAY.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%CHEM1.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%CHEM2.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%CHEM3.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%CHEM4.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%CHEM5.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%NSOILM.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%GHG1.OR.&
     & IVNMRQ(JOBS,JBODY) == VARNO%GHG2 ) THEN
      IF(ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0.) &
       & IVNMRQ(JOBS,JBODY)=0
    ENDIF
    ENDIF

    !*          3.3.3 Discard thickness data above model's top
    IF(IVNMRQ(JOBS,JBODY) == VARNO%DZ .AND.&
     & ZVERTP(JOBS,JBODY) < YGP5%PRESF(JOBS,1,IH)) IVNMRQ(JOBS,JBODY)=0
  ENDDO

  !*          3.3.5 For SCAT require at least two ambiguous winds
  IF( .NOT. LENKF) THEN
    IF(IOBSTYPE == NSCATT) &
     & WHERE(ICMBDY < 4) IVNMRQ(:,JBODY)=0
  ENDIF
  !*          3.3.6a Only consider TCWV amongst SSMI 1D-Var
  !                 body entries (skipping radiances, for example).

  IF(LL_TCWV) &
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%PWC)  IVNMRQ(:,JBODY)=0  

  !*          3.3.6b Only consider radiances for MWAVE 4D-Var

  IF(LL_MWAVE) &
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%RAWBT) IVNMRQ(:,JBODY)=0  

  !*          3.3.7 To reproduce current operations we must not compute
  !*                R/S T2m departures, not to affect 'Combined flagging'

  IF (LECMWF) THEN
    IF(IOBSTYPE == NTEMP) &
     & WHERE(IVNMRQ(:,JBODY) == VARNO%T2M) IVNMRQ(:,JBODY)=0
  ELSEIF(NCONF == 131) THEN
    IF(IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT) &
     & WHERE(IVNMRQ(:,JBODY) == VARNO%RH2M .OR. &
     & IVNMRQ(:,JBODY) == VARNO%T2M) IVNMRQ(:,JBODY)=0
  ENDIF

  !*          3.3.8 Discard radiances and ambiguous winds, in CANARI

  IF (LCANARI) THEN
    WHERE(IVNMRQ(:,JBODY) == VARNO%RAWBT .OR.&
     & IVNMRQ(:,JBODY) == VARNO%SCATDD .OR.&
     & IVNMRQ(:,JBODY) == VARNO%SCATFF) IVNMRQ(:,JBODY)=0
  ENDIF

 !*          3.3.9 Discard SMOS radiances 

  IF(LL_SMOS) IVNMRQ(:,JBODY)=0 

!*          3.3.10 Only consider rain rates for ground-based radar 4D-Var

  IF(LL_GBRAD) &
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%LNPRC) IVNMRQ(:,JBODY)=0  


!*          3.3.11 Only consider rain rates for rain gauge 4D-Var

  IF(LL_RAINGG) &
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%LNPRC) IVNMRQ(:,JBODY)=0  

ENDDO

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
 & YGP5%APHI(:,NFLEVG,IH),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT .AND. NUPTRA /= NRESUPD) &
 & CALL HQSCATT(KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)


!     ------------------------------------------------------------------
!*       4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities
!                 --------------------------------------------

!*          4.1   Loop variables, skip empty ones

IF(LVARBC) THEN
!HHack: this choice should be made more upstream in the varbc routines
  IVLEN  =KDLEN
  IVMXBDY=IMXBDY
  IF (LL_RSONDE.AND.LBC_RSONDE) THEN
     IVLEN=KDLEN*IMXBDY
     IVMXBDY=1
  ENDIF

  ALLOCATE(IXVARBC_GLOBAL(IVLEN,IVMXBDY),ZXPRED(0:JPMXNPRED,IVLEN))

  IXVARBC_GLOBAL(:,:)=NMDI
  ZXPRED        (:,:)=RMDI

  VARBC_INDEX_LOOP: DO JVNM=1,NVNUMAX

    CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
    IF(CLV == 'XXXXXXXXXX') CYCLE VARBC_INDEX_LOOP

    DO JBODY=1,IMXBDY
      JVBODY=MIN(JBODY,IVMXBDY)
      DO JOBS = 1,KDLEN
        JVOBS=JOBS
        IF (IVMXBDY==1) JVOBS=JOBS+(JBODY-1)*KDLEN

        IBODY = MLNKH2B(JOBS) + JBODY - 1
        IF(IVNMRQ(JOBS,JBODY) == JVNM) THEN
          IXVARBC_GLOBAL(JVOBS,JVBODY)=ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDIF
      ENDDO
    ENDDO

  ENDDO VARBC_INDEX_LOOP


ENDIF

! AJGDB section for "New" observation operators
! Basic principles:
!   Input   is a gom_plus 
!           is LSCREEN, which drives any self-screening or other one-off preparations, and ultimately anything now in hretr.F90
!   In/out  is an ODB view (this will appear with the new ODB interface and is currently accessed through globals)
!   Out     is ZHOFX but the operator must allow for the fact that 
!            some positions here may be filled by other operators (the multiple varno case - AJGDB if we can eliminate that possibility, much simplification ensues)
!   - if there are multiple varnos (e.g. particularly MACC and conventional) the varno loop will be done INSIDE the operator.
!   at this level the obsop should be varno-unaware, except as a means of routing to a particular obsop
! (but old operators remain inside the old vnm_loop for now)
! ==============================================

! Preset observation equivalent to missing
ZHOFX(:,:)=RMDI

! Radiance observations
IF(ANY(IVNMRQ(:,:) == VARNO%RAWBT)) THEN
  CALL OBSOP_RAD(YGP5,LSCREEN,NUPTRA==MUPTRA,KDBDY,IOBSTYPE,IGRP,LL_VARBC_PRED_DONE,ZHOFX)
ENDIF

! AJGDB section for old observation operators
! Note that crucially this is now a loop over true ODB varnos, rather than over 
! the implicit variable index x used in NVNUMB(x)
! ==============================================
VNM_LOOP: DO JVNM=1,NVNUMAX

  CALL MAP_VARNO_TO_NVAR(JVNM,CLV,IVARL)
  IF(CLV == 'XXXXXXXXXX') CYCLE VNM_LOOP

  CALL OBSOP_VARNO_SUBSET(IVNMRQ,KDLEN,IMXBDY,JVNM,ICOUNT,IMXCOUNT,IPNLV)
  IF(IMXCOUNT == 0) CYCLE VNM_LOOP

  !*          4.5   Now that we know the number of data, of this variable,
  !                 allocate the array to hold PP-values (ZXPP) and
  !                 contracted lists of vertical positions (ZVPOBS, ZVPOBS_L)

  IDF=2

  ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))

  IF (LMFSCREEN) THEN
    ALLOCATE(ZXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(ZXPPE2(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(ZXPPE3(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(IXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(LLXPPE1(KDLEN,IMXCOUNT,IDF))
    ALLOCATE(LLXPPE2(KDLEN,IMXCOUNT,IDF))
  ENDIF

  ALLOCATE(ZVPOBS(KDLEN,IMXCOUNT))
  ALLOCATE(ZVPOBS_L(KDLEN,IMXCOUNT))
  ZVPOBS(:,:)=RMDI
  ZVPOBS(:,:)=Z500HPA
  ZVPOBS_L(:,:)=RMDI
  ZVPOBS_L(:,:)=Z500HPA
  DO JNLV=1,IMXCOUNT
    DO JOBS=1,KDLEN
      IF(JNLV <= ICOUNT(JOBS)) THEN
        IBDY=IPNLV(JOBS,JNLV)
        ZVPOBS(JOBS,JNLV)=ZVERTP(JOBS,IBDY)
        ZVPOBS_L(JOBS,JNLV)=ZVERTP_L(JOBS,IBDY)
        ENDIF
    ENDDO
  ENDDO

  !*          4.5   Call the appropriate PPOBSA routine

  !*          4.5.1 Upper air operators

  IF( (JVNM==VARNO%U .AND. .NOT.LL_MEAN_UV)  .OR.&
     & JVNM==VARNO%LOS.OR.&
     & JVNM==VARNO%T  .OR. JVNM==VARNO%RH  .OR. (&
     & JVNM==VARNO%FF .AND. IOBSTYPE /= NSCATT) .OR.&
     & JVNM==VARNO%RHLAY .OR. JVNM==VARNO%PWC.OR. JVNM==VARNO%Q  .OR.&
     & JVNM==VARNO%Z  .OR. JVNM==VARNO%DZ .OR. JVNM==VARNO%O3LAY.OR.&
     & JVNM==VARNO%SATCL ) THEN

    ! winds need special treatment
    LL_WIND = JVNM==VARNO%U
    LL_SPEED= JVNM==VARNO%FF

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

    IF (.NOT.LLAPACH) THEN
      CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT, &
       & NFLEVG,NPPM,&
       & ZVPOBS,YGP5%OROG(:,IH),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF,ZXPP)

      !*          4.5.1b Upper air operators, lower level

      IF(LL_LAYER) THEN
        CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT,&
         & NFLEVG,NPPM,&
         & ZVPOBS_L,YGP5%OROG(:,IH),&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
         & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
         & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
         & IDF-1,ZXPP(1,1,2))
      ENDIF
    ELSE
      CALL PPOBSAP(KDLEN,KDBDY,KDLEN,IMXCOUNT,IPNLV,CLV,ICOUNT,&
       & NFLEVG,NPPM, &
       & ZVPOBS,YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TS(:,IH),YGP5%PRESH(:,:,IH),ZOROGOB,YGP5%OROG(:,IH),&
       & IDF,ZXPP)
    ENDIF

    !*          4.6   Transfer PP-values (i.e. the model equivalents of
    !*                the observations) to their location in ZHOFX
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)

        IF(LL_WIND) THEN
          ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
          ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
        ELSEIF(LL_SPEED) THEN
          ZSPEED5=SQRT(ZXPP(JOBS,JNLV,1)**2+ZXPP(JOBS,JNLV,2)**2)
          ZHOFX(JOBS,IBDY)=MAX(ZSPEED5,1.E-10_JPRB)
        ELSEIF(JVNM==VARNO%LOS) THEN
          ! Horizontal line-of-sight wind operator
          ! Used for Aeolus Doppler Wind Lidar
          IBODY = MLNKH2B(JOBS)+(IBDY-1)
          ZAZIM=SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
          ZSIN_AZIM=SIN(ZAZIM)
          ZCOS_AZIM=COS(ZAZIM)
          ZHLS=-ZXPP(JOBS,JNLV,1)*ZSIN_AZIM-ZXPP(JOBS,JNLV,2)*ZCOS_AZIM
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
          ZHOFX(JOBS,IBDY)=ZLAYL(1)*ZXPP(JOBS,JNLV,1) &
          & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
        ELSE
          ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDIF
 
      ENDDO
    ENDDO

    !*          4.5.2 Surface operators

  ELSEIF((JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF) .OR. JVNM==VARNO%T2M .OR. &
       & JVNM==VARNO%RH2M .OR. &
      & JVNM==VARNO%SCATWS .OR. JVNM==VARNO%TS .OR. (&
      & JVNM==VARNO%FF  .AND. IOBSTYPE == NSCATT)) THEN  

    ! winds need special treatment
    LL_WIND = (JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF) 
    LL_SPEED= JVNM==VARNO%FF  .OR. JVNM==VARNO%SCATWS

    ! Hack to get scatterometer windspeeds treated right
    IF(JVNM==VARNO%FF) CLV='FFS'

    IF(LL_WIND .OR. LL_SPEED) THEN
      ZINTH=ZINTHUV
    ELSE
      ZINTH=2.0_JPRB*RG
    ENDIF
    IF(.NOT.LL_SFC_OP) CALL ABOR1('HOP: PPOBSAS requires LL_SFC_OP=.T.')
    IF(.NOT.LCACHMT) THEN
      CALL PPOBSAS(KDLEN,KDLEN,IMXCOUNT,CLV,ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZZ0SCAT,&
       & YGP5%PRESF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QN(:,:,IH),YGP5%U0(:,IH),YGP5%V0(:,IH),&
       & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),YGP5%ES(:,:,IH),YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),IDF,ZXPP)
    ELSE
      CALL PPOBSAC(YDSURF,KDLEN,KDLEN,IMXCOUNT,CLV,ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZOROGOB,YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%SST(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),YDGOM,IDF,ZXPP,YGP5%TCLS(:,IH),YGP5%HUCLS(:,IH))
    ENDIF

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    ! AJGDB assuming that LL_LAYER is not a posibility here - will soon be clear looking at PPOBSAS and PPOBSAC
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IF(LL_WIND) THEN
          ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
          ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
        ELSEIF(LL_SPEED) THEN
          ZSPEED5=SQRT(ZXPP(JOBS,JNLV,1)**2+ZXPP(JOBS,JNLV,2)**2)
          ZHOFX(JOBS,IBDY)=MAX(ZSPEED5,1.E-10_JPRB)
          ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ELSE
          ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDIF
      ENDDO
    ENDDO

    !*          4.5.2.2 Surface operators CANARI

  ELSEIF(JVNM==VARNO%RR .OR. JVNM==VARNO%SFALL ) THEN

    CALL PPOBSN(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,NFLEVG,&
     & ZOROGOB,YGP5%OROG(:,IH),YGP5%TF(:,:,IH),YGP5%TS(:,IH),IDF,ZXPP,YDGOM)

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDDO
    ENDDO

    !*          4.5.3 Surface pressure, with height as vertical coordinate
    !                 ZVPOBS is height

  ELSEIF(JVNM==VARNO%PS) THEN
    LLEXTLI=.FALSE.
    ISLCT=1
    CALL PPOBSAZ(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT,&
     & NFLEVG,NPPM,&
     & ZVPOBS,YGP5%OROG(:,IH),ISLCT,LLEXTLI,&
     & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%TSTAR(:,IH),IDF,ZXPP)

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

    !*          4.5.6 Mean layer wind (for SATOB/AMVs)
  ELSEIF(JVNM==VARNO%U .AND. LL_MEAN_UV) THEN
    SELECT CASE (TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER))
      !*           4.5.6a Function averaging
    CASE ('Gauss average','Boxcar average')
      ALLOCATE(ZUV(KDLEN,NFLEVG,2))
      ALLOCATE(ZW(KDLEN,NFLEVG))
      ALLOCATE(ZTAU(KDLEN,IMXCOUNT,NFLEVG))
      CALL MEANUV_WEIGHTS(KDLEN,IMXCOUNT,NFLEVG,&
       & SATOBGRP_TABLE(IGRP)%OBS_OPER,ZTAU,ZVPOBS,&
       & YGP5%PRESF(:,:,IH),SATOBGRP_TABLE(IGRP)%SIGMA,ZW)
      ZUV(:,1:NFLEVG,1) = YGP5%UF(:,1:NFLEVG,IH)
      ZUV(:,1:NFLEVG,2) = YGP5%VF(:,1:NFLEVG,IH)
      CALL MEANUV_AVERAGE(KDLEN,IMXCOUNT,NFLEVG,ZUV,&
       & ZW,ZXPP)
      DEALLOCATE(ZUV,ZW,ZTAU)
    CASE DEFAULT
      CALL ABOR1("Unimplemented observation operator choice for AMVs")
    END SELECT

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY  )=ZXPP(JOBS,JNLV,1)
        ZHOFX(JOBS,IBDY+1)=ZXPP(JOBS,JNLV,2)
      ENDDO
    ENDDO

    !*           4.5.7 Radar reflectivity

  ELSEIF(JVNM==VARNO%REFL) THEN


    IF (KHORIZ == 1) THEN

      CALL REFLSIM(KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%CLWF(:,:,IH),&
       & YGP5%CIWF(:,:,IH),YGP5%CSWF(:,:,IH),YGP5%CRWF(:,:,IH),YGP5%CGWF(:,:,IH),YGP5%GEOPF(:,:,IH),IDF,ZXPP)

    ELSE

      ! call to the 2d_operator in order to inverse reflectivities
      ZXPP(:,:,:)=0.0_JPRB
      ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))
      CALL REFLSIM_2DOP(KDLEN,KDBDY,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,&
        & IPNLV,YGP5%TF,YGP5%QF,&
        & YGP5%CLWF, YGP5%CIWF,YGP5%CSWF,YGP5%CRWF,YGP5%CGWF,&
        & YGP5%GEOPF,IDF,ZXPP_2D)

      ZXPP(:,:,:)=ZXPP_2D(:,:,:,1)
      DEALLOCATE(ZXPP_2D,ZXPP)

    ENDIF

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+(IBDY-1)

        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)

        ! Modify simulated reflectivity if simulation below threshold (in case of signal below the noise)
        ZOBSV = ROBODY (IBODY,MDBVAR)
        IF ( (SATBODY(IBODY,MDB_FLGDYN_AT_RADAR_BODY) == 0 ) .AND. (ZHOFX(JOBS,IBDY)<ZOBSV) ) THEN
          ZHOFX(JOBS,IBDY) = ZOBSV
        ENDIF

      ENDDO
    ENDDO

    !*           4.5.7 bis Radar doppler wind

  ELSEIF(JVNM==VARNO%DOPP) THEN

    CALL DOPPLSIM(KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),&
       & YGP5%GEOPH(:,:,IH),IDF,ZXPP)

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDDO
    ENDDO

    !*          4.5.8 GPS Atmospheric Path Delay
  ELSEIF(JVNM==VARNO%APDSS) THEN

    ALLOCATE(ZORDIF(KDLEN)) ! AJGDB should be an automatic array when pushed to subroutine

    DO JOBS = 1,KDLEN
      ZOBALT=ROBHDR(JOBS,MDBALT)
      IF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
        ZORDIF(JOBS) = 0.0_JPRB
      ELSE
        ZORDIF(JOBS) = YGP5%OROG(JOBS,IH)-ZOBALT*RG
      ENDIF
    ENDDO
    CALL PPPMER(KDLEN,1,KDLEN,YGP5%PRESH(:,NFLEVG,IH),ZORDIF,YGP5%TSTAR(:,IH),YGP5%T0(:,IH),ZVPOBS)
    IF (LMFSCREEN) THEN
      CALL GPSZEN_DELAY(KDLEN,KDLEN,IMXCOUNT,ICOUNT,&
                       & YGP5%PRESH(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),ZOROGOB,ZVPOBS,&
                       & IDF,ZXPP,PZHD_DELAY=ZXPPE1,PZWD_DELAY=ZXPPE2)
    ELSE
      CALL GPSZEN_DELAY(KDLEN,KDLEN,IMXCOUNT,ICOUNT,&
                       & YGP5%PRESH(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),ZOROGOB,ZVPOBS,&
                       & IDF,ZXPP)
    ENDIF

    DEALLOCATE(ZORDIF)
      
    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

    !*          4.5.9 Radio occultation
  ELSEIF(JVNM==VARNO%BEND_ANGLE) THEN

    IF (KHORIZ == 1) THEN

      IF (LMFSCREEN) THEN
        CALL GPSRO_OP(KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,&
                     & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%GEOPF(:,:,IH),ZXPP, &
                     & P_ZXPP_N=ZXPPE1,P_ZXPP_DNDZ=ZXPPE2,P_ZXPP_T=ZXPPE3, &
                     & K_LEVM=IXPPE1,LD_QC_DNDZ=LLXPPE1,LD_QC_D2NDZ2=LLXPPE2)
        DO JNLV = 1,IMXCOUNT
          DO JOBS = 1,KDLEN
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
        CALL GPSRO_OP(KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,&
                     & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%GEOPF(:,:,IH),ZXPP)  
      ENDIF

    ELSE

      ! call the 2d routine

      CALL &
       & GPSRO_2DOP(KDLEN,KDBDY,KHORIZ,IMXCOUNT,KDLEN,IVNMRQ, &
       & YGP5%PRESF,YGP5%TF,YGP5%QF,YGP5%GEOPF,ZXPP)  

    ENDIF

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
      ENDDO
    ENDDO

    !*          4.5.9 Aerosol optical depth 
  ELSEIF(JVNM==VARNO%AEROD) THEN

   IF(L_AOD_DUALCV_OP) THEN
      CALL AOD_DUALCV_OP(KDLEN,KDLEN,IMXCOUNT,YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH),  &
 & YLGEMSPROF5, ZXPP)
   ELSE
      CALL AOD_OP(KDLEN,KDLEN,IMXCOUNT,YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5,  &
 & ZXPP)
   ENDIF 

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

    !*          4.5.9.b Cloud optical depth
  ELSEIF(JVNM==VARNO%COD) THEN

    ALLOCATE(ZTAUC(KDLEN,NFLEVG))
    CALL COD_OP(KDLEN,KDLEN,IMXCOUNT,YGP5%QF(:,:,IH), YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YGP5%LS(:,IH), &
 & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),ZXPP,ZTAUC)
    DEALLOCATE(ZTAUC)

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV = 1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

    !*          4.5.9.b Aerosol reflectance
  ELSEIF(JVNM==VARNO%RFLTNC) THEN
    ZHOFX = 0.0_JPRB

    !*          4.5.9.c Ratio fine mode to total aerosol optical depth at 0.55 microns
    ! BEN - for now no operator
  ELSEIF(JVNM==VARNO%RAO) THEN

    CALL RAO_OP(KDLEN,KDLEN,IMXCOUNT,YGP5%QF(:,:,IH),YGP5%TF(:,:,IH), YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), YLGEMSPROF5,  &
 & ZXPP)

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

    !*          4.5.9.e Aerosol optical depth (multi-channel)
  ELSEIF(JVNM==VARNO%OD) THEN

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
    DO JNLV = 1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=0.0_JPRB
      ENDDO
    ENDDO

    !*          4.5.9.f Aerosol lidar backscattering
  ELSEIF(JVNM==VARNO%LIBKSC) THEN 
 
! BEN - For now it only works with SINGLE AEROSOL CV abort if otherwise
   IF(L_AOD_DUALCV_OP) THEN

      WRITE(NULERR,*)'HOP: L_AOD_DUALCV_OP=',L_AOD_DUALCV_OP
      CALL ABOR1('HOP: Lidar backscattering operator (LBS) only works when L_AOD_DUALCV_OP==F!!!!')

    ENDIF

! BEN - Check that IMXBDY is not greater than NAELID
      IF(IMXBDY > NAELID) THEN
       WRITE(NULOUT,*) 'HOP: IMXBDY = ', IMXBDY, ' NAELID = ', NAELID
       CALL ABOR1('HOP: IMXBDY > NAELID')
      ENDIF

    ! AJGDB tidying obsop in preparation for pushing this to subroutines
    ZLIDPRES(:,1:IMXBDY)=RMDI

    DO JBODY=1,IMXBDY
      DO JOBS = 1,KDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE 
        IBODY = MLNKH2B(JOBS)+(JBODY-1)

        ! BEN - Aerosol lidar backscattering (LBS, VARNO%LIBKSC, varno = 222)
        IF(ROBODY(IBODY,MDBVNM) == VARNO%LIBKSC ) ZLIDPRES(JOBS,JBODY) = ROBODY(IBODY,MDBPPP)

      ENDDO 
    ENDDO 

    DO JOBS=1,KDLEN  ! Loop over horizontal points

! Only use levels with no missing data
      IMXCNTLID=ICOUNT(JOBS)

      ICNTXLID(1) = ICOUNT(JOBS)

        ALLOCATE(ZPRESLID(IMXCNTLID))
      ZPRESLID(1:IMXCNTLID)= ZLIDPRES(JOBS,1:IMXCNTLID)

! BEN - interpolate model inputs to the lidar pressure levels (height to pressure conversion in hretr.F90)
! Interpolate Geopotential
      IDFS=2
      ALLOCATE(ZGAUX(1,IMXCNTLID,IDFS))
      ALLOCATE(ZGEOPLID5(1,IMXCNTLID))

      CALL PPOBSA(1,1,IMXCNTLID,'Z',IOBSTYPE,ICNTXLID,&
      & NFLEVG,NPPM,&
      & ZPRESLID,YGP5%OROG(JOBS:JOBS,IH),&
      & YGP5%PRESH(JOBS,:,IH),YGP5%PRESF(JOBS,:,IH),YGP5%PXP(JOBS,:,:,IH),YGP5%PXPD(JOBS,:,:,IH),&
      & YGP5%UF(JOBS,:,IH),YGP5%VF(JOBS,:,IH),YGP5%TF(JOBS,:,IH),YGP5%QF(JOBS,:,IH),YGP5%O3F(JOBS,:,IH),&
      & YGP5%CLWF(JOBS,:,IH),YGP5%CIWF(JOBS,:,IH),YGP5%CCF(JOBS,:,IH),YGP5%TSTAR(JOBS:JOBS,IH),YGP5%T0(JOBS:JOBS,IH),&
       & YGP5%PXYB(JOBS,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JOBS,:,YYTXYB%M_ALPH,IH),&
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
      & ZPRESLID,YGP5%OROG(JOBS:JOBS,IH),&
      & YGP5%PRESH(JOBS,:,IH),YGP5%PRESF(JOBS,:,IH),YGP5%PXP(JOBS,:,:,IH),YGP5%PXPD(JOBS,:,:,IH),&
      & YGP5%UF(JOBS,:,IH),YGP5%VF(JOBS,:,IH),YGP5%TF(JOBS,:,IH),YGP5%QF(JOBS,:,IH),YGP5%O3F(JOBS,:,IH),&
      & YGP5%CLWF(JOBS,:,IH),YGP5%CIWF(JOBS,:,IH),YGP5%CCF(JOBS,:,IH),YGP5%TSTAR(JOBS:JOBS,IH),YGP5%T0(JOBS:JOBS,IH),&
      & YGP5%PXYB(JOBS,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(JOBS,:,YYTXYB%M_ALPH,IH),&
      & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5(JOBS,:))

      ZNO2LID5(1,:) = 0.0_JPRB
! Fixed value for CO2
      ZCO2LID5(1,:) = 378.0_JPRB * 1.E-06 ! in kg/kg

! BEN - now call the lidar operator
      CALL AER_LIDSIMOP ( 1, 1, IMXCNTLID, IDFS, ZPRESLID,  &
                      & ZCO2LID5, ZNO2LID5, ZGEOPLID5, ZTQOPP5  ,YLGEMSPROF5(JOBS,:), &
                      & ZLISIS5, ZLISIT5)

! BEN - For now, this is fixed, but this information will have to come from ODB
      LLIDSAT=.TRUE. ! true if lidar data are from satellite, false if from ground-based stations

      ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
      ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
      IF(LLIDSAT) THEN
          ! 2 corresponds to 532 nm - again this info will have to come from ODB
          ZHOFX(JOBS,IBDY)=ZLISIT5(1,2,JNLV)
      ELSE
          ZHOFX(JOBS,IBDY)=ZLISIS5(1,2,JNLV)      
      ENDIF
      ENDDO

      DEALLOCATE(ZTQOPP5,ZCO2LID5,ZNO2LID5)
      DEALLOCATE(ZGEOPLID5)
      DEALLOCATE(ZLISIS5,ZLISIT5)
      DEALLOCATE(ZPRESLID)

    ENDDO ! End loop over horizontal points

    !*           4.5.10  Limb radiances
  ELSEIF (JVNM==VARNO%LIMB_RADIANCE) THEN

    IF (KHORIZ == 1) THEN

      CALL RTL_HOP_1D(KDLEN,KDLEN,IMXCOUNT,ICOUNT,IOBSTYPE,         &
       & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,YGP5%OROG(:,IH),    &
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),   &
       & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & ZXPP)

    ELSE

      DO IHORIZ=1,KHORIZ
        ZALPH5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_ALPH,IHORIZ)
        ZLNPR5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_LNPR,IHORIZ)
      ENDDO

      CALL RTL_HOP_2D(KDLEN,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,IOBSTYPE,  &
       & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,YGP5%OROG,          &
       & YGP5%PRESH,YGP5%PRESF,YGP5%PXP,YGP5%PXPD,YGP5%UF,YGP5%VF, &
       & YGP5%TF,YGP5%QF,YGP5%O3F,YGP5%CLWF,YGP5%CIWF,YGP5%CCF,    &
       & YGP5%TSTAR,YGP5%T0,&
       & ZLNPR5_2D,ZALPH5_2D,&
       & ZXPP)

    ENDIF

    ! AJGDB these blocks may seem repetitive now, but ultimately we should be filling
    ! ZHOFX in the lower-level obsop, not ZXPP.
      DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDDO
      ENDDO

  ELSEIF (JVNM==VARNO%CHEM1 .OR. JVNM==VARNO%CHEM2 .OR. JVNM==VARNO%CHEM3 .OR. JVNM==VARNO%CHEM4 .OR. JVNM==VARNO%CHEM5 &
   & .OR. JVNM==VARNO%GHG1 .OR. JVNM==VARNO%GHG2 ) THEN

    ! Identify and deal with layer quantities
    ! AJGDB extracted from hvnmtlt.F90; may need tidying later:
    LL_LAYER = ( (.NOT.LL_AK) .AND. (.NOT.LL_ISAC) .AND. (&
                 &  (JVNM == VARNO%CHEM1) .OR. (JVNM == VARNO%CHEM2) .OR. (&
                 & JVNM == VARNO%CHEM3) .OR. (JVNM == VARNO%CHEM4) .OR. (&
                 & JVNM == VARNO%CHEM5) ))
    IF(LL_LAYER) THEN
      ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
    ENDIF

    ! AJGDB sensor determination need only be done once per set of observations (not once
    ! per varno) once this is pushed to subroutine
    LL_GOSAT=.FALSE.
    LL_OCO2=.FALSE.
    LL_MOPITT=.FALSE.

    ALLOCATE(IO3SENSOR(KDLEN))
    DO JOBS = 1,KDLEN
      IO3SENSOR(JOBS)= ROBHDR(JOBS,MDBSSIA)

      ! only MOPITT data should be in this set sorted by ecset.F90
      IF (.NOT.LL_MOPITT .AND. (IO3SENSOR(JOBS)==NSENSOR_MOPITT)) LL_MOPITT=.TRUE.
      ! only ACOS GOSAT data should be in this set sorted by ecset.F90
      IF (.NOT.LL_OCO2 .AND. (IO3SENSOR(JOBS)==MSENSOR_OCO2)) LL_OCO2=.TRUE.
      IF (.NOT.LL_GOSAT .AND. (IO3SENSOR(JOBS)==MSENSOR_GOSAT)) LL_GOSAT=.TRUE.

    ENDDO
    DEALLOCATE(IO3SENSOR)

    ! AJGDB collecting MACC/REO3 code in one place, before pushing it to subroutine
    IF( .NOT. ALLOCATED(ZPRES_AK) ) THEN

      ! Preparations that are only done once, bearing in mind there may be mutiple varnos
      ! in a set of observations
      ALLOCATE(ZPRES_AK(KDLEN,KDBDY,JPMX_AK),&
            & ZWEIGHT_AK(KDLEN,KDBDY,JPMX_AK),&
            & ZPRIOR_AK(KDLEN,KDBDY,JPMX_AK), &
            & INAK(KDLEN,KDBDY))
      INAK(:,1:IMXBDY)=0
      ZPRES_AK(:,1:IMXBDY,1:JPMX_AK)=RMDI
      ZWEIGHT_AK(:,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
      ZPRIOR_AK(:,1:IMXBDY,1:JPMX_AK)=0.0_JPRB
      IF (LL_GOSAT .AND. L_ACOS_CO2) THEN 
        ALLOCATE(ZPRIOR_TC(KDLEN,KDBDY))
        ZPRIOR_TC(:,1:IMXBDY)=0.0_JPRB
      ENDIF
      IF (LL_OCO2 .AND.  (NUPTRA == MUPTRA)) THEN
        ALLOCATE(ZDIF_SP(KDLEN,KDBDY))
        ZDIF_SP(:,1:IMXBDY)=0.0_JPRB
      ENDIF

      DO JBODY=1,IMXBDY
        DO JOBS = 1,KDLEN
          IF(JBODY > ICMBDY(JOBS)) CYCLE 
          IBODY = MLNKH2B(JOBS)+(JBODY-1)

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
            IF (LL_OCO2 .AND.  (NUPTRA == MUPTRA)) THEN
              ZDIF_SP(JOBS,JBODY)=SATHDR(JOBS,MDBRESATCP)
            ENDIF
          ENDIF

        ENDDO 
      ENDDO 

    ENDIF

    ! One-per varno allocations and fills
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

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV <= ICOUNT(JOBS)) THEN
          IBDY=IPNLV(JOBS,JNLV)

          IAK(JOBS,JNLV)=INAK(JOBS,IBDY)
          IF(IAK(JOBS,JNLV) > 0) THEN
            ZPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                & ZPRES_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZWAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                & ZWEIGHT_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            ZAPAK(JOBS,JNLV,1:IAK(JOBS,JNLV)) = &
                & ZPRIOR_AK(JOBS,IBDY,1:INAK(JOBS,IBDY))
            IF (LL_GOSAT .AND. (JVNM==VARNO%GHG1) .AND. L_ACOS_CO2) THEN
              ZAPTC(JOBS,JNLV) = &
                & ZPRIOR_TC(JOBS,IBDY)
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    !*           4.5.11  Greenhouse gases (GHG) operator
    IF(JVNM==VARNO%GHG1 .OR. JVNM==VARNO%GHG2) THEN

    !*          4.5.11b GEMS operators using averaging kernels
    IF (LL_AK) THEN

      IF (LL_GOSAT .AND. (JVNM==VARNO%GHG1) .AND. L_ACOS_CO2) THEN
        CALL ACOS_AK_OP(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZAPTC,ZPAK,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
         & YLGEMSPROF5,IDF,ZXPP)
      ELSEIF (LL_OCO2 .AND.  (NUPTRA == MUPTRA)) THEN
        CALL GHG_AK_OP(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),&
         & YLGEMSPROF5,IDF,ZXPP,ZDIF_SP)
        SATHDR(:,MDBRESATCP)=ZDIF_SP(:,1)
      ELSE
        CALL GHG_AK_OP(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
         & IAK,ZWAK,ZAPAK,ZPAK,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),&
         & YLGEMSPROF5,IDF,ZXPP)
      ENDIF

      !*          4.5.11c GHG operators without averaging kernels
    ELSE

      !*          Mean Total Column CO2 Mixing Ratio
      ALLOCATE(ZSOLEL(KDLEN)) ! AJGDB can become an automatic array when this is pushed to subroutine
      IF(JVNM==VARNO%GHG1) THEN

          ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
          CALL CO2_TCMR(KDLEN,KDLEN,IMXCOUNT,ICOUNT,YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP)

      ENDIF

      !*          Mean Total Column CH4 Mixing Ratio
      IF(JVNM==VARNO%GHG2) THEN

        ALLOCATE(ZCH4COR(KDLEN,IMXCOUNT)) ! AJGDB can become an automatic array when this is pushed to subroutine

        ZSOLEL(:)  = SATHDR(:,MDBRESATSOE)
        CALL CH4_TCMR(KDLEN,KDLEN,IMXCOUNT,ICOUNT,YGP5%PRESH(:,:,IH), YGP5%PRESF(:,:,IH), ZSOLEL, YLGEMSPROF5, ZXPP, ZCH4COR)
        SATHDR(:,MDB_CH4COR_AT_RESAT) = ZCH4COR(:,1)

        DEALLOCATE(ZCH4COR)

      ENDIF
      DEALLOCATE(ZSOLEL)

    ENDIF

    !*           4.5.12  CHEM operator
  ELSEIF(JVNM==VARNO%CHEM1 .OR. JVNM==VARNO%CHEM2 .OR. JVNM==VARNO%CHEM3 .OR. JVNM==VARNO%CHEM4 .OR. JVNM==VARNO%CHEM5) THEN

    IF (LL_ISAC) THEN

      !*          4.5.12b CHEM mixing ratio
      CALL ISAC_GRG(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
             & ZVPOBS,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
             & YLGEMSPROF5,IDF,ZXPP)

    ELSE

      !*          4.5.12c CHEM columns
      IF (LL_AK) THEN

        !*          4.5.12c1 GEMS operators using averaging kernels
        IF(LL_MOPITT) THEN
          CALL MOPITT_AK_OP(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
            & IAK,ZWAK,ZAPAK,ZPAK,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
            & YLGEMSPROF5,IDF,ZXPP)
        ELSE
          CALL GRG_AK_OP(KDLEN,KDLEN,IMXCOUNT,CLV,ICOUNT,&
            & IAK,ZWAK,ZAPAK,ZPAK,YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
            & YLGEMSPROF5,IDF,ZXPP)
        ENDIF

      ELSE

        !*          4.5.12c2 CHEM operators without averaging kernels
        CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT, &
            & NFLEVG,NPPM, &
            & ZVPOBS,&
            & YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
            & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
            & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
            & IDF,ZXPP,&
            & YDGEMSPROF5=YLGEMSPROF5)

        IF(LL_LAYER) THEN
          CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT, &
              & NFLEVG,NPPM, &
              & ZVPOBS_L,YGP5%OROG(:,IH),&
              & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
              & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
              & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
              & IDF-1,ZXPP(1,1,2),YDGEMSPROF5=YLGEMSPROF5)
        ENDIF
  
      ENDIF
    ENDIF
  ENDIF

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IF(.NOT. LL_LAYER) THEN
          ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ELSE
          ZHOFX(JOBS,IBDY)=ZLAYL(1)*ZXPP(JOBS,JNLV,1) &
            & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
        ENDIF
      ENDDO
    ENDDO

    DEALLOCATE(IAK,ZPAK,ZWAK,ZAPAK)
    IF (LL_GOSAT .AND. L_ACOS_CO2) DEALLOCATE(ZAPTC)
    IF (LL_OCO2 .AND.  (NUPTRA == MUPTRA)) DEALLOCATE(ZDIF_SP)

    !*           4.5.13  ASCAT Soil Moisture
  ELSEIF(JVNM==VARNO%SOILM) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF(JNLV > ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        ! nullify soil moisture if Temperature is below 0 or snow is present
        ! under these conditions soil moisture is not correct
        ! AJGDB this looks like a bug as the near-surface level is at NFLEVG. This code is checking TOA temperature...
        IF ((YGP5%TF(JOBS,1,IH) > 273.15).AND.(YGP5%SN(JOBS,IH) < 0.1)) THEN
          ZHOFX(JOBS,IBDY)=MAX(1.E-10_JPRB,YGP5%WS(JOBS,IH))
        ENDIF
      ENDDO
    ENDDO

!*          4.5.14 Case of ground-based radar rain 
  ELSEIF(JVNM==VARNO%LNPRC .AND. LL_GBRAD) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (GBRAD_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          ZHOFX(JOBS,IBDY)=SATBODY(IBODY,MDB_RRVALUE)
        ENDIF
      ENDDO
    ENDDO

!*          4.5.15 Case of rain gauge data
  ELSEIF(JVNM==VARNO%LNPRC .AND. LL_RAINGG) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (RAINGG_OK(INT(SATHDR(JOBS,MDB_REPORT_RRFLAG),JPIM))) THEN
          ZHOFX(JOBS,IBDY)=SATBODY(IBODY,MDB_RRVALUE)
        ENDIF
      ENDDO
    ENDDO

  ENDIF

  ! AJGDB not intended to be visible at this level in the future. ZHOFX is the output from the obsops
  DEALLOCATE(ZXPP)

  !*          4.7   CANARI CALLS CALVER
  IF(LCANARI) THEN
    IF(JVNM==VARNO%U  .OR. JVNM==VARNO%T  .OR. JVNM==VARNO%RH  .OR.(&
     & JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF).OR. JVNM==VARNO%T2M .OR. JVNM==VARNO%RH2M .OR.&
     & JVNM==VARNO%Z  .OR. JVNM==VARNO%TS .OR. JVNM==VARNO%SFALL .OR.&
     & JVNM==VARNO%RR .OR. JVNM==VARNO%Q  .OR. JVNM==VARNO%PWC ) THEN

      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
       & ICOUNT,YGP5%PRESF(:,:,IH),MDBFGE,YDGOM)

    ENDIF
  ENDIF

  IF ( LCANARI .OR. LMFSCREEN ) THEN
    IF(JVNM==VARNO%DZ ) THEN
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
       & ICOUNT,YGP5%PRESF(:,:,IH),MDBFGE,YDGOM)
      CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS_L,&
       & ICOUNT,YGP5%PRESF(:,:,IH),MDBRBOE,YDGOM)
    ENDIF
  ENDIF

  DEALLOCATE(ZVPOBS,ZVPOBS_L)

  IF(LMFSCREEN) DEALLOCATE(ZXPPE1,ZXPPE2,ZXPPE3,IXPPE1,LLXPPE1,LLXPPE2)

  ! AJGDB Merged bias correction for everything but all-sky so far
  ! AJGDB ultimately, bias correction will be applied generically to all obs types if required
  ! AJGDB while still allowing individual obs ops to compute bias correction locally - in case they neeed it
  IF(LVARBC) THEN

    ! AJGDB so we need a better way of generically seeing whether a particular datum is a varBC obs or not
    IF ( ((JVNM==VARNO%CHEM1 .OR. JVNM==VARNO%CHEM2 .OR. JVNM==VARNO%CHEM3 .OR. JVNM==VARNO%CHEM4 .OR. JVNM==VARNO%CHEM5 &
      & .OR. JVNM==VARNO%GHG1 .OR. JVNM==VARNO%GHG2 ) .AND. (.NOT. LL_ISAC)) &
      & .OR. (JVNM==VARNO%RAO) &
      & .OR. (JVNM==VARNO%AEROD) &
      & .OR. (JVNM==VARNO%O3LAY) &
      & .OR. (JVNM==VARNO%RAWBT .AND. .NOT. LL_MWAVE) &
      & .OR. (JVNM==VARNO%PS .AND. LBC_SFCOBS_PS) &
      & .OR. (JVNM==VARNO%APDSS .AND. LBC_SFCOBS_APD) &
      & .OR. (LBC_AIREP .AND. LL_AIREP .AND. JVNM==VARNO%T) &
      & .OR. (LL_TCWV .AND. JVNM==VARNO%PWC) &
      & .OR. (JVNM==VARNO%LNPRC .AND. LL_GBRAD .AND. LBC_GBRAD ) ) THEN

      ALLOCATE(ZXPPB(KDLEN,IMXCOUNT), ZSOLAR(KDLEN), &
             & ZOMF(KDLEN,IMXCOUNT),IXVARBC(KDLEN,IMXCOUNT))

      IXVARBC(:,:)=NMDI
      ZOMF(:,:)=RMDI
      DO JNLV=1,IMXCOUNT
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBDY=IPNLV(JOBS,JNLV)
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZHOFX(JOBS,IBDY) /= RMDI) THEN
            ZOMF(JOBS,JNLV) = ROBODY(IBODY,MDBVAR) - ZHOFX(JOBS,IBDY)
          ENDIF
          IXVARBC(JOBS,JNLV) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO
      ENDDO

      IF (JVNM==VARNO%LNPRC .AND. LL_GBRAD .AND. LBC_GBRAD ) THEN

        ! ground-based radar precipitation
        ZPRECFG(:)=RMDI
        ZPRECOBS(:)=RMDI
        DO JNLV = 1,IMXCOUNT
          DO JOBS = 1,KDLEN
          IF (JNLV>ICOUNT(JOBS)) CYCLE
            IBDY=IPNLV(JOBS,JNLV)
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (LIFSTRAJ) THEN
              IF (ZHOFX(JOBS,IBDY) /= RMDI) ZPRECFG(JOBS) = ZHOFX(JOBS,IBDY)
          ELSE
            IF (ROBODY(IBODY,MDBVAR) /= RMDI .AND. ROBODY(IBODY,MDBIFC1(NUPTRA+1)) /= RMDI) THEN
              ZPRECFG(JOBS) = ROBODY(IBODY,MDBVAR) - ROBODY(IBODY,MDBIFC1(NUPTRA+1)) &
                          & - ROBODY(IBODY,MDBTORB)
            ENDIF
          ENDIF
          ZPRECOBS(JOBS)=ROBODY(IBODY,MDBVAR)
          ENDDO
        ENDDO

        CALL VARBC_PRED_GBRAD (KDLEN, KDLEN, ZPRECFG, ZPRECOBS, &
          & JPMXNPRED, ZXPRED)
  
      ELSEIF (LBC_AIREP .AND. LL_AIREP .AND. JVNM==VARNO%T) THEN

        ! Variational bias correction for AIREP T
        ALLOCATE(ZDPDT(KDLEN))

        DO JOBS = 1,KDLEN
          ZDPDT(JOBS) = ROBSU(JOBS,MDB_FLIGHT_DP_O_DT_AT_CONV)
        ENDDO

        CALL VARBC_PRED_AIREP(KDLEN, ZDPDT, &
       & JPMXNPRED, ZXPRED)
  
        DEALLOCATE(ZDPDT)

      ELSEIF( (JVNM==VARNO%PS  .AND. LBC_SFCOBS_PS) .OR. (&
            & JVNM==VARNO%APDSS .AND. LBC_SFCOBS_APD) ) THEN

        CALL VARBC_PRED_SFCOBS (KDLEN, KDLEN, JPMXNPRED, ZXPRED)

      ELSEIF( (JVNM==VARNO%RAWBT .AND. .NOT. LL_MWAVE) .OR. (&
            & LL_TCWV .AND. JVNM==VARNO%PWC) ) THEN

        IF(LL_TCWV) THEN
  
          DO JOBS = 1,KDLEN
            ZNVANG     (JOBS) = RMDI
            ZSOLZENANG (JOBS) = RMDI
            ZSOLHOUR   (JOBS) = 0.0_JPRB ! check this if ever solar hour is required
          ENDDO
 
        ELSE
     
          ! Things only available for satellite radiances, probably

          ! AJGDB eliminating negative humidities for rad now has to be done twice, once in obsop_rad
          ! and once here (to maintain bitrep bias correction for GEOS, which have a ); same for hsatang.
          ! More broadly, many different operators do the same thing (mwave, rad, some conv) and it
          ! might be nice to eliminate negative humidities once and for all in gom_plus. That would
          ! probably not be bitrep so it will nto be part of the pre-OOPS cleaning. 
          CALL QNEGLIM(YGP5%QF(:,1:NFLEVG,IH),1,KDLEN,1,NFLEVG,1,KDLEN,1,NFLEVG)
          CALL HSATANG(KDLEN,KDLEN,IOBSTYPE,SATGRP_TABLE(IGRP)%RTSERIES,ICDTYP_TOVS,IGRP,ZNVANG,ZZEANG)

          DO JOBS = 1,KDLEN
            ZLAT(JOBS) = ROBHDR(JOBS,MDBLAT) * RDEGREES 
            ZLON(JOBS) = ROBHDR(JOBS,MDBLON) * RDEGREES
            IF (ZLON(JOBS)< 0.0_JPRB) ZLON(JOBS) =ZLON(JOBS) + 360.0_JPRB
            ZAZIANG(JOBS)    = SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
            ZSOLZENANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_ZENITH_AT_SAT)
            ZSOLAZIANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_AZIMUTH_AT_SAT)
            IOBTIME = ROBHDR(JOBS,MDBETM)
            ! AJGDB the chances that ZSOLAR and ZSOLHOUR are much different is minimal!
            ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB &
                        & + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 
          ENDDO

        ENDIF

        CALL VARBC_PRED_RAD (KDLEN, KDLEN,  &
          & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,:,IH), YGP5%QF(:,1:NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), YGP5%TS(:,IH), &
          & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
          & NFLEVG, JPMXNPRED, ZXPRED)

      ELSE
 
        ! TO3 users       
        DO JOBS= 1, KDLEN
          ZZLAT   = ROBHDR(JOBS,MDBLAT) * RDEGREES
          ZZLON   = ROBHDR(JOBS,MDBLON) * RDEGREES
          IOBDATE = ROBHDR(JOBS,MDBDAT)
          IYEAR   = IOBDATE/10000
          IMONTH  = IOBDATE/100 - IYEAR*100
          IDAY    = IOBDATE - (IYEAR*10000+IMONTH*100)
          IOBTIME = ROBHDR(JOBS,MDBETM)
          IHOUR   = IOBTIME/10000
          ! AJGDB the chances that ZSOLAR and ZSOLHOUR are much different is minimal!
          CALL DIURNAL ( IMONTH, IDAY, IHOUR, ZZLAT, ZZLON, ZSOLAR(JOBS))
        ENDDO

        IF (JVNM==VARNO%AEROD) THEN

          ! BEN calculate total cloud cover from ZCLWF5,ZCIWF5,ZCCF5 using subroutine phys_ec/cdlpp.F90
          LLCLDCOVER=.TRUE.

          ALLOCATE(ZAUX1(KDLEN,NFLEVG), ZAUX2(KDLEN,NFLEVG), ZAUX3(KDLEN,NFLEVG))
          ALLOCATE(ZCLW15(KDLEN,NFLEVG), ZCIW15(KDLEN,NFLEVG), ZCC15(KDLEN,NFLEVG))
          ALLOCATE(ZT15(KDLEN,NFLEVG))

          ZCLW15(:,:)= YGP5%CLWF(:,1:NFLEVG,IH) ! redimension cloud arrays
          ZCIW15(:,:)= YGP5%CIWF(:,1:NFLEVG,IH)
          ZCC15(:,:) = YGP5%CCF(:,1:NFLEVG,IH)
          ZT15(:,:)  = YGP5%TF(:,1:NFLEVG,IH)

          CALL  CLDPP_SIMPLIFIED (&
              &  1 , KDLEN  , KDLEN   , NFLEVG,&
              & YGP5%PRESH(:,:,IH)   , YGP5%PRESF(:,:,IH) ,  ZCC15   , ZCLW15, ZCIW15, ZT15,&
              & ZLAT  , ZLON , &
              & LLCLDCOVER  , ZCCC5    , ZHCC5   , ZLCC5   , ZMCC5  , ZTCC5,&
              & ZAUX1    , ZAUX2  , ZAUX3 )

          DEALLOCATE(ZAUX1,ZAUX2,ZAUX3)
          DEALLOCATE(ZCLW15,ZCIW15,ZCC15)
          DEALLOCATE(ZT15)

        ELSE
          ZTCC5(:)=RMDI !total cloud cover not used in GHG/CHEM VARBC
        ENDIF

        CALL VARBC_PRED_TO3 (KDLEN,KDLEN,  &
          & YGP5%PRESF(:,:,IH), YGP5%GEOPF(:,:,IH),YGP5%TS(:,IH),YGP5%TF(:,NFLEVG,IH),ZSOLAR, &
          & YGP5%UF(:,NFLEVG,IH), YGP5%VF(:,NFLEVG,IH), YGP5%LS(:,IH), YGP5%CI(:,IH), ZTCC5, &
          & NFLEVG, JPMXNPRED, ZXPRED)

       ENDIF

       CALL VARBC_BIAS (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, &
        & JPMXNPRED, ZXPRED, ZXPPB)

       CALL VARBC_HIST (IXVARBC, IMXCOUNT, ICOUNT, KDLEN, KDLEN, ZOMF)

      IF (.NOT. LMONITOR_OBSTATFC) THEN
        DO JNLV = 1,IMXCOUNT
          DO JOBS = 1,KDLEN
            IF (JNLV>ICOUNT(JOBS)) CYCLE
            IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
            ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,JNLV)
          ENDDO
        ENDDO
      ENDIF
      DEALLOCATE(ZXPPB, ZSOLAR, ZOMF, IXVARBC)

    ELSEIF (LBC_RSONDE .AND. LL_RSONDE .AND. JVNM==VARNO%T) THEN

!   Variational bias correction for RADIOSONDE T


      ALLOCATE(ZXPPB(KDLEN,1),ZYPRED(0:JPMXNPRED,KDLEN), &
       & ZSOLAR(KDLEN), ZPRESRAD(KDLEN), &
       & ZOMF(KDLEN,1),IXVARBC(KDLEN,1))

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

!     DO JOBS = 1,KDLEN
!       ZSOLAR(JOBS)= ROBHDR(JOBS,MDB_SOLAREL_AT_CONV)
!     ENDDO

      DO JNLV=1,IMXCOUNT
        ZOMF(:,:)=RMDI
        ICOUNTX(:)=0
        IXVARBC(:,1)=NMDI
        DO JOBS = 1,KDLEN
          IF (JNLV > ICOUNT(JOBS)) CYCLE
          IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
          IF (ZXPP(JOBS,JNLV,1) /= RMDI) THEN
              ZOMF(JOBS,1) = ROBODY(IBODY,MDBVAR) - ZXPP(JOBS,JNLV,1)
          ENDIF
          ICOUNTX (JOBS  ) = 1
          ZPRESRAD(JOBS  ) = ROBODY(IBODY,MDBPPP              )
          IXVARBC (JOBS,1) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
        ENDDO

        CALL VARBC_PRED_RSONDE (KDLEN, ZPRESRAD, ZSOLAR, JPMXNPRED, ZYPRED)

        CALL VARBC_BIAS (IXVARBC, 1, ICOUNTX, KDLEN, KDLEN, &
          & JPMXNPRED, ZYPRED, ZXPPB)

        CALL VARBC_HIST (IXVARBC, 1, ICOUNTX, KDLEN, KDLEN, ZOMF)

        IF (.NOT. LMONITOR_OBSTATFC) THEN
           DO JOBS = 1,KDLEN
             IF (JNLV>ICOUNT(JOBS)) CYCLE
             IBODY = MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
             ROBODY(IBODY,MDBTORB) = ZXPPB(JOBS,1)
           ENDDO
        ENDIF

      !-Map predictors into the global ZXPRED array
        DO JOBS = 1,KDLEN
           IF (JNLV > ICOUNT(JOBS)) CYCLE
           JVOBS=JOBS+(IPNLV(JOBS,JNLV)-1)*KDLEN
           ZXPRED(0:JPMXNPRED,JVOBS)=ZYPRED(0:JPMXNPRED,JOBS)
        ENDDO

      ENDDO
      DEALLOCATE(ZXPPB, ZYPRED, ZSOLAR, ZPRESRAD, ZOMF, IXVARBC)

    ENDIF
  ENDIF

ENDDO VNM_LOOP

IF (LIFSTRAJ .AND. LVARBC .AND. .NOT. LL_MWAVE) THEN
  CALL VARBC_ACCUM_STATS ( ZXPRED, IXVARBC_GLOBAL, JPMXNPRED, IVLEN, IVMXBDY )
  LL_VARBC_PRED_DONE=.TRUE.
ENDIF

IF (.NOT. LL_VARBC_PRED_DONE) THEN
!$OMP ORDERED
      ICC=ICC+1
!$OMP END ORDERED
ENDIF

IF(LVARBC) DEALLOCATE(ZXPRED,IXVARBC_GLOBAL)
IF(ALLOCATED(ZPRES_AK))   DEALLOCATE(ZPRES_AK)
IF(ALLOCATED(ZWEIGHT_AK)) DEALLOCATE(ZWEIGHT_AK)
IF(ALLOCATED(ZPRIOR_AK))  DEALLOCATE(ZPRIOR_AK)
IF(ALLOCATED(INAK))       DEALLOCATE(INAK)
IF(ALLOCATED(ZPRIOR_TC))  DEALLOCATE(ZPRIOR_TC)

IF (PRESENT(PHOFX)) THEN
  DO JBODY=1,IMXBDY
    DO JOBS = 1,KDLEN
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

!     ------------------------------------------------------------------
!*       5.       Departures (obs-model)
!                 ----------------------

IF(IOBSTYPE == NAIREP .OR. IOBSTYPE == NISAC) THEN
  CALL HDEPART(KDLEN,KDBDY,IMXBDY,IOBSTYPE,ICMBDY,IVNMRQ,ZHOFX)
ELSE
  CALL HDEPART(KDLEN,KDBDY,IMXBDY,ICDTYP_TOVS,ICMBDY,IVNMRQ,ZHOFX)
ENDIF

!*          5.1   In verification mode vi only want Jo for active data

IF (NUPTRA==NRESUPD.OR.LTWINEXP) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,KDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      IDSTA_ACTIVE=IBITS(INT(ROBODY(IBODY,MDBDSTA)), NCMDACBP, NCMDACOC)
      IF(IDSTA_ACTIVE /= 1) ZHOFX(JOBS,JBODY)=RMDI
    ENDDO
  ENDDO
ENDIF

IF ( .NOT.LCANARI ) THEN
  DO JOBS = 1,KDLEN
    IOBDATE= ROBHDR(JOBS,MDBDAT)
    IOBTIME= ROBHDR(JOBS,MDBETM)
    CALL TIMDIF(IOBDATE,IOBTIME,ZTIME)
    ZRELTIME(JOBS) = (ZTIME-ZLEFTTM)/(ZRIGHTM-ZLEFTTM)
  ENDDO
ENDIF

!*           5.3  Archive bias correction used in FG
IF(LSCREEN) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,KDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IBODY = MLNKH2B(JOBS)+(JBODY-1)
      ROBODY(IBODY,MDB_BIASCORR_FG_AT_BODY) = ROBODY(IBODY,MDBTORB)
    ENDDO
  ENDDO
ENDIF

! AJGBD ideally this would be with the radiance operator stuff, but I can't move it
! there yet because it relies on FG depar from the ODB, which needs to be computed by hdepart
! AJGDB actually, if it is screening based on FG deaprtures it should go there, under decis.F90!
! AJGDB3 - note that this is now relying on the VarBC code to prepare ZZEANG and ZLAT!
IF(LSCREEN .AND. LL_RAD_OP)THEN
  IF(     ISENSOR == INST_ID_AMSUA .OR. ISENSOR == INST_ID_ATMS &
   & .OR. ISENSOR == INST_ID_AMSUB .OR. ISENSOR == INST_ID_MHS  &
   & .OR. ISENSOR == INST_ID_MWTS  .OR. ISENSOR == INST_ID_MWHS &
   & .OR. ISENSOR == INST_ID_MWTS2 .OR. ISENSOR == INST_ID_SSMIS &
   & .OR. ISENSOR == INST_ID_SAPHIR) THEN
    DO JOBS = 1,KDLEN
      CALL MW_CLEARSKY_SCREEN(JOBS,ISENSOR,ZZEANG(JOBS),       &
                                 & ZLAT(JOBS),YGP5%LS(JOBS,IH),YGP5%CI(JOBS,IH),YGP5%TS(JOBS,IH))
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       6.       Cost function
!                 -------------

!*           6.1  Cost-function, with or without VarQC.

ISCAN=1
IF(.NOT.LCANARI) CALL HJO(KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
 & IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,ISCAN)


!     ------------------------------------------------------------------
!*       7.       Update ODB
!                 ----------

IF (LENKF .AND. NUPTRA == 1) THEN
  IMLNKH2B_SAV = MLNKH2B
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
    & ROBODY(JOBS, MDBVAR) - ROBODY(JOBS, MDBOMN)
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

CALL GOM_PLUS_DESTROY(YGP5)
CALL GEMS_PROFS_DEALLOC(YLGEMSPROF5)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HOP
