SUBROUTINE HOP(YDDIMV,YGP5,YDVARBC,KDLEN,KDBDY,KSET,KHORIZ,LDOOPS,PHOFX)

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
!     A. Geer       27 Jul 2015 More OOPS cleaning: YDVARBC, extracted obsop_composition
!     P. Lean       21 Aug 2015 Introduce new ODB view objects
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARCMA   , ONLY : JPMX_AK, JPMXFCDIAG
USE YOMDIMF  , ONLY : YRDIMF
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, MUPTRA, LMONITOR_OBSTATFC, NUPTRA_RANGE
USE YOMCMA   , ONLY : NRESUPD
USE YOMCT0   , ONLY : LECMWF, LCANARI, NCONF, LSCREEN, LIFSTRAJ
USE YOMCST   , ONLY : RG
USE YOMOBS   , ONLY : LCAPACH  ,LMFSCREEN,LCACHMT
USE YOMVNMB  , ONLY : NVNUMB, NVNUMAX
USE YOMOBSET , ONLY : MTYPOB   ,MTSLSET
USE YOMCOSJO , ONLY : LQSCATT  
USE YOMCOCTP , ONLY : NAIREP, NSATOB, NTEMP, NPILOT, NSSMI, NGTHRB, NTCWC, NSCATT,&
 & NSYNOP, NDRIBU, NPAOB, NSTRESAT, NSATEM, NLIMB, NSMOS ,NGBRAD, NLIDAR,&
 & NDWLPCD, NISAC, NALLSKY, NRAINGG, NSMOS, NLRAD, NGPSRO, NRADAR
USE YOMDB
USE YOMLUN   , ONLY : NULERR   , NULOUT
USE YOMANCS  , ONLY : RMDI ,RDEGREES ,NMDI
USE YOMSATS  , ONLY : SATGRP_TABLE, SATOBGRP_TABLE, NSENSOR_MOPITT,&
 & MSENSOR_GOSAT, NSENSOR_MERIS
USE RTTOV_CONST, ONLY :&
 & INST_ID_AMSUA, INST_ID_ATMS, INST_ID_AMSUB, INST_ID_MHS, INST_ID_MWTS,&
 & INST_ID_MWTS2, INST_ID_MWHS, INST_ID_SAPHIR, INST_ID_SSMIS,&
 & NINST
USE YOMLIMB,   ONLY : Y_LIMBGRP_TABLE
USE YOMCMBDY , ONLY : NCMDACBP ,NCMDACOC
USE ENKF_MIX , ONLY : LENKF
USE YOMGRIB  , ONLY : NENSFNB
USE TESTVAR_MIX  , ONLY : LTWINEXP, LGOM_PLUS_DUMP, LHOP_RESULTS
USE YOM_YGFL , ONLY : YGFL
USE YOEPHY   , ONLY : YREPHY
USE YOMGBRAD , ONLY : GBRAD_OK
USE YOMRAINGG, ONLY : RAINGG_OK
USE YOMMKODB , ONLY : NTBMAR, NTFMAR
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS,IH,GOM_PLUS_DUMP
USE VARNO_MODULE, ONLY : VARNO
USE INTDYN_MOD,ONLY : YYTXYB
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE ODB_INTERFACE, ONLY: AVIEW, WHERE_CONDITION, DBASE
USE VARBC_PRED, ONLY : TYPE_VARBC_PRED
USE YOMMP0, ONLY : MYPROC

!     -------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
TYPE(TYPE_GOM_PLUS), INTENT(IN) :: YGP5
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
INTEGER(KIND=JPIM),INTENT(IN) :: KDLEN
INTEGER(KIND=JPIM),INTENT(IN) :: KDBDY
INTEGER(KIND=JPIM),INTENT(IN) :: KSET
INTEGER(KIND=JPIM),INTENT(IN) :: KHORIZ
LOGICAL,OPTIONAL,INTENT(IN)   :: LDOOPS
REAL(KIND=JPRB),OPTIONAL,INTENT(INOUT) :: PHOFX(KDLEN*KDBDY)
!     -------------------------------------------------------------------------
! For KHORIZ >1
!   ZALPH5_2D  :   Coefficients of the hydrostatics
!   ZLNPR5_2D  :   LOG. of the ratio of pressure
REAL(KIND=JPRB), DIMENSION(KDLEN,YDDIMV%NFLEVG,KHORIZ) ::&
 & ZALPH5_2D,ZLNPR5_2D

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
!   ZSOLZENANG : Solar zenith  angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZINTH,ZINTHUV,ZOROGOB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSOLZENANG,ZSOLHOUR

REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZES

!   ZVERTP  : Vertical position of obs datum (Pressure/Height/Channel)
!   ZVERTP_L: Vertical position of obs datum (Lower level)
!   ZHOFX   : Observation equivalents, H(x)
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZVERTP,ZVERTP_L,ZHOFX
INTEGER(KIND=JPIM), DIMENSION(KDLEN)    :: IMLNKH2B_SAV

!   IVNM    : Variable number from observation array
!   IPNLV   : Pointer to locations in ZHOFX
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IVNMRQ,IPNLV

!   ICDTYP  :  Observation code type from observation array
!   ICMBDY  :  Number of data entries in each report in this KSET
!   ICOUNT  :  Number of data per obs, for call to PP-routines
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICDTYP,ICMBDY,ICOUNT,ICOUNTX
REAL(KIND=JPRB) :: ZRELTIME(KDLEN)

INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: IOBTIME, IOBDATE

INTEGER(KIND=JPIM) :: IVLEN,IVMXBDY,JVOBS,JVBODY

! For ozone and radiosonde bias correction
REAL(KIND=JPRB), ALLOCATABLE :: ZSOLAR(:), ZPRESRAD(:)
REAL(KIND=JPRB)    :: ZZLON, ZZLAT
INTEGER(KIND=JPIM) :: ISCAN
! For airep flight rates
REAL(KIND=JPRB), ALLOCATABLE :: ZDPDT(:)

!   ZXPP    : Post-processed values, i.e. outputs from obs operators.
!   ZXPPE1  : Post-processed values (extra output 1 from obs operators)
!   ZXPPE2  : Post-processed values (extra output 2 from obs operators)
!   ZXPPE3  : Post-processed values (extra output 3 from obs operators)
!   IXPPE1  : Post-processed values (integer extra output from obs operators)
!   LLXPPE1 : Post-processed values (logical extra output 1 from obs operators)
!   LLXPPE2 : Post-processed values (logical extra output 2 from obs operators)
!   ZXPPB   : Bias estimates for post-processed values
!   ZVPOBS  : List of pressures/heights to interpolate to.
!   ZVPOBS_L: Second list of (lower) pressures/heights to interpolate to.
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:),ZVPOBS(:,:),ZVPOBS_L(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPPE1(:,:,:),ZXPPE2(:,:,:),ZXPPE3(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXPPE1(:,:,:)
LOGICAL(KIND=JPIM), ALLOCATABLE :: LLXPPE1(:,:,:), LLXPPE2(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP_2D(:,:,:,:)

! Bias correction
REAL(KIND=JPRB) :: ZXPPB(KDLEN,KDBDY)

!   ZORDIF  : Difference (orography model) minus (orography observation)
REAL(KIND=JPRB), ALLOCATABLE :: ZORDIF(:)
REAL(KIND=JPRB)              :: ZOBALT

!   ZUV  : U and V on model or RTTOV pressure levels
!   ZW   : Weights used for mean layer winds
!   ZTAU : Transmittances on RTTOV pressure levels
REAL(KIND=JPRB), ALLOCATABLE :: ZUV(:,:,:), ZW(:,:), ZTAU(:,:,:)

CHARACTER (LEN = 50)  ::  CL_OBSTATFC
CHARACTER (LEN = 255) ::  CL_UPDATE_HPRIOR
CHARACTER (LEN = 10)  ::  CLV
INTEGER(KIND=JPIM) :: IVARL
INTEGER(KIND=JPIM) :: IOBSTYPE,ICDTYP_TOVS,IGRP,IMXBDY,&
 & IBODY,INFO(1),IRET,IMXCOUNT,ISLCT,IBDY,IDF,&
 & IDSTA_ACTIVE,ISENSOR,ITSLOT,IRETRTYPE
INTEGER(KIND=JPIM) :: ISENSOR_GETDB
INTEGER(KIND=JPIM) :: IX
INTEGER(KIND=JPIM) :: JOBS,JBODY,JVNM,JNLV
REAL(KIND=JPRB) :: Z500HPA,ZLAYL(2),ZCMALT,ZSPEED5
REAL(KIND=JPRB) :: ZOBSV
REAL(KIND=JPRB) :: ZHLS,ZAZIM,ZSIN_AZIM,ZCOS_AZIM,ZTIME,ZLEFTTM,ZRIGHTM
LOGICAL :: LLAPACH,LL_MWAVE,LL_GBRAD,LL_RAINGG,LL_LAYER,LL_WIND,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LL_SPEED,LL_MEAN_UV,LLREO3,&
 & LL_TCWV, LL_AIREP, LL_SMOS, LL_AEOLUS_SET, LL_RSONDE
REAL(KIND=JPRB) :: ZINFO(1)

TYPE(TYPE_VARBC_PRED) :: YLVARBC_EXTRA_PRED

! For radiances
REAL(KIND=JPRB) :: ZLAT

LOGICAL :: LLCLDCOVER

LOGICAL :: LLOOPS

LOGICAL :: LFIRST_AIREP

INTEGER(KIND=JPIM), POINTER :: IVARBC_PRED(:)
REAL(KIND=JPRB),    POINTER :: ZVARBC_PRED(:,:)

! For ground-based radar precipitation bias correction
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZPRECFG, ZPRECOBS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: ICC
INTEGER(KIND=JPIM) :: IHORIZ

INTEGER(KIND=JPIM) :: IPOSM(KDLEN)

INTEGER(KIND=JPIM) :: IU
CHARACTER(LEN=100) :: CFILENAME

TYPE(DBASE)           :: ODB
TYPE(AVIEW)           :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(WHERE_CONDITION) :: WHERE_CONDS
LOGICAL               :: LL_ROBHDR,LL_ROBODY,LL_SATHDR,LL_SATBODY,LL_ROBSU
CHARACTER(LEN=128)    :: CL_ROBHDR_SQL,CL_ROBODY_SQL,CL_SATHDR_SQL,CL_SATBODY_SQL,CL_ROBSU_SQL

INTEGER               :: IHANDLE, IRC, IREQ_INDEX
CHARACTER(LEN=20)     :: CL_DBNAME

!     -------------------------------------------------------------------------

#include "append_num.h"
#include "abortdb.h"

#include "abor1.intfb.h"
#include "calver.intfb.h"
#include "cldpp_simplified.intfb.h"
#include "diurnal.intfb.h"
#include "fcobs.func.h"
#include "getactivedb.h"
#include "gpsro_op.intfb.h"
#include "gpsro_2dop.intfb.h"
#include "gpszen_delay.intfb.h"
#include "hdepart.intfb.h"
#include "hinth.intfb.h"
#include "hjo.intfb.h"
#include "hop_decide_required_sqls.intfb.h"
#include "hqscatt.intfb.h"
#include "meanuv_average.intfb.h"
#include "meanuv_weights.intfb.h"
#include "mw_clearsky_screen.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsac.intfb.h"
#include "ppobsap.intfb.h"
#include "ppobsas.intfb.h"
#include "ppobsaz.intfb.h"
#include "ppobsn.intfb.h"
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
#include "obsop_composition.intfb.h"
#include "hsatang.intfb.h"
#include "obsop_varbc.intfb.h"

!     -------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HOP',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG, &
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
  LL_MEAN_UV  = TRIM(SATOBGRP_TABLE(IGRP)%OBS_OPER) == 'Gauss average'&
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
   & ' OUT OF RANGE FOR&
   & KSET,IOBSTYPE,IGRP,ITSLOT=',KSET,IOBSTYPE,IGRP,ITSLOT
  CALL ABORTDB('HOP', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF
!*          1.3   Initialize ODB

IHANDLE = GETACTIVEDB()
DO IX=1,JPMAXSIMDB
    IF(NHANDLEDB(IX) == IHANDLE) IREQ_INDEX = IX
ENDDO

CL_DBNAME = TRIM(COPENDB(IREQ_INDEX))

CALL ODB%INITIALIZE()
IRC = ODB%USE_EXISTING_DBHANDLE(IHANDLE,CL_DBNAME,"w")

IF (LCANARI) THEN
    WHERE_CONDS%POOLNO = -1
    WHERE_CONDS%KSET = KSET
    WHERE_CONDS%TSLOT = -1
    WHERE_CONDS%OBSTYPE = -1
    WHERE_CONDS%CODETYPE = -1
    WHERE_CONDS%SENSOR = -1

    ROBHDR = ODB%GET_DATA('hop_canari_robhdr', WHERE_CONDITIONS=WHERE_CONDS)
    ROBODY = ODB%GET_DATA('hop_canari_robody', WHERE_CONDITIONS=WHERE_CONDS)
    ROBSU  = ODB%GET_DATA('hop_canari_conv',   WHERE_CONDITIONS=WHERE_CONDS)
ELSE
    WHERE_CONDS%POOLNO = -1
    WHERE_CONDS%KSET = KSET
    WHERE_CONDS%TSLOT = ITSLOT
    WHERE_CONDS%OBSTYPE = IOBSTYPE
    WHERE_CONDS%CODETYPE = ICDTYP_TOVS
    WHERE_CONDS%SENSOR = ISENSOR_GETDB

    ! Different SQLs are called for different obstype and codetypes;
    !  -decide which SQLs need to be run here (code shared with hopad.F90 and hoptl.F90)
    CALL HOP_DECIDE_REQUIRED_SQLS(IOBSTYPE, ICDTYP_TOVS, CL_DBNAME,&
                                  & LL_ROBHDR, LL_ROBODY, LL_SATHDR, LL_SATBODY, LL_ROBSU,&
                                  & CL_ROBHDR_SQL, CL_ROBODY_SQL, CL_SATHDR_SQL, CL_SATBODY_SQL, CL_ROBSU_SQL)

    ! Run the required SQLs in ODB and fill the results into ODB view objects
    IF (LL_ROBHDR)  ROBHDR  = ODB%GET_DATA(TRIM(CL_ROBHDR_SQL),  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBODY)  ROBODY  = ODB%GET_DATA(TRIM(CL_ROBODY_SQL),  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATHDR)  SATHDR  = ODB%GET_DATA(TRIM(CL_SATHDR_SQL),  WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_SATBODY) SATBODY = ODB%GET_DATA(TRIM(CL_SATBODY_SQL), WHERE_CONDITIONS=WHERE_CONDS)
    IF (LL_ROBSU)   ROBSU   = ODB%GET_DATA(TRIM(CL_ROBSU_SQL),   WHERE_CONDITIONS=WHERE_CONDS)

END IF

! Make new interface compatible with old interface for now... can be turned off once the odb interface upgrade is complete
CALL ROBHDR%COMPATIBILITY_MODE()
CALL ROBODY%COMPATIBILITY_MODE()
CALL SATHDR%COMPATIBILITY_MODE()
CALL SATBODY%COMPATIBILITY_MODE()
CALL ROBSU%COMPATIBILITY_MODE()

IRET = ROBHDR%NROWS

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
LL_TCWV  = ICDTYP_TOVS == NTCWC
LL_AIREP = IOBSTYPE    == NAIREP
LL_RSONDE= IOBSTYPE    == NTEMP

!*          1.5.3 Are surface/cloud/radiance operators required or not

LL_SFC_OP=ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NTEMP,NPILOT,NPAOB,NSCATT/))

!           1.5.4 SMOS L1C brightness temperatures (L-band)
LL_SMOS = ICDTYP_TOVS == NSMOS .AND. LESMOS

!           1.5.5 Ground-based radar rain
LL_GBRAD = IOBSTYPE == NGBRAD .AND. LEGBRAD

!           1.5.7 Rain gauge data
LL_RAINGG = IOBSTYPE == NRAINGG .AND. LERAINGG

!     ------------------------------------------------------------------
!*       3.       Look in CMA to see what data is there
!                 -------------------------------------

!*          3.1   Find out number of bodies (ICMBDY)
!                 code-type (ICDTYP), 
!                 obs orography (ZOROGOB) from obs array.

ZLEFTTM = REAL(NTBMAR,JPRB)
ZRIGHTM = REAL(NTFMAR,JPRB)

DO JOBS = 1,KDLEN
  ICMBDY(JOBS)=ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)
  ICDTYP(JOBS)=ROBHDR%DATA(JOBS,ROBHDR%CODETYPE_AT_HDR)
  ZCMALT=ROBHDR%DATA(JOBS,ROBHDR%STALT_AT_HDR)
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
    IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)

    IF(ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI)&
     & IVNMRQ(JOBS,JBODY) = ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)
    ZVERTP(JOBS,JBODY)  = ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
    ZVERTP_L(JOBS,JBODY)= ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY)

  ENDDO 
ENDDO 

!*          3.3   Nullify invalid requests, by setting IVNMRQ=0

DO JBODY=1,IMXBDY
  DO JOBS = 1,KDLEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE

    IF (.NOT.LCANARI.AND.IVNMRQ(JOBS,JBODY)==VARNO%SFALL) IVNMRQ(JOBS,JBODY)=0

    !*          3.3.1 Missing vertical position

    IF(ZVERTP(JOBS,JBODY) == RMDI) IVNMRQ(JOBS,JBODY)=0
    IF(ZVERTP(JOBS,JBODY) <= 0. .AND. IVNMRQ(JOBS,JBODY) /= VARNO%PS .AND.&
     & IVNMRQ(JOBS,JBODY) /= VARNO%LNPRC)&
     & IVNMRQ(JOBS,JBODY)=0

    !*          3.3.2 Missing lower vertical position

    IF(IOBSTYPE /= NISAC) THEN
      IF(IVNMRQ(JOBS,JBODY) == VARNO%DZ .OR.&
      & IVNMRQ(JOBS,JBODY) == VARNO%RHLAY .OR.&
      & IVNMRQ(JOBS,JBODY) == VARNO%O3LAY) THEN
        IF(ZVERTP_L(JOBS,JBODY) == RMDI .OR. ZVERTP_L(JOBS,JBODY) <= 0.)&
        & IVNMRQ(JOBS,JBODY)=0
      ENDIF
    ENDIF

    !*          3.3.3 Discard thickness data above model's top
    IF(IVNMRQ(JOBS,JBODY) == VARNO%DZ .AND.&
     & ZVERTP(JOBS,JBODY) < YGP5%PRESF(JOBS,1,IH)) IVNMRQ(JOBS,JBODY)=0
  ENDDO

  !*          3.3.5 For SCAT require at least two ambiguous winds
  IF( .NOT. LENKF) THEN
    IF(IOBSTYPE == NSCATT)&
     & WHERE(ICMBDY < 4) IVNMRQ(:,JBODY)=0
  ENDIF
  !*          3.3.6a Only consider TCWV amongst SSMI 1D-Var
  !                 body entries (skipping radiances, for example).

  IF(LL_TCWV)&
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%PWC)  IVNMRQ(:,JBODY)=0  

  !*          3.3.7 To reproduce current operations we must not compute
  !*                R/S T2m departures, not to affect 'Combined flagging'

  IF (LECMWF) THEN
    IF(IOBSTYPE == NTEMP)&
     & WHERE(IVNMRQ(:,JBODY) == VARNO%T2M) IVNMRQ(:,JBODY)=0
  ELSEIF(NCONF == 131) THEN
    IF(IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)&
     & WHERE(IVNMRQ(:,JBODY) == VARNO%RH2M .OR.&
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

  IF(LL_GBRAD)&
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%LNPRC) IVNMRQ(:,JBODY)=0  


!*          3.3.11 Only consider rain rates for rain gauge 4D-Var

  IF(LL_RAINGG)&
   & WHERE(IVNMRQ(:,JBODY) /= VARNO%LNPRC) IVNMRQ(:,JBODY)=0  

ENDDO

!*          3.5   Surface wind data

IF(LL_SFC_OP) CALL HINTH(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                       & KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,&
 & YGP5%APHI(:,NFLEVG,IH),ZINTHUV,IVNMRQ)

!*          3.6   Quadratic SCAT cost function requires that one of the two
!                 ambiguous winds is chosen a priori.
!                 Use the one closest to the high resolution trajectory.

IF(IOBSTYPE == NSCATT .AND. LQSCATT .AND. NUPTRA /= NRESUPD)&
 & CALL HQSCATT(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
              & KDLEN,KDLEN,KDBDY,IMXBDY,ICMBDY,IOBSTYPE,IVNMRQ)


!     ------------------------------------------------------------------
!*       4.       Postprocessing of the model variables to
!                 obtain the equivalent of observed quantities
!                 --------------------------------------------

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
  CALL OBSOP_RAD(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
               & YGP5,LSCREEN,NUPTRA==MUPTRA,KDBDY,IOBSTYPE,IGRP,ZHOFX,YDVARBC,YLVARBC_EXTRA_PRED)
ENDIF

! Composition observations
IF( ANY(IVNMRQ(:,:) == VARNO%AEROD) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%COD)   .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%RFLTNC).OR.&
  & ANY(IVNMRQ(:,:) == VARNO%OD)    .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%RAO)   .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%LIBKSC).OR.&
  & ANY(IVNMRQ(:,:) == VARNO%CHEM1) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%CHEM2) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%CHEM3) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%CHEM4) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%CHEM5) .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%GHG1)  .OR.&
  & ANY(IVNMRQ(:,:) == VARNO%GHG2) ) THEN

  CALL OBSOP_COMPOSITION(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                       & YGP5,LSCREEN,NUPTRA==MUPTRA,KDBDY,IOBSTYPE,ZHOFX)

ENDIF

! AJGDB section for old observation operators
! Note that crucially this is now a loop over true ODB varnos, rather than over 
! the implicit variable index x used in NVNUMB(x)
! ==============================================
LFIRST_AIREP=.TRUE.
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
  ZVPOBS(:,:)=Z500HPA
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
    LL_LAYER = ( JVNM == VARNO%DZ  .OR. JVNM == VARNO%PWC .OR.&
               & JVNM == VARNO%RHLAY .OR. JVNM == VARNO%O3LAY )
    IF(LL_LAYER) THEN
      IF (JVNM == VARNO%RHLAY) THEN
        ZLAYL(1:2)=(/0.5_JPRB,0.5_JPRB/)
      ELSE
        ZLAYL(1:2)=(/-1.0_JPRB,1.0_JPRB/)
      ENDIF
    ENDIF

    IF (.NOT.LLAPACH) THEN
      CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT,&
       & NFLEVG,NPPM,&
       & ZVPOBS,YGP5%OROG(:,IH),&
       & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),&
       & YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
       & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
       & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & IDF,ZXPP)

      !*          4.5.1b Upper air operators, lower level

      IF(LL_LAYER) THEN
        CALL PPOBSA(KDLEN,KDLEN,IMXCOUNT,CLV,IOBSTYPE,ICOUNT,&
         & NFLEVG,NPPM,&
         & ZVPOBS_L,YGP5%OROG(:,IH),&
         & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),&
         & YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
         & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
         & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
         & IDF-1,ZXPP(1,1,2))
      ENDIF
    ELSE
      CALL PPOBSAP(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                 & KDLEN,KDBDY,KDLEN,IMXCOUNT,IPNLV,CLV,ICOUNT,&
                 & NFLEVG,NPPM,&
                 & ZVPOBS,YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TS(:,IH),&
                 & YGP5%PRESH(:,:,IH),ZOROGOB,YGP5%OROG(:,IH),&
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
          IBODY = ROBODY%MLNKH2B(JOBS)+(IBDY-1)
          ZAZIM=SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)
          ZSIN_AZIM=SIN(ZAZIM)
          ZCOS_AZIM=COS(ZAZIM)
          ZHLS=-ZXPP(JOBS,JNLV,1)*ZSIN_AZIM-ZXPP(JOBS,JNLV,2)*ZCOS_AZIM
          ZHOFX(JOBS,IBDY)=ZHLS

          ! Fill in the Aeolus L2C product information
          IF (NUPTRA == 0) THEN  !first trajectory
            SATHDR%DATA(JOBS,SATHDR%U_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
            SATHDR%DATA(JOBS,SATHDR%V_FG_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
            SATHDR%DATA(JOBS,SATHDR%HLOS_FG_AT_AEOLUS_L2C)=ZHLS !HLOS
          ENDIF

          IF (NUPTRA == MUPTRA) THEN  !final trajectory
            SATHDR%DATA(JOBS,SATHDR%U_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,1) !u component
            SATHDR%DATA(JOBS,SATHDR%V_AN_AT_AEOLUS_L2C)=ZXPP(JOBS,JNLV,2) !v component
            SATHDR%DATA(JOBS,SATHDR%HLOS_AN_AT_AEOLUS_L2C)=ZHLS !HLOS
          ENDIF

        ELSEIF(LL_LAYER) THEN
          ZHOFX(JOBS,IBDY)=ZLAYL(1)*ZXPP(JOBS,JNLV,1)&
          & +ZLAYL(2)*ZXPP(JOBS,JNLV,2)
        ELSE
          ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)
        ENDIF
 
      ENDDO
    ENDDO

    ! Special extra predictors for VarBC
    IF(LL_AIREP .AND. LFIRST_AIREP) THEN

      CALL YLVARBC_EXTRA_PRED%SETUP(YGP5%NDLEN,(/YLVARBC_EXTRA_PRED%DPDT/))
      DO JOBS = 1,YGP5%NDLEN
        YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBSU%DATA(JOBS,ROBSU%FLIGHT_DP_O_DT_AT_CONV)
      ENDDO    

      LFIRST_AIREP=.FALSE.

    ENDIF

    !*          4.5.2 Surface operators

  ELSEIF((JVNM==VARNO%U10M .OR. JVNM==VARNO%SCATFF) .OR. JVNM==VARNO%T2M .OR.&
       & JVNM==VARNO%RH2M .OR.&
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
       & YGP5%CPTGZ(:,IH),YGP5%CPTS(:,IH),YGP5%APHI(:,:,IH),ZES,YGP5%RI(:,IH),YGP5%BN(:,IH),YGP5%BM(:,IH),YGP5%BH(:,IH),IDF,ZXPP)
    ELSE
      CALL PPOBSAC(YGP5,KDLEN,KDLEN,IMXCOUNT,CLV,ZINTH,IOBSTYPE,ICOUNT,NFLEVG,&
       & ZOROGOB,YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),&
       & YGP5%CP(:,:,IH),YGP5%RF(:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),&
       & YGP5%TS(:,IH),YGP5%SST(:,IH),YGP5%WS(:,IH),YGP5%VEG(:,IH),YGP5%SN(:,IH),YGP5%LS(:,IH),YGP5%Z0(:,IH),IDF,ZXPP,YGP5%TCLS(:,IH),&
       & YGP5%HUCLS(:,IH))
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

  ELSEIF(JVNM==VARNO%SFALL ) THEN

    CALL PPOBSN(YGP5,KDLEN,IMXCOUNT,CLV,ICOUNT,IDF,ZXPP)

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
     & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),&
     & YGP5%TSTAR(:,IH),IDF,ZXPP)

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

      CALL REFLSIM(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                 & KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%CLWF(:,:,IH),&
       & YGP5%CIWF(:,:,IH),YGP5%CSWF(:,:,IH),YGP5%CRWF(:,:,IH),YGP5%CGWF(:,:,IH),YGP5%GEOPF(:,:,IH),IDF,ZXPP)

    ELSE

      ! call to the 2d_operator in order to inverse reflectivities
      ZXPP(:,:,:)=0.0_JPRB
      ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))
      CALL REFLSIM_2DOP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                      & KDLEN,KDBDY,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,&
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
        IBODY = ROBODY%MLNKH2B(JOBS)+(IBDY-1)

        ZHOFX(JOBS,IBDY)=ZXPP(JOBS,JNLV,1)

        ! Modify simulated reflectivity if simulation below threshold (in case of signal below the noise)
        ZOBSV = ROBODY%DATA (IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF ( (SATBODY%DATA(IBODY,SATBODY%FLGDYN_AT_RADAR_BODY) == 0 ) .AND. (ZHOFX(JOBS,IBDY)<ZOBSV) ) THEN
          ZHOFX(JOBS,IBDY) = ZOBSV
        ENDIF

      ENDDO
    ENDDO

    !*           4.5.7 bis Radar doppler wind

  ELSEIF(JVNM==VARNO%DOPP) THEN

    CALL DOPPLSIM(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                & KDLEN,KDBDY,KDLEN,IMXCOUNT,ICOUNT,IPNLV,YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),&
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
      ZOBALT=ROBHDR%DATA(JOBS,ROBHDR%STALT_AT_HDR)
      IF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
        ZORDIF(JOBS) = 0.0_JPRB
      ELSE
        ZORDIF(JOBS) = YGP5%OROG(JOBS,IH)-ZOBALT*RG
      ENDIF
    ENDDO
    CALL PPPMER(KDLEN,1,KDLEN,YGP5%PRESH(:,NFLEVG,IH),ZORDIF,YGP5%TSTAR(:,IH),YGP5%T0(:,IH),ZVPOBS)
    IF (LMFSCREEN) THEN
      CALL GPSZEN_DELAY(YDDIMV,KDLEN,KDLEN,IMXCOUNT,ICOUNT,&
                       & YGP5%PRESH(:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),ZOROGOB,ZVPOBS,&
                       & IDF,ZXPP,PZHD_DELAY=ZXPPE1,PZWD_DELAY=ZXPPE2)
    ELSE
      CALL GPSZEN_DELAY(YDDIMV,KDLEN,KDLEN,IMXCOUNT,ICOUNT,&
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
        CALL GPSRO_OP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,&
                    & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%GEOPF(:,:,IH),ZXPP,&
                    & P_ZXPP_N=ZXPPE1,P_ZXPP_DNDZ=ZXPPE2,P_ZXPP_T=ZXPPE3,&
                     & K_LEVM=IXPPE1,LD_QC_DNDZ=LLXPPE1,LD_QC_D2NDZ2=LLXPPE2)
        DO JNLV = 1,IMXCOUNT
          DO JOBS = 1,KDLEN
            IF (JNLV>ICOUNT(JOBS)) CYCLE
            IBODY = ROBODY%MLNKH2B(JOBS) + (IPNLV(JOBS,JNLV)-1)
            SATBODY%DATA(IBODY,SATBODY%BG_REFRACTIVITY_AT_GNSSRO_BODY) = ZXPPE1(JOBS,JNLV,1)
            SATBODY%DATA(IBODY,SATBODY%BG_DNDZ_AT_GNSSRO_BODY) = ZXPPE2(JOBS,JNLV,1)
            SATBODY%DATA(IBODY,SATBODY%BG_LAYERNO_AT_GNSSRO_BODY) = REAL(IXPPE1(JOBS,JNLV,1))
            IRETRTYPE=ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR)
            IF (.NOT.LLXPPE1(JOBS,JNLV,1)) IRETRTYPE=IBSET(IRETRTYPE,19)
            IF (.NOT.LLXPPE2(JOBS,JNLV,1)) IRETRTYPE=IBSET(IRETRTYPE,20)
            ROBHDR%DATA(JOBS,ROBHDR%RETRTYPE_AT_HDR)=IRETRTYPE
            SATBODY%DATA(IBODY,SATBODY%BG_TVALUE_AT_GNSSRO_BODY) = ZXPPE3(JOBS,JNLV,1)
          ENDDO
        ENDDO
      ELSE
        CALL GPSRO_OP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDBDY,IMXCOUNT,KDLEN,IVNMRQ,&
                     & YGP5%PRESF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%GEOPF(:,:,IH),ZXPP)  
      ENDIF

    ELSE

      ! call the 2d routine

      CALL GPSRO_2DOP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDBDY,KHORIZ,IMXCOUNT,KDLEN,IVNMRQ,&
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

    !*           4.5.10  Limb radiances
  ELSEIF (JVNM==VARNO%LIMB_RADIANCE) THEN

    IF (KHORIZ == 1) THEN

      CALL RTL_HOP_1D(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDLEN,IMXCOUNT,ICOUNT,IOBSTYPE,&
                    & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,YGP5%OROG(:,IH),&
                    & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),&
                    & YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
                    & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
                    & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
       & ZXPP)

    ELSE

      DO IHORIZ=1,KHORIZ
        ZALPH5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_ALPH,IHORIZ)
        ZLNPR5_2D(:,:,IHORIZ)=YGP5%PXYB(:,:,YYTXYB%M_LNPR,IHORIZ)
      ENDDO

      CALL RTL_HOP_2D(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,IOBSTYPE,&
                    & Y_LIMBGRP_TABLE(IGRP),ZVPOBS,ZVPOBS_L,YGP5%OROG,&
                    & YGP5%PRESH,YGP5%PRESF,YGP5%PXP,YGP5%PXPD,YGP5%UF,YGP5%VF,&
                    & YGP5%TF,YGP5%QF,YGP5%O3F,YGP5%CLWF,YGP5%CIWF,YGP5%CCF,&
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
        IBODY = ROBODY%MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (GBRAD_OK(INT(SATHDR%DATA(JOBS,SATHDR%REPORT_RRFLAG_AT_GBRAD),JPIM))) THEN
          ZHOFX(JOBS,IBDY)=SATBODY%DATA(IBODY,SATBODY%RRVALUE_AT_GBRAD_BODY)
        ENDIF
      ENDDO
    ENDDO

    ! Special VarBC predictors
    CALL YLVARBC_EXTRA_PRED%SETUP(YGP5%NDLEN,(/YLVARBC_EXTRA_PRED%PREC_FG,YLVARBC_EXTRA_PRED%PREC_OB/))
    YLVARBC_EXTRA_PRED%VALUE(:,:)=RMDI
    DO JBODY=1,KDBDY
      DO JOBS = 1,YGP5%NDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE 
        IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1
        IF(IVNMRQ(JOBS,JBODY) == VARNO%LNPRC) THEN
          IF (LIFSTRAJ) THEN
            IF (ZHOFX(JOBS,JBODY) /= RMDI) YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ZHOFX(JOBS,JBODY)
          ELSE
            IF (ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI .AND. ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1))&
 &  /= RMDI) THEN
              YLVARBC_EXTRA_PRED%VALUE(JOBS,1) = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)&
                          & - ROBODY%DATA(IBODY,ROBODY%HIRES_AT_UPDATE(NUPTRA+1))&
                          & - ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)
            ENDIF
          ENDIF
          YLVARBC_EXTRA_PRED%VALUE(JOBS,2)=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        ENDIF
      ENDDO
    ENDDO

!*          4.5.15 Case of rain gauge data
  ELSEIF(JVNM==VARNO%LNPRC .AND. LL_RAINGG) THEN

    DO JNLV=1,IMXCOUNT
      DO JOBS=1,KDLEN
        IF (JNLV>ICOUNT(JOBS)) CYCLE
        IBDY=IPNLV(JOBS,JNLV)
        IBODY = ROBODY%MLNKH2B(JOBS)+IPNLV(JOBS,JNLV)-1
        IF (RAINGG_OK(INT(SATHDR%DATA(JOBS,SATHDR%REPORT_RRFLAG_AT_GBRAD),JPIM))) THEN
          ZHOFX(JOBS,IBDY)=SATBODY%DATA(IBODY,SATBODY%RRVALUE_AT_GBRAD_BODY)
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

      !AJGDB Need to remove direct GOM access from CALVER (instead add the required fields to GOM_PLUS and get them there)
      !AJGDB CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
      !AJGDB & ICOUNT,YGP5%PRESF(:,:,IH),MDBFGE,YDGOM)

    ENDIF
  ENDIF

  IF ( LCANARI .OR. LMFSCREEN ) THEN
    IF(JVNM==VARNO%DZ ) THEN
       !AJGDB CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS,&
       !AJGDB & ICOUNT,YGP5%PRESF(:,:,IH),MDBFGE,YDGOM)
       !AJGDB CALL CALVER(KDLEN,KDBDY,KSET,IMXCOUNT,IPNLV,ZVPOBS_L,&
       !AJGDB & ICOUNT,YGP5%PRESF(:,:,IH),MDBRBOE,YDGOM)
    ENDIF
  ENDIF

  DEALLOCATE(ZVPOBS,ZVPOBS_L)

  IF(LMFSCREEN) DEALLOCATE(ZXPPE1,ZXPPE2,ZXPPE3,IXPPE1,LLXPPE1,LLXPPE2)

ENDDO VNM_LOOP

! Generic VarBC bias correction 
ZXPPB(:,:)=0.0_JPRB
IF(LVARBC) CALL OBSOP_VARBC(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                          & YDVARBC,YGP5,KDBDY,ZHOFX,YLVARBC_EXTRA_PRED,&
  & LDRSONDE_BODY = LL_RSONDE .AND. ANY(IVNMRQ(:,:) == VARNO%T),LD_MWAVE=LL_MWAVE,PVERTP=ZVERTP,PBIAS=ZXPPB)

! Store bias correction
DO JBODY=1,KDBDY
  DO JOBS = 1,YGP5%NDLEN
    IF(JBODY > ICMBDY(JOBS)) CYCLE 
    IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1
    IF (.NOT. LMONITOR_OBSTATFC) THEN
      ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY) = ZXPPB(JOBS,JBODY)
    ENDIF
  ENDDO
ENDDO

IF (PRESENT(PHOFX)) THEN
  DO JBODY=1,IMXBDY
    DO JOBS = 1,KDLEN
      IF (JBODY>ICMBDY(JOBS)) CYCLE
      IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
      PHOFX(IBODY)=ZHOFX(JOBS,JBODY)
    ENDDO
  ENDDO
ENDIF

! Support for HOP_DRIVER external test harness 
IF(LGOM_PLUS_DUMP) THEN
  CALL GOM_PLUS_DUMP(YGP5,KSET)
ENDIF
IF(LHOP_RESULTS) THEN
!$OMP CRITICAL
  ! Output for comparison between online and offline results:
  WRITE(CFILENAME,'("hop_results",I4.4)') MYPROC
  OPEN(NEWUNIT=IU,FILE=CFILENAME,POSITION='APPEND',ACTION='WRITE',FORM='FORMATTED')
  DO JOBS = 1,KDLEN
    DO JBODY=1,IMXBDY
      IF (JBODY>ICMBDY(JOBS)) CYCLE
      IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
      WRITE(IU,'(5I8,2F30.14)') MYPROC, KSET, JOBS, NINT(ROBHDR%DATA(JOBS,ROBODY%SEQNO_AT_HDR)),&
        & NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)), ZHOFX(JOBS,JBODY), ZXPPB(JOBS,JBODY)
    ENDDO
  ENDDO
  CLOSE(IU)
!$OMP END CRITICAL
ENDIF

IF(LLOOPS)THEN

  IF(ALLOCATED(ROBHDR%DATA))  IRET = ODB%PUT_DATA(ROBHDR)
  IF(ALLOCATED(ROBODY%DATA))  IRET = ODB%PUT_DATA(ROBODY)
  IF(ALLOCATED(SATHDR%DATA))  IRET = ODB%PUT_DATA(SATHDR)
  IF(ALLOCATED(SATBODY%DATA)) IRET = ODB%PUT_DATA(SATBODY)
  IF(ALLOCATED(ROBSU%DATA))   IRET = ODB%PUT_DATA(ROBSU)

  IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!     ------------------------------------------------------------------
!*       5.       Departures (obs-model)
!                 ----------------------

IF(IOBSTYPE == NAIREP .OR. IOBSTYPE == NISAC) THEN
  CALL HDEPART(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
             & KDLEN,KDBDY,IMXBDY,IOBSTYPE,ICMBDY,IVNMRQ,ZHOFX)
ELSE
  CALL HDEPART(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
             & KDLEN,KDBDY,IMXBDY,ICDTYP_TOVS,ICMBDY,IVNMRQ,ZHOFX)
ENDIF

!*          5.1   In verification mode vi only want Jo for active data

IF (NUPTRA==NRESUPD.OR.LTWINEXP) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,KDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE

      IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
      IDSTA_ACTIVE=IBITS(INT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)), NCMDACBP, NCMDACOC)
      IF(IDSTA_ACTIVE /= 1) ZHOFX(JOBS,JBODY)=RMDI
    ENDDO
  ENDDO
ENDIF

IF ( .NOT.LCANARI ) THEN
  DO JOBS = 1,KDLEN
    IOBDATE(JOBS)= ROBHDR%DATA(JOBS,ROBHDR%DATE_AT_HDR)
    IOBTIME(JOBS)= ROBHDR%DATA(JOBS,ROBHDR%TIME_AT_HDR)
    CALL TIMDIF(IOBDATE(JOBS),IOBTIME(JOBS),ZTIME)
    ZRELTIME(JOBS) = (ZTIME-ZLEFTTM)/(ZRIGHTM-ZLEFTTM)
  ENDDO
ENDIF

!*           5.3  Archive bias correction used in FG
IF(LSCREEN) THEN
  DO JBODY=1,IMXBDY
    DO JOBS=1,KDLEN
      IF(JBODY > ICMBDY(JOBS)) CYCLE
      IBODY = ROBODY%MLNKH2B(JOBS)+(JBODY-1)
      ROBODY%DATA(IBODY,ROBODY%BIASCORR_FG_AT_BODY) = ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)
    ENDDO
  ENDDO
ENDIF

! AJGBD ideally this would be with the radiance operator stuff, but I can't move it
! there yet because it relies on FG depar from the ODB, which needs to be computed by hdepart
! AJGDB actually, if it is screening based on FG deaprtures it should go there, under decis.F90!
IF(LSCREEN .AND. LL_RAD_OP)THEN
  IF(     ISENSOR == INST_ID_AMSUA .OR. ISENSOR == INST_ID_ATMS&
   & .OR. ISENSOR == INST_ID_AMSUB .OR. ISENSOR == INST_ID_MHS&
   & .OR. ISENSOR == INST_ID_MWTS  .OR. ISENSOR == INST_ID_MWHS&
   & .OR. ISENSOR == INST_ID_MWTS2 .OR. ISENSOR == INST_ID_SSMIS&
   & .OR. ISENSOR == INST_ID_SAPHIR) THEN

    CALL HSATANG(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
               & KDLEN,KDLEN,IOBSTYPE,SATGRP_TABLE(IGRP)%RTSERIES,ICDTYP_TOVS,IGRP,ZNVANG,ZZEANG)

    DO JOBS = 1,KDLEN
      ZLAT = ROBHDR%DATA(JOBS,ROBHDR%LAT_AT_HDR) * RDEGREES 
      CALL MW_CLEARSKY_SCREEN(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                            & JOBS,ISENSOR,ZZEANG(JOBS),&
                                 & ZLAT,YGP5%LS(JOBS,IH),YGP5%CI(JOBS,IH),YGP5%TS(JOBS,IH))
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       6.       Cost function
!                 -------------

!*           6.1  Cost-function, with or without VarQC.

ISCAN=1
IF(.NOT.LCANARI) CALL HJO(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                        & KDLEN,KDBDY,KSET,ICMBDY,IOBSTYPE,ICDTYP,&
 & IVNMRQ,ZHOFX,ISENSOR,ZRELTIME,ISCAN)


!     ------------------------------------------------------------------
!*       7.       Update ODB
!                 ----------

IF (LENKF .AND. NUPTRA == 1) THEN
  IMLNKH2B_SAV = ROBODY%MLNKH2B
ENDIF

IF (LCANARI) THEN
   IRET = ODB%PUT_DATA(ROBHDR)
   IRET = ODB%PUT_DATA(ROBODY)
   IRET = ODB%PUT_DATA(ROBSU)
ELSE
   IF(ALLOCATED(ROBHDR%DATA))  IRET = ODB%PUT_DATA(ROBHDR)
   IF(ALLOCATED(ROBODY%DATA))  IRET = ODB%PUT_DATA(ROBODY)
   IF(ALLOCATED(SATHDR%DATA))  IRET = ODB%PUT_DATA(SATHDR)
   IF(ALLOCATED(SATBODY%DATA)) IRET = ODB%PUT_DATA(SATBODY)
   IF(ALLOCATED(ROBSU%DATA))   IRET = ODB%PUT_DATA(ROBSU)
ENDIF


IF (LENKF .AND. NUPTRA == 1) THEN
  
  CALL APPEND_NUM(CL_UPDATE_HPRIOR, 'UPDATE_HPRIOR_', NENSFNB)
  ROBODY = ODB%GET_DATA(CL_UPDATE_HPRIOR, KSET=KSET, TSLOT=ITSLOT, POOLNO=-1, OBSTYPE=IOBSTYPE, CODETYPE=ICDTYP_TOVS,&
 & SENSOR=ISENSOR_GETDB)
  IRET = ROBODY%NROWS

  DO JOBS=1, IRET
    ROBODY%DATA(JOBS,ROBODY%HPRIOR_AT_ENKF(NENSFNB))=&
   &  ROBODY%DATA(JOBS, ROBODY%OBSVALUE_AT_BODY) - ROBODY%DATA(JOBS, ROBODY%AN_DEPAR_AT_BODY)
  ENDDO

  IRET = ODB%PUT_DATA(ROBODY)

ENDIF



IF (LMONITOR_OBSTATFC) THEN
  IF (NUPTRA_RANGE<1 .OR. NUPTRA_RANGE>JPMXFCDIAG) CALL ABOR1('HOP: NUPTRA_RANGE OUT OF RANGE')  
  CALL APPEND_NUM(CL_OBSTATFC, 'OBSTATFC_', NUPTRA_RANGE)

  ROBODY = ODB%GET_DATA(CL_OBSTATFC, KSET=KSET, TSLOT=ITSLOT, POOLNO=-1, OBSTYPE=IOBSTYPE, CODETYPE=ICDTYP_TOVS,&
 & SENSOR=ISENSOR_GETDB)
  IRET = ROBODY%NROWS

  DO JOBS=1, IRET
    ROBODY%DATA(JOBS,ROBODY%FC_DEPAR_AT_FCDIAGNOSTIC_BODY(NUPTRA_RANGE))=ROBODY%DATA(JOBS,ROBODY%AN_DEPAR_AT_BODY)
  ENDDO

  IRET = ODB%PUT_DATA(ROBODY)
ENDIF



!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HOP',1,ZHOOK_HANDLE)


END SUBROUTINE HOP
