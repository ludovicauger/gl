SUBROUTINE HRETR(YDDIMV,KDLEN,KDBDY,KSET,KHORIZ,YGP5,YDVARBC)

!**** *HRETR* - Retrievals

!     E. ANDERSSON            ECMWF          01/04/99
!     Based on sections of TOVCLR, SATEM, UPPERAIR and SURFACEO

!     PURPOSE
!     -------

!     Treats one set of observations and performs the following tasks:
!   1. Prepare for interpolation in vertical
!   2. Convert height vertical coordinates to pressure
!   4. Check contents of observation array, for consistency, or reject
!   5. TOVS/SSMI/MVIRI retrievals
!      5.1 Radiance preparations
!      5.2 TOVS 1D-Var (removed)
!      5.3 SSMI 1D-Var (removed)
!      5.4 RAD-1C preparations
!   6. Surface emissivity / skin temp. computation
!   7. Computes cloudy radiances (Rad-1C only) 
!      For HIRS also retrieves effective cloud top 
!      and effective cloud effective emissivity with CO2 slicing method

!**   INTERFACE
!     ---------
!     *CALL* *HRETR(KDLEN,KDBDY,KSET,KHORIZ,YDGOM)*

!     WHERE KDLEN = First dimension: Max number of observations, this set
!           KDBDY = Second dimension: Max number of bodies, this set
!           KSET  = Number (numero) of the obs set to be treated (INPUT)
!           KHORIZ = ???

!        HRETR is called from TASKOB

!**   METHOD
!     ------
!**   EXTERNALS
!     ---------
!        QNEGLIM - Remove negative specific humidity
!        EXHEIZ2P- Height to pressure conversion
!        PPOBSA  - Equivalents of observed values
!        HRADP   - Radiance preparation
!        HRADP_ML- Radiance preparation in case interpolation is performed in RTTOV
!        RAD1COBE- Observation errors for RAD-1C
!        RAD1CEMIS-Emissivity for RAD-1C
!        AMV_REASSIGN- Height reassignment for AMV/SATOBs
!        CLOUD_DETECT - Cloud detection for AIRS and IASI and CRIS
!        IMAGER_CLOUD_DETECT - Assistance to the cloud detection
!**   AUTHOR
!     ------
!     Erik Andersson  99/04/01 : Original
!**   MODIFICATIONS
!     -------------
!     N. Bormann      01/09/21 : AMV/SATOB height reassignment, preparations
!                                for layer-mean observation operator
!     A. Dethof       02/07/03 : Disable summing up of PWC layers for reo3 PWC
!     A. Dethof       03/04/25 : REO3 bias correction 
!     D. Salmond      03/06/16 : Fix for ICOUNT
!     D. Dee          04/03/11 : Support variational bias correction
!     E. Andersson    04/11/02 : Introduce ground-based GPS. Remove 1D-Var
!     S. Healy        04/10/27 : Set the GPSRO oberrors. 
!     F. Taillefer    04/08/12 : Update code for CANARI
!     P. Burton       14/10/04 : Added kset arg to radtrb
!     A. Benedetti    05/04/01 : Surface pressure into REO3 if needed (for AER)
!     N. Bormann      04/12/23 : Obs-errors for limb radiances; cloud screening
!                                for limb rad.; RARAD -> LIMB + new codetypes
!     S. Healy        05/04/21 : Changes for 2d operators
!     N. Bormann      06/02/17 : METOP
!     P Bauer, G Kelly, N Bormann 06/02/03 : Add AMSRE, SSMIS, TMI
!     S.Saarinen      16/08/06 : More vectorization by use of ROBODY%MBODYJOBS
!     N. Bormann      06/07/14 : Move HIRS cloud dection from thinning to here
!     N. Bormann      06/08/15 : Move varbc to before rad1cemis
!     T. Auligne      10/01/07 : old scan correction no longer added to VarBC
!     D. Tan          07/03/02 : Intercept Aeolus DWL within PILOT
!     S. Kobayashi    06/11/16 : Store surface emissivity in ODB
!     D. Tan          07/07/04 : More arguments for aeolus_getamd
!     E. Wattrelot    07/07/16 : Add inversion of radar reflectivities
!     F. Karbou, N. Bormann 09/05/2007 : Add and optimize mw emissivity calculations over land
!     A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rules
!     N. Bormann      07/11/15 : RTTOV-9
!     P. Bauer        08/01/03 : Add Envisat MERIS TCWV
!     D. Tan        05-Mar-2008 : Logical flag for Aeolus Level-2B Processor
!     S. Saarinen  20-Jan-2008 : Fixed array bound violation in radar reflectivities, removed
!                                double-loop by use of ROBODY%MBODYJOBS, added reference to NRADAR & 
!                                VARNO%REFL (used to be hardcoded 192). Deallocated ZXPP*-arrays, too.
!     F. Karbou   : 26-Feb-2008 reject bad AMSU-A AQUA zenithal angles
!     V. Guidard  : 24-Feb-2009 CO2-slicing for AIRS
!     N. Bormann  :  1-Sep-2008 : Fix bug affecting bias corrections for sensors with missing
!                                 data in some channels
!     A. Geer       03-Oct-2008 pass solar zenith angle to VarBC
!     D. Dee        10-Oct-2008 generalise VarBC
!     P. Bauer        23/01/09 : Add VarBC for TCWV
!     A. Geer       03-Dec-2008 Solar hour VarBC predictor for TMI
!     B. Krzeminski 29-Jan-2009 revised AMSU-A/B mw emissivity calculations and
!                               quality control over land and land/sea mixture
!     A. Inness     19-Aug-2009 Add Varbc for CHEM
!     Q. Lu         11-Mar-2009 add fy3a IRAS, MWTS, MWHS and MWRI
!     A. Geer       10-Jun-2009 VarBC statistics per channel
!     A. Geer       18-Aug-2009 Stop use of an ODB variable which had been hijacked here
!     H. Hersbach   04-Dec-2009 10-m neutral wind
!     N. Bormann    09-Oct-2009 Call to amv_get_preds
!     A. Fouilloux   31/03/10: use new codetype for MERIS data
!     R. Eresmaa    27-Apr-2010 Save aerosol flags of AIRS and IASI
!     V. Guidard    02-Mar-2010 Clean Up AIRS Neural Network
!     A. Geer       26-Jul-2010 Separate varbc bias and histogram computation
!     A. Geer       21-Sep-2010 VarBC more flexible
!     D. Tan        28-Oct-2010 Shift aeolus_getamd and aeolus_l2bp_wrapper 
!                               to hretr_aeolus
!     A. Geer       23-Mar-2011 Generic ODB storage of basic surface variables +
!                               remove pointless varbc calls: do it once, in HOP
!     P. Poli       03-Mar-2011 VarBC for surface observations (Ps and APD/ZTD)
!     K. Salonen     1-Apr-2011 Call to amv_oberr
!     M. Rennie     11-Mar-2011 Tidy-up Aeolus.  Remove various logicals
!                               that are no longer needed
!     J. Hague      21-Mar-2011 YDGOM Derived type added
!     N. Bormann    08-Mar-2011 RTTOV-11
!     M. Rennie     03-Jun-2011 Aeolus now codetype NDWLPCD in obstype NLIDAR
!     A. Geer       17-Jun-2011 Clean gom/gom5 duplication
!     M. Rennie     01-Nov-2011 Remove unnecessary Aeolus code
!     N. Bormann    20-Jul-2011 Update IFS/RTTOV interface
!     C. Lupu       22-Nov-2011 Add Met-9 cloud parameter estimation
!     E. Di Tomaso  29-Nov-2011 Use atlas for chs used for dynamic emissivity
!     W. Bell       20-Nov-2011 Cloudy IR calculations
!     A. Geer       26-Mar-2012 GOM rewrite
!     N. Bormann    08-Jun-2012 Screening parameters for MW sounders
!     A. Geer       18-Jul-2012 Re-enable mulipoint ("2D") GOMs
!     R. Eresmaa    13-Feb-2013 Imager-assisted cloud detection for IASI
!     N. Bormann    01-Feb-2013 Move clear-sky QC to hop
!     E. Di Tomaso  08-Feb-2013 Dynamic emissivity option for seaice,
!                               dummy emis. as backup over land/coast/seaice,
!                               use thresholds to discriminate land/sea/seaice
!     C. Payan      27-Apr-2011 Fix the channels for AMSUB/MHS emissivity on sea-ice, base cy37_t1.03 + cleaning LLQCATLAS
!     V. Guidard    24-Aug-2011 Modify call to HRADP_ML and handle CO2-slicing when LRTTOV_INTERPOL=T
!     P. Marguinaud 07-Nov-2012 Fix array bounds
!     LF. Meunier   22-Aug-2012 Bugfix + ATMS and SSMIS handling in emissivity and skin temp retrievals
!                               QC tightned when dyn. emissivity or atlases are missing
!                               Add LCHECK_DYNEMIS (check dyn. emis aginst atlas)
!     LF. Meunier   22-Aug-2012 Handling of station height for SATEM
!     LF. Meunier    1-Oct-2012 Add std deviation check for ATMS obs
!     H. Lawrence   12-Feb-2014 ATMS over land
!     C. Lupu       19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!     S. Migliorini 10 Dec-2013 Cloudy channel rejection for IASI done only for non-all-sky channels
!     S. Migliorini 01-May-2014 Increase IASI obs errors for all-sky channels either when obs or model are cloudy (symmetric error).  
!     S. Migliorini 13-Aug-2014 VarQC for IASI cloudy obs and predicted obs in all-sky channels
!     J. Letertre-Danczak 21-01-2015 aerosol detect for all pixels on IR
!     A. Geer       15-May-2015 Pre-OOPS cleaning
!     A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!     P. Lean       21 Aug 2015 Introduce ODB view objects
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE GOM_MOD  , ONLY : TYPE_GOM, GID
USE YOMCT0   , ONLY : LCANARI, L_SCREEN_CALL, LECMWF
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,&
 & RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD    ,RG       ,RA
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, LTOVSCV  ,LCLDSINK, LMONITOR_OBSTATFC 
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB,MTSLSET
USE YOMCOCTP , ONLY : NAIREP   ,NTEMP    ,NPILOT   ,NSSMI    ,NGTHRB   ,&
 & NSTRESAT   ,NSCATT   ,NSYNOP   ,NDRIBU   ,&
 & NPAOB    ,NSATEM   ,NSATOB   ,NPGPS    ,&
 & NLIMB    ,NGPSRO   ,NLRAD    ,&
 & NRADAR   ,NTCWC    ,NLIDAR, NALLSKY
USE YOMDB
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE YOMANCS  , ONLY : RMDI, NMDI, RDEGREES ,RADIANS
USE YOMSATS  , ONLY : RADPRE, SATGRP_TABLE, SATOBGRP_TABLE, NSENSOR_MERIS, MSENSOR_CHANCOUNT, MSENSOR_MSG_HR, LALLSKY_IASI_BACK
USE RTTOV_CONST, ONLY : PLATFORM_ID_EOS, INST_ID_HIRS,&
 & INST_ID_SEVIRI, INST_ID_IRAS, INST_ID_AMSUA, INST_ID_SSMIS,&
 & INST_ID_AIRS, INST_ID_IASI, INST_ID_CRIS,  INST_ID_AMSUB,&
 & INST_ID_MHS, NINST, INST_ID_AVHRR, INST_ID_ATMS,&
 & INST_ID_MVIRI, INST_ID_GOESIM, INST_ID_MTSATIM, INST_ID_MWTS2
USE SATS_MIX , ONLY : NLSAT, LRTCALC_HRETR,&
 & LCO2_DIAG_IASI, LCO2_DIAG_AIRS
USE YOMLIMB , ONLY : Y_LIMBGRP_TABLE
USE YOEAERLID, ONLY : YREAERLID
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,&
 & RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,RTWAT_RTICE_R      ,&
 & RTWAT_RTICECU_R
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT
USE YOMEMIS , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN,&
 & MEMIS_CHAN, MEMIS_CHAN_ICE, MTSKIN_CHAN, LDYN_ICE, LCHECK_DYNEMIS,&
 & RLSTH_EMIS, RLSTH_ATLAS, RISTH, RTSTH_ICE
USE INTDYN_MOD,ONLY : YYTXYB
USE VARNO_MODULE, ONLY : VARNO
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE ODB_INTERFACE, ONLY: AVIEW, WHERE_CONDITION, DBASE
USE VARBC_PRED, ONLY: TYPE_VARBC_PRED
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
TYPE(TYPE_GOM_PLUS) ,INTENT(IN) :: YGP5
TYPE(CLASS_VARBC), INTENT(IN) :: YDVARBC

!     ------------------------------------------------------------------

TYPE(TYPE_VARBC_PRED) :: YLVARBC_EXTRA_PRED

!   Effective cloud top and effective cloud effective emissivity
REAL(KIND=JPRB), DIMENSION(KDLEN,3) :: ZEFF_PTOP,ZEFF_NE

!   ZOROGOB :   Elevation*RG of observation
!   ZORDIF  :   Model minus Observation orography (ZOROG5-ZOROGOB)
!   ZP_AT_OBALT: Model pressure at Observation orography
!   ZNVANG,ZZEANG,ZAZIANG :   Nadir viewing, zenith and azimuth angle
!   ZSOLZENANG,ZSOLAZIANG : Solar zenith and azimuth angle
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZLAT,ZLON,ZOROGOB,ZORDIF,ZP_AT_OBALT
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZNVANG,ZZEANG, ZAZIANG
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSOLZENANG,ZSOLAZIANG,ZSOLHOUR
REAL(KIND=JPRB) :: ZTCWV(KDLEN,1,1)

REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5

!   IDATOB,ITIMOB: Date and time of observation
!   ICMBDY  :  Number of data entries in each report in this KSET
!   IFOVOB  :  Field of view
!   ZBOAOB  :  bearing_azimuth .. amsu sensor 3 asc/dec node 1 or 2 o unknown
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT,IDATOB,ITIMOB,IFOVOB,ICMBDY
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZBOAOB
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZTS5_UPDATED
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZPPP,ZPPO

REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZBIAS_PREVIEW

!   ZP:         AMV/SATOB pressure
!   ZU:         AMV/SATOB U
!   ZV:         AMV/SATOB V
REAL(KIND=JPRB), DIMENSION(KDLEN)  :: ZP,ZU,ZV
REAL(KIND=JPRB)   :: ZCMOER,ZCMPER,ZCMFOE,ZCLROER

REAL(KIND=JPRB), ALLOCATABLE :: ZPS5(:),ZTQOPP5(:,:,:),ZPRES(:,:)

!   Parameters/arrays of the interface to ADVAR:
!   JP1DIN/OUT: LENGTH OF THE INPUT/OUTPUT ARRAY OF ADVAR

REAL(KIND=JPRB) :: ZU10IN,ZV10IN,ZORIN,ZSNIN,ZWSIN  

! For TOVS radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZEM5(:,:), ZVPOBS(:,:), ZOBSC(:,:) 
REAL(KIND=JPRB), ALLOCATABLE :: ZTBCLR(:,:)  ! Model clear brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZTBTOT(:,:)  ! Model total brightness temps
REAL(KIND=JPRB), ALLOCATABLE :: ZCLDLEV(:,:) ! Cloud level (AIRS&IASI)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAUSFC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IXVARBC(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ICLDFLG(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPRED(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZPEAKP(:,:,:)  ! Model level pressure of jacobian peak
INTEGER(KIND=JPIM), ALLOCATABLE :: IPEAKL(:,:,:)

! For ozone bias correction
INTEGER(KIND=JPIM) :: IOBTIME
REAL(KIND=JPRB), ALLOCATABLE :: ZVAROUT(:,:,:)
REAL(KIND=JPRB)  :: ZATLAS_EMIS, ZDUMMY_EMIS
INTEGER (KIND=JPIM), ALLOCATABLE :: IC2I(:,:)

!   Effective skin temperature and surface emissivities (for dynam emis)
REAL(KIND=JPRB)  :: ZEMIS_NEW, ZSKIN_NEW(1), ZEMIS_NEW2, ZDIFF_AMB


! For cloud detection of advanced infrared sounders
INTEGER(KIND=JPIM) :: IMINLEV(1), IMAXLEV(1)
INTEGER(KIND=JPIM) :: ISENSOR_IMAGER, ICOUNT_IMAGER(KDLEN)
INTEGER(KIND=JPIM) :: I_IMAGER_CHANS, I_IMAGER_CLUSTERS
INTEGER(KIND=JPIM), ALLOCATABLE :: IMAGER_CLOUD_FLAG(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZVPOBS_IMAGER(:,:), ZEM5_IMAGER(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTBCLR_IMAGER(:,:), ZTBTOT_IMAGER(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZTAU_IMAGER(:,:,:), ZRADCLDLEV_IMAGER(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_CL_FRACTION(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_CL_MEAN(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: Z_IMAGER_OV_STDDEV(:,:)


! For radiances
REAL(KIND=JPRB), ALLOCATABLE :: ZOBS(:,:)

! For statistic inversion of radar reflectivities
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZXPP_2D(:,:,:,:)

!   ZTAU : Transmittances on RTTOV pressure levels
!   ZRADCLDLEV overcast radiances at every level        
REAL(KIND=JPRB), ALLOCATABLE :: ZTAU(:,:,:), ZRADCLDLEV(:,:,:)

! Other local variables
INTEGER(KIND=JPIM) :: IPOSM(KDLEN)
INTEGER(KIND=JPIM) :: IOBSTYPE,ICODETYPE,ICDTYP,ICDTYP_TOVS,ICDTYP_LIMB,IGRP,IMXBDY,&
 & ISELE,IVNM,IVNM2,IBODY,&
 & ISERIES,ISATID,ICOEF,ICOEF_COLLOC,&
 & ISENSOR,INFO(1),IRET,ISUR_M,ICHAN,ICHANSURF,&
 & IMXCOUNT,ITSLOT,ISENSOR_GETDB,IDF,JPROF
CHARACTER (LEN = 6) ::  CLGET(2),CLPUT(2)
INTEGER(KIND=JPIM) :: JOBS,JCASE,JBODY
! add ipnlv integer array , zrhmin, zrhmax, ZPRH,ZPES for inversion of radar reflectivities
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IPNLV
REAL(KIND=JPRB) :: Z500HPA,ZOBALT,ZPRED(8,1),ZPSOL,ZPSOLPPP, ZRHMIN, ZRHMAX
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ) :: ZPRH,ZPES
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ) :: ZQN
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YDDIMV%NFLEVG,KHORIZ) :: ZO3F_UPDATED
! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZBIAS,ZOBSV,ZINFO(1),ZSOLEL,ZCLEAR
REAL(KIND=JPRB) :: ZBATS_VEG
!REAL(KIND=JPRB) :: ZTFG, ZMPS
REAL(KIND=JPRB) :: ZSZA
LOGICAL :: LL_RAD_OP,LL_TCWV,LL_AIREP,&
 & LLEXTLI,LL_SFC_OP,LLREO3, LL_MF, LLMCLD
LOGICAL :: LL_TCWV_OK, LL_MERIS_OK
LOGICAL :: LLCHANMISS, LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ICLDTYPE,ICLDTYPEQF
INTEGER(KIND=JPIM) :: IEMIS_CHAN, ITSKIN_CHAN
REAL(KIND=JPRB) :: ZSWATH_WIDTH_AMSUA, ZFOV_SPACING_AMSUA, ZANG_SCAN_AMSUA,ZANG_ZENI_AMSUA
REAL(KIND=JPRB), PARAMETER :: ZHSAT_AQUA=705000.0_JPRB  ! Nominal satellite altitude aqua
REAL    (KIND=JPRB), POINTER :: ZBODYPRED(:,:,:)=>NULL()

TYPE(DBASE)           :: ODB
TYPE(AVIEW)           :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
TYPE(WHERE_CONDITION) :: WHERE_CONDS
LOGICAL               :: LLRAD1C,LLSATEM,LLSCATT,LLSATOB,LLLRAD,LLSSMI,LLRADAR,LLRESAT,LLGBRAD,&
                       & LLGPSRO,LLECMA,LLCONV,LLRAINGG,LLSMOS,LLAEOLUSL2BP,LLALLSKY,LLTCWV,LLTEMP
INTEGER               :: IHANDLE, IRC, IREQ_INDEX, IX
CHARACTER(LEN=20)     :: C_DBNAME

!     ------------------------------------------------------------------

#include "abortdb.h"

#include "abor1.intfb.h"
#include "amv_get_preds.intfb.h"
#include "amv_oberr.intfb.h"
#include "amv_reassign.intfb.h"
#include "ch4bcor.intfb.h"
#include "exheiz2p.intfb.h"
#include "exheiz2p_lidar.intfb.h"
#include "hirs_cld.intfb.h"
#include "iras_cld.intfb.h"
#include "jacobian_peak.intfb.h"
#include "hradp_ml.intfb.h"
#include "getactivedb.h"
#include "gpsro_oberror.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsaz.intfb.h"
#include "qneglim.intfb.h"
#include "rad1cemis.intfb.h"
#include "rad1cobe.intfb.h"
#include "radtr_ml.intfb.h"
#include "reo3bcor.intfb.h"
#include "pppmer.intfb.h"
#include "rtl_oberror.intfb.h"
#include "rtl_screen.intfb.h"
#include "sat_avg_stdev_filter.intfb.h"
#include "fcobs.func.h"
#include "fcttrm.func.h"
#include "fcttre.func.h"
!#include "addoer.intfb.h"
#include "cloud_detect.intfb.h"
#include "cloud_estimate.intfb.h"
#include "gprh.intfb.h"
#include "inv_refl1dstat.intfb.h"
#include "reflsim_2dop.intfb.h"
!#include "reflsim.intfb.h"
#include "imager_cloud_detect.intfb.h"


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HRETR',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID)
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------
!*          1.0   Parameters of this set
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

ZPRED=0.0_JPRB

!           1.0.1 Get actual series and satid number

ISENSOR_GETDB = -1
IF(IOBSTYPE == NSATEM) THEN
  ICDTYP_TOVS      = SATGRP_TABLE(IGRP)%CODETYPE
  ICOEF            = SATGRP_TABLE(IGRP)%RTCOEF_POS
  ICOEF_COLLOC     = SATGRP_TABLE(IGRP)%RTCOEF_POS_COLLOC
  ISERIES          = SATGRP_TABLE(IGRP)%RTSERIES
  ISATID           = SATGRP_TABLE(IGRP)%RTID
  ISENSOR          = SATGRP_TABLE(IGRP)%SENSOR
  IF (ICDTYP_TOVS == NSTRESAT) ISENSOR = 1
  IF (ICDTYP_TOVS == NGTHRB) ISENSOR_GETDB = ISENSOR
  IF (ICDTYP_TOVS == NSSMI ) ISENSOR_GETDB = ISENSOR
  IF (ICDTYP_TOVS == NTCWC ) ISENSOR_GETDB = ISENSOR

  IF (ISENSOR == NSENSOR_MERIS) ISENSOR = 1
ELSEIF(IOBSTYPE == NSATOB)THEN
  ICDTYP_TOVS = SATOBGRP_TABLE(IGRP)%CODETYPE
  ISENSOR     = 1
ELSEIF(IOBSTYPE == NLIMB)THEN
  ICDTYP_LIMB = Y_LIMBGRP_TABLE(IGRP)%CODETYPE
  ICDTYP_TOVS = Y_LIMBGRP_TABLE(IGRP)%CODETYPE  ! For ODB
  ISENSOR     = 1                             ! Not used
ELSE
  ICDTYP_TOVS=-1
  ISENSOR=1
ENDIF

IF (ISENSOR < 0 .OR. ISENSOR > NINST-1) THEN
  WRITE(NULERR,*)'*** ERROR IN HRETR: ISENSOR=',ISENSOR,&
   & ' OUT OF RANGE FOR KSET,IOBSTYPE,IGRP,ITSLOT=',&
   & KSET,IOBSTYPE,IGRP,ITSLOT  
  CALL ABORTDB('HRETR', 'ISENSOR OUT OF RANGE', ISENSOR)
ENDIF

!*          1.0.2 Initialize ODB

IHANDLE = GETACTIVEDB()
DO IX=1,JPMAXSIMDB
    IF(NHANDLEDB(IX) == IHANDLE) IREQ_INDEX = IX
ENDDO
 C_DBNAME = TRIM(COPENDB(IREQ_INDEX))

CALL ODB%INITIALIZE()
IRC = ODB%USE_EXISTING_DBHANDLE(IHANDLE,C_DBNAME,"w")

! Set up switches
ICODETYPE = ICDTYP_TOVS

LLECMA = (TRIM(C_DBNAME) == "ECMA")

LLSATOB = (IOBSTYPE == NSATOB)
LLSATEM = (IOBSTYPE == NSATEM)
LLALLSKY = (IOBSTYPE == NALLSKY)
LLSCATT = (IOBSTYPE == NSCATT)
IF (LLSATEM) THEN
  LLRAD1C = (ICODETYPE == NGTHRB)
  LLRESAT  = (ICODETYPE == NSTRESAT)
  LLSSMI  = (ICODETYPE == NSSMI)
  LLTCWV  = (ICODETYPE == NTCWC)
ELSE IF (LLALLSKY) THEN
  LLRAD1C = .FALSE.
  LLRESAT  = .FALSE.
  LLSSMI  = (ICODETYPE == NSSMI)
  LLSMOS  = .FALSE.
  LLTCWV  = .FALSE.
ELSE
  LLRAD1C = .FALSE.
  LLRESAT  = .FALSE.
  LLSSMI  = .FALSE.
  LLSMOS  = .FALSE.
  LLTCWV  = .FALSE.
ENDIF

LLLRAD = (IOBSTYPE == NLIMB .AND. ICODETYPE == NLRAD)
LLGPSRO = (IOBSTYPE == NLIMB .AND. ICODETYPE == NGPSRO)
LLRADAR = (IOBSTYPE == NRADAR)
LLCONV = (IOBSTYPE == NSYNOP .OR. IOBSTYPE == NDRIBU .OR. IOBSTYPE == NTEMP .OR.&
                &   IOBSTYPE == NPILOT .OR. IOBSTYPE == NAIREP )


IF (LCANARI) THEN
    WHERE_CONDS%POOLNO = -1
    WHERE_CONDS%KSET = KSET
    WHERE_CONDS%TSLOT = -1
    WHERE_CONDS%OBSTYPE = -1
    WHERE_CONDS%CODETYPE = -1
    WHERE_CONDS%SENSOR = -1

    ROBHDR = ODB%GET_DATA('robhdr_screen', WHERE_CONDITIONS=WHERE_CONDS)
    ROBODY = ODB%GET_DATA('hretr_canari_robody', WHERE_CONDITIONS=WHERE_CONDS)
    ROBSU  = ODB%GET_DATA('robhdr_screen_conv', WHERE_CONDITIONS=WHERE_CONDS)

ELSE
    WHERE_CONDS%POOLNO = -1
    WHERE_CONDS%KSET = KSET
    WHERE_CONDS%TSLOT = ITSLOT
    WHERE_CONDS%OBSTYPE = IOBSTYPE
    WHERE_CONDS%CODETYPE = ICDTYP_TOVS
    WHERE_CONDS%SENSOR = ISENSOR_GETDB

    ROBHDR = ODB%GET_DATA('robhdr_screen', WHERE_CONDITIONS=WHERE_CONDS)
    ROBODY = ODB%GET_DATA('robody_screen', WHERE_CONDITIONS=WHERE_CONDS)

    IF (LLRAD1C) THEN
      SATHDR  = ODB%GET_DATA('sathdr_screen_atovs', WHERE_CONDITIONS=WHERE_CONDS)
      SATBODY = ODB%GET_DATA('satbody_screen_atovs', WHERE_CONDITIONS=WHERE_CONDS)
      ROBSU   = ODB%GET_DATA('sathdr_screen_cloud_sink', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLSATOB) THEN
      SATHDR  = ODB%GET_DATA('sathdr_screen_satob', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLRESAT) THEN
      SATHDR  = ODB%GET_DATA('sathdr_screen_resat', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLLRAD) THEN
      SATHDR  = ODB%GET_DATA('sathdr_screen_lrad', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLRADAR) THEN
      SATHDR  = ODB%GET_DATA('sathdr_radar', WHERE_CONDITIONS=WHERE_CONDS)
      SATBODY = ODB%GET_DATA('satbody_radar', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLGPSRO) THEN
      SATHDR  = ODB%GET_DATA('sathdr_screen_gpsro', WHERE_CONDITIONS=WHERE_CONDS)
    ELSE IF (LLCONV) THEN
      ROBSU   = ODB%GET_DATA('robhdr_screen_conv', WHERE_CONDITIONS=WHERE_CONDS)
    ENDIF
ENDIF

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
  CALL ABORTDB('HRETR', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.0.3 Set 500 hPa

Z500HPA=50000._JPRB

!*          1.1   Switches

!*          1.1.1 Types of TOVS/RAD1C/SSMI/REO3 processing
!                 LL_RAD_OP=Calibrated 'raw' radiances, no 1D-Var
!                 LLREO3 =Retrieved ozone layers
!                 MVIRI and SSMI radiances are LL_RAD_OP
!                 LL_TCWV SSM/I processing has been done in grid-point space, elsewhere
LL_RAD_OP = ICDTYP_TOVS == NGTHRB
LL_TCWV = ICDTYP_TOVS == NTCWC   ! Do nothing in HRETR except setting of top/bottom pressure in ODB
LL_AIREP= IOBSTYPE    == NAIREP
LLREO3  = ICDTYP_TOVS == NSTRESAT

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=.FALSE.

!*          1.1.3 Meteo-France case

LL_MF=LMFSCREEN .OR. LCANARI


!*          1.2.3 Radiance
IF(LL_RAD_OP) THEN
  ZQN = YGP5%QF
  CALL QNEGLIM(ZQN(:,1:NFLEVG,IH),1,KDLEN,1,NFLEVG,1,KDLEN,1,NFLEVG)
ENDIF

!*          1.2.3.1 Store basic model surface variables
DO JOBS= 1, KDLEN

  ROBHDR%DATA(JOBS,ROBHDR%OROGRAPHY_AT_MODSURF)  = YGP5%OROG(JOBS,IH)/RG
  ROBHDR%DATA(JOBS,ROBHDR%LSM_AT_MODSURF)        = YGP5%LS(JOBS,IH)     
  ROBHDR%DATA(JOBS,ROBHDR%TSFC_AT_MODSURF)       = YGP5%TS(JOBS,IH)
  ROBHDR%DATA(JOBS,ROBHDR%ALBEDO_AT_MODSURF)     = YGP5%AL(JOBS,IH)
  ROBHDR%DATA(JOBS,ROBHDR%SEAICE_AT_MODSURF)     = YGP5%CI(JOBS,IH)
  ROBHDR%DATA(JOBS,ROBHDR%SNOW_DEPTH_AT_MODSURF) = MIN(YGP5%SN(JOBS,IH)*1000._JPRB,10._JPRB) !AJGDB should remove min()
  ROBHDR%DATA(JOBS,ROBHDR%U10M_AT_MODSURF)       = YGP5%UF(JOBS,NFLEVG,IH)
  ROBHDR%DATA(JOBS,ROBHDR%V10M_AT_MODSURF)       = YGP5%VF(JOBS,NFLEVG,IH)
  ROBHDR%DATA(JOBS,ROBHDR%WINDSPEED10M_AT_MODSURF)&
    & = SQRT(YGP5%UF(JOBS,NFLEVG,IH)**2 + YGP5%VF(JOBS,NFLEVG,IH)**2)    
  ROBHDR%DATA(JOBS,ROBHDR%T2M_AT_MODSURF)        = YGP5%TF(JOBS,NFLEVG,IH)
ENDDO

ZEFF_PTOP(:,:)=RMDI        
ZEFF_NE(:,:)=RMDI                                       

ZBIAS_PREVIEW = 0.0_JPRB

!*          1.3   Loop observation array

!*          1.3.1 Find out number of bodies (ICMBDY)
!                 latitude and longitude (ZLAT, ZLON),
!                 date and time (IDATOB, ITIMOB) and obs orography (ZOROGOB)
!                 from observation array.

DO JOBS = 1,KDLEN
  ICMBDY(JOBS)=ROBODY%MLNKH2B(JOBS+1)-ROBODY%MLNKH2B(JOBS)

  ZLAT(JOBS)   = ROBHDR%DATA(JOBS,ROBHDR%LAT_AT_HDR)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBHDR%DATA(JOBS,ROBHDR%LON_AT_HDR)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = ROBHDR%DATA(JOBS,ROBHDR%DATE_AT_HDR)
  ITIMOB(JOBS) = ROBHDR%DATA(JOBS,ROBHDR%TIME_AT_HDR)

  ZOBALT=ROBHDR%DATA(JOBS,ROBHDR%STALT_AT_HDR)
  IF(ZOBALT == RMDI .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)) THEN
    ROBHDR%DATA(JOBS,ROBHDR%STALT_AT_HDR) = YGP5%OROG(JOBS,IH)/RG ! we had to put it back even if we shouldnt change odb here....
    ZOROGOB(JOBS) = YGP5%OROG(JOBS,IH)
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSEIF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSE
    ZOROGOB(JOBS) = ZOBALT*RG
    ZORDIF(JOBS)  = YGP5%OROG(JOBS,IH)-ZOROGOB(JOBS)
  ENDIF

  IF(LL_RAD_OP) THEN
    IFOVOB(JOBS) = NINT(SATHDR%DATA(JOBS,SATHDR%SCANPOS_AT_RADIANCE))
    ZBOAOB(JOBS) =      SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)
  ENDIF
ENDDO
IMXBDY=MAXVAL(ICMBDY)

!*
!     ------------------------------------------------------------------
!*
!        2.       Height to pressure
!                 ------------------

!*          2.0   Model's pressure at station height

IF(IOBSTYPE == NSYNOP) THEN

!           2.0.1   Compute model's pressure at station height
!                (currently used only for PPP of ground-based GPS data)

  CALL PPPMER(KDLEN,1,KDLEN,YGP5%PRESH(:,NFLEVG,IH),ZORDIF,YGP5%TSTAR(:,IH),YGP5%T0(:,IH),ZP_AT_OBALT)

!           2.0.2   Total Column Water Vapour (For reference, for GPS)

  ICOUNT(:)=1
  CALL PPOBSA(KDLEN,KDLEN,1,'PWC',IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
   & ZP_AT_OBALT,YGP5%OROG(:,IH),&
   & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
   & YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),&
   & YGP5%CCF(:,:,IH),&
   & YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
   & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
   & 1,ZTCWV)

!           2.0.3   Write PPP and TCWV into ODB, for ground-based GPS data

!OCL NOVREC
  DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    ICDTYP=ROBHDR%DATA(JOBS,ROBHDR%CODETYPE_AT_HDR)
    IVNM  =ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)
    IF(ICDTYP == NPGPS .AND. IVNM == VARNO%APDSS) THEN
      IF(ROBHDR%DATA(JOBS,ROBHDR%STALT_AT_HDR) /= RMDI) ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)=ZP_AT_OBALT(JOBS)
      ROBODY%DATA(IBODY,ROBODY%PERS_ERROR_AT_ERRSTAT)=ZTCWV(JOBS,1,1)
      ROBODY%DATA(IBODY,ROBODY%REPRES_ERROR_AT_ERRSTAT)=YGP5%TF(JOBS,NFLEVG,IH)
    ENDIF
  ENDDO
ENDIF

!*          2.1   Assign first guess pressure to SYNOP/DRIBU/PAOB
!                 and TEMP/PILOT and LIDAR

IF(ANY(IOBSTYPE == (/NSYNOP,NDRIBU,NPAOB,NTEMP,NPILOT,NLIDAR/))) THEN

!           2.1.1   Loop twice (1. Standard case
!                               2. Near surface parmeters case)
  CLGET=(/'GETHVC','GETNSU'/)
  CLPUT=(/'PUTHVC','PUTNSU'/)

  CASE_LOOP: DO JCASE = 1,2
    IF(JCASE == 1 .AND. IOBSTYPE == NTEMP) CYCLE CASE_LOOP

!*          2.1.3   Loop over the set and extract the height of observation

    ICOUNT(:) = 0
    ZPPO(:,:) = Z500HPA
    DO JOBS = 1, KDLEN
      CALL EXHEIZ2P(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                  & CLGET(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPO,LL_MF)
    ENDDO

!*          2.1.4   Post-process the heights to pressures

    ISELE   = 1
    LLEXTLI = .FALSE.
    CALL PPOBSAZ(KDLEN,KDLEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
     & ZPPO,&
     & YGP5%OROG(:,IH),ISELE,LLEXTLI,&
     & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),&
     & YGP5%TSTAR(:,IH),&
     & 1,ZPPP)

!*          2.1.5   Loop over the set and insert the pressure of observation

    ICOUNT(:) = 0
    DO JOBS = 1, KDLEN
      CALL EXHEIZ2P(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                  & CLPUT(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPP,LL_MF)
    ENDDO
  ENDDO CASE_LOOP

ENDIF

!*          2.2   Go from height to pressure coordinates for AEROSOL LIDAR BACKSCATTERING DATA
!                                   under IVNM == VARNO%LIBKSC (varno@body=222)
IF(LLREO3 .AND. IVNM == VARNO%LIBKSC) THEN
!!*          2.2.1   Loop over the set and extract the height of observation
!
  ICOUNT(:) = 0
  ZPPO(:,:) = Z500HPA
  DO JOBS = 1, KDLEN
    CALL EXHEIZ2P_LIDAR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                      & .TRUE.,KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPO,.TRUE.)
  ENDDO

!*          2.2.2   Post-process the heights to pressures

  ISELE   = 1
  LLEXTLI = .FALSE.
  CALL PPOBSAZ(KDLEN,KDLEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
   & ZPPO,YGP5%OROG(:,IH),ISELE,LLEXTLI,&
   & YGP5%PXZ(:,:,:,IH),YGP5%PXZD(:,:,:,IH),YGP5%GEOPH(:,:,IH),YGP5%GEOPF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),&
   & YGP5%TSTAR(:,IH),&
   & 1,ZPPP)

!*          2.2.3   Loop over the set and insert the pressure of observation

  ICOUNT(:) = 0
  DO JOBS = 1, KDLEN
    CALL EXHEIZ2P_LIDAR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                      & .FALSE.,KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPP,.TRUE.)
  ENDDO

ENDIF

!*
!     ------------------------------------------------------------------
!*
!        3.       Thicknesses and PWC
!                 -------------------

!*          3.1   Sum-up HAS been removed.

!     ------------------------------------------------------------------
!*
!        4.       Modify contents of observation array, if necessary
!                 --------------------------------------------------

!*          4.1   Thicknesses

IF(LECMWF .AND. (LLREO3 .OR. LL_TCWV) ) THEN

!*          4.1.1 Loop bodies of observation array

!OCL NOVREC
  NEW_BODY_LOOP: DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
    JOBS = ROBODY%MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)

    IVNM=ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)

!*          4.1.2 Missing observed value

    IF(ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) == RMDI) THEN
!          Do nothing

!*          4.1.4 Replace lower pressure of retrieved ozone layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total ozone)
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == VARNO%O3LAY .OR. IVNM == VARNO%CHEM1 .OR.&
     &     IVNM == VARNO%CHEM2 .OR. IVNM == VARNO%CHEM3 .OR.&
     &     IVNM == VARNO%CHEM4 .OR. IVNM == VARNO%CHEM5 ) THEN
      ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY) = MIN(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY),&
 & YGP5%PRESH(JOBS,NFLEVG,IH))


!*          4.1.5 Replace lower pressure of retrieved pwc layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total PWC) 
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == VARNO%PWC) THEN
      IF(LL_TCWV) THEN
        ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) = YGP5%PRESF(JOBS,1,IH)
        ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY) = YGP5%PRESH(JOBS,NFLEVG,IH)
      ELSE
        ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY) = MIN(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY),&
 & YGP5%PRESH(JOBS,NFLEVG,IH))
      ENDIF

    ENDIF
  ENDDO NEW_BODY_LOOP

ENDIF

!*          4.2   Winds and pressures

IF(IOBSTYPE /= NSATEM) THEN

  DO JOBS = 1,KDLEN

    ZPSOL    = LOG(YGP5%PRESH(JOBS,NFLEVG,IH))
    ZPSOLPPP = YGP5%PRESH(JOBS,NFLEVG,IH)

!*         4.2.1 Use model pressure when pressure at observation point
!                is missing, for some of the observations only (MF)

    IF(LL_MF)THEN
      BODY_LOOPMF: DO JBODY=1,ICMBDY(JOBS)
        IBODY=ROBODY%MLNKH2B(JOBS)+(JBODY-1)
        IVNM=ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)
        IF ( ( IOBSTYPE /= NTEMP .AND. IOBSTYPE /= NPILOT ) .OR.&
         & ( IVNM == VARNO%RH2M .OR. IVNM == VARNO%T2M .OR.&
         & IVNM == VARNO%SCATDD .OR. IVNM == VARNO%SCATFF .OR.&
         & IVNM == VARNO%U10M .OR. IVNM == VARNO%V10M )   ) THEN
          IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) <= 1.0_JPRB)&
 &  ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)=ZPSOLPPP
        ENDIF
      ENDDO BODY_LOOPMF
    ENDIF

!*          4.2.2 Loop bodies of observation array

    BODY_LOOP2: DO JBODY=1,ICMBDY(JOBS)
      IBODY=ROBODY%MLNKH2B(JOBS)+(JBODY-1)
      IVNM=ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)

!*          4.2.3 Check that V/V10 comes after U/U10, and pressures agree.

      IF(IVNM == VARNO%U .OR. IVNM == VARNO%U10M .OR. IVNM == VARNO%SCATFF) THEN
        IVNM2=IVNM+1
        IF(IVNM == VARNO%SCATFF) IVNM2=VARNO%SCATDD
        IF(ROBODY%DATA(IBODY+1,ROBODY%VARNO_AT_BODY) /= IVNM2) THEN
          CALL ABOR1(' ERROR IN HRETR: V DOES NOT FOLLOW U')
        ENDIF
        IF((ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) /= ROBODY%DATA(IBODY+1,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) .AND.&
         & (ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) > 1.0_JPRB)) THEN  
          CALL ABOR1(' ERROR IN HRETR: U P-LEVEL DIFFERENT FROM V'')')
        ENDIF
      ENDIF

!*          4.2.4 Check that U/U10 comes before V/V10, and pressures agree.

      IF(IVNM == VARNO%V .OR. IVNM == VARNO%V10M .OR. IVNM == VARNO%SCATDD ) THEN
        IVNM2=IVNM-1
        IF(IVNM == VARNO%SCATDD) IVNM2=VARNO%SCATFF
        IF(ROBODY%DATA(IBODY-1,ROBODY%VARNO_AT_BODY) /= IVNM2)&
         & CALL ABOR1(' ERROR IN HRETR: U DOES NOT PRECEED V')  
        IF ((ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) /= ROBODY%DATA(IBODY-1,ROBODY%VERTCO_REFERENCE_1_AT_BODY)) .AND.&
         & (ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) > 1.0_JPRB))&
         & CALL ABOR1(' ERROR IN HRETR: V P-LEVEL DIFFERENT FROM U'')')  
      ENDIF

!*         4.2.5 Put psol guess in NCMRBPIO for CANARI

      IF(LCANARI .AND. (&
       & IVNM == VARNO%RH2M .OR. IVNM == VARNO%T2M .OR.&
       & IVNM == VARNO%U10M .OR. IVNM == VARNO%V10M .OR.&
       & IVNM == VARNO%SCATDD .OR. IVNM == VARNO%SCATFF .OR.&
       & IVNM == VARNO%SFALL )) THEN
        ROBODY%DATA(IBODY,ROBODY%MF_LOG_P_AT_BODY) = ZPSOL
      ENDIF

!*          4.2.6 Check that pressure is set, otherwise reject

      IF(.NOT.LCANARI .AND. ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) <= 0 .AND.&
       & (ROBODY%DATA(IBODY,ROBODY%VERTCO_TYPE_AT_BODY)) == 1) THEN  
        ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
        ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
         & ND1EVENT%VERTCO_MISSING)
      ENDIF

    ENDDO BODY_LOOP2

    IF(.NOT.LCANARI .AND. IOBSTYPE == NSCATT) THEN
      IF(ICMBDY(JOBS) < 4) THEN
        ROBHDR%DATA(JOBS,ROBHDR%REPORT_STATUS_AT_HDR) =ZCHSTAT_REJECT(ROBHDR%DATA(JOBS,ROBHDR%REPORT_STATUS_AT_HDR))
        ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR)=ZCHEV1(ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR),NR1EVENT%BAD_PRACTICE)
      ENDIF
    ENDIF

  ENDDO
ENDIF

!*          4.3   End for CANARI

IF(LCANARI) THEN
!  CALL PUTDB('HRETR_CA', 0, IRET, INFO, 0, ZINFO, 0)
  IRET = ODB%PUT_DATA(ROBHDR)
  IRET = ODB%PUT_DATA(ROBODY)
  IRET = ODB%PUT_DATA(ROBSU)
  IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!****************************************
! Add loop for inversion of reflectivities


IF (IOBSTYPE == NRADAR) THEN ! do this only when radar obstype

  ICOUNT(:)=0
  DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
    IVNM = ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)
    IF(IVNM == VARNO%REFL) THEN ! not the hardcoced 192, but nvnumb !!
      JOBS = ROBODY%MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO

  IMXCOUNT = MAXVAL(ICOUNT(:))

  IF (IMXCOUNT > 0) THEN
! Add allocation for statistic inversion of radar reflectivities
    IDF = 2
    IF (KHORIZ == 1) THEN
      ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
      ZXPP(:,:,:) = 0.0_JPRB
      DEALLOCATE(ZXPP)
    ELSE

! call to the 2d_operator in order to inverse reflectivities

      ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))

      ZXPP_2D(:,:,:,:)=0.0_JPRB
      CALL REFLSIM_2DOP(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                      & KDLEN,KDBDY,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,&
                      & IPNLV,YGP5%TF,YGP5%QF,&
                      & YGP5%CLWF, YGP5%CIWF,YGP5%CSWF,YGP5%CRWF,YGP5%CGWF,&
       &  YGP5%GEOPF,IDF,ZXPP_2D)

      ZRHMIN=-0.2_JPRB
      ZRHMAX=1.2_JPRB
      DO JPROF = 1, KHORIZ
        CALL GPRH(.TRUE.,KDLEN,1,KDLEN,NFLEVG,ZRHMAX,ZRHMIN,&
         & YGP5%QF(1:KDLEN,1:NFLEVG,JPROF),YGP5%TF(1:KDLEN,1:NFLEVG,JPROF),&
         & YGP5%PXP(1:KDLEN,1:NFLEVG,2,JPROF),ZPES(1:KDLEN,1:NFLEVG,JPROF),&
         & ZPRH(1:KDLEN,1:NFLEVG,JPROF))
      ENDDO
      CALL INV_REFL1DSTAT(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                        & KDLEN,KDBDY,KDLEN,KHORIZ,IMXCOUNT,ICOUNT,&
       & IPNLV,YGP5%TF,ZPRH(1:KDLEN,1:NFLEVG,1:KHORIZ),ZXPP_2D,YGP5%GEOPF,YGP5%PRESF,IDF)
      DEALLOCATE(ZXPP_2D)

    ENDIF ! condition on khoriz

  ENDIF ! condition on imxcount
ENDIF
!*
!     ------------------------------------------------------------------
!*
!        5.       Preparation for radiances
!                 -------------------------

!*          5.1   Prepare model fields

IF(LL_RAD_OP) THEN
  ALLOCATE(ZPS5(KDLEN))
  ZTS5_UPDATED=YGP5%TS(:,IH)
  ZO3F_UPDATED=YGP5%O3F
  CALL HRADP_ML(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
              & 1,KDLEN,IOBSTYPE,IGRP,ZNVANG,ZZEANG,ICOEF,&
              & YGP5%PRESF(:,:,IH),YGP5%PRESH(:,:,IH),YGP5%TF(:,:,IH),ZQN(:,:,IH),&
    & YGP5%LS(:,IH),YGP5%CI(:,IH),ZPS5,ZTS5_UPDATED,ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5,ZO3F_UPDATED(:,:,IH))
  ALLOCATE(ZTAU(KDLEN,IMXBDY,NFLEVG+1))
  ALLOCATE(ZRADCLDLEV(KDLEN,IMXBDY,NFLEVG+1))
ENDIF

!*          5.2   1D-Var for TOVS (obsolete)

!*          5.3    SSMI 1DVAR (obsolete)

!*          5.4    Rad-1C preparations
!*          5.4.1 Fill the input arrays with model values
!*          5.4.2 Estimate (and load into obs. array) bias/sdev 

IF(LL_RAD_OP) THEN

  OBS_LOOP_1C_A: DO JOBS= 1, KDLEN

    CALL RAD1COBE(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                & JOBS,ISENSOR)  
    IF( .NOT. LVARBC )THEN
      CALL ABOR1('HRETR: H&K-bias correction has been removed from IFS') 
    ENDIF
    ZAZIANG(JOBS)    = SATHDR%DATA(JOBS,SATHDR%AZIMUTH_AT_SAT)! Satellite azimuth angle, for some
    ZSOLZENANG(JOBS) = SATHDR%DATA(JOBS,SATHDR%SOLAR_ZENITH_AT_SAT)! Solar zenith angle, always filled
    ZSOLAZIANG(JOBS) = SATHDR%DATA(JOBS,SATHDR%SOLAR_AZIMUTH_AT_SAT)! Solar azimuth angle, always filled
    IOBTIME = ROBHDR%DATA(JOBS,ROBHDR%TIME_AT_HDR)
    ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB&
     &             + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 

  ENDDO OBS_LOOP_1C_A

!*          5.4.3 Variational bias correction

  ALLOCATE(ZVPOBS(KDLEN,IMXBDY))
  ZVPOBS(:,:)=RMDI

  IF (LVARBC) THEN

    ALLOCATE(IXVARBC(KDLEN,IMXBDY))
    ALLOCATE(ZXPRED(0:YDVARBC%MXNPRED,KDLEN))

    IXVARBC   (:,:)=NMDI
    ZXPRED    (:,:)=RMDI
    DO JBODY=1,KDBDY
      DO JOBS = 1,YGP5%NDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE 
        IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1
        IXVARBC(JOBS,JBODY)=ROBODY%DATA(IBODY,ROBODY%VARBC_IX_AT_BODY)
      ENDDO
    ENDDO

    ! Set up and fill special VarBC predictors
    CALL YLVARBC_EXTRA_PRED%SETUP(YGP5%NDLEN,(/YLVARBC_EXTRA_PRED%NVANG,YLVARBC_EXTRA_PRED%SOLZEANG/))
    YLVARBC_EXTRA_PRED%VALUE(:,1)=ZNVANG
    YLVARBC_EXTRA_PRED%VALUE(:,2)=ZSOLZENANG

    CALL YDVARBC%PREDICTORS(YGP5, IDATOB, ITIMOB, ZLAT, ZLON, ZXPRED, YLVARBC_EXTRA_PRED, LD_MWAVE=.FALSE.)

    CALL YDVARBC%BIAS (IXVARBC, IMXBDY, ICMBDY, YGP5%NDLEN, ZXPRED, ZBIAS_PREVIEW, ZBODYPRED)

    ! Both of the following stupid things are required for reproducing old code but must be removed
    ! eventually (AJGDB):

    ! A stupid and pointless thing, but required for complete reproducibility with old code (AJGDB):
    DO JBODY=1,KDBDY
      DO JOBS = 1,YGP5%NDLEN
        IF(JBODY > ICMBDY(JOBS)) CYCLE 
        IBODY = ROBODY%MLNKH2B(JOBS) + JBODY - 1

        ! Set channel 20 HIRS bias correction to RMDI
        IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) THEN 
          ZBIAS_PREVIEW(JOBS,JBODY) = RMDI
        ENDIF

      ENDDO
    ENDDO

    ! Another stupid thing, again to reproduce old code, as this affects hop and hdepart too (AJGBD):
    ! Basically, the bias preview created here is in some cases USED via the ODB in hop and hdepart later! 
    IF (.NOT. LMONITOR_OBSTATFC) THEN
      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)
        JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
        IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT .AND. ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) /= RMDI) THEN ! Radiance datum
          ICOUNT(JOBS) = ICOUNT(JOBS) + 1
          ROBODY%DATA(IBODY,ROBODY%BIASCORR_AT_BODY)              = ZBIAS_PREVIEW(JOBS,ICOUNT(JOBS))
        ENDIF
      ENDDO
    ENDIF

  ENDIF


!*          5.4.4 Estimate (and load into obs. array) surface emissivity values

  OBS_LOOP_1C_B: DO JOBS= 1, KDLEN
    ZU10IN = YGP5%UF(JOBS,NFLEVG,IH)              ! 10m u-component
    ZV10IN = YGP5%VF(JOBS,NFLEVG,IH)              ! 10m v-component
    ZORIN  = YGP5%OROG(JOBS,IH)/RG                ! orography (in metres)
    ZWSIN  = YGP5%WS(JOBS,IH)*1000._JPRB          ! soil wetness
    ZSNIN  = YGP5%SN(JOBS,IH)*1000._JPRB          ! snow depth

    ISUR_M=0
    ZBATS_VEG=0

    IF (L_SCREEN_CALL) THEN

      CALL RAD1CEMIS(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                   & JOBS,ISENSOR,ZNVANG(JOBS),ZZEANG(JOBS),&
                   & YGP5%LS(JOBS,IH),ZTS5_UPDATED(JOBS),YGP5%CI(JOBS,IH),&
                   & ZSNIN,ZWSIN,ZLAT(JOBS),ZLON(JOBS),IFOVOB(JOBS),&
       & .FALSE.,ISUR_M,ZBATS_VEG)
    ENDIF

!*          5.4.5 Load into obs. array other variables for feedback
    SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(1)) = ZTS5_UPDATED(JOBS)
    SATHDR%DATA(JOBS,SATHDR%SURFACE_CLASS_AT_MODSURF) = ISUR_M 
    SATHDR%DATA(JOBS,SATHDR%T2M_AT_MODSURF) = ZT2M_TOVS5(JOBS)

!*          5.4.6 REJECT BAD AQUA OBSERVATIONS: IF BAD ZENITH ANGLE REJECT ALL AMSUA CHANNELS

    IF((ISENSOR == INST_ID_AMSUA) .AND. (ISERIES==PLATFORM_ID_EOS)) THEN

      ZSWATH_WIDTH_AMSUA=48.333333_JPRB*RADIANS
      ZFOV_SPACING_AMSUA=3.333333_JPRB*RADIANS
      ZANG_SCAN_AMSUA=-ZSWATH_WIDTH_AMSUA+(IFOVOB(JOBS)-1)*ZFOV_SPACING_AMSUA

      ZANG_ZENI_AMSUA = ABS(ASIN( SIN(ZANG_SCAN_AMSUA) *(RA+ZHSAT_AQUA)/RA))*RDEGREES

      IF(ABS(ZZEANG(JOBS)-ZANG_ZENI_AMSUA) > 5) THEN  
        DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
          IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
          ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)=RMDI 
          ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
          ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%DATUM_REDUNDANT)
        ENDDO
      ENDIF
    ENDIF

!*          5.4.7 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMI,AMSRE,TMI (Removed)

!*          5.4.8 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMIS (Removed)

!*          5.4.9 REJECT SEVIRI DATA CONSIDERING CLOUD PRODUCTS FROM CMS

    IF( ISENSOR == MSENSOR_MSG_HR ) THEN

      ICLDTYPE   = INT(SATHDR%DATA(JOBS,SATHDR%CLDNE_1_AT_RADIANCE))   ! Cld type as computed by CMS
      ICLDTYPEQF = INT(SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE))
      ICLDTYPEQF = IBITS(ICLDTYPEQF,7,2)                   ! Quality of the processing

      DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
        IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
        ICHAN=NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                ! Channel number

        IF( ICLDTYPEQF /= 1 .OR.&
         & ((ICHAN == 2 .OR. ICHAN == 3) .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR.&
         & ICLDTYPE >= 9)) .OR.&
         & ((ICHAN == 1 .OR. ICHAN == 4 .OR. ICHAN == 5 .OR. ICHAN == 6 .OR. ICHAN == 7 .OR. ICHAN == 8).AND.&
         &  (ICLDTYPE /= 1 .AND. ICLDTYPE /= 2))) THEN

          ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
          ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%DATUM_REDUNDANT)
        ENDIF

      ENDDO
    ENDIF

!*          5.4.10 REJECT SEVIRI CSR DATA CONSIDERING PERCENTAGE OF CLEAR AIR

    IF( LMFSCREEN .AND. (ISENSOR == INST_ID_SEVIRI) ) THEN

      DO JBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1
        IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
        ZCLEAR   = ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_2_AT_BODY)
        IF (ZCLEAR < 70.) THEN
          ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
          ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%DATUM_REDUNDANT)
        ENDIF
      ENDDO
    ENDIF

  ENDDO OBS_LOOP_1C_B

!*          6.   Surface emissivity/skin temp. computation 

  IF (      LDYN_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR)&
   &   .OR. LATLAS_EMIS(ISENSOR).OR.&
   &   ((ISENSOR==INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
   & ((ISENSOR==INST_ID_IASI).AND.LCO2_DIAG_IASI) ) THEN

    ALLOCATE(ZTBCLR(KDLEN,IMXBDY))
    ALLOCATE(ZTBTOT(KDLEN,IMXBDY))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))
    ALLOCATE(ZVAROUT(KDLEN,IMXBDY,4))
    ALLOCATE(IC2I(KDLEN,SATGRP_TABLE(IGRP)%NRTCHANNELS)) 
    ALLOCATE(ZPEAKP(KDLEN,IMXBDY,2))
    ALLOCATE(IPEAKL(KDLEN,IMXBDY,2))
    ALLOCATE(ZTAUSFC(KDLEN,IMXBDY))

    ZPEAKP(:,:,:)=RMDI           
    IPEAKL(:,:,:)=RMDI           
    ZEM5(:,:)=1.0_JPRB
    ZVPOBS = RMDI
    IC2I   = RMDI
    ZOBS   = RMDI

    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN       ! Radiance datum
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        ZBIAS = ZBIAS_PREVIEW(JOBS,JBODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                   ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
          IF(((ISENSOR==INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
           &((ISENSOR==INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
            ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV-ZBIAS
          ELSE
            ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV
          ENDIF
          !emissivity atlas is passed for Tskin retrievals to RADTR()
          !through ZEM5. It was filled in RAD1CEMIS() subroutine.
          IF (YGP5%LS(JOBS,IH) >= RLSTH_EMIS) THEN
            !over land and land-sea mixture, initialize ZEM5 with
            !"dummy" emissivity. It will substitute missing atlas cases
            !for Tskin retrievals, but will be later replaced with
            !dynamic emissivies.
            IF (ISENSOR==MSENSOR_MSG_HR) THEN
              ! IR
              ZEM5(JOBS,ICOUNT(JOBS)) = 0.98_JPRB
            ELSE
              ! MW
            ZEM5(JOBS,ICOUNT(JOBS)) =&
             & 0.55_JPRB * (1.0_JPRB-YGP5%LS(JOBS,IH)) +&
             & 0.95_JPRB * YGP5%LS(JOBS,IH)
            ENDIF
          ELSE
            !over sea, set to "old" emissivity (i.e 2.0)
            ZEM5(JOBS,ICOUNT(JOBS))=SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)
          ENDIF
          IF( YGP5%LS(JOBS,IH) > RLSTH_ATLAS ) THEN
            ZATLAS_EMIS = SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY)
            IF (ZATLAS_EMIS>0.1_JPRB .AND. ZATLAS_EMIS<=1.0_JPRB) THEN
              !use sensible atlas values for Tskin retrievals,
              ZEM5(JOBS,ICOUNT(JOBS)) = ZATLAS_EMIS
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO

    !At this point, ZEM5 contains:
    !  * 2.0 for land<0.01
    !  * "dummy" emissivity for 0.01<=land<0.8
    !  * atlas (if available) for land<=0.8, dummy emis. otherwise


!*          6.2   Interface to the actual radiation code : RTTOV-9
!*                + CO2 slicing

    IF (.NOT.LECMWF) THEN
      YGP5%CCF(:,:,IH)  = 0.0_JPRB
      YGP5%CLWF(:,:,IH) = 0.0_JPRB
      YGP5%CIWF(:,:,IH) = 0.0_JPRB
    ENDIF

    CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,IMXBDY,ICOUNT,&
      & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS,&
      & SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM,&
      & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
      & YGP5, ZQN(:,:,IH),ZO3F_UPDATED(:,:,IH),&
      & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
      & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5,&
      & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV,&
      & POBS=ZOBS, PTAUSFC=ZTAUSFC, PVAROUT=ZVAROUT)

    IF ((LCO2_DIAG_AIRS.AND.(ISENSOR == INST_ID_AIRS)).OR.&
     & (LCO2_DIAG_IASI.AND.(ISENSOR == INST_ID_IASI))) THEN
      ZEFF_PTOP(:,3)=ZCTOP_TOVS5
      ZEFF_NE(:,3)=  ZCAMT_TOVS5
    ENDIF

!*          7.2.8 Estimation of Jacobian peak level

    IF (LECMWF) THEN
      DO JOBS = 1,KDLEN
        CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),NFLEVG,&
         & ZTAU(JOBS,:,1:NFLEVG),&
         & YGP5%PRESF(JOBS,:,IH), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )

      ENDDO
      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)
        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN             ! Radiance datum
          ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1

            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),1)                                   
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),1)
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
          ENDIF
        ENDIF
      ENDDO
    ENDIF

    IF (      LDYN_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR)&
     &   .OR. LATLAS_EMIS(ISENSOR)) THEN

      ! Available emissivities at this point:
      !   * FASTEM for land<0.01 and seaice<0.5 in ZVAROUT(3,:)
      !   * Kelly&Bauer emissivity over seaice>0.5 (in emis_rtin@radiance_body)
      !   * dynamic emissivity (or RMDI in some cases!) everywhere - ZVAROUT(2,:)
      !   * atlas in SATBODY%DATA(:,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) for land > 0.8, RMDI otherwise

!*          6.3   Update emissivities

      ! First pass through data:
      !  * map channel numbers (ICHAN) to the ZVAROUT array indexes (IC2I)
      !    (ZVAROUT array contains retrieved emissivities but only for non-missing
      !    channels, therefore channel number cannot be used as an index)
      !  * check if atlas emissivity is available for QC channel.

      IC2I(:,:) = -1

      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)
        IF (ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY)==VARNO%RAWBT) THEN             ! Radiance datum
          ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
          ZOBSV = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
          IF (ZOBSV /= RMDI) THEN
            ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data
            IC2I(JOBS,ICHAN) = ICOUNT(JOBS)
          ENDIF
        ENDIF
      ENDDO

      ! second pass: assign emissivity for each radiance datum

      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)

        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN            ! Radiance datum
          ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                   ! Chan number from body
          ZOBSV = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)

          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data

          ! Store atmospheric transmissivity
            SATBODY%DATA(IBODY,SATBODY%TAUSFC_AT_RADIANCE_BODY)=ZTAUSFC(JOBS,ICOUNT(JOBS)) !* atmospheric transmissivity

            IF (YGP5%LS(JOBS,IH) >= RLSTH_EMIS .AND. YGP5%CI(JOBS,IH) < YGP5%LS(JOBS,IH)) THEN ! land/coast

              ! get dummy emissivity
              IF (ISENSOR == MSENSOR_MSG_HR) THEN
                ! IR
                ZDUMMY_EMIS = 0.98_JPRB
              ELSE
                ! MW
                ZDUMMY_EMIS = 0.55_JPRB * (1.0_JPRB-YGP5%LS(JOBS,IH)) + 0.95_JPRB * YGP5%LS(JOBS,IH)
              ENDIF

              ! get atlas emissivity, but only for land fraction > 0.8
              ZATLAS_EMIS = RMDI
              IF (YGP5%LS(JOBS,IH) > RLSTH_ATLAS) THEN
                ZATLAS_EMIS = SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY)   ! can be RMDI
              ENDIF

              ! get dynamic emissivity
              ZEMIS_NEW = RMDI
              IEMIS_CHAN = MEMIS_CHAN(ISENSOR,ICHAN)
              IF (IEMIS_CHAN >= 1 .AND. IEMIS_CHAN <= SATGRP_TABLE(IGRP)%NRTCHANNELS) THEN
                IF (IC2I(JOBS,IEMIS_CHAN) >= 1) THEN
                  ZEMIS_NEW = ZVAROUT(JOBS,IC2I(JOBS,IEMIS_CHAN),2) !can be RMDI
                ENDIF
              ENDIF

              ! Dynamic emissivity option:
              ! emis_rtin@radiance_body (which is filled with K&B emissivities
              ! at this point) will be filled either with dynamic emissivity (if
              ! sensible) or atlas (if sensible) or "dummy" emissivity 
              ! as a last resort.

              IF (LDYN_EMIS(ISENSOR)) THEN

                IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB&
                 & .AND. ICHAN/=IEMIS_CHAN) THEN
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW
                  ! If atlas available - use it to check dynamic emissivity
                  IF (LCHECK_DYNEMIS .AND.&
                     & ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                    IF (ABS(ZEMIS_NEW-ZATLAS_EMIS) > 0.2_JPRB) THEN
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
                    ENDIF
                  ENDIF
                ELSEIF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
                ELSE
                  !both atlas and dyn. emissivity is missing -
                  !use "dummy" emissivity                
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  = ZDUMMY_EMIS
                ENDIF


              ! Atlas or dynamic skin temperature option:
              ! emis_rtin@radiance_body (filled with K&B emissivities
              ! at this point) will be filled either with atlas emissivity (if
              ! sensible), dynamic emissivity (if sensible) or "dummy" emissivity
              ! as a last resort.

              ELSE

                IF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                  !use atlas where available (never available for 0.01<land<0.8)
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZATLAS_EMIS
                ELSEIF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB ) THEN
                  !use dyn.emis. for missing atlas (in particular for 0.01<land<0.8)
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW
                ELSE
                  !atlas and dynamic emissivities are missing, use "dummy" emissivity
                  SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  = ZDUMMY_EMIS
                ENDIF

              ENDIF

              ! If both dynamic emissivity and atlas are missing reject surface
              ! sensitive channels
              IF ((LDYN_EMIS(ISENSOR) .OR. LATLAS_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR))&
                    &.AND. .NOT.(&
                    &(ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) .OR.&
                    &   (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB))) THEN

                IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7)&
                 & .OR. ISENSOR==INST_ID_AMSUB&
                 & .OR. ISENSOR==INST_ID_MHS&
                 & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16))&
                 & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8))&
                 & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

                      ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                        & ND1EVENT%BAD_EMISSIVITY)
                      ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
 &  = ZCHSTAT_REJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                ENDIF
              ENDIF
          
            !  Dynamic emissivity option for sea ice
            ELSEIF ((ZTS5_UPDATED(JOBS) < RTSTH_ICE .OR. YGP5%CI(JOBS,IH) >= RISTH)&
              & .AND. LDYN_EMIS(ISENSOR)&
              & .AND. LDYN_ICE(ISENSOR)) THEN

              ! get dummy emissivity
              ZDUMMY_EMIS = 0.8_JPRB
              ZEMIS_NEW = RMDI
              IEMIS_CHAN = MEMIS_CHAN_ICE(ISENSOR,ICHAN)

              IF (      IEMIS_CHAN >= 1&
               &  .AND. IEMIS_CHAN <= SATGRP_TABLE(IGRP)%NRTCHANNELS ) THEN
                IF (IC2I(JOBS,IEMIS_CHAN) >= 1) THEN
                  ZEMIS_NEW = ZVAROUT(JOBS,IC2I(JOBS,IEMIS_CHAN),2) !can be RMDI
                ENDIF
              ENDIF

              IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) THEN

                ! Fill emis_rtin@radiance_body wihh dynamic emissivity
                SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW

                ! Apply instrument specific corrections :

                !AMSU-B and MHS : Correction based on the 150Ghz Tb
                IF (ANY(ISENSOR==(/INST_ID_AMSUB,INST_ID_MHS/))) THEN   
                  IF (IC2I(JOBS,2)>=1 .AND. IC2I(JOBS,1)>=1) THEN
                    ! in this case IC2I(JOBS,1)=1 and IC2I(JOBS,2)=2
                    ZDIFF_AMB = (ZOBS(JOBS,2)-ZOBS(JOBS,1)) / ZTS5_UPDATED(JOBS)

                    IF(IEMIS_CHAN == 2)THEN                      
                      ! correction for ch1 only, if correction is sensible
                      IF(ICHAN==1) THEN
                        ZEMIS_NEW2 = RMDI
                        IF (ZDIFF_AMB > 0) THEN
                          ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.01_JPRB
                        ELSE
                          ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.02_JPRB
                        ENDIF
                        IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                          SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                        ENDIF
                      ENDIF
                    ELSEIF (IEMIS_CHAN == 1)THEN          
                      ! correction for ch2-5, if correction is sensible
                      IF(ICHAN>1) THEN
                        IF (ZDIFF_AMB > 0) THEN
                          ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.01_JPRB
                        ELSE
                          ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                        ENDIF
                        IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                          SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  
                ! ATMS : Correction based on the 165Ghz Tb. only for 89-183 GHz channels 
                ELSEIF (ISENSOR==INST_ID_ATMS .AND. ICHAN >= 16) THEN
                  IF (IC2I(JOBS,16) >= 1 .AND. IC2I(JOBS,17) >= 1) THEN
                    ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,17))-ZOBS(JOBS,IC2I(JOBS,16)))&
                    &           / ZTS5_UPDATED(JOBS)

                    IF(IEMIS_CHAN == 17)THEN                      
                      ! correction for ch16 only, if correction is sensible
                      IF(ICHAN==16) THEN
                        ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.01_JPRB
                        IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                          SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                ENDIF
              ENDIF
                    ELSEIF (IEMIS_CHAN == 16)THEN          
                      ! correction for ch17-22, if correction is sensible
                      IF(ICHAN>16) THEN
                        IF (ZDIFF_AMB > 0) THEN
                          ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.01_JPRB
                        ELSE
                          ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                        ENDIF
                        IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                          SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                        ENDIF
                      ENDIF  
                    ENDIF
                  ENDIF
                 
                ! SSMI/S : Correction based on the 150Ghz Tb. only for channel
                ! in H2O band (i.e channels 8,9,10,11)
                ELSEIF (ISENSOR==INST_ID_SSMIS .AND. ICHAN >= 8 .AND. ICHAN <= 11) THEN
                  IF (IC2I(JOBS,8) >= 1 .AND. IC2I(JOBS,18) >= 1) THEN
                    ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,8))-ZOBS(JOBS,IC2I(JOBS,18)))&
                    &           / ZTS5_UPDATED(JOBS)
                    IF (ZDIFF_AMB > 0) THEN
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                    ELSE
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.04_JPRB
                    ENDIF
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      ! take dynamic emissivities 
                      SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) = ZEMIS_NEW2
                    ENDIF
                  ENDIF

                ENDIF

              ELSE ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)

                ! If dynamic emissivity is missing reject surface sensitive channels
                IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7)&
                 & .OR. ISENSOR==INST_ID_AMSUB&
                 & .OR. ISENSOR==INST_ID_MHS&
                 & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16))&
                 & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8))&
                 & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

                  ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%BAD_EMISSIVITY)
                  ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                ENDIF

              ENDIF ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)
  
            ENDIF ! end of emissivity retrieval over sea-ice
  
            ! In any case, store results in the ODB
  
            SATBODY%DATA(IBODY,SATBODY%EMIS_RETR_AT_RADIANCE_BODY)=ZVAROUT(JOBS,ICOUNT(JOBS),2) !* dynamic emis
            IF (SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) /= RMDI .OR.&
                           &              SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY) > 1.5_JPRB) THEN
              !store retrieved skin temperature for non-missing atlas cases and over sea
              SATBODY%DATA(IBODY,SATBODY%SKINTEMP_RETR_AT_RADIANCE_BODY)=ZVAROUT(JOBS,ICOUNT(JOBS),1)
            ELSE
              !discard skin temperature retrieved with "dummy" emissivity
              SATBODY%DATA(IBODY,SATBODY%SKINTEMP_RETR_AT_RADIANCE_BODY)=RMDI
            ENDIF

              ! update skin temperature for the dynamic skin temperature
              ! option for non-missing atlas cases over land>0.8

            IF (LDYN_TSKIN(ISENSOR)) THEN
              ITSKIN_CHAN=MTSKIN_CHAN(ISENSOR)
              IF (ICHAN==ITSKIN_CHAN) THEN
                IF (YGP5%LS(JOBS,IH)>RLSTH_ATLAS) THEN
                  IF (SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) > 0.01_JPRB&
                  & .AND. SATBODY%DATA(IBODY,SATBODY%EMIS_ATLAS_AT_RADIANCE_BODY) <= 1.0_JPRB) THEN
                    IF (IC2I(JOBS,ITSKIN_CHAN)<1 .OR. IC2I(JOBS,ITSKIN_CHAN)>IMXBDY) THEN
                      CALL ABOR1('HRETR: Invalid array index')
                    ENDIF
                    ZSKIN_NEW(1) = ZVAROUT(JOBS,IC2I(JOBS,ITSKIN_CHAN),1)
                    IF ((ZSKIN_NEW(1) > 90.0_JPRB).AND.(ZSKIN_NEW(1) < 360.0_JPRB)) THEN
                      SATHDR%DATA(JOBS,SATHDR%SKINTEMP_AT_RADIANCE(1)) = ZSKIN_NEW(1)
                    ENDIF
                  ENDIF
                ENDIF
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDIF


    IF (ALLOCATED(ZEM5)) DEALLOCATE(ZEM5)
    IF (ALLOCATED(ZTBCLR)) DEALLOCATE(ZTBCLR)
    IF (ALLOCATED(ZTBTOT)) DEALLOCATE(ZTBTOT)
    IF (ALLOCATED(ZOBS)) DEALLOCATE(ZOBS)
    IF (ALLOCATED(ZVAROUT)) DEALLOCATE(ZVAROUT)
    IF (ALLOCATED(IC2I)) DEALLOCATE(IC2I)
    IF(ALLOCATED(ZPEAKP))DEALLOCATE(ZPEAKP)
    IF(ALLOCATED(IPEAKL))DEALLOCATE(IPEAKL)
    IF (ALLOCATED(ZTAUSFC)) DEALLOCATE(ZTAUSFC)

  ENDIF ! IF (amsua, amsub, mhs, ssmi, ...) THEN ...

!*          7.     Cloudy radiance computation (1c TOVS and ATOVS only)



  IF (LRTCALC_HRETR(ISENSOR)) THEN

!*          7.1    Various preparations

    ALLOCATE(ZTBCLR(KDLEN,IMXBDY))
    ALLOCATE(ZTBTOT(KDLEN,IMXBDY))
    ALLOCATE(ZCLDLEV(KDLEN,IMXBDY))
    ALLOCATE(ZEM5(KDLEN,IMXBDY))
    ALLOCATE(ZOBSC(KDLEN,IMXBDY))

    ALLOCATE(ICLDFLG(KDLEN,IMXBDY))
    ALLOCATE(ZOBS(KDLEN,IMXBDY))
    ALLOCATE(ZTAUSFC(KDLEN,IMXBDY))
    ALLOCATE(ZPEAKP(KDLEN,IMXBDY,2))
    ALLOCATE(IPEAKL(KDLEN,IMXBDY,2))

    ALLOCATE(IMAGER_CLOUD_FLAG(KDLEN))

    IF (ISENSOR==INST_ID_IASI) THEN    ! Preparing imager cloud detection

      ISENSOR_IMAGER=INST_ID_AVHRR
      I_IMAGER_CHANS=MSENSOR_CHANCOUNT(ISENSOR_IMAGER)
      I_IMAGER_CLUSTERS=7

      ICOUNT_IMAGER(:)=I_IMAGER_CHANS

      ALLOCATE(ZVPOBS_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZEM5_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZTBCLR_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZTBTOT_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(Z_IMAGER_CL_FRACTION(KDLEN,I_IMAGER_CLUSTERS))
      ALLOCATE(Z_IMAGER_CL_MEAN(KDLEN,I_IMAGER_CHANS,I_IMAGER_CLUSTERS))
      ALLOCATE(Z_IMAGER_OV_STDDEV(KDLEN,I_IMAGER_CHANS))

      DO IBODY=1,I_IMAGER_CHANS
        ZVPOBS_IMAGER(:,IBODY)=IBODY
      ENDDO

      ZEM5_IMAGER(:,:)=0.0
      ZTBCLR_IMAGER=RMDI
      ZTBTOT_IMAGER=RMDI
      Z_IMAGER_CL_FRACTION=RMDI
      Z_IMAGER_CL_MEAN=RMDI
      Z_IMAGER_OV_STDDEV=RMDI

    ENDIF


    ZPEAKP(:,:,:)=RMDI           
    IPEAKL(:,:,:)=RMDI           
    ZEM5(:,:)=1.0_JPRB
    ZVPOBS = RMDI
    ZOBS   = RMDI
    ZOBSC  = RMDI
    ZTBCLR = RMDI
    ZTBTOT = RMDI
    ZCLDLEV= RMDI
    ZTAUSFC  = RMDI
    ICLDFLG= 0

    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)

      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN       ! Radiance datum
        IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
          ZEM5  (JOBS,ICOUNT(JOBS))=SATBODY%DATA(IBODY,SATBODY%EMIS_RTIN_AT_RADIANCE_BODY)  ! Emissivity
          ZBIAS                    =ZBIAS_PREVIEW(JOBS,JBODY)
          ZOBS  (JOBS,ICOUNT(JOBS))=ZOBSV
          ZOBSC (JOBS,ICOUNT(JOBS))=ZOBSV-ZBIAS

!* to avoid mismatch between preset emissivities and land/sea flag b/w loops
          IF (ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB .AND. YGP5%LS(JOBS,IH) >= 0.01_JPRB) THEN
            ZEM5(JOBS,ICOUNT(JOBS))=1.0_JPRB
            ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)=999.0_JPRB
          ENDIF
        ENDIF
      ENDIF
    ENDDO


!*          7.2.1  Interface to the actual radiation code : RTTOV

    IF (.NOT.LECMWF) THEN
      YGP5%CCF(:,:,IH)  = 0.0_JPRB
      YGP5%CLWF(:,:,IH) = 0.0_JPRB
      YGP5%CIWF(:,:,IH) = 0.0_JPRB
    ENDIF

    CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,IMXBDY,ICOUNT,&
      & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS,&
      & SATGRP_TABLE(IGRP)%CLD_RTCALC_SCREEN,&
      & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
      & YGP5, ZQN(:,:,IH),ZO3F_UPDATED(:,:,IH),&
      & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
      & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5,&
      & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV,&
      & PCLDLEV=ZCLDLEV, PTAUSFC=ZTAUSFC)

    IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN   ! Forward modelling of collocated imager data

      ALLOCATE(ZTAU_IMAGER(KDLEN,I_IMAGER_CHANS,NFLEVG+1))
      ALLOCATE(ZRADCLDLEV_IMAGER(KDLEN,I_IMAGER_CHANS,NFLEVG+1))

      CALL RADTR_ML(ICOEF_COLLOC,ISENSOR_IMAGER,KDLEN,&
        & I_IMAGER_CHANS,ICOUNT_IMAGER,&
        & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS_IMAGER,&
        & .FALSE.,&! There is no AVHRR complex cloud at the moment
        & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,&
        & YGP5, ZQN(:,:,IH), ZO3F_UPDATED(:,:,IH),&
        & ZPS5,ZTS5_UPDATED(:),ZT2M_TOVS5,ZQ2M_TOVS5,&
        & ZCTOP_TOVS5,ZCAMT_TOVS5,ZEM5_IMAGER,&
        & ZTBCLR_IMAGER, ZTBTOT_IMAGER, ZTAU_IMAGER, ZRADCLDLEV_IMAGER)

    ENDIF

!*          7.2.8 Estimation of Jacobian peak level 

    IF(LECMWF)THEN
    IF(    .TRUE.&
!!$     &  ISENSOR == INST_ID_AIRS  .OR. & 
!!$     &  ISENSOR == INST_ID_IASI  .OR. & 
!!$     &  ISENSOR == INST_ID_CRIS  .OR. & 
!!$     &  ISENSOR == INST_ID_AMSUA .OR. & 
!!$     &  ISENSOR == INST_ID_AMSUB .OR. & 
!!$     &  ISENSOR == INST_ID_MVIRI  .OR. & 
!!$     &  ISENSOR == INST_ID_SEVIRI  .OR. & 
!!$     &  ISENSOR == INST_ID_GOESIM  .OR. & 
!!$     &  ISENSOR == INST_ID_MTSATIM  .OR. & 
!!$     &  ISENSOR == INST_ID_MHS   .OR. & 
!!$     &  ISENSOR == INST_ID_HIRS       & 
     &                                 ) THEN
      DO JOBS = 1,KDLEN
        CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),NFLEVG,&
         & ZTAU(JOBS,:,1:NFLEVG),&
         & YGP5%PRESF(JOBS,:,IH), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )
      ENDDO

      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)
        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN             ! Radiance datum
          ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1

            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),1)
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_PEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),1)
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAK_AT_BODY)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
            SATBODY%DATA(IBODY,SATBODY%JACOBIAN_HPEAKL_AT_BODY)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
          ENDIF
        ENDIF
      ENDDO
    ENDIF
    ENDIF


!*          7.2.3 AIRS cloud detection using band-ranked channels 

    IF ((ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. ISENSOR == INST_ID_CRIS) ) THEN 
      DO JOBS = 1,KDLEN

        IMINLEV(:) = MAXLOC( YGP5%PRESF(JOBS,:,IH) ,&
          & MASK =  (YGP5%PRESF(JOBS,:,IH)/100.0_JPRB < 200._JPRB) )
        IF (ANY(YGP5%PRESF(JOBS,:,IH)/100.0_JPRB > 900._JPRB)) THEN
          IMAXLEV(:) = MINLOC( YGP5%PRESF(JOBS,:,IH) ,&
            & MASK =  (YGP5%PRESF(JOBS,:,IH)/100.0_JPRB > 900._JPRB) )
        ELSE
          IMAXLEV(1) = NFLEVG+1
        ENDIF

        IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN

          Z_IMAGER_CL_FRACTION(JOBS,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_FRACTION(JOBS,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_FRAC_CL7_AT_COLLOCATED_IMAGER_INFORMATION)

          Z_IMAGER_CL_MEAN(JOBS,2,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,2,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR1_CL7_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,1) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL1_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL2_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL3_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,4) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL4_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,5) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL5_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,6) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL6_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_CL_MEAN(JOBS,3,7) = SATHDR%DATA(JOBS,SATHDR%AVHRR_M_IR2_CL7_AT_COLLOCATED_IMAGER_INFORMATION)

          Z_IMAGER_OV_STDDEV(JOBS,2) = SATHDR%DATA(JOBS,SATHDR%AVHRR_STDDEV_IR_AT_COLLOCATED_IMAGER_INFORMATION)
          Z_IMAGER_OV_STDDEV(JOBS,3) = SATHDR%DATA(JOBS,SATHDR%AVHRR_STDDEV_IR2_AT_COLLOCATED_IMAGER_INFORMATION)

          CALL IMAGER_CLOUD_DETECT( ISENSOR,&
               & I_IMAGER_CHANS,&
               & I_IMAGER_CLUSTERS,&
               & IMAGER_CLOUD_FLAG(JOBS),&
               & Z_IMAGER_CL_FRACTION(JOBS,:),&
               & Z_IMAGER_CL_MEAN(JOBS,:,:),&
               & Z_IMAGER_OV_STDDEV(JOBS,:),&
               & ZTBCLR_IMAGER(JOBS,:) )

        ELSE

          IMAGER_CLOUD_FLAG(JOBS)=0_JPIM

        ENDIF

        CALL CLOUD_DETECT(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),&
         & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),&
         & ZCLDLEV(JOBS,:),ICLDFLG(JOBS,:),IMINLEV(1), IMAXLEV(1),&
         & IMAGER_CLOUD_FLAG(JOBS))
      ENDDO
    ENDIF
    IF(((ISENSOR == INST_ID_AIRS) .AND. LCO2_DIAG_AIRS).OR.&
     &((ISENSOR == INST_ID_IASI) .AND. LCO2_DIAG_IASI)) THEN
      SELECT CASE (ISENSOR)
      CASE (INST_ID_AIRS)
        ICHANSURF=787
      CASE (INST_ID_IASI)
        ICHANSURF=867
      END SELECT
      ICOUNT(:) = 0
      DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
        JOBS = ROBODY%MBODYJOBS(IBODY)
        IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN
          ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                    ! Chan number from body
          ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1
            IF ((ICHAN == ICHANSURF) .AND. (ICLDFLG(JOBS,ICOUNT(JOBS)) == 0)) THEN
              ZEFF_PTOP(JOBS,3) = 500._JPRB
              ZEFF_NE(JOBS,3) = 0._JPRB
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDIF

!*          7.2.5 HIRS cloud detection  

    IF (ISENSOR == INST_ID_HIRS .AND. .NOT. SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM) THEN
      LLP=.TRUE.

      DO JOBS = 1,KDLEN
        LLCHANMISS=.FALSE.
        DO ICHAN=1,15
          IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
        ENDDO
        IF(.NOT.LLCHANMISS)THEN
          CALL HIRS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),&
           &            YGP5%T0(JOBS,IH), ICLDFLG(JOBS,:))
        ELSEIF (LLP) THEN
          WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for HIRS cloud detect'
          LLP=.FALSE.
        ENDIF
      ENDDO
    ENDIF
!*          6.2.6 IRAS cloud detection

    IF (ISENSOR == INST_ID_IRAS) THEN
      LLP=.TRUE.
      DO JOBS = 1,KDLEN
        LLCHANMISS=.FALSE.
        DO ICHAN=1,15
          IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
        ENDDO
        IF(.NOT.LLCHANMISS)THEN
          CALL IRAS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),&
           &            YGP5%T0(JOBS,IH), ICLDFLG(JOBS,:))
        ELSEIF (LLP) THEN
          WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for IRAS cloud detect'
          LLP=.FALSE.
        ENDIF
      ENDDO
    ENDIF

!*          6.2.7 HIRS, AIRS and IASI cloud parameter estimation                        

    IF(LTOVSCV .AND. LCLDSINK) THEN
      IF (      ISENSOR == INST_ID_AIRS&
       &   .OR. ISENSOR == INST_ID_IASI&
       &   .OR. ISENSOR == INST_ID_CRIS&
       &   .OR. ISENSOR == INST_ID_HIRS&
       &   .OR. ISENSOR == INST_ID_IRAS&
       &   .OR. ISENSOR == INST_ID_SEVIRI   ) THEN
        DO JOBS = 1,KDLEN

          CALL CLOUD_ESTIMATE(YDDIMV,ISENSOR, IMXBDY,&
           & NINT(ZVPOBS(JOBS,:)),NFLEVG+1,&
           & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),ZRADCLDLEV(JOBS,:,:),&
           & YGP5%PRESF(JOBS,:,IH), ZEFF_PTOP(JOBS,2), ZEFF_NE(JOBS,2) )

!        reset dodgey cloud parameters to avoid their use in cloud analysis
          IF(        ZTS5_UPDATED(JOBS) <= 275.0_JPRB .OR.&
           &      YGP5%LS(JOBS,IH) >= 0.01_JPRB .OR.&
           &      ZEFF_PTOP(JOBS,2) > 900.0_JPRB .OR.&
           &      ZEFF_PTOP(JOBS,2) < 100.0_JPRB .OR.&
           &      ABS( ZEFF_PTOP(JOBS,2)-ZPS5(JOBS)/100.0_JPRB) < 100.0_JPRB .OR.&
           &      ZEFF_NE(JOBS,2) > 1.0_JPRB .OR.&
           &      ZEFF_NE(JOBS,2) < 0.0_JPRB) THEN
            ZEFF_NE(JOBS,2) = MIN (ZEFF_NE(JOBS,2),0.98_JPRB) !thus can't be overcast and used
          ENDIF

        ENDDO
      ENDIF

      IF (ISENSOR == INST_ID_SEVIRI) THEN
        DO JOBS = 1,KDLEN
          IF (ZEFF_NE(JOBS,2) > 0.99_JPRB .AND. ZEFF_NE(JOBS,2) <=1.0_JPRB ) THEN 
            SATHDR%DATA(JOBS, SATHDR%ASR_PCLOUDY_HIGH_AT_RADIANCE)=101
            ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR) = ZCHEV1( ROBHDR%DATA(JOBS,ROBHDR%REPORT_EVENT1_AT_HDR),&
 & NR1EVENT%OVERCAST_IR)
          ENDIF
        ENDDO
      ENDIF
    ENDIF

!*          7.3.1   Save departures to ODB

    ICOUNT(:) = 0
    DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - ROBODY%MLNKH2B(JOBS)
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) THEN             ! Radiance datum
        IF(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ICHAN = NINT(ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))                    ! Chan number from body
        ZOBSV=ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          ZBIAS=ZBIAS_PREVIEW(JOBS,JBODY)
          ZCLROER = ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT)                       ! original (clear-sky) observation error
          IF(ZBIAS /= RMDI) THEN
            IF(ZTBTOT(JOBS,ICOUNT(JOBS)) /= RMDI)&
              & SATBODY%DATA(IBODY,SATBODY%CLD_FG_DEPAR_AT_RADIANCE_BODY)=ZOBSV-ZTBTOT(JOBS,ICOUNT(JOBS))-ZBIAS
            IF(ZTBCLR(JOBS,ICOUNT(JOBS)) /= RMDI)&
              & SATBODY%DATA(IBODY,SATBODY%TBCLEAR_AT_RADIANCE_BODY)=ZTBCLR(JOBS,ICOUNT(JOBS))
            IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
             &  ISENSOR == INST_ID_CRIS ) THEN
              SATBODY%DATA(IBODY,SATBODY%RANK_CLD_AT_RADIANCE_BODY)=ZCLDLEV(JOBS,ICOUNT(JOBS))
            ENDIF

            IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
             &  ISENSOR == INST_ID_CRIS .OR.&
             &  ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS) THEN

              IF(LTOVSCV .AND. LCLDSINK) THEN
                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .AND. (ZEFF_NE(JOBS,2) <= 0.99_JPRB&
                 & .OR. (ISENSOR == INST_ID_AIRS .AND. ICHAN > 1000)&
                 & .OR. (ISENSOR == INST_ID_HIRS .AND. ICHAN > 8)&
                 & .OR. (ISENSOR == INST_ID_IASI .AND. ICHAN > 1000)&
                 & .OR. (ISENSOR == INST_ID_CRIS .AND. ICHAN > 560)&
                 & .OR. (ISENSOR == INST_ID_IRAS .AND. ( ICHAN > 9 .OR. ICHAN == 8 )) )) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
 &  = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%CONTAM_CLD_FLAG)
                  ENDIF
                ELSEIF(ICLDFLG(JOBS,ICOUNT(JOBS)) <= -1 .AND. (ZEFF_NE(JOBS,2) <= 0.99_JPRB&
                 & .OR. (ISENSOR == INST_ID_AIRS .AND. ICHAN > 1000)&
                 & .OR. (ISENSOR == INST_ID_IASI .AND. ICHAN > 1000)&
                 & .OR. (ISENSOR == INST_ID_CRIS .AND. ICHAN > 560)  )) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
 &  = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                     & ND1EVENT%CONTAM_AEROSOL_FLAG)
                  ENDIF
                ENDIF

              ELSEIF (ISENSOR == INST_ID_IASI .AND. SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM&
                     & .AND. LALLSKY_IASI_BACK(ICHAN)) THEN 

                ! AJGDB this needs to be merged with the above so cldsink & allsky channels are compatible

                ! IASI all-sky channels - currently incompatible with cloud sink variable (AJGDB why?)
                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1) THEN 

                  IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == 1)&! cloudy obs
                    & ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                    & ND1EVENT%CONTAM_CLD_FLAG)
                  
                  IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == -1)&! aerosol-affected obs
                    & ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                    & ND1EVENT%CONTAM_AEROSOL_FLAG)

                ENDIF

                ! Model cloud flag set to true when ZTBCLR - ZTBTOT greater than a chosen fraction of original obs error.
                ! Here fraction set to 0.04, chosen to make threshold equal to 0.08 K for humidity channels
                ! which seems to ensure similar amount of cloudy data as in observations
                LLMCLD = ZTBCLR(JOBS,ICOUNT(JOBS)) - ZTBTOT(JOBS,ICOUNT(JOBS)) > 0.04_JPRB*ZCLROER
                IF (LLMCLD) ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
                    & ND1EVENT%MODEL_CLD_FLAG)

                ! Symmetric obs error inflation: larger obs error for cloudy obs or cloudy modelobs
                IF ( ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 .OR. LLMCLD ) THEN

                  ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT) = 5.0_JPRB ! Obs error (see RAD1COBE)
                  ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = 5.0_JPRB ! Final error

                  ! VarQC
                  ! prior probabability of gross error set to 0.5 for cloudy model-obs in all-sky channels
                  !RAQC_RAD1C(MSENSOR_IASI,ICHAN)=0.50_JPRB 
                      
                ENDIF

              ELSE

                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 ) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
 &  = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%CONTAM_CLD_FLAG)
                  ENDIF
                ENDIF

                ! below addition to be considered, for consistency with all-sky route
                !IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 ) THEN
                !  IF (.NOT. LMONITOR_OBSTATFC) THEN
                !    ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                !    ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%CONTAM_AEROSOL_FLAG)
                !  ENDIF
                !ENDIF

              ENDIF                

                IF ((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) THEN
                  IF((ZEFF_NE(JOBS,3)<1._JPRB) .OR.&
                   & (ZEFF_PTOP(JOBS,3)<600_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>950_JPRB).OR.&
                   & (ZLS5(JOBS) >= 0.1_JPRB) .OR.&                            !land
                   & ((ZLS5(JOBS) < 0.1_JPRB).AND.(ZTS5(JOBS) < 275.))) THEN   !seaice
                   & (ZEFF_PTOP(JOBS,3)<600_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>950_JPRB)) THEN
                     ! Nothing, we are in the case we do not want to modify anything
                    SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE)= 500._JPRB
                    SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE)= 0._JPRB
                  ELSE
                    SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                    SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                    IF (ICHAN > 251) THEN
                      ! Nothing, we are in the case we do not want to modify anything
                    ELSE
                      IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                        ! White-list activation of cloud-affected radiance
                        ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA( &
                            & IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%ASSIM_CLD_FLAG)
                        ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_UNREJECT( &
                            & ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                      ENDIF       
                    ENDIF
                  ENDIF
                ENDIF

                IF ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI) THEN
                  IF (SATHDR%DATA(JOBS,SATHDR%CLDCOVER_AT_RADIANCE) < 100) THEN
                    ZEFF_PTOP(JOBS,3) = 500._JPRB
                    ZEFF_NE(JOBS,3) = 0._JPRB
                    SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                    SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                  ELSE
                    IF((ZEFF_NE(JOBS,3)<1._JPRB) .OR.&
                     & (ZEFF_PTOP(JOBS,3)<650_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>900_JPRB).OR.&
                     & (YGP5%LS(JOBS,IH) >= 0.1_JPRB) .OR.&! land
                     & ((YGP5%LS(JOBS,IH) < 0.1_JPRB).AND.(ZTS5_UPDATED(JOBS) < 275.))) THEN  ! sea ice
                      SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE)= 500._JPRB
                      SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE)= 0._JPRB
                    ELSE
                      SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                      SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                      IF (ICHAN >= 323) THEN
                        ! Nothing, we are in the case we do not want to modify anything
                      ELSE
                        IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                          ! White-list activation of cloud-affected radiance
                          ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) =&
                           & ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%ASSIM_CLD_FLAG)
                          ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY)&
 &  = ZCHSTAT_UNREJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF

              SATBODY%DATA(IBODY,SATBODY%TAUSFC_AT_RADIANCE_BODY)= ZTAUSFC(JOBS,ICOUNT(JOBS))
            ENDIF
          ENDIF

          IF(ISENSOR == INST_ID_SEVIRI ) THEN
            IF(LTOVSCV .AND. LCLDSINK) THEN
              IF ( ZEFF_NE(JOBS,2) <= 0.99_JPRB )THEN
                ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) = ROBODY%DATA(IBODY+1,ROBODY%OBSVALUE_AT_BODY) 
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO

! 2: effective cloud parameters from the 2D-cost function (HIRS/AIRS/IASI)

    IF(LTOVSCV .AND. LCLDSINK) THEN
      IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR.&
       & ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS .OR.&
       & ISENSOR == INST_ID_SEVIRI  .OR. ISENSOR == INST_ID_CRIS ) THEN
        DO JOBS = 1,KDLEN
          IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
            SATHDR%DATA(JOBS,SATHDR%CLDPTOP_1_AT_RADIANCE) = ZEFF_PTOP(JOBS,1)
            SATHDR%DATA(JOBS,SATHDR%CLDNE_1_AT_RADIANCE) = ZEFF_NE(JOBS,1)
            SATHDR%DATA(JOBS,SATHDR%CLDPTOP_2_AT_RADIANCE) = ZEFF_PTOP(JOBS,2)
            SATHDR%DATA(JOBS,SATHDR%CLDNE_2_AT_RADIANCE) = ZEFF_NE(JOBS,2)
            SATHDR%DATA(JOBS,SATHDR%CLDPTOP_3_AT_RADIANCE) = ZEFF_PTOP(JOBS,3)
            SATHDR%DATA(JOBS,SATHDR%CLDNE_3_AT_RADIANCE) = ZEFF_NE(JOBS,3)
          ENDIF
        ENDDO
      ENDIF
      IF (ISENSOR==INST_ID_IASI) THEN
        DO JOBS=1,KDLEN
          SATHDR%DATA(JOBS,SATHDR%AVHRR_FG_IR1_AT_COLLOCATED_IMAGER_INFORMATION)     = ZTBCLR_IMAGER(JOBS,2)
          SATHDR%DATA(JOBS,SATHDR%AVHRR_FG_IR2_AT_COLLOCATED_IMAGER_INFORMATION)     = ZTBCLR_IMAGER(JOBS,3)
          SATHDR%DATA(JOBS,SATHDR%AVHRR_CLOUD_FLAG_AT_COLLOCATED_IMAGER_INFORMATION) = IMAGER_CLOUD_FLAG(JOBS)
        ENDDO
      ENDIF
    ENDIF
    IF(((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
     & ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
      DO JOBS = 1,KDLEN
        IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
          SATHDR%DATA(JOBS,SATHDR%CLDPTOP_1_AT_RADIANCE) = ZEFF_PTOP(JOBS,1)
          SATHDR%DATA(JOBS,SATHDR%CLDNE_1_AT_RADIANCE) = ZEFF_NE(JOBS,1)
          SATHDR%DATA(JOBS,SATHDR%CLDPTOP_3_AT_RADIANCE) = ZEFF_PTOP(JOBS,3)
          SATHDR%DATA(JOBS,SATHDR%CLDNE_3_AT_RADIANCE) = ZEFF_NE(JOBS,3)
        ENDIF
      ENDDO
    ENDIF


    IF (ALLOCATED(ZEM5))    DEALLOCATE(ZEM5)
    IF (ALLOCATED(ZVPOBS))  DEALLOCATE(ZVPOBS)
    IF (ALLOCATED(ZOBSC))   DEALLOCATE(ZOBSC)
    IF (ALLOCATED(ZTBCLR))  DEALLOCATE(ZTBCLR)
    IF (ALLOCATED(ZTBTOT))  DEALLOCATE(ZTBTOT)
    IF (ALLOCATED(ZTAU))    DEALLOCATE(ZTAU)
    IF (ALLOCATED(ZRADCLDLEV))    DEALLOCATE(ZRADCLDLEV)
    IF (ALLOCATED(ZCLDLEV)) DEALLOCATE(ZCLDLEV)
    IF (ALLOCATED(ICLDFLG)) DEALLOCATE(ICLDFLG)
    IF (ALLOCATED(ZTAUSFC)) DEALLOCATE(ZTAUSFC)
    IF (ALLOCATED(ZVPOBS_IMAGER))        DEALLOCATE(ZVPOBS_IMAGER)
    IF (ALLOCATED(ZEM5_IMAGER))          DEALLOCATE(ZEM5_IMAGER)
    IF (ALLOCATED(ZTBCLR_IMAGER))        DEALLOCATE(ZTBCLR_IMAGER)
    IF (ALLOCATED(ZTBTOT_IMAGER))        DEALLOCATE(ZTBTOT_IMAGER)
    IF (ALLOCATED(ZTAU_IMAGER))          DEALLOCATE(ZTAU_IMAGER)
    IF (ALLOCATED(ZRADCLDLEV_IMAGER))    DEALLOCATE(ZRADCLDLEV_IMAGER)
    IF (ALLOCATED(IMAGER_CLOUD_FLAG))    DEALLOCATE(IMAGER_CLOUD_FLAG)
    IF (ALLOCATED(Z_IMAGER_CL_FRACTION)) DEALLOCATE(Z_IMAGER_CL_FRACTION)
    IF (ALLOCATED(Z_IMAGER_CL_MEAN))     DEALLOCATE(Z_IMAGER_CL_MEAN)
    IF (ALLOCATED(Z_IMAGER_OV_STDDEV))   DEALLOCATE(Z_IMAGER_OV_STDDEV)


  ENDIF ! IF (LRTCALC_HRETR(ISENSOR)) THEN ...

  IF (ALLOCATED(ZVPOBS)) DEALLOCATE(ZVPOBS)
ENDIF ! IF(LL_RAD_OP) THEN ...

!*       8.       Bias correction/height reassignment/weights for AMV/SATOBs
!                 ----------------------------------------------------------

IF(IOBSTYPE == NSATOB) THEN

!*       8.0     Observation error contribution due to uncertainty in p

  CALL AMV_OBERR(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
               & KDLEN,KDLEN,IOBSTYPE,&
               & YGP5%OROG(:,IH),YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),&
               & YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
               & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
               & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
   & ZLAT,ZLON)

!*        8.1    Some preparations

  DO JOBS = 1,KDLEN
    DO IBODY = ROBODY%MLNKH2B(JOBS),ROBODY%MLNKH2B(JOBS+1)-1

      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%U)THEN
        ZP(JOBS) = ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)
        ZU(JOBS) = ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY) 
      ENDIF
      IF(ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%V) THEN
        ZV(JOBS)= ROBODY%DATA(IBODY,ROBODY%OBSVALUE_AT_BODY)
      ENDIF

    ENDDO
  ENDDO

  CALL AMV_GET_PREDS(YDDIMV,ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                   & KDLEN,KDLEN,IOBSTYPE,YGP5%OROG(:,IH),&
                   & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),&
                   & YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),&
                   & YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),YGP5%CCF(:,:,IH),YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
                   & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
   & ZLAT,ZLON,ZU,ZV,ZP)

  IF(SATOBGRP_TABLE(IGRP)%IPCOR > 0)THEN

!*        8.2    Perform reassignment (also old p values are stored)
    CALL AMV_REASSIGN(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                    & KDLEN,KDLEN,IGRP,ZLAT,ZLON,ZP)  

!*        8.3    Overwrite old pressure 
!OCL NOVREC
    DO IBODY=1,ROBODY%MLNKH2B(KDLEN+1)-1
      JOBS = ROBODY%MBODYJOBS(IBODY)
      IF(ZP(JOBS) /= RMDI)THEN
        IF(     ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%U&! u
         & .OR. ROBODY%DATA(IBODY,ROBODY%VARNO_AT_BODY) == VARNO%V)THEN        ! v  
          IF(      ZP(JOBS) - ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) < 10000._JPRB&
           & .AND. ZP(JOBS) - ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY) > -5000._JPRB&
           & .AND. ZP(JOBS) >= 10000._JPRB) THEN  
            ! Reassign pressure if reassignment not too large
            ! ("not too large": approx. +- 3 sd around mean reassignment)
            ROBODY%DATA(IBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY)     = ZP(JOBS)
            ! Adjust observation errors
            ZCMOER = ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT)
            ZCMOER = ZCMOER * SATOBGRP_TABLE(IGRP)%OERR_FACTOR
            ROBODY%DATA(IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT) = ZCMOER

            ZCMPER = ROBODY%DATA(IBODY,ROBODY%PERS_ERROR_AT_ERRSTAT)
            IF(ZCMPER == RMDI) THEN
              ZCMFOE = ZCMOER
            ELSE
              ZCMFOE = SQRT(ZCMOER*ZCMOER + ZCMPER*ZCMPER)
            ENDIF
            ROBODY%DATA(IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT) = ZCMFOE
          ELSE
            ! Reject wind if reassignment too large
            ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
            ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1( ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),&
 & ND1EVENT%LEVEL_SELECTION)   
          ENDIF
        ENDIF
      ENDIF
    ENDDO
  ENDIF
ENDIF

!*       9.       Bias correction for REO3 (based on solar elevation)
!                 ---------------------------------------------------

IF(LLREO3) THEN

  ISATID=SATGRP_TABLE(IGRP)%BUFRID
  ISENSOR=SATGRP_TABLE(IGRP)%SENSOR
  OBS_LOOP_O3: DO JOBS= 1, KDLEN
    ZSOLEL  = SATHDR%DATA(JOBS,SATHDR%SOLAR_ELEVATION_AT_RESAT)
    CALL REO3BCOR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                & JOBS,ISATID,ISENSOR,ZSOLEL)
  ENDDO OBS_LOOP_O3

ENDIF

!*       9.1       Bias correction for SCIAMACHY CH4
!                  ---------------------------------

IF(LLREO3) THEN
  ISATID=SATGRP_TABLE(IGRP)%BUFRID
  ISENSOR=SATGRP_TABLE(IGRP)%SENSOR
  OBS_LOOP_CH4: DO JOBS= 1, KDLEN
    ZSOLEL  = SATHDR%DATA(JOBS,SATHDR%SOLAR_ELEVATION_AT_RESAT)
    CALL CH4BCOR (ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                & JOBS,ISATID,ISENSOR,ZSOLEL)
  ENDDO OBS_LOOP_CH4
ENDIF

!*       10. Observation errors, screening and VarBC for TCWV observations 

IF (LL_TCWV .AND. ISENSOR_GETDB == NSENSOR_MERIS) THEN

!* Apply operator for FG TCWV
  CALL PPPMER(KDLEN,1,KDLEN,YGP5%PRESH(:,NFLEVG,IH),ZORDIF,YGP5%TSTAR(:,IH),YGP5%T0(:,IH),ZP_AT_OBALT)

  ICOUNT(:)=1
  CALL PPOBSA(KDLEN,KDLEN,1,'PWC',IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
   & ZP_AT_OBALT,YGP5%OROG(:,IH),&
   & YGP5%PRESH(:,:,IH),YGP5%PRESF(:,:,IH),YGP5%PXP(:,:,:,IH),YGP5%PXPD(:,:,:,IH),&
   & YGP5%UF(:,:,IH),YGP5%VF(:,:,IH),YGP5%TF(:,:,IH),YGP5%QF(:,:,IH),YGP5%O3F(:,:,IH),YGP5%CLWF(:,:,IH),YGP5%CIWF(:,:,IH),&
   & YGP5%CCF(:,:,IH),&
   & YGP5%TSTAR(:,IH),YGP5%T0(:,IH),&
   & YGP5%PXYB(:,:,YYTXYB%M_LNPR,IH),YGP5%PXYB(:,:,YYTXYB%M_ALPH,IH),&
   & 1,ZTCWV)

!* Screening and observation errors
  DO IBODY = 1, ROBODY%MLNKH2B (KDLEN+1) - 1

    IVNM  = ROBODY%DATA    (IBODY,ROBODY%VARNO_AT_BODY)
    JOBS  = ROBODY%MBODYJOBS (IBODY)

    ZOBSV = ROBODY%DATA (IBODY,ROBODY%OBSVALUE_AT_BODY)
!*AF       ZSZA  = ROBHDR%DATA (JOBS,ROBHDR%MDB_SAT_ZENITH_AT_HDR)
    ZSZA  = ROBHDR%DATA (JOBS,ROBHDR%ZENITH_AT_SAT)

    LL_TCWV_OK  = IVNM == VARNO%PWC .AND. ZOBSV /= RMDI .AND.&
     & ZTCWV (JOBS,1,1) /= RMDI

    LL_MERIS_OK = YGP5%LS(JOBS,IH) > 0.99_JPRB .AND.&
     & ALL (YGP5%CCF(JOBS,1:NFLEVG,IH) < 0.1_JPRB) .AND.&
     & ABS (ZSZA) < 35.0 .AND. ABS (ZOBSV - ZTCWV (JOBS,1,1)) < 8.0_JPRB

    IF(LL_TCWV_OK) THEN 
      IF (LL_MERIS_OK) THEN
        ROBODY%DATA (IBODY,ROBODY%OBS_ERROR_AT_ERRSTAT)   = ZOBSV * 0.15_JPRB
        ROBODY%DATA (IBODY,ROBODY%FINAL_OBS_ERROR_AT_ERRSTAT)   = ZOBSV * 0.15_JPRB
      ENDIF
    ELSE
      ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT(ROBODY%DATA(IBODY,ROBODY%DATUM_STATUS_AT_BODY))
      ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(IBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%DEPAR2BIG)
    ENDIF
  ENDDO

ENDIF

!*       12. Observation errors and cloud screening for limb observations 
!           ------------------------------------------------------------

IF (IOBSTYPE == NLIMB) THEN
  IF (ICDTYP_LIMB == NGPSRO) THEN
    ! Set the GPSRO observation errors
    CALL GPSRO_OBERROR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                     & KDLEN)             
  ELSEIF (ICDTYP_LIMB == NLRAD) THEN
    ! Set the observation errors for limb radiances
    CALL RTL_OBERROR(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                   & KDLEN,Y_LIMBGRP_TABLE(IGRP)%SENSOR) 
    ! Cloud and height screening for limb radiances
    CALL RTL_SCREEN(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                  & KDLEN,Y_LIMBGRP_TABLE(IGRP)%SENSOR,&
     &                   Y_LIMBGRP_TABLE(IGRP)%RTCOEF_POS) 
  ENDIF
ENDIF


!*       13.       FOR AVERAGED OBS. CHECK STANDARD DEVIATION
!                 ------------------------------------------

IF( .NOT.LECMWF .AND. ( ISENSOR == INST_ID_ATMS .OR. &
                      & INST_ID_SSMIS ) ) THEN
  CALL SAT_AVG_STDEV_FILTER(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU,&
                          & JOBS,ISENSOR)
ENDIF

!     ------------------------------------------------------------------
!*
!       14.       Finish
!                 ------

!*         14.1    Deallocates

IF(ALLOCATED(ZPS5))DEALLOCATE(ZPS5)
IF(ALLOCATED(ZTAU))DEALLOCATE(ZTAU)
IF(ALLOCATED(ZRADCLDLEV))DEALLOCATE(ZRADCLDLEV)
IF(ALLOCATED(ZTQOPP5))DEALLOCATE(ZTQOPP5)
IF(ALLOCATED(ZPRES))DEALLOCATE(ZPRES)
IF(ALLOCATED(ZVPOBS))DEALLOCATE(ZVPOBS)
IF(ALLOCATED(ZVARBC))DEALLOCATE(ZVARBC)
IF(ALLOCATED(ZXPRED))DEALLOCATE(ZXPRED)
IF(ALLOCATED(IXVARBC))DEALLOCATE(IXVARBC)
IF(ALLOCATED(ZTBCLR))DEALLOCATE(ZTBCLR)
IF(ALLOCATED(ZPEAKP))DEALLOCATE(ZPEAKP)
IF(ALLOCATED(IPEAKL))DEALLOCATE(IPEAKL)
IF(ALLOCATED(ZTBTOT))DEALLOCATE(ZTBTOT)
IF(ALLOCATED(ZEM5))DEALLOCATE(ZEM5)
IF(ALLOCATED(ZOBS))DEALLOCATE(ZOBS)
IF(ALLOCATED(ZVAROUT))DEALLOCATE(ZVAROUT)
IF(ALLOCATED(IC2I))DEALLOCATE(IC2I)
IF(ALLOCATED(ZCLDLEV))DEALLOCATE(ZCLDLEV)
IF(ALLOCATED(ZOBSC))DEALLOCATE(ZOBSC)
IF(ALLOCATED(ICLDFLG))DEALLOCATE(ICLDFLG)
IF(ALLOCATED(ZTAUSFC))DEALLOCATE(ZTAUSFC)

!*         14.2    Say good-bye to ODB

IF(ALLOCATED(ROBHDR%DATA))  IRET = ODB%PUT_DATA(ROBHDR)
IF(ALLOCATED(ROBODY%DATA))  IRET = ODB%PUT_DATA(ROBODY)
IF(ALLOCATED(SATHDR%DATA))  IRET = ODB%PUT_DATA(SATHDR)
IF(ALLOCATED(SATBODY%DATA)) IRET = ODB%PUT_DATA(SATBODY)
IF(ALLOCATED(ROBSU%DATA))   IRET = ODB%PUT_DATA(ROBSU)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)


END SUBROUTINE HRETR

