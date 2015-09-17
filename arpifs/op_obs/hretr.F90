SUBROUTINE HRETR(KDLEN,KDBDY,KSET,KHORIZ,YDGOM)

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
!        PREINT  - Prepare interpolation
!        PREINTS - Prepare interpolation, surface
!        PREINTR - Prepare interpolation, radiances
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
!     S.Saarinen      16/08/06 : More vectorization by use of MBODYJOBS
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
!                                double-loop by use of MBODYJOBS, added reference to NRADAR & 
!                                NVNUMB(74) (used to be hardcoded 192). Deallocated ZXPP*-arrays, too.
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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDIMO  , ONLY : NPNAV
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_SET, GID
USE YOMCT0   , ONLY : LCANARI, L_SCREEN_CALL, LECMWF
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,RBETW    ,&
 & RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,RALPD    ,RBETD    ,&
 & RGAMD    ,RG       ,RA
USE YOMVAR   , ONLY : NUPTRA   ,LVARBC, LTOVSCV  ,LCLDSINK, LMONITOR_OBSTATFC 
USE VARBC_EVAL, ONLY : VARBC_BIAS
USE VARBC_PRED, ONLY : JPMXNPRED, VARBC_PRED_RAD
USE YOMOBS   , ONLY : LMFSCREEN
USE YOMVNMB  , ONLY : NVNUMB
USE YOMOBSET , ONLY : MTYPOB   ,MLNSET   ,MTSLSET
USE YOMCOCTP , ONLY : NAIREP   ,NTEMP    ,NPILOT   ,NSSMI    ,NGTHRB   ,&
 & NSTRESAT   ,NSCATT   ,NSYNOP   ,NDRIBU   ,&
 & NPAOB    ,NSATEM   ,NSATOB   ,NPGPS    ,&
 & NLIMB    ,NGPSRO   ,NLRAD    ,&
 & NRADAR   ,NTCWC    ,NLIDAR
USE YOMLUN   , ONLY : NULERR
USE YOM_YGFL , ONLY : YGFL
USE YOMANCS  , ONLY : RMDI     ,RDEGREES ,RADIANS
USE YOMSATS  , ONLY : RADPRE, SATGRP_TABLE, SATOBGRP_TABLE, NSENSOR_MERIS, MSENSOR_CHANCOUNT, MSENSOR_MSG_HR, LALLSKY_IASI_BACK
USE RTTOV_CONST, ONLY : PLATFORM_ID_EOS, INST_ID_HIRS, &
 & INST_ID_SEVIRI, INST_ID_IRAS, INST_ID_AMSUA, INST_ID_SSMIS, & 
 & INST_ID_AIRS, INST_ID_IASI, INST_ID_CRIS,  INST_ID_AMSUB, &
 & INST_ID_MHS, NINST, INST_ID_AVHRR, INST_ID_ATMS, &
 & INST_ID_MVIRI, INST_ID_GOESIM, INST_ID_MTSATIM, INST_ID_MWTS2
USE SATS_MIX , ONLY : LRTTOV_INTERPOL, NLSAT, LRTCALC_HRETR, &
 & LCO2_DIAG_IASI, LCO2_DIAG_AIRS
USE YOMLIMB , ONLY : Y_LIMBGRP_TABLE
USE YOEAERLID, ONLY : YREAERLID
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,&
 & RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,RTWAT_RTICE_R      ,&
 & RTWAT_RTICECU_R
USE YOMNMEV  , ONLY : ND1EVENT ,NR1EVENT
USE YOMDB
USE TYPE_GEMS_PROFILES, ONLY : TYPE_GEMSPROF
USE YOMEMIS , ONLY : LATLAS_EMIS, LDYN_EMIS, LDYN_TSKIN, &
 & MEMIS_CHAN, MEMIS_CHAN_ICE, MTSKIN_CHAN, LDYN_ICE, LCHECK_DYNEMIS, &
 & RLSTH_EMIS, RLSTH_ATLAS, RISTH, RTSTH_ICE
USE INTDYN_MOD,ONLY : YYTXYB
USE YOMCOSJO , ONLY : RAQC_RAD1C

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDBDY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSET
INTEGER(KIND=JPIM),INTENT(IN)    :: KHORIZ
TYPE(TYPE_GOM) ,INTENT(INOUT)    :: YDGOM

!     ------------------------------------------------------------------

!   ZPRESH5 :   Half level pressure values at obs points of set KSET
!   ZPRESF5 :   Full level pressure values at obs points of set KSET
!   ZGEOPH5 :   Half level geopotential values at obs points of set KSET
!   ZGEOPF5 :   Full level geopotential values at obs points of set KSET
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG) :: ZPRESH5,ZGEOPH5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG)   :: ZPRESF5,ZGEOPF5

!   ZPRESH5_2D,ZPRESF5_2D :   Half/Full level pressure values at obs points
!   ZGEOPH5_2D,ZGEOPF5_2D :   Half/Full level geopotential values at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,KHORIZ) :: ZPRESH5_2D,ZGEOPH5_2D
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ)   :: ZPRESF5_2D,ZGEOPF5_2D


!   ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
!   ZPXZ5,ZPXZD5 : Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM) ::ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5

!   ZPXP5_2D,ZPXPD5_2D :   Intermediate variables (see PPINIT)
!   ZPXZ5_2D,ZPXZD5_2D :   Intermediate variables (see PPINITZ)
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,YRDIMF%NPPM,KHORIZ) ::ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D

!For GPHPRE
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,YYTXYB%NDIM) :: ZXYB5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,YYTXYB%NDIM,KHORIZ) :: ZXYB5_2D

!   ZT05    :   Surface temperature (see CTSTAR)
!   ZTSTAR5 :   Surface temperature (see CTSTAR)
!   ZTS5    :   Model's surface temperature.
!   ZOROG5  :   Model orography at obs points
!   ZLS5    :   Land/sea
!   ZAL5    :   Albedo
!   ZCI5    :   Sea-ice fraction
!   ZU05    :   U-COMP OCEAN CURRENT
!   ZV05    :   V-COMP OCEAN CURRENT
!   ZU10N5  :   U-COMP 10M NEUTRAL WIND
!   ZV10N5  :   V-COMP 10M NEUTRAL WIND 
!   ZCHN5   :   WAVE CHARNOCK
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT05,ZTSTAR5,ZTS5,ZOROG5,ZLS5,ZCI5,&
 &  ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
 &  ZAL5,ZSST5


!   ZT05_2D    :   Surface temperature (see CTSTAR)
!   ZTSTAR5_2D :   Surface temperature (see CTSTAR)
!   ZOROG5_2D  :   Model orography at obs points
REAL(KIND=JPRB), DIMENSION(KDLEN,KHORIZ) :: &
 & ZT05_2D,ZTSTAR5_2D,ZOROG5_2D

!   Model surface fields, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZSLM5,ZWS5,ZVEG5,ZWL5,ZSN5,ZZ05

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

!   Variables for the surface layer observation operators
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZRI5,ZBN5,ZBM5,ZBH5
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5
REAL(KIND=JPRB), DIMENSION(KDLEN,2) :: ZES5
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZAPHI5

!   Model U/V/T/Q/O3/CLW/CIW/CC/CSW/CRW/CGW at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG) ::&
 & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,ZQN5, &
 & ZCSWF5,ZCRWF5,ZCGWF5

!   Model U/V/T/Q/O3/CLW/CIW/CC at observation points, model levels
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,KHORIZ) ::&
 & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
 & ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG) :: ZCP5,ZRF5,ZKAP5

!   Cp  R and  Kappa, at observation points
REAL(KIND=JPRB), DIMENSION(KDLEN,YRDIMV%NFLEVG,KHORIZ) :: ZCP5_2D,ZRF5_2D,ZKAP5_2D

!   IDATOB,ITIMOB: Date and time of observation
!   ICMBDY  :  Number of data entries in each report in this KSET
!   IFOVOB  :  Field of view
!   ZBOAOB  :  bearing_azimuth .. amsu sensor 3 asc/dec node 1 or 2 o unknown
INTEGER(KIND=JPIM), DIMENSION(KDLEN) :: ICOUNT,IDATOB,ITIMOB,IFOVOB,ICMBDY
REAL(KIND=JPRB), DIMENSION(KDLEN) :: ZBOAOB
REAL(KIND=JPRB), DIMENSION(KDLEN,KDBDY) :: ZPPP,ZPPO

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

INTEGER(KIND=JPIM) :: ILEN,IOBSTYPE,ICDTYP,ICDTYP_TOVS,ICDTYP_LIMB,IGRP,IMXBDY,&
 & ISELE,IVNM,IVNM2,IBODY,&
 & ISERIES,ISATID,ICOEF,ICOEF_COLLOC,&
 & IDFS,ISENSOR,INFO(1),IRET,ISUR_M,ICHAN,ICHANSURF,&
 & IMXCOUNT,ITSLOT,ISENSOR_GETDB,IDF,JPROF
CHARACTER (LEN = 6) ::  CLGET(2),CLPUT(2)
CHARACTER (LEN = 3) ::  CLPP
INTEGER(KIND=JPIM) :: JOBS,JLEV,JCASE,JBODY,IPOSM
! add ipnlv integer array , zrhmin, zrhmax, ZPRH,ZPES for inversion of radar reflectivities
INTEGER(KIND=JPIM), DIMENSION(KDLEN,KDBDY) :: IPNLV
REAL(KIND=JPRB) :: Z500HPA,ZOBALT,ZPRED(8,1),ZPSOL,ZPSOLPPP, ZRHMIN, ZRHMAX
REAL(KIND=JPRB), DIMENSION(KDLEN,0:YRDIMV%NFLEVG,KHORIZ) :: ZPRH,ZPES
! end of adding variables for reflectivities
REAL(KIND=JPRB) :: ZBIAS,ZOBSV,ZINFO(1),ZSOLEL,ZCLEAR
REAL(KIND=JPRB) :: ZBATS_VEG
!REAL(KIND=JPRB) :: ZTFG, ZMPS
REAL(KIND=JPRB) :: ZSZA
LOGICAL :: LLRAD1C,LL_TCWV,LL_AIREP,&
 & LLEXTLI,LL_SFC_OP,LL_RAD_OP,LLREO3, LL_MF, LLMCLD
LOGICAL :: LL_TCWV_OK, LL_MERIS_OK
LOGICAL :: LLCHANMISS, LLP
LOGICAL :: LLSET
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ICLDTYPE,ICLDTYPEQF
INTEGER(KIND=JPIM) :: IEMIS_CHAN, ITSKIN_CHAN
REAL(KIND=JPRB), TARGET :: Z_AELIDPROF(KDLEN,YGFL%NGEMS,YREAERLID%NAELID)
TYPE (TYPE_GEMSPROF), DIMENSION(KDLEN,YGFL%NGEMS) :: YLGEMSPROF5
REAL(KIND=JPRB), TARGET :: Z_MODELPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
REAL(KIND=JPRB), TARGET :: Z_RTTOVPROF(KDLEN,YGFL%NGEMS,NLSAT)
REAL(KIND=JPRB), TARGET :: Z_QPROF(KDLEN,YGFL%NGEMS,YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JLEN,IGEMS
REAL(KIND=JPRB) :: ZSWATH_WIDTH_AMSUA, ZFOV_SPACING_AMSUA, ZANG_SCAN_AMSUA,ZANG_ZENI_AMSUA
REAL(KIND=JPRB), PARAMETER :: ZHSAT_AQUA=705000.0_JPRB  ! Nominal satellite altitude aqua

!     ------------------------------------------------------------------

#include "getdb.h"
#include "putdb.h"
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
#include "hradp.intfb.h"
#include "hradp_ml.intfb.h"
#include "gpsro_oberror.intfb.h"
#include "ppobsa.intfb.h"
#include "ppobsaz.intfb.h"
#include "preint.intfb.h"
#include "preintr.intfb.h"
#include "preints.intfb.h"
#include "qneglim.intfb.h"
#include "rad1cemis.intfb.h"
#include "rad1cobe.intfb.h"
#include "radtr.intfb.h"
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

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('HRETR',0,ZHOOK_HANDLE)
ASSOCIATE(NGEMS=>YGFL%NGEMS, &
 & NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NAELID=>YREAERLID%NAELID)
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------
!*
!        1.       Introduction
!                 ------------
!*          1.0   Parameters of this set
ILEN     = MLNSET(KSET)
IOBSTYPE = MOD(MTYPOB(KSET),100)
IGRP     = MOD(MTYPOB(KSET)/100,100)
ITSLOT   = MTSLSET(KSET)

ZPRED=0.0_JPRB

DO JLEN=1,KDLEN
  DO IGEMS=1,NGEMS
    YLGEMSPROF5(JLEN,IGEMS)%MODELPROF => Z_MODELPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%RTTOVPROF => Z_RTTOVPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%QPROF     => Z_QPROF(JLEN,IGEMS,:)
    YLGEMSPROF5(JLEN,IGEMS)%AELIDPROF => Z_AELIDPROF(JLEN,IGEMS,:)
  ENDDO
ENDDO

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

IF (LCANARI) THEN
  CALL GETDB('HRETR_CA',0,IRET, INFO, 0, ZINFO, 0, &
   & KSET, -1, -1, -1, -1, -1)
ELSE
  CALL GETDB('HRETR', NUPTRA, IRET, INFO, 0, ZINFO,0, &
   & KSET, ITSLOT, -1, IOBSTYPE, ICDTYP_TOVS, ISENSOR_GETDB )  
ENDIF

IF (IRET /= ILEN) THEN
  WRITE(NULERR,'('' ** INCONSISTENT NO. OF OBSERVATIONS FROM GETDB'')')
  WRITE(NULERR,*)' Expecting ',ILEN,', but got =',IRET
  CALL ABORTDB('HRETR', 'INCONSISTENCIES FROM GETDB', IRET)
ENDIF

!*          1.0.3 Set 500 hPa

Z500HPA=50000._JPRB

!*          1.1   Switches

!*          1.1.1 Types of TOVS/RAD1C/SSMI/REO3 processing
!                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
!                 LLREO3 =Retrieved ozone layers
!                 MVIRI and SSMI radiances are LLRAD1C
!                 LL_TCWV SSM/I processing has been done in grid-point space, elsewhere
LLRAD1C = ICDTYP_TOVS == NGTHRB
LL_TCWV = ICDTYP_TOVS == NTCWC   ! Do nothing in HRETR except setting of top/bottom pressure in ODB
LL_AIREP= IOBSTYPE    == NAIREP
LLREO3  = ICDTYP_TOVS == NSTRESAT

!*          1.1.2 Are surface/cloud/radiance operators required or not

LL_SFC_OP=.FALSE.
LL_RAD_OP=LLRAD1C

!*          1.1.3 Meteo-France case

LL_MF=LMFSCREEN .OR. LCANARI

!*          1.2   Interpolation preparation

!*          1.2.1 Upper-air


IF (KHORIZ > 1) THEN 

! call the 2d planar observation routine (eg, GPSRO or MIPAS)

  CALL PREINT(KDLEN,KHORIZ,ILEN,KSET,ZOROG5_2D,&
   & ZPRESH5_2D,ZPRESF5_2D,ZGEOPH5_2D,ZGEOPF5_2D,&
   & ZPXP5_2D,ZPXPD5_2D,ZPXZ5_2D,ZPXZD5_2D,ZCP5_2D,ZRF5_2D,ZKAP5_2D,&
   & ZUF5_2D,ZVF5_2D,ZTF5_2D,ZQF5_2D,ZO3F5_2D,ZCLWF5_2D,ZCIWF5_2D,ZCCF5_2D,&
   & ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D,&
   & ZTSTAR5_2D,ZT05_2D,&
   & ZXYB5_2D,&
   & YDGOM)

  DO JOBS=1,ILEN
  ROBHDR(JOBS,MDB_OROGRAPHY) = ZOROG5_2D(JOBS,1)/RG
  ENDDO
  ZOROG5(:) = ZOROG5_2D(:,1)

ELSE

  ! standard vertical profile routine
  CALL PREINT(KDLEN,KHORIZ,ILEN,KSET,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZGEOPH5,ZGEOPF5,&
   & ZPXP5,ZPXPD5,ZPXZ5,ZPXZD5,ZCP5,ZRF5,ZKAP5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZCSWF5,ZCRWF5,ZCGWF5,&
   & ZTSTAR5,ZT05,&
   & ZXYB5,&
   & YDGOM,YDGEMSPROF5=YLGEMSPROF5)  

  !*          1.2.2 Surface 
  IF(LL_SFC_OP) THEN
    CALL PREINTS(KDLEN,KHORIZ,ILEN,KSET,&
     & ZPRESH5,&
     & ZUF5,ZVF5,ZTF5,ZQF5,ZQN5,ZTS5,ZSST5,ZU05,ZV05,ZU10N5,ZV10N5,ZCHN5,&
     & ZRF5,ZWS5,ZVEG5,ZCI5,ZWL5,ZSN5,ZSLM5,ZZ05,&
     & ZES5,ZCPTGZ5,ZWET5,ZQS5,ZCPTS5,ZAPHI5,&
     & ZRI5,ZBN5,ZBM5,ZBH5,ZLS5,ZAL5,&
     & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
     & YDGOM)  
  ELSE
    CALL PREINTR(KDLEN,KHORIZ,ILEN,KSET,ZLS5,ZCI5,ZAL5,ZTS5,ZWS5,ZSN5,ZU10N5,ZV10N5,YDGOM)
  ENDIF

  !*          1.2.3 Radiance
  IF(LL_RAD_OP) THEN
    CALL QNEGLIM(ZQF5(1,1),1,KDLEN,1,NFLEVG,1,ILEN,1,NFLEVG)
  ENDIF

  !*          1.2.3.1 Store basic model surface variables
  DO JOBS= 1, ILEN

    ROBHDR(JOBS,MDB_OROGRAPHY)  = ZOROG5(JOBS)/RG
    ROBHDR(JOBS,MDB_LSM)        = ZLS5(JOBS)     
    ROBHDR(JOBS,MDB_TSFC)       = ZTS5(JOBS)
    ROBHDR(JOBS,MDB_ALBEDO)     = ZAL5(JOBS)
    ROBHDR(JOBS,MDB_SEAICE)     = ZCI5(JOBS)
    ROBHDR(JOBS,MDB_SNOW_DEPTH) = MIN(ZSN5(JOBS)*1000._JPRB,10._JPRB) !AJGDB should remove min()
    ROBHDR(JOBS,MDB_U10M)       = ZUF5(JOBS,NFLEVG)
    ROBHDR(JOBS,MDB_V10M)       = ZVF5(JOBS,NFLEVG)
    ROBHDR(JOBS,MDB_WINDSPEED10M) &
     & = SQRT(ZUF5(JOBS,NFLEVG)**2 + ZVF5(JOBS,NFLEVG)**2)    
    ROBHDR(JOBS,MDB_T2M)        = ZTF5(JOBS,NFLEVG)

  ENDDO

ENDIF

ZEFF_PTOP(:,:)=RMDI        
ZEFF_NE(:,:)=RMDI                                       

!*          1.3   Loop observation array

!*          1.3.1 Find out number of bodies (ICMBDY)
!                 latitude and longitude (ZLAT, ZLON),
!                 date and time (IDATOB, ITIMOB) and obs orography (ZOROGOB)
!                 from observation array.

DO JOBS = 1,ILEN
  ICMBDY(JOBS)=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

  ZLAT(JOBS)   = ROBHDR(JOBS,MDBLAT)*RDEGREES ! latitude in degrees
  ZLON(JOBS)   = ROBHDR(JOBS,MDBLON)*RDEGREES ! longitude in degrees

  IDATOB(JOBS) = ROBHDR(JOBS,MDBDAT)
  ITIMOB(JOBS) = ROBHDR(JOBS,MDBETM)

  ZOBALT=ROBHDR(JOBS,MDBALT)
  IF(ZOBALT == RMDI .AND. (IOBSTYPE == NTEMP .OR. IOBSTYPE == NPILOT)) THEN
    ROBHDR(JOBS,MDBALT) = ZOROG5(JOBS)/RG ! we had to put it back even if we shouldnt change odb here....
    ZOROGOB(JOBS) = ZOROG5(JOBS)
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSEIF(ZOBALT == RMDI .OR. ABS(ZOBALT) >  10000._JPRB) THEN
    ZOROGOB(JOBS) = RMDI
    ZORDIF(JOBS)  = 0.0_JPRB
  ELSE
    ZOROGOB(JOBS) = ZOBALT*RG
    ZORDIF(JOBS)  = ZOROG5(JOBS)-ZOROGOB(JOBS)
  ENDIF

  IF(LLRAD1C) THEN
    IFOVOB(JOBS) = NINT(SATHDR(JOBS,MDB_SCANPOS_AT_RADIANCE))
    ZBOAOB(JOBS) =      SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
  ENDIF
ENDDO
IMXBDY=MAXVAL(ICMBDY(1:ILEN))

!*
!     ------------------------------------------------------------------
!*
!        2.       Height to pressure
!                 ------------------

!*          2.0   Model's pressure at station height

IF(IOBSTYPE == NSYNOP) THEN

!           2.0.1   Compute model's pressure at station height
!                (currently used only for PPP of ground-based GPS data)

  CALL PPPMER(KDLEN,1,ILEN,ZPRESH5(1,NFLEVG),ZORDIF,ZTSTAR5,ZT05,ZP_AT_OBALT)

!           2.0.2   Total Column Water Vapour (For reference, for GPS)

  ICOUNT(1:ILEN)=1
  CALL PPOBSA(KDLEN,ILEN,1,'PWC',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
   & ZP_AT_OBALT,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZTSTAR5,ZT05,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
   & 1,ZTCWV)

!           2.0.3   Write PPP and TCWV into ODB, for ground-based GPS data

!OCL NOVREC
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    ICDTYP=ROBHDR(JOBS,MDB_CODETYPE_AT_HDR)
    IVNM  =ROBODY(IBODY,MDBVNM)
    IF(ICDTYP == NPGPS .AND. IVNM == NVNUMB(75)) THEN
      IF(ROBHDR(JOBS,MDBALT) /= RMDI) ROBODY(IBODY,MDBPPP)=ZP_AT_OBALT(JOBS)
      ROBODY(IBODY,MDBPER)=ZTCWV(JOBS,1,1)
      ROBODY(IBODY,MDBRER)=ZTF5(JOBS,NFLEVG)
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

    ICOUNT(1:ILEN) = 0
    ZPPO(1:ILEN,:) = Z500HPA
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLGET(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPO,LL_MF)
    ENDDO

!*          2.1.4   Post-process the heights to pressures

    ISELE   = 1
    LLEXTLI = .FALSE.
    CALL PPOBSAZ(KDLEN,ILEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZPPO,&
     & ZOROG5,ISELE,LLEXTLI,&
     & ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,&
     & 1,ZPPP)

!*          2.1.5   Loop over the set and insert the pressure of observation

    ICOUNT(1:ILEN) = 0
    DO JOBS = 1, ILEN
      CALL EXHEIZ2P(CLPUT(JCASE),KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPP,LL_MF)
    ENDDO
  ENDDO CASE_LOOP

ENDIF

!*          2.2   Go from height to pressure coordinates for AEROSOL LIDAR BACKSCATTERING DATA
!                                   under IVNM == NVNUMB(101) (varno@body=222)
IF(LLREO3 .AND. IVNM == NVNUMB(101)) THEN
!!*          2.2.1   Loop over the set and extract the height of observation
!
  ICOUNT(1:ILEN) = 0
  ZPPO(1:ILEN,:) = Z500HPA
  DO JOBS = 1, ILEN
    CALL EXHEIZ2P_LIDAR(.TRUE.,KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPO,.TRUE.)
  ENDDO

!*          2.2.2   Post-process the heights to pressures

  ISELE   = 1
  LLEXTLI = .FALSE.
  CALL PPOBSAZ(KDLEN,ILEN,KDBDY,'PS ',IOBSTYPE,ICOUNT,NFLEVG,NPPM,&
   & ZPPO,ZOROG5,ISELE,LLEXTLI,&
   & ZPXZ5,ZPXZD5,ZGEOPH5,ZGEOPF5,ZPRESH5,ZPRESF5,ZTSTAR5,&
   & 1,ZPPP)

!*          2.2.3   Loop over the set and insert the pressure of observation

  ICOUNT(1:ILEN) = 0
  DO JOBS = 1, ILEN
    CALL EXHEIZ2P_LIDAR(.FALSE.,KDLEN,KDBDY,JOBS,KSET,ICOUNT,ZPPP,.TRUE.)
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
  NEW_BODY_LOOP: DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)

    IVNM=ROBODY(IBODY,MDBVNM)

!*          4.1.2 Missing observed value

    IF(ROBODY(IBODY,MDBVAR) == RMDI) THEN
!          Do nothing

!*          4.1.4 Replace lower pressure of retrieved ozone layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total ozone)
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == NVNUMB(68) .OR. IVNM == NVNUMB(80) .OR. &
     &     IVNM == NVNUMB(81) .OR. IVNM == NVNUMB(82) .OR. &
     &     IVNM == NVNUMB(83) .OR. IVNM == NVNUMB(84) ) THEN
      ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))


!*          4.1.5 Replace lower pressure of retrieved pwc layers
!                 by surface pressure if below surface. This is
!                 because the lowest retrieved layer (or total PWC) 
!                 most of the time has a dummy lower pressure of 1013 hPa.

    ELSEIF(IVNM == NVNUMB(6)) THEN
      IF(LL_TCWV) THEN
        ROBODY(IBODY,MDBPPP) = ZPRESF5(JOBS,1)
        ROBODY(IBODY,MDBPRL) = ZPRESH5(JOBS,NFLEVG)
      ELSE
        ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))
      ENDIF

! BEN - Commented out as BUFR files do not contain this information
!!*          4.1.6 Replace lower pressure of retrieved aerosol optical depth 
!!                 by surface pressure if below surface. This is
!!                 because the lowest retrieved layer most of the time 
!!                 has a dummy lower pressure of 1013 hPa.

!    ELSEIF(IVNM == NVNUMB(78)) THEN
!      ROBODY(IBODY,MDBPRL) = MIN(ROBODY(IBODY,MDBPRL),ZPRESH5(JOBS,NFLEVG))
    ENDIF
  ENDDO NEW_BODY_LOOP

ENDIF

!*          4.2   Winds and pressures

IF(IOBSTYPE /= NSATEM) THEN

  DO JOBS = 1,ILEN

    IF(KHORIZ==1) THEN
      ZPSOL    = LOG(ZPRESH5(JOBS,NFLEVG))
      ZPSOLPPP = ZPRESH5(JOBS,NFLEVG)
    ELSE
      ZPSOL    = LOG(ZPRESH5_2D(JOBS,NFLEVG,1))
      ZPSOLPPP  = ZPRESH5_2D(JOBS,NFLEVG,1)
    ENDIF

!*         4.2.1 Use model pressure when pressure at observation point
!                is missing, for some of the observations only (MF)

    IF(LL_MF)THEN
      BODY_LOOPMF: DO JBODY=1,ICMBDY(JOBS)
        IBODY=MLNKH2B(JOBS)+(JBODY-1)
        IVNM=ROBODY(IBODY,MDBVNM)
        IF ( ( IOBSTYPE /= NTEMP .AND. IOBSTYPE /= NPILOT ) .OR.&
         & ( IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR.&
         & IVNM == NVNUMB(61) .OR. IVNM == NVNUMB(62) .OR.&
         & IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) )   ) THEN
          IF(ROBODY(IBODY,MDBPPP) <= 1.0_JPRB) ROBODY(IBODY,MDBPPP)=ZPSOLPPP
        ENDIF
      ENDDO BODY_LOOPMF
    ENDIF

!*          4.2.2 Loop bodies of observation array

    BODY_LOOP2: DO JBODY=1,ICMBDY(JOBS)
      IBODY=MLNKH2B(JOBS)+(JBODY-1)
      IVNM=ROBODY(IBODY,MDBVNM)

!*          4.2.3 Check that V/V10 comes after U/U10, and pressures agree.

      IF(IVNM == NVNUMB( 1) .OR. IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(62)) THEN
        IVNM2=IVNM+1
        IF(IVNM == NVNUMB(62)) IVNM2=NVNUMB(61)
        IF(ROBODY(IBODY+1,MDBVNM) /= IVNM2) THEN
          CALL ABOR1(' ERROR IN HRETR: V DOES NOT FOLLOW U')
        ENDIF
        IF((ROBODY(IBODY,MDBPPP) /= ROBODY(IBODY+1,MDBPPP)) .AND. &
         & (ROBODY(IBODY,MDBPPP) > 1.0_JPRB)) THEN  
          CALL ABOR1(' ERROR IN HRETR: U P-LEVEL DIFFERENT FROM V'')')
        ENDIF
      ENDIF

!*          4.2.4 Check that U/U10 comes before V/V10, and pressures agree.

      IF(IVNM == NVNUMB( 2) .OR. IVNM == NVNUMB(57) .OR. IVNM == NVNUMB(61) ) THEN
        IVNM2=IVNM-1
        IF(IVNM == NVNUMB(61)) IVNM2=NVNUMB(62)
        IF(ROBODY(IBODY-1,MDBVNM) /= IVNM2) &
         & CALL ABOR1(' ERROR IN HRETR: U DOES NOT PRECEED V')  
        IF ((ROBODY(IBODY,MDBPPP) /= ROBODY(IBODY-1,MDBPPP)) .AND.&
         & (ROBODY(IBODY,MDBPPP) > 1.0_JPRB)) &
         & CALL ABOR1(' ERROR IN HRETR: V P-LEVEL DIFFERENT FROM U'')')  
      ENDIF

!*         4.2.5 Put psol guess in NCMRBPIO for CANARI

      IF(LCANARI .AND. ( &
       & IVNM == NVNUMB( 7) .OR. IVNM == NVNUMB(10) .OR. &
       & IVNM == NVNUMB(56) .OR. IVNM == NVNUMB(57) .OR. &
       & IVNM == NVNUMB(61) .OR. IVNM == NVNUMB(62) .OR. &
       & IVNM == NVNUMB(46) )) THEN
        ROBODY(IBODY,MDBRBPIO) = ZPSOL
      ENDIF

!*          4.2.6 Check that pressure is set, otherwise reject

      IF(.NOT.LCANARI .AND. ROBODY(IBODY,MDBPPP) <= 0 .AND. &
       & (ROBODY(IBODY,MDBVCO)) == 1) THEN  
        ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
        ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1), &
         & ND1EVENT%VERTCO_MISSING)
      ENDIF

    ENDDO BODY_LOOP2

    IF(.NOT.LCANARI .AND. IOBSTYPE == NSCATT) THEN
      IF(ICMBDY(JOBS) < 4) THEN
        ROBHDR(JOBS,MDBRST) =ZCHSTAT_REJECT(ROBHDR(JOBS,MDBRST))
        ROBHDR(JOBS,MDBREV1)=ZCHEV1(ROBHDR(JOBS,MDBREV1),NR1EVENT%BAD_PRACTICE)
      ENDIF
    ENDIF

  ENDDO
ENDIF

!*          4.3   End for CANARI

IF(LCANARI) THEN
  CALL PUTDB('HRETR_CA', 0, IRET, INFO, 0, ZINFO, 0)
  IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)
  RETURN
ENDIF

!****************************************
! Add loop for inversion of reflectivities


IF (IOBSTYPE == NRADAR) THEN ! do this only when radar obstype

  ICOUNT(:)=0
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    IVNM = ROBODY(IBODY,MDBVNM)
    IF(IVNM == NVNUMB( 74)) THEN ! not the hardcoced 192, but NVNUMB !!
      JOBS = MBODYJOBS(IBODY)
      JBODY = IBODY + 1 - MLNKH2B(JOBS)
      ICOUNT(JOBS)=ICOUNT(JOBS)+1
      IPNLV(JOBS,ICOUNT(JOBS))=JBODY
    ENDIF
  ENDDO

  IMXCOUNT = MAXVAL(ICOUNT(1:ILEN))

  IF (IMXCOUNT > 0) THEN
! Add allocation for statistic inversion of radar reflectivities
    IDF = 2
    IF (KHORIZ == 1) THEN
      ALLOCATE(ZXPP(KDLEN,IMXCOUNT,IDF))
      ZXPP(:,:,:) = 0.0_JPRB
      ! CALL REFLSIM(KDLEN,KDBDY,ILEN,IMXCOUNT,ICOUNT,IPNLV,ZTF5,ZQF5,ZCLWF5,&
      !  & ZCIWF5,ZCSWF5,ZCRWF5,ZCGWF5,ZGEOPF5,IDF,ZXPP)
      DEALLOCATE(ZXPP)
    ELSE

! call to the 2d_operator in order to inverse reflectivities

      ALLOCATE(ZXPP_2D(KDLEN,IMXCOUNT,IDF,KHORIZ))

      ZXPP_2D(:,:,:,:)=0.0_JPRB
      CALL REFLSIM_2DOP(KDLEN,KDBDY,ILEN,KHORIZ,IMXCOUNT,ICOUNT,&
       &  IPNLV,ZTF5_2D,ZQF5_2D,&
       &  ZCLWF5_2D, ZCIWF5_2D,ZCSWF5_2D,ZCRWF5_2D,ZCGWF5_2D,&
       &  ZGEOPF5_2D,IDF,ZXPP_2D)

      ZRHMIN=-0.2_JPRB
      ZRHMAX=1.2_JPRB
      DO JPROF = 1, KHORIZ
        CALL GPRH(.TRUE.,KDLEN,1,ILEN,NFLEVG,ZRHMAX,ZRHMIN,&
         & ZQF5_2D(1:KDLEN,1:NFLEVG,JPROF),ZTF5_2D(1:KDLEN,1:NFLEVG,JPROF),&
         & ZPXP5_2D(1:KDLEN,1:NFLEVG,2,JPROF),ZPES(1:KDLEN,1:NFLEVG,JPROF),&
         & ZPRH(1:KDLEN,1:NFLEVG,JPROF))
      ENDDO
      CALL INV_REFL1DSTAT(KDLEN,KDBDY,ILEN,KHORIZ,IMXCOUNT,ICOUNT,&
       & IPNLV,ZTF5_2D,ZPRH(1:KDLEN,1:NFLEVG,1:KHORIZ),ZXPP_2D,ZGEOPF5_2D,ZPRESF5_2D,IDF)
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
  IF( LRTTOV_INTERPOL )THEN
    CALL HRADP_ML(1,KDLEN,ILEN,KSET,ZNVANG,ZZEANG,ICOEF,&
     & ZPRESF5,ZPRESH5,ZTF5,ZQF5,&
     & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5,ZO3F5,YDGOM)
    ALLOCATE(ZTAU(KDLEN,IMXBDY,NFLEVG+1))
    ALLOCATE(ZRADCLDLEV(KDLEN,IMXBDY,NFLEVG+1))
  ELSE
    IF(SATGRP_TABLE(IGRP)%CLD_RTCALC_SCREEN)THEN
      CLPP='TVC'
      IDFS=NPNAV+3
    ELSE
      CLPP='TV1'
      IDFS=NPNAV
    ENDIF
    ALLOCATE(ZTQOPP5(KDLEN,NLSAT,IDFS))
    ALLOCATE(ZPRES(KDLEN,NLSAT))
    ALLOCATE(ZTAU(KDLEN,IMXBDY,NLSAT))
    ALLOCATE(ZRADCLDLEV(KDLEN,IMXBDY,NLSAT))

!*          5.1.1 Postprocess T, q and O3 to fix pressure levels

    ICOUNT(:)=NLSAT
    DO JLEV=1,NLSAT
      ZPRES(:,JLEV) = RADPRE(JLEV)
    ENDDO

    CALL PPOBSA(KDLEN,ILEN,NLSAT,CLPP,IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
     & ZPRES,ZOROG5,&
     & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,&
     & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
     & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
     & IDFS,ZTQOPP5,YDGEMSPROF5=YLGEMSPROF5)

!*          5.1.2 Various other preparations


    CALL HRADP(1,KDLEN,ILEN,IDFS,KSET,ZOROG5,ZOROGOB,ZNVANG,ZZEANG,ICOEF,&
     & ZPRESH5,ZPRESF5,ZTF5,ZTSTAR5,ZT05,ZTQOPP5,&
     & ZLS5,ZCI5,ZPS5,ZTS5,ZT2M_TOVS5,ZQ2M_TOVS5,ZCTOP_TOVS5,ZCAMT_TOVS5,YDGOM)

  ENDIF
ENDIF

!*          5.2   1D-Var for TOVS (obsolete)

!*          5.3    SSMI 1DVAR (obsolete)

!*          5.4    Rad-1C preparations
!*          5.4.1 Fill the input arrays with model values
!*          5.4.2 Estimate (and load into obs. array) bias/sdev 

IF(LLRAD1C) THEN

  OBS_LOOP_1C_A: DO JOBS= 1, ILEN

    CALL RAD1COBE(JOBS,ISENSOR)  
    IF( .NOT. LVARBC )THEN
      CALL ABOR1('HRETR: H&K-bias correction has been removed from IFS') 
    ENDIF
    ZAZIANG(JOBS)    = SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)! Satellite azimuth angle, for some
    ZSOLZENANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_ZENITH_AT_SAT)! Solar zenith angle, always filled
    ZSOLAZIANG(JOBS) = SATHDR(JOBS,MDB_SOLAR_AZIMUTH_AT_SAT)! Solar azimuth angle, always filled
    IOBTIME = ROBHDR(JOBS,MDBETM)
    ZSOLHOUR(JOBS) = MOD(IOBTIME/10000 + MOD(IOBTIME/100, 100)/60.0_JPRB &
     &             + ZLON(JOBS)/15.0_JPRB + 24.0_JPRB, 24.0_JPRB) 

  ENDDO OBS_LOOP_1C_A

!*          5.4.3 Variational bias correction

  ALLOCATE(ZVPOBS(KDLEN,IMXBDY))
  ZVPOBS(:,:)=RMDI
  ICOUNT(1:ILEN) = 0
  IF (LVARBC) THEN
    ALLOCATE(ZVARBC(KDLEN,IMXBDY),ZXPRED(0:JPMXNPRED,ILEN),IXVARBC(KDLEN,IMXBDY))
    IXVARBC(:,:)=0
    ZXPRED(:,:)=RMDI 
  ENDIF
  DO IBODY=1,MLNKH2B(ILEN+1)-1
    JOBS = MBODYJOBS(IBODY)
    JBODY = IBODY + 1 - MLNKH2B(JOBS)
    IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
    IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50) .AND. ROBODY(IBODY,MDBVAR) /= RMDI) THEN ! Radiance datum
      ICOUNT(JOBS)=ICOUNT(JOBS)+1        
      ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
      IF (LVARBC) THEN
        IXVARBC(JOBS,ICOUNT(JOBS)) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)
      ENDIF
    ENDIF
  ENDDO

  IF (LVARBC) THEN

    CALL VARBC_PRED_RAD (KDLEN, ILEN,  &
     & ZPRESF5, ZGEOPF5(:,1:NFLEVG), ZQF5(:,1:NFLEVG), ZLS5(:), ZCI5(:), ZTS5(:), &
     & ZUF5(:,NFLEVG), ZVF5(:,NFLEVG), ZNVANG, ZSOLZENANG, ZSOLHOUR, &
     & NFLEVG, JPMXNPRED, ZXPRED, LDSTATS=.FALSE.)

    CALL VARBC_BIAS (IXVARBC, IMXBDY, ICOUNT, KDLEN, ILEN, &
     & JPMXNPRED, ZXPRED, ZVARBC)
    IF (.NOT. LMONITOR_OBSTATFC) THEN
      ICOUNT(:) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)
        JBODY = IBODY + 1 - MLNKH2B(JOBS)
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50) .AND. ROBODY(IBODY,MDBVAR) /= RMDI) THEN ! Radiance datum
          ICOUNT(JOBS) = ICOUNT(JOBS) + 1
          ROBODY(IBODY,MDBTORB)              = ZVARBC(JOBS,ICOUNT(JOBS))
        ENDIF
      ENDDO
    ENDIF
    DEALLOCATE(ZVARBC,ZXPRED,IXVARBC)
  ENDIF


!*          5.4.4 Estimate (and load into obs. array) surface emissivity values

  OBS_LOOP_1C_B: DO JOBS= 1, ILEN
    ZU10IN = ZUF5(JOBS,NFLEVG)              ! 10m u-component
    ZV10IN = ZVF5(JOBS,NFLEVG)              ! 10m v-component
    ZORIN  = ZOROG5(JOBS)/RG                ! orography (in metres)
    ZWSIN  = ZWS5(JOBS)*1000._JPRB          ! soil wetness
    ZSNIN  = ZSN5(JOBS)*1000._JPRB          ! snow depth

    ISUR_M=0
    ZBATS_VEG=0

    IF (L_SCREEN_CALL) THEN

      CALL RAD1CEMIS(JOBS,ISENSOR,ZNVANG(JOBS),ZZEANG(JOBS),&
       & ZLS5(JOBS),ZTS5(JOBS),ZCI5(JOBS),&
       & ZSNIN,ZWSIN,ZLAT(JOBS),ZLON(JOBS),IFOVOB(JOBS),&
       & .FALSE.,ISUR_M,ZBATS_VEG)
    ENDIF

!*          5.4.5 Load into obs. array other variables for feedback
    SATPRED(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) = ZTS5(JOBS)
    SATPRED(JOBS,MDB_SURFACE_CLASS) = ISUR_M 
    SATPRED(JOBS,MDB_T2M) = ZT2M_TOVS5(JOBS)

!*          5.4.6 REJECT BAD AQUA OBSERVATIONS: IF BAD ZENITH ANGLE REJECT ALL AMSUA CHANNELS

    IF((ISENSOR == INST_ID_AMSUA) .AND. (ISERIES==PLATFORM_ID_EOS)) THEN

      ZSWATH_WIDTH_AMSUA=48.333333_JPRB*RADIANS
      ZFOV_SPACING_AMSUA=3.333333_JPRB*RADIANS
      ZANG_SCAN_AMSUA=-ZSWATH_WIDTH_AMSUA+(IFOVOB(JOBS)-1)*ZFOV_SPACING_AMSUA

      ZANG_ZENI_AMSUA = ABS(ASIN( SIN(ZANG_SCAN_AMSUA) *(RA+ZHSAT_AQUA)/RA))*RDEGREES

      IF(ABS(ZZEANG(JOBS)-ZANG_ZENI_AMSUA) > 5) THEN  
        DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
          IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
          ROBODY(JBODY,MDBVAR)=RMDI 
          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%DATUM_REDUNDANT)
        ENDDO
      ENDIF
    ENDIF

!*          5.4.7 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMI,AMSRE,TMI (Removed)

!*          5.4.8 REJECT FOR CLOUDS/RAIN AND LAND/SEAICE SSMIS (Removed)

!*          5.4.9 REJECT SEVIRI DATA CONSIDERING CLOUD PRODUCTS FROM CMS

    IF( ISENSOR == MSENSOR_MSG_HR ) THEN

      ICLDTYPE   = INT(SATHDR(JOBS,MDB_CLDNE1_AT_RADIANCE))   ! Cld type as computed by CMS
      ICLDTYPEQF = INT(SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE))
      ICLDTYPEQF = IBITS(ICLDTYPEQF,7,2)                   ! Quality of the processing

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))                ! Channel number

        IF( ICLDTYPEQF /= 1 .OR. &
         & ((ICHAN == 2 .OR. ICHAN == 3) .AND. (ICLDTYPE == 0 .OR. ICLDTYPE == 3 .OR. ICLDTYPE == 4 .OR. &
         &                    ICLDTYPE >= 9)) .OR. &
         & ((ICHAN == 1 .OR. ICHAN == 4 .OR. ICHAN == 5 .OR. ICHAN == 6 .OR. ICHAN == 7 .OR. ICHAN == 8).AND. &
         &  (ICLDTYPE /= 1 .AND. ICLDTYPE /= 2))) THEN

          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%DATUM_REDUNDANT)
        ENDIF

      ENDDO
    ENDIF

!*          5.4.10 REJECT SEVIRI CSR DATA CONSIDERING PERCENTAGE OF CLEAR AIR

    IF( LMFSCREEN .AND. (ISENSOR == INST_ID_SEVIRI) ) THEN

      DO JBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ZCLEAR   = ROBODY(JBODY,MDBPRL)
        IF (ZCLEAR < 70.) THEN
          ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
          ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%DATUM_REDUNDANT)
        ENDIF
      ENDDO
    ENDIF

  ENDDO OBS_LOOP_1C_B

!*          6.   Surface emissivity/skin temp. computation 

  IF (      LDYN_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR) &
   &   .OR. LATLAS_EMIS(ISENSOR).OR.&
   & ((ISENSOR==INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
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
    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVPOBS = RMDI
    IC2I   = RMDI
    ZOBS   = RMDI

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
        ZOBSV=ROBODY(IBODY,MDBVAR)
        ZBIAS = ROBODY(IBODY, MDBTORB)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                   ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
          IF(((ISENSOR==INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR. &
           &((ISENSOR==INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
            ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV-ZBIAS
          ELSE
            ZOBS (JOBS,ICOUNT(JOBS)) = ZOBSV
          ENDIF
          !emissivity atlas is passed for Tskin retrievals to RADTR()
          !through ZEM5. It was filled in RAD1CEMIS() subroutine.
          IF (ZLS5(JOBS) >= RLSTH_EMIS) THEN
            !over land and land-sea mixture, initialize ZEM5 with
            !"dummy" emissivity. It will substitute missing atlas cases
            !for Tskin retrievals, but will be later replaced with
            !dynamic emissivies.
            IF (ISENSOR==MSENSOR_MSG_HR) THEN
              ! IR
              ZEM5(JOBS,ICOUNT(JOBS)) = 0.98_JPRB
            ELSE
              ! MW
            ZEM5(JOBS,ICOUNT(JOBS)) = &
             & 0.55_JPRB * (1.0_JPRB-ZLS5(JOBS)) + &
             & 0.95_JPRB * ZLS5(JOBS)
            ENDIF
          ELSE
            !over sea, set to "old" emissivity (i.e 2.0)
            ZEM5(JOBS,ICOUNT(JOBS))=SATBODY(IBODY,MDB_EMIS_RTIN)
          ENDIF
          IF( ZLS5(JOBS) > RLSTH_ATLAS ) THEN
            ZATLAS_EMIS = SATBODY(IBODY,MDB_EMIS_ATLAS)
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
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF

    IF( LRTTOV_INTERPOL )THEN

      CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,ILEN,IMXBDY,ICOUNT,&
       & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS,&
       & SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM,&
       & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
       & ZPRESF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
       & ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
       & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
       & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV, &
       & POBS=ZOBS, PTAUSFC=ZTAUSFC, PVAROUT=ZVAROUT, YDGEMSPROF=YLGEMSPROF5)

    ELSE

      CALL RADTR(ICOEF,ISENSOR,KDLEN,ILEN,IDFS,IMXBDY,ICOUNT,ZVPOBS,&
       & SATGRP_TABLE(IGRP)%CLD_RTCALC_SCREEN,&
       & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
       & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
       & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
       & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV, &
       & POBS=ZOBS, PTAUSFC=ZTAUSFC, PVAROUT=ZVAROUT, YDGEMSPROF=YLGEMSPROF5)

    ENDIF

    IF ((LCO2_DIAG_AIRS.AND.(ISENSOR == INST_ID_AIRS)).OR.&
     & (LCO2_DIAG_IASI.AND.(ISENSOR == INST_ID_IASI))) THEN
      ZEFF_PTOP(:,3)=ZCTOP_TOVS5
      ZEFF_NE(:,3)=  ZCAMT_TOVS5
    ENDIF

!*          7.2.8 Estimation of Jacobian peak level

    IF (LECMWF) THEN
    IF(      .TRUE.                    & 
!!$     &  ISENSOR == INST_ID_AIRS  .OR. & 
!!$     &  ISENSOR == INST_ID_IASI  .OR. & 
!!$     &  ISENSOR == INST_ID_CRIS  .OR. &
!!$     &  ISENSOR == INST_ID_AMSUA .OR. & 
!!$     &  ISENSOR == INST_ID_AMSUB .OR. & 
!!$     &  ISENSOR == INST_ID_HIRS  .OR. & 
!!$     &  ISENSOR == INST_ID_MVIRI  .OR. & 
!!$     &  ISENSOR == INST_ID_SEVIRI  .OR. & 
!!$     &  ISENSOR == INST_ID_GOESIM  .OR. & 
!!$     &  ISENSOR == INST_ID_MTSATIM  .OR. & 
!!$     &  ISENSOR == INST_ID_MHS        & 
     &                                 ) THEN
      DO JOBS = 1,ILEN
        CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),NFLEVG,                        &
         & ZTAU(JOBS,:,1:NFLEVG),    &
         & ZPRESF5(JOBS,:), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )

      ENDDO
      ICOUNT(1:ILEN) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)
        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
          ZOBSV=ROBODY(IBODY,MDBVAR)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1

            SATBODY(IBODY,MDB_JACOBIAN_PEAK)=ZPEAKP(JOBS,ICOUNT(JOBS),1)                                   
            SATBODY(IBODY,MDB_JACOBIAN_PEAKL)=IPEAKL(JOBS,ICOUNT(JOBS),1)
            SATBODY(IBODY,MDB_JACOBIAN_HPEAK)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
            SATBODY(IBODY,MDB_JACOBIAN_HPEAKL)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
          ENDIF
        ENDIF
      ENDDO
    ENDIF
    ENDIF

    IF (      LDYN_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR) &
     &   .OR. LATLAS_EMIS(ISENSOR)) THEN

      ! Available emissivities at this point:
      !   * FASTEM for land<0.01 and seaice<0.5 in ZVAROUT(3,:)
      !   * Kelly&Bauer emissivity over seaice>0.5 (in emis_rtin@radiance_body)
      !   * dynamic emissivity (or RMDI in some cases!) everywhere - ZVAROUT(2,:)
      !   * atlas in SATBODY(:,MDB_EMIS_ATLAS) for land > 0.8, RMDI otherwise

!*          6.3   Update emissivities

      ! First pass through data:
      !  * map channel numbers (ICHAN) to the ZVAROUT array indexes (IC2I)
      !    (ZVAROUT array contains retrieved emissivities but only for non-missing
      !    channels, therefore channel number cannot be used as an index)
      !  * check if atlas emissivity is available for QC channel.

      IC2I(:,:) = -1

      ICOUNT(1:ILEN) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)
        IF (ROBODY(IBODY,MDBVNM)==NVNUMB(50)) THEN             ! Radiance datum
          ICHAN = NINT(ROBODY(IBODY,MDBPPP))
          ZOBSV = ROBODY(IBODY,MDBVAR)
          IF (ZOBSV /= RMDI) THEN
            ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data
            IC2I(JOBS,ICHAN) = ICOUNT(JOBS)
          ENDIF
        ENDIF
      ENDDO

      ! second pass: assign emissivity for each radiance datum

      ICOUNT(1:ILEN) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)

        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN            ! Radiance datum
          ICHAN = NINT(ROBODY(IBODY,MDBPPP))                   ! Chan number from body
          ZOBSV = ROBODY(IBODY,MDBVAR)

          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS) = ICOUNT(JOBS)+1                      ! Count rad. data

          ! Store atmospheric transmissivity
            SATBODY(IBODY,MDB_TAUSFC)=ZTAUSFC(JOBS,ICOUNT(JOBS)) !* atmospheric transmissivity

            IF (ZLS5(JOBS) >= RLSTH_EMIS .AND. ZCI5(JOBS) < ZLS5(JOBS)) THEN ! land/coast

              ! get dummy emissivity
              IF (ISENSOR == MSENSOR_MSG_HR) THEN
                ! IR
                ZDUMMY_EMIS = 0.98_JPRB
              ELSE
                ! MW
                ZDUMMY_EMIS = 0.55_JPRB * (1.0_JPRB-ZLS5(JOBS)) + 0.95_JPRB * ZLS5(JOBS)
              ENDIF

              ! get atlas emissivity, but only for land fraction > 0.8
              ZATLAS_EMIS = RMDI
              IF (ZLS5(JOBS) > RLSTH_ATLAS) THEN
                ZATLAS_EMIS = SATBODY(IBODY,MDB_EMIS_ATLAS)   ! can be RMDI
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

                IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB &
                 & .AND. ICHAN/=IEMIS_CHAN) THEN
                  SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW
                  ! If atlas available - use it to check dynamic emissivity
                  IF (LCHECK_DYNEMIS .AND. &
                     & ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                    IF (ABS(ZEMIS_NEW-ZATLAS_EMIS) > 0.2_JPRB) THEN
                      SATBODY(IBODY,MDB_EMIS_RTIN) = ZATLAS_EMIS
                    ENDIF
                  ENDIF
                ELSEIF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                  SATBODY(IBODY,MDB_EMIS_RTIN) = ZATLAS_EMIS
                ELSE
                  !both atlas and dyn. emissivity is missing -
                  !use "dummy" emissivity                
                  SATBODY(IBODY,MDB_EMIS_RTIN)  = ZDUMMY_EMIS
                ENDIF


              ! Atlas or dynamic skin temperature option:
              ! emis_rtin@radiance_body (filled with K&B emissivities
              ! at this point) will be filled either with atlas emissivity (if
              ! sensible), dynamic emissivity (if sensible) or "dummy" emissivity
              ! as a last resort.

              ELSE

                IF (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB) THEN
                  !use atlas where available (never available for 0.01<land<0.8)
                  SATBODY(IBODY,MDB_EMIS_RTIN) = ZATLAS_EMIS
                ELSEIF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB ) THEN
                  !use dyn.emis. for missing atlas (in particular for 0.01<land<0.8)
                  SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW
                ELSE
                  !atlas and dynamic emissivities are missing, use "dummy" emissivity
                  SATBODY(IBODY,MDB_EMIS_RTIN)  = ZDUMMY_EMIS
                ENDIF

              ENDIF

              ! If both dynamic emissivity and atlas are missing reject surface
              ! sensitive channels
              IF ((LDYN_EMIS(ISENSOR) .OR. LATLAS_EMIS(ISENSOR) .OR. LDYN_TSKIN(ISENSOR)) &
                    &.AND. .NOT.( &
                    &   (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) .OR. &
                    &   (ZATLAS_EMIS > 0.01_JPRB .AND. ZATLAS_EMIS <= 1.0_JPRB))) THEN

                IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7) &
                 & .OR. ISENSOR==INST_ID_AMSUB &
                 & .OR. ISENSOR==INST_ID_MHS &
                 & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16)) &
                 & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8)) &
                 & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

                      ROBODY(IBODY,MDBDEV1) = ZCHEV1(ROBODY(IBODY,MDBDEV1), &
                        & ND1EVENT%BAD_EMISSIVITY)
                      ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT(ROBODY(IBODY,MDBDSTA))
                ENDIF
              ENDIF
          
            !  Dynamic emissivity option for sea ice
            ELSEIF ((ZTS5(JOBS) < RTSTH_ICE .OR. ZCI5(JOBS) >= RISTH) &
              & .AND. LDYN_EMIS(ISENSOR) &
              & .AND. LDYN_ICE(ISENSOR)) THEN

              ! get dummy emissivity
              ZDUMMY_EMIS = 0.8_JPRB
              ZEMIS_NEW = RMDI
              IEMIS_CHAN = MEMIS_CHAN_ICE(ISENSOR,ICHAN)

              IF (      IEMIS_CHAN >= 1 &
               &  .AND. IEMIS_CHAN <= SATGRP_TABLE(IGRP)%NRTCHANNELS ) THEN
                IF (IC2I(JOBS,IEMIS_CHAN) >= 1) THEN
                  ZEMIS_NEW = ZVAROUT(JOBS,IC2I(JOBS,IEMIS_CHAN),2) !can be RMDI
                ENDIF
              ENDIF

              IF (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB) THEN

                ! Fill emis_rtin@radiance_body wihh dynamic emissivity
                SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW

                ! Apply instrument specific corrections :

                !AMSU-B and MHS : Correction based on the 150Ghz Tb
                IF (ANY(ISENSOR==(/INST_ID_AMSUB,INST_ID_MHS/))) THEN   
                  IF (IC2I(JOBS,2)>=1 .AND. IC2I(JOBS,1)>=1) THEN
                    ! in this case IC2I(JOBS,1)=1 and IC2I(JOBS,2)=2
                    ZDIFF_AMB = (ZOBS(JOBS,2)-ZOBS(JOBS,1)) / ZTS5(JOBS)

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
                          SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW2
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
                          SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW2
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                  
                ! ATMS : Correction based on the 165Ghz Tb. only for 89-183 GHz channels 
                ELSEIF (ISENSOR==INST_ID_ATMS .AND. ICHAN >= 16) THEN
                  IF (IC2I(JOBS,16) >= 1 .AND. IC2I(JOBS,17) >= 1) THEN
                    ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,17))-ZOBS(JOBS,IC2I(JOBS,16))) &
                    &           / ZTS5(JOBS)

                    IF(IEMIS_CHAN == 17)THEN                      
                      ! correction for ch16 only, if correction is sensible
                      IF(ICHAN==16) THEN
                        ZEMIS_NEW2 = ZEMIS_NEW - ZDIFF_AMB + 0.01_JPRB
                        IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                          SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW2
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
                          SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW2
                        ENDIF
                      ENDIF  
                    ENDIF
                  ENDIF
                 
                ! SSMI/S : Correction based on the 150Ghz Tb. only for channel
                ! in H2O band (i.e channels 8,9,10,11)
                ELSEIF (ISENSOR==INST_ID_SSMIS .AND. ICHAN >= 8 .AND. ICHAN <= 11) THEN
                  IF (IC2I(JOBS,8) >= 1 .AND. IC2I(JOBS,18) >= 1) THEN
                    ZDIFF_AMB = (ZOBS(JOBS,IC2I(JOBS,8))-ZOBS(JOBS,IC2I(JOBS,18))) &
                    &           / ZTS5(JOBS)
                    IF (ZDIFF_AMB > 0) THEN
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.02_JPRB
                    ELSE
                      ZEMIS_NEW2 = ZEMIS_NEW + ZDIFF_AMB - 0.04_JPRB
                    ENDIF
                    IF (ZEMIS_NEW2 > 0.01_JPRB .AND. ZEMIS_NEW2 <= 1.0_JPRB) THEN
                      ! take dynamic emissivities 
                      SATBODY(IBODY,MDB_EMIS_RTIN) = ZEMIS_NEW2
                    ENDIF
                  ENDIF

                ENDIF

              ELSE ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)

                ! If dynamic emissivity is missing reject surface sensitive channels
                IF (    (ISENSOR==INST_ID_AMSUA .AND. ICHAN<=7) &
                 & .OR. ISENSOR==INST_ID_AMSUB &
                 & .OR. ISENSOR==INST_ID_MHS & 
                 & .OR. (ISENSOR==INST_ID_ATMS .AND. (ICHAN<=8 .OR. ICHAN>=16)) &
                 & .OR. (ISENSOR==INST_ID_SSMIS .AND. (ICHAN<=4 .OR. ICHAN>=8)) &
                 & .OR. (ISENSOR==INST_ID_MWTS2 .AND. (ICHAN<=6)) ) THEN

                  ROBODY(IBODY,MDBDEV1) = ZCHEV1(ROBODY(IBODY,MDBDEV1),ND1EVENT%BAD_EMISSIVITY)
                  ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT(ROBODY(IBODY,MDBDSTA))
                ENDIF

              ENDIF ! (ZEMIS_NEW > 0.01_JPRB .AND. ZEMIS_NEW <= 1.0_JPRB)
  
            ENDIF ! end of emissivity retrieval over sea-ice
  
            ! In any case, store results in the ODB
  
            SATBODY(IBODY,MDB_EMIS_RETR)=ZVAROUT(JOBS,ICOUNT(JOBS),2) !* dynamic emis
            IF (SATBODY(IBODY,MDB_EMIS_ATLAS) /= RMDI .OR. &
                           &              SATBODY(IBODY,MDB_EMIS_RTIN) > 1.5_JPRB) THEN
              !store retrieved skin temperature for non-missing atlas cases and over sea
              SATBODY(IBODY,MDB_SKINTEMP_RETR)=ZVAROUT(JOBS,ICOUNT(JOBS),1)
            ELSE
              !discard skin temperature retrieved with "dummy" emissivity
              SATBODY(IBODY,MDB_SKINTEMP_RETR)=RMDI
            ENDIF

              ! update skin temperature for the dynamic skin temperature
              ! option for non-missing atlas cases over land>0.8

            IF (LDYN_TSKIN(ISENSOR)) THEN
              ITSKIN_CHAN=MTSKIN_CHAN(ISENSOR)
              IF (ICHAN==ITSKIN_CHAN) THEN
                IF (ZLS5(JOBS)>RLSTH_ATLAS) THEN
                  IF (SATBODY(IBODY,MDB_EMIS_ATLAS) > 0.01_JPRB &
                  & .AND. SATBODY(IBODY,MDB_EMIS_ATLAS) <= 1.0_JPRB) THEN
                    IPOSM = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)
                    IF (IC2I(JOBS,ITSKIN_CHAN)<1 .OR. IC2I(JOBS,ITSKIN_CHAN)>IMXBDY) THEN
                      CALL ABOR1('HRETR: Invalid array index')
                    ENDIF
                    ZSKIN_NEW(1) = ZVAROUT(JOBS,IC2I(JOBS,ITSKIN_CHAN),1)
                    IF ((ZSKIN_NEW(1) > 90.0_JPRB).AND.(ZSKIN_NEW(1) < 360.0_JPRB)) THEN
                      SATPRED(JOBS,MDB_SKINTEMP_AT_RADIANCE(1)) = ZSKIN_NEW(1)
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

      ICOUNT_IMAGER(1:ILEN)=I_IMAGER_CHANS

      ALLOCATE(ZVPOBS_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZEM5_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZTBCLR_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(ZTBTOT_IMAGER(KDLEN,I_IMAGER_CHANS))
      ALLOCATE(Z_IMAGER_CL_FRACTION(KDLEN,I_IMAGER_CLUSTERS))
      ALLOCATE(Z_IMAGER_CL_MEAN(KDLEN,I_IMAGER_CHANS,I_IMAGER_CLUSTERS))
      ALLOCATE(Z_IMAGER_OV_STDDEV(KDLEN,I_IMAGER_CHANS))

      DO IBODY=1,I_IMAGER_CHANS
        ZVPOBS_IMAGER(1:ILEN,IBODY)=IBODY
      ENDDO

      ZEM5_IMAGER(1:ILEN,:)=0.0
      ZTBCLR_IMAGER=RMDI
      ZTBTOT_IMAGER=RMDI
      Z_IMAGER_CL_FRACTION=RMDI
      Z_IMAGER_CL_MEAN=RMDI
      Z_IMAGER_OV_STDDEV=RMDI

    ENDIF


    ZPEAKP(:,:,:)=RMDI           
    IPEAKL(:,:,:)=RMDI           
    ZEM5(1:ILEN,:)=1.0_JPRB
    ZVPOBS = RMDI
    ZOBS   = RMDI
    ZOBSC  = RMDI
    ZTBCLR = RMDI
    ZTBTOT = RMDI
    ZCLDLEV= RMDI
    ZTAUSFC  = RMDI
    ICLDFLG= 0

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)


      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN       ! Radiance datum
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                     ! Count rad. data
          ZVPOBS(JOBS,ICOUNT(JOBS))=ROBODY(IBODY,MDBPPP)
          ZEM5  (JOBS,ICOUNT(JOBS))=SATBODY(IBODY,MDB_EMIS_RTIN)  ! Emissivity
          ZBIAS                    =ROBODY(IBODY,MDBTORB)
          ZOBS  (JOBS,ICOUNT(JOBS))=ZOBSV
          ZOBSC (JOBS,ICOUNT(JOBS))=ZOBSV-ZBIAS

!* to avoid mismatch between preset emissivities and land/sea flag b/w loops
          IF (ZEM5(JOBS,ICOUNT(JOBS)) > 1.0_JPRB .AND. ZLS5 (JOBS) >= 0.01_JPRB) THEN
            ZEM5(JOBS,ICOUNT(JOBS))=1.0_JPRB
            ROBODY(IBODY,MDBFOE)=999.0_JPRB
          ENDIF
        ENDIF
      ENDIF
    ENDDO


!*          7.2.1  Interface to the actual radiation code : RTTOV

    IF (.NOT.LECMWF) THEN
      ZCCF5  = 0.0_JPRB
      ZCLWF5 = 0.0_JPRB
      ZCIWF5 = 0.0_JPRB
    ENDIF


    IF( LRTTOV_INTERPOL )THEN

      CALL RADTR_ML(ICOEF,ISENSOR,KDLEN,ILEN,IMXBDY,ICOUNT,&
       & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS,&
       & SATGRP_TABLE(IGRP)%CLD_RTCALC_SCREEN,&
       & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
       & ZPRESF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
       & ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
       & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
       & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV, &
       & PCLDLEV=ZCLDLEV, PTAUSFC=ZTAUSFC, YDGEMSPROF=YLGEMSPROF5)

      IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN   ! Forward modelling of collocated imager data

        ALLOCATE(ZTAU_IMAGER(KDLEN,I_IMAGER_CHANS,NFLEVG+1))
        ALLOCATE(ZRADCLDLEV_IMAGER(KDLEN,I_IMAGER_CHANS,NFLEVG+1))

        CALL RADTR_ML(ICOEF_COLLOC,ISENSOR_IMAGER,KDLEN,ILEN,&
         & I_IMAGER_CHANS,ICOUNT_IMAGER,&
         & SATGRP_TABLE(IGRP)%NTOPLEVELS,ZVPOBS_IMAGER,&
         & .FALSE.,& ! There is no AVHRR complex cloud at the moment
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZPRESF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
         & ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
         & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5_IMAGER,&
         & ZTBCLR_IMAGER, ZTBTOT_IMAGER, ZTAU_IMAGER, ZRADCLDLEV_IMAGER, YDGEMSPROF=YLGEMSPROF5)

      ENDIF

    ELSE

      CALL RADTR(ICOEF,ISENSOR,KDLEN,ILEN,IDFS,IMXBDY,ICOUNT,ZVPOBS,&
       & SATGRP_TABLE(IGRP)%CLD_RTCALC_SCREEN,&
       & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
       & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
       & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5,&
       & ZTBCLR, ZTBTOT, ZTAU, ZRADCLDLEV, &
       & PCLDLEV=ZCLDLEV, PTAUSFC=ZTAUSFC, YDGEMSPROF=YLGEMSPROF5)

      IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN   ! Forward modelling of collocated imager data

        ALLOCATE(ZTAU_IMAGER(KDLEN,I_IMAGER_CHANS,NLSAT))
        ALLOCATE(ZRADCLDLEV_IMAGER(KDLEN,I_IMAGER_CHANS,NLSAT))

        CALL RADTR(ICOEF_COLLOC,ISENSOR_IMAGER,KDLEN,ILEN,IDFS,&
         & I_IMAGER_CHANS,ICOUNT_IMAGER,ZVPOBS_IMAGER,&
         & .FALSE.,& ! There is no AVHRR complex cloud at the moment
         & ZZEANG,ZAZIANG,ZSOLZENANG,ZSOLAZIANG,ZLAT,ZLON,ZOROG5,&
         & ZTQOPP5,ZPS5,ZTS5,ZLS5,ZT2M_TOVS5,ZQ2M_TOVS5,&
         & ZCTOP_TOVS5,ZCAMT_TOVS5,ZUF5(1,NFLEVG),ZVF5(1,NFLEVG),ZEM5_IMAGER,&
         & ZTBCLR_IMAGER, ZTBTOT_IMAGER, ZTAU_IMAGER, ZRADCLDLEV_IMAGER)

      ENDIF

    ENDIF

!*          7.2.8 Estimation of Jacobian peak level 

    IF(LECMWF)THEN
    IF(    .TRUE.                           & 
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
      DO JOBS = 1,ILEN
        CALL JACOBIAN_PEAK(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),NFLEVG,&
         & ZTAU(JOBS,:,1:NFLEVG), &
         & ZPRESF5(JOBS,:), ZPEAKP(JOBS,:,:), IPEAKL(JOBS,:,:) )
      ENDDO

      ICOUNT(1:ILEN) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)
        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
          ZOBSV=ROBODY(IBODY,MDBVAR)
          IF(ZOBSV /= RMDI) THEN
            ICOUNT(JOBS)=ICOUNT(JOBS)+1

            SATBODY(IBODY,MDB_JACOBIAN_PEAK)=ZPEAKP(JOBS,ICOUNT(JOBS),1)
            SATBODY(IBODY,MDB_JACOBIAN_PEAKL)=IPEAKL(JOBS,ICOUNT(JOBS),1)
            SATBODY(IBODY,MDB_JACOBIAN_HPEAK)=ZPEAKP(JOBS,ICOUNT(JOBS),2)
            SATBODY(IBODY,MDB_JACOBIAN_HPEAKL)=IPEAKL(JOBS,ICOUNT(JOBS),2)    
          ENDIF
        ENDIF
      ENDDO
    ENDIF
    ENDIF


!*          7.2.3 AIRS cloud detection using band-ranked channels 

    IF ((ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. ISENSOR == INST_ID_CRIS) ) THEN 
      DO JOBS = 1,ILEN
        IF( LRTTOV_INTERPOL ) THEN
          IMINLEV(:) = MAXLOC( ZPRESF5(JOBS,:) , &
           & MASK =  (ZPRESF5(JOBS,:)/100.0_JPRB < 200._JPRB) )
          IF (ANY(ZPRESF5(JOBS,:)/100.0_JPRB > 900._JPRB)) THEN
            IMAXLEV(:) = MINLOC( ZPRESF5(JOBS,:) , &
             & MASK =  (ZPRESF5(JOBS,:)/100.0_JPRB > 900._JPRB) )
          ELSE
            IMAXLEV(1) = NFLEVG+1
          ENDIF
        ELSE
          IMINLEV(:) =  MAXLOC( RADPRE(:) , &
           & MASK = ( RADPRE(:)/100.0_JPRB < 200._JPRB ))
          IF (ANY(RADPRE(:)/100.0_JPRB > 900._JPRB)) THEN
            IMAXLEV(:) = &
             & MINLOC( RADPRE(:) , MASK =  (RADPRE(:)/100.0_JPRB > 900._JPRB ))
          ELSE
            IMAXLEV(1) = NLSAT+1
          ENDIF
        ENDIF

        IF (LECMWF .AND. ISENSOR==INST_ID_IASI) THEN

          Z_IMAGER_CL_FRACTION(JOBS,1) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL1)
          Z_IMAGER_CL_FRACTION(JOBS,2) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL2)
          Z_IMAGER_CL_FRACTION(JOBS,3) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL3)
          Z_IMAGER_CL_FRACTION(JOBS,4) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL4)
          Z_IMAGER_CL_FRACTION(JOBS,5) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL5)
          Z_IMAGER_CL_FRACTION(JOBS,6) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL6)
          Z_IMAGER_CL_FRACTION(JOBS,7) = SATHDR(JOBS,MDB_AVHRR_FRAC_CL7)

          Z_IMAGER_CL_MEAN(JOBS,2,1) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL1)
          Z_IMAGER_CL_MEAN(JOBS,2,2) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL2)
          Z_IMAGER_CL_MEAN(JOBS,2,3) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL3)
          Z_IMAGER_CL_MEAN(JOBS,2,4) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL4)
          Z_IMAGER_CL_MEAN(JOBS,2,5) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL5)
          Z_IMAGER_CL_MEAN(JOBS,2,6) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL6)
          Z_IMAGER_CL_MEAN(JOBS,2,7) = SATHDR(JOBS,MDB_AVHRR_M_IR1_CL7)
          Z_IMAGER_CL_MEAN(JOBS,3,1) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL1)
          Z_IMAGER_CL_MEAN(JOBS,3,2) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL2)
          Z_IMAGER_CL_MEAN(JOBS,3,3) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL3)
          Z_IMAGER_CL_MEAN(JOBS,3,4) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL4)
          Z_IMAGER_CL_MEAN(JOBS,3,5) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL5)
          Z_IMAGER_CL_MEAN(JOBS,3,6) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL6)
          Z_IMAGER_CL_MEAN(JOBS,3,7) = SATHDR(JOBS,MDB_AVHRR_M_IR2_CL7)

          Z_IMAGER_OV_STDDEV(JOBS,2) = SATHDR(JOBS,MDB_AVHRR_STDDEV_IR)
          Z_IMAGER_OV_STDDEV(JOBS,3) = SATHDR(JOBS,MDB_AVHRR_STDDEV_IR2)

          CALL IMAGER_CLOUD_DETECT( ISENSOR,   &
               & I_IMAGER_CHANS,               &
               & I_IMAGER_CLUSTERS,            &
               & IMAGER_CLOUD_FLAG(JOBS),      &
               & Z_IMAGER_CL_FRACTION(JOBS,:), &
               & Z_IMAGER_CL_MEAN(JOBS,:,:),   &
               & Z_IMAGER_OV_STDDEV(JOBS,:),   &
               & ZTBCLR_IMAGER(JOBS,:) )

        ELSE

          IMAGER_CLOUD_FLAG(JOBS)=0_JPIM

        ENDIF

        CALL CLOUD_DETECT(ISENSOR, IMXBDY,&
         & NINT(ZVPOBS(JOBS,:)),                          &
         & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),                  &
         & ZCLDLEV(JOBS,:),ICLDFLG(JOBS,:),IMINLEV(1), IMAXLEV(1), &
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
      ICOUNT(1:ILEN) = 0
      DO IBODY=1,MLNKH2B(ILEN+1)-1
        JOBS = MBODYJOBS(IBODY)
        IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN
          ICHAN = NINT(ROBODY(IBODY,MDBPPP))                    ! Chan number from body
          ZOBSV=ROBODY(IBODY,MDBVAR)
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

      DO JOBS = 1,ILEN
        LLCHANMISS=.FALSE.
        DO ICHAN=1,15
          IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
        ENDDO
        IF(.NOT.LLCHANMISS)THEN
          CALL HIRS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),  &
           &            ZT05(JOBS), ICLDFLG(JOBS,:))
        ELSEIF (LLP) THEN
          WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for HIRS cloud detect'
          LLP=.FALSE.
        ENDIF
      ENDDO
    ENDIF
!*          6.2.6 IRAS cloud detection

    IF (ISENSOR == INST_ID_IRAS) THEN
      LLP=.TRUE.
      DO JOBS = 1,ILEN
        LLCHANMISS=.FALSE.
        DO ICHAN=1,15
          IF(NINT(ZVPOBS(JOBS,ICHAN))/=ICHAN) LLCHANMISS=.TRUE.
        ENDDO
        IF(.NOT.LLCHANMISS)THEN
          CALL IRAS_CLD(IMXBDY,ZOBSC(JOBS,:)-ZTBCLR(JOBS,:),  &
           &            ZT05(JOBS), ICLDFLG(JOBS,:))
        ELSEIF (LLP) THEN
          WRITE(NULERR,*)'HRETR-WARNING: At least one missing channel for IRAS cloud detect'
          LLP=.FALSE.
        ENDIF
      ENDDO
    ENDIF

!*          6.2.7 HIRS, AIRS and IASI cloud parameter estimation                        

    IF(LTOVSCV .AND. LCLDSINK) THEN
      IF (      ISENSOR == INST_ID_AIRS  &
       &   .OR. ISENSOR == INST_ID_IASI  &
       &   .OR. ISENSOR == INST_ID_CRIS  &
       &   .OR. ISENSOR == INST_ID_HIRS  &
       &   .OR. ISENSOR == INST_ID_IRAS  &
       &   .OR. ISENSOR == INST_ID_SEVIRI   ) THEN
        DO JOBS = 1,ILEN

          CALL CLOUD_ESTIMATE(ISENSOR, IMXBDY,&
           & NINT(ZVPOBS(JOBS,:)),NFLEVG+1,                        &
           & ZTBCLR(JOBS,:),ZOBSC(JOBS,:),ZRADCLDLEV(JOBS,:,:),    &
           & ZPRESF5(JOBS,:), ZEFF_PTOP(JOBS,2), ZEFF_NE(JOBS,2) )

!        reset dodgey cloud parameters to avoid their use in cloud analysis
          IF(        ZTS5(JOBS) <= 275.0_JPRB .OR. &
           &      ZLS5(JOBS) >= 0.01_JPRB .OR. &
           &      ZEFF_PTOP(JOBS,2) > 900.0_JPRB .OR. &
           &      ZEFF_PTOP(JOBS,2) < 100.0_JPRB .OR. &
           & ABS( ZEFF_PTOP(JOBS,2)-ZPS5(JOBS)/100.0_JPRB) < 100.0_JPRB .OR. &
           &      ZEFF_NE(JOBS,2) > 1.0_JPRB .OR. &
           &      ZEFF_NE(JOBS,2) < 0.0_JPRB) THEN
            ZEFF_NE(JOBS,2) = MIN (ZEFF_NE(JOBS,2),0.98_JPRB) !thus can't be overcast and used
          ENDIF

        ENDDO
      ENDIF

      IF (ISENSOR == INST_ID_SEVIRI) THEN
        DO JOBS = 1,ILEN
          IF (ZEFF_NE(JOBS,2) > 0.99_JPRB .AND. ZEFF_NE(JOBS,2) <=1.0_JPRB ) THEN 
            SATHDR(JOBS, MDB_ASR_PCLOUDY_HIGH)=101
            ROBHDR(JOBS,MDBREV1) = ZCHEV1( ROBHDR(JOBS,MDBREV1),NR1EVENT%OVERCAST_IR)
          ENDIF
        ENDDO
      ENDIF
    ENDIF

!*          7.3.1   Save departures to ODB

    ICOUNT(1:ILEN) = 0
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(50)) THEN             ! Radiance datum
        IF(ROBODY(IBODY,MDBPPP)  ==  20 .AND. ISENSOR == INST_ID_HIRS ) CYCLE      ! Radiance datum not hirs 20
        ICHAN = NINT(ROBODY(IBODY,MDBPPP))                    ! Chan number from body
        ZOBSV=ROBODY(IBODY,MDBVAR)
        IF(ZOBSV /= RMDI) THEN
          ICOUNT(JOBS)=ICOUNT(JOBS)+1                         ! Count rad. data
          ZBIAS=ROBODY(IBODY,MDBTORB)
          ZCLROER = ROBODY(IBODY,MDBOER)                       ! original (clear-sky) observation error
          IF(ZBIAS /= RMDI) THEN
            IF(ZTBTOT(JOBS,ICOUNT(JOBS)) /= RMDI) &
              & SATBODY(IBODY,MDB_CLD_FG_DEPAR)=ZOBSV-ZTBTOT(JOBS,ICOUNT(JOBS))-ZBIAS
            IF(ZTBCLR(JOBS,ICOUNT(JOBS)) /= RMDI) &
              & SATBODY(IBODY,MDB_TBCLEAR)=ZTBCLR(JOBS,ICOUNT(JOBS))
            IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. &
             &  ISENSOR == INST_ID_CRIS ) THEN
              SATBODY(IBODY,MDB_RANK_CLD)=ZCLDLEV(JOBS,ICOUNT(JOBS))
            ENDIF

            IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. &
             &  ISENSOR == INST_ID_CRIS .OR. &
             &  ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS) THEN

              IF(LTOVSCV .AND. LCLDSINK) THEN
                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .AND. (ZEFF_NE(JOBS,2) <= 0.99_JPRB &
                 & .OR. (ISENSOR == INST_ID_AIRS .AND. ICHAN > 1000)   &
                 & .OR. (ISENSOR == INST_ID_HIRS .AND. ICHAN > 8)      &
                 & .OR. (ISENSOR == INST_ID_IASI .AND. ICHAN > 1000)   &
                 & .OR. (ISENSOR == INST_ID_CRIS .AND. ICHAN > 560)    &
                 & .OR. (ISENSOR == INST_ID_IRAS .AND. ( ICHAN > 9 .OR. ICHAN == 8 )) )) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
                    ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%CONTAM_CLD_FLAG)
                  ENDIF
                ELSEIF(ICLDFLG(JOBS,ICOUNT(JOBS)) <= -1 .AND. (ZEFF_NE(JOBS,2) <= 0.99_JPRB &
                 & .OR. (ISENSOR == INST_ID_AIRS .AND. ICHAN > 1000)   &
                 & .OR. (ISENSOR == INST_ID_IASI .AND. ICHAN > 1000)   &
                 & .OR. (ISENSOR == INST_ID_CRIS .AND. ICHAN > 560)  )) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
                    ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1), &
                     & ND1EVENT%CONTAM_AEROSOL_FLAG)
                  ENDIF
                ENDIF

              ELSEIF (ISENSOR == INST_ID_IASI .AND. SATGRP_TABLE(IGRP)%CLD_RTCALC_ASSIM &
                     & .AND. LALLSKY_IASI_BACK(ICHAN)) THEN 

                ! AJGDB this needs to be merged with the above so cldsink & allsky channels are compatible

                ! IASI all-sky channels - currently incompatible with cloud sink variable (AJGDB why?)
                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1) THEN 

                  IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) & ! cloudy obs
                    & ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%CONTAM_CLD_FLAG)
                  
                  IF (ICLDFLG(JOBS,ICOUNT(JOBS)) == -1) & ! aerosol-affected obs
                    & ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%CONTAM_AEROSOL_FLAG)

                ENDIF

                ! Model cloud flag set to true when ZTBCLR - ZTBTOT greater than a chosen fraction of original obs error.
                ! Here fraction set to 0.04, chosen to make threshold equal to 0.08 K for humidity channels
                ! which seems to ensure similar amount of cloudy data as in observations
                LLMCLD = ZTBCLR(JOBS,ICOUNT(JOBS)) - ZTBTOT(JOBS,ICOUNT(JOBS)) > 0.04_JPRB*ZCLROER
                IF (LLMCLD) ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1), &
                    & ND1EVENT%MODEL_CLD_FLAG)

                ! Symmetric obs error inflation: larger obs error for cloudy obs or cloudy modelobs
                IF ( ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 .OR. ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 .OR. LLMCLD ) THEN

                  ROBODY(IBODY,MDBOER) = 5.0_JPRB ! Obs error (see RAD1COBE)
                  ROBODY(IBODY,MDBFOE) = 5.0_JPRB ! Final error

                  ! VarQC
                  ! prior probabability of gross error set to 0.5 for cloudy model-obs in all-sky channels
                  !RAQC_RAD1C(MSENSOR_IASI,ICHAN)=0.50_JPRB 
                      
                ENDIF

              ELSE

                IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1 ) THEN
                  IF (.NOT. LMONITOR_OBSTATFC) THEN
                    ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
                    ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%CONTAM_CLD_FLAG)
                  ENDIF
                ENDIF

                ! below addition to be considered, for consistency with all-sky route
                !IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == -1 ) THEN
                !  IF (.NOT. LMONITOR_OBSTATFC) THEN
                !    ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
                !    ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%CONTAM_AEROSOL_FLAG)
                !  ENDIF
                !ENDIF

              ENDIF                

                IF ((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS) THEN
                  IF((ZEFF_NE(JOBS,3)<1._JPRB) .OR.&
                   & (ZEFF_PTOP(JOBS,3)<600_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>950_JPRB).OR.&
                   & (ZLS5(JOBS) >= 0.1_JPRB) .OR.&                            !land
                   & ((ZLS5(JOBS) < 0.1_JPRB).AND.(ZTS5(JOBS) < 275.))) THEN   !seaice
                    SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)= 500._JPRB
                    SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)= 0._JPRB
                  ELSE
                    SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                    SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                    IF (ICHAN > 251) THEN
                      ! Nothing, we are in the case we do not want to modify anything
                    ELSE
                      IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                        ! White-list activation of cloud-affected radiance
                        ROBODY(IBODY,MDBDEV1) = &
                         & ZCHEV1(ROBODY(IBODY,MDBDEV1),ND1EVENT%ASSIM_CLD_FLAG)
                        ROBODY(IBODY,MDBDSTA) = ZCHSTAT_UNREJECT(ROBODY(IBODY,MDBDSTA))
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF

                IF ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI) THEN
                  IF (SATHDR(JOBS,MDB_CLDCOVER_AT_RADIANCE) < 100) THEN
                    ZEFF_PTOP(JOBS,3) = 500._JPRB
                    ZEFF_NE(JOBS,3) = 0._JPRB
                    SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                    SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                  ELSE
                    IF((ZEFF_NE(JOBS,3)<1._JPRB) .OR.&
                     & (ZEFF_PTOP(JOBS,3)<650_JPRB) .OR. (ZEFF_PTOP(JOBS,3)>900_JPRB).OR.&
                     & (ZLS5(JOBS) >= 0.1_JPRB) .OR.&                            ! land
                     & ((ZLS5(JOBS) < 0.1_JPRB).AND.(ZTS5(JOBS) < 275.))) THEN  ! sea ice
                      SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)= 500._JPRB
                      SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)= 0._JPRB
                    ELSE
                      SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE)=ZEFF_PTOP(JOBS,3)
                      SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE)=ZEFF_NE(JOBS,3)
                      IF (ICHAN >= 323) THEN
                        ! Nothing, we are in the case we do not want to modify anything
                      ELSE
                        IF(ICLDFLG(JOBS,ICOUNT(JOBS)) == 1) THEN
                          ! White-list activation of cloud-affected radiance
                          ROBODY(IBODY,MDBDEV1) = &
                           & ZCHEV1(ROBODY(IBODY,MDBDEV1),ND1EVENT%ASSIM_CLD_FLAG)
                          ROBODY(IBODY,MDBDSTA) = ZCHSTAT_UNREJECT(ROBODY(IBODY,MDBDSTA))
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDIF
                ENDIF

              SATBODY(IBODY,MDB_TAUSFC)= ZTAUSFC(JOBS,ICOUNT(JOBS))
            ENDIF
          ENDIF

          IF(ISENSOR == INST_ID_SEVIRI ) THEN
            IF(LTOVSCV .AND. LCLDSINK) THEN
              IF ( ZEFF_NE(JOBS,2) <= 0.99_JPRB )THEN
                ROBODY(IBODY,MDBVAR) = ROBODY(IBODY+1,MDBVAR) 
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF
    ENDDO

! 2: effective cloud parameters from the 2D-cost function (HIRS/AIRS/IASI)

    IF(LTOVSCV .AND. LCLDSINK) THEN
      IF(ISENSOR == INST_ID_AIRS .OR. ISENSOR == INST_ID_IASI .OR. &
       & ISENSOR == INST_ID_HIRS .OR. ISENSOR == INST_ID_IRAS .OR. &
       & ISENSOR == INST_ID_SEVIRI  .OR. ISENSOR == INST_ID_CRIS ) THEN
        DO JOBS = 1,ILEN
          IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
            SATHDR(JOBS,MDB_CLDPTOP1_AT_RADIANCE) = ZEFF_PTOP(JOBS,1)
            SATHDR(JOBS,MDB_CLDNE1_AT_RADIANCE) = ZEFF_NE(JOBS,1)
            SATHDR(JOBS,MDB_CLDPTOP2_AT_RADIANCE) = ZEFF_PTOP(JOBS,2)
            SATHDR(JOBS,MDB_CLDNE2_AT_RADIANCE) = ZEFF_NE(JOBS,2)
            SATHDR(JOBS,MDB_CLDPTOP3_AT_RADIANCE) = ZEFF_PTOP(JOBS,3)
            SATHDR(JOBS,MDB_CLDNE3_AT_RADIANCE) = ZEFF_NE(JOBS,3)
          ENDIF
        ENDDO
      ENDIF
      IF (ISENSOR==INST_ID_IASI) THEN
        DO JOBS=1,ILEN
          SATHDR(JOBS,MDB_AVHRR_FG_IR1)     = ZTBCLR_IMAGER(JOBS,2)
          SATHDR(JOBS,MDB_AVHRR_FG_IR2)     = ZTBCLR_IMAGER(JOBS,3)
          SATHDR(JOBS,MDB_AVHRR_CLOUD_FLAG) = IMAGER_CLOUD_FLAG(JOBS)
        ENDDO
      ENDIF
    ENDIF
    IF(((ISENSOR == INST_ID_AIRS).AND.LCO2_DIAG_AIRS).OR.&
     & ((ISENSOR == INST_ID_IASI).AND.LCO2_DIAG_IASI)) THEN
      DO JOBS = 1,ILEN
        IF (ZEFF_PTOP(JOBS,2) /= RMDI .OR. ZEFF_PTOP(JOBS,3) /= RMDI) THEN
          SATHDR(JOBS,MDB_CLDPTOP1_AT_RADIANCE) = ZEFF_PTOP(JOBS,1)
          SATHDR(JOBS,MDB_CLDNE1_AT_RADIANCE) = ZEFF_NE(JOBS,1)
          SATHDR(JOBS,MDB_CLDPTOP3_AT_RADIANCE) = ZEFF_PTOP(JOBS,3)
          SATHDR(JOBS,MDB_CLDNE3_AT_RADIANCE) = ZEFF_NE(JOBS,3)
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
ENDIF ! IF(LLRAD1C) THEN ...

!*       8.       Bias correction/height reassignment/weights for AMV/SATOBs
!                 ----------------------------------------------------------

IF(IOBSTYPE == NSATOB) THEN

!*       8.0     Observation error contribution due to uncertainty in p

  CALL AMV_OBERR(KDLEN,ILEN,IOBSTYPE, &
   & ZOROG5,ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5, &
   & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
   & ZLAT,ZLON)

!*        8.1    Some preparations

  DO JOBS = 1,ILEN
    DO IBODY = MLNKH2B(JOBS),MLNKH2B(JOBS+1)-1

      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(1))THEN
        ZP(JOBS) = ROBODY(IBODY,MDBPPP)
        ZU(JOBS) = ROBODY(IBODY,MDBVAR) 
      ENDIF
      IF(ROBODY(IBODY,MDBVNM) == NVNUMB(2)) THEN
        ZV(JOBS)= ROBODY(IBODY,MDBVAR)
      ENDIF

    ENDDO
  ENDDO

  CALL AMV_GET_PREDS(KDLEN,ILEN,IOBSTYPE,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5, &
   & ZCLWF5,ZCIWF5,ZCCF5,ZTSTAR5,ZT05,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
   & ZLAT,ZLON,ZU,ZV,ZP)

  IF(SATOBGRP_TABLE(IGRP)%IPCOR > 0)THEN

!*        8.2    Perform reassignment (also old p values are stored)
    CALL AMV_REASSIGN(KDLEN,ILEN,IGRP,ZLAT,ZLON,ZP)  

!*        8.3    Overwrite old pressure 
!OCL NOVREC
    DO IBODY=1,MLNKH2B(ILEN+1)-1
      JOBS = MBODYJOBS(IBODY)
      IF(ZP(JOBS) /= RMDI)THEN
        IF(     ROBODY(IBODY,MDBVNM) == NVNUMB(1)            &! u
         & .OR. ROBODY(IBODY,MDBVNM) == NVNUMB(2))THEN        ! v  
          IF(      ZP(JOBS) - ROBODY(IBODY,MDBPPP) < 10000._JPRB       &
           & .AND. ZP(JOBS) - ROBODY(IBODY,MDBPPP) > -5000._JPRB       &
           & .AND. ZP(JOBS) >= 10000._JPRB) THEN  
            ! Reassign pressure if reassignment not too large
            ! ("not too large": approx. +- 3 sd around mean reassignment)
            ROBODY(IBODY,MDBPPP)     = ZP(JOBS)
            ! Adjust observation errors
            ZCMOER = ROBODY(IBODY,MDBOER)
            ZCMOER = ZCMOER * SATOBGRP_TABLE(IGRP)%OERR_FACTOR
            ROBODY(IBODY,MDBOER) = ZCMOER

            ZCMPER = ROBODY(IBODY,MDBPER)
            IF(ZCMPER == RMDI) THEN
              ZCMFOE = ZCMOER
            ELSE
              ZCMFOE = SQRT(ZCMOER*ZCMOER + ZCMPER*ZCMPER)
            ENDIF
            ROBODY(IBODY,MDBFOE) = ZCMFOE
          ELSE
            ! Reject wind if reassignment too large
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
            ROBODY(IBODY,MDBDEV1) = ZCHEV1( ROBODY(IBODY,MDBDEV1),ND1EVENT%LEVEL_SELECTION)   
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
  OBS_LOOP_O3: DO JOBS= 1, ILEN
    ZSOLEL  = SATHDR(JOBS,MDBRESATSOE)
    CALL REO3BCOR(JOBS,ISATID,ISENSOR,ZSOLEL)
  ENDDO OBS_LOOP_O3

ENDIF

!*       9.1       Bias correction for SCIAMACHY CH4
!                  ---------------------------------

IF(LLREO3) THEN
  ISATID=SATGRP_TABLE(IGRP)%BUFRID
  ISENSOR=SATGRP_TABLE(IGRP)%SENSOR
  OBS_LOOP_CH4: DO JOBS= 1, ILEN
    ZSOLEL  = SATHDR(JOBS,MDBRESATSOE)
    CALL CH4BCOR (JOBS,ISATID,ISENSOR,ZSOLEL)
  ENDDO OBS_LOOP_CH4
ENDIF

!*       10. Observation errors, screening and VarBC for TCWV observations 

IF (LL_TCWV .AND. ISENSOR_GETDB == NSENSOR_MERIS) THEN

!* Apply operator for FG TCWV
  CALL PPPMER(KDLEN,1,ILEN,ZPRESH5(1,NFLEVG),ZORDIF,ZTSTAR5,ZT05,ZP_AT_OBALT)

  ICOUNT(1:ILEN)=1
  CALL PPOBSA(KDLEN,ILEN,1,'PWC',IOBSTYPE,ICOUNT,NFLEVG,NPPM, &
   & ZP_AT_OBALT,ZOROG5,&
   & ZPRESH5,ZPRESF5,ZPXP5,ZPXPD5,&
   & ZUF5,ZVF5,ZTF5,ZQF5,ZO3F5,ZCLWF5,ZCIWF5,ZCCF5,&
   & ZTSTAR5,ZT05,&
   & ZXYB5(1,1,YYTXYB%M_LNPR),ZXYB5(1,1,YYTXYB%M_ALPH),&
   & 1,ZTCWV)

!* Screening and observation errors
  DO IBODY = 1, MLNKH2B (ILEN+1) - 1

    IVNM  = ROBODY    (IBODY,MDBVNM)
    JOBS  = MBODYJOBS (IBODY)

    ZOBSV = ROBODY (IBODY,MDBVAR)
!*AF       ZSZA  = ROBHDR (JOBS,MDB_SAT_ZENITH_AT_HDR)
    ZSZA  = ROBHDR (JOBS,MDB_ZENITH_AT_SAT)

    LL_TCWV_OK  = IVNM == NVNUMB (6) .AND. ZOBSV /= RMDI .AND. &
     & ZTCWV (JOBS,1,1) /= RMDI

    LL_MERIS_OK = ZLS5 (JOBS) > 0.99_JPRB .AND. &
     & ALL (ZCCF5 (JOBS,1:NFLEVG) < 0.1_JPRB) .AND. & 
     & ABS (ZSZA) < 35.0 .AND. ABS (ZOBSV - ZTCWV (JOBS,1,1)) < 8.0_JPRB

    IF(LL_TCWV_OK) THEN 
      IF (LL_MERIS_OK) THEN
        ROBODY (IBODY,MDBOER)   = ZOBSV * 0.15_JPRB
        ROBODY (IBODY,MDBFOE)   = ZOBSV * 0.15_JPRB
      ENDIF
    ELSE
      ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT(ROBODY(IBODY,MDBDSTA))
      ROBODY(IBODY,MDBDEV1) = ZCHEV1(ROBODY(IBODY,MDBDEV1),ND1EVENT%DEPAR2BIG)
    ENDIF
  ENDDO

ENDIF

!*       12. Observation errors and cloud screening for limb observations 
!           ------------------------------------------------------------

IF (IOBSTYPE == NLIMB) THEN
  IF (ICDTYP_LIMB == NGPSRO) THEN
    ! Set the GPSRO observation errors
    CALL GPSRO_OBERROR(ILEN)             
  ELSEIF (ICDTYP_LIMB == NLRAD) THEN
    ! Set the observation errors for limb radiances
    CALL RTL_OBERROR(ILEN,Y_LIMBGRP_TABLE(IGRP)%SENSOR) 
    ! Cloud and height screening for limb radiances
    CALL RTL_SCREEN(ILEN,Y_LIMBGRP_TABLE(IGRP)%SENSOR,&
     &                   Y_LIMBGRP_TABLE(IGRP)%RTCOEF_POS) 
  ENDIF
ENDIF


!*       13.       FOR AVERAGED OBS. CHECK STANDARD DEVIATION
!                 ------------------------------------------

IF( .NOT.LECMWF .AND. ( ISENSOR == INST_ID_ATMS .OR. &
                      & INST_ID_SSMIS ) ) THEN
  CALL SAT_AVG_STDEV_FILTER(JOBS,ISENSOR)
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

CALL PUTDB('HRETR', NUPTRA, IRET, INFO, 0,ZINFO,0)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('HRETR',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE HRETR

