SUBROUTINE APL_AROME ( KIDIA , KFDIA , KLON ,&
 & KTDIA  , KLEV , KGL1 , KGL2 , KSTEP ,&
 & KSGST, PDT,&
 & PGEMU,PGELAM,POROG,PGM,PMU0,PMU0M,PCLON, PSLON,PVO3ABC,PITM,&
 & PAESEA , PAELAN , PAESOO , PAEDES ,&
 !---------------------------------------------------------------------
 ! - INPUT A M
 & PAPHIM,PAPHIFM,PAPRSM, PAPRSFM, PRDELPM, PDELPM, PTM, PQVM ,&
 & PCPM    , PRM     ,PALPHM , PLNPRM, &
 & PQCM    , PQIM    ,PQRM, PQSM, PQGM, PTKEM,PSIGM,PSVM,&
 & PUM    , PVM, PWM, &
 !---------------------------------------------------------------------
 !  - INOUT A S
 & PGPAR,PEMTD,PEMTU,PTRSO,PTS,&
 !
 !  - OUT A S
 & PCLFS,PSIGS, &
 & PTENDT, PTENDR, PTENDU, PTENDV,PTENDW, PTENDTKE, PTENDEXT,&
 !---------------------------------------------------------------------
 !  - IN FOR RADIATION IF NO SURFACE SCHEME
 & PALB,PEMIS)   

!**** *APL_AROME * - CALL OF PHYSICAL PARAMETERISATIONS FOR ALARO/AROME

!     Sujet.
!     ------
!     - APPEL DES SOUS-PROGRAMMES DE PARAMETRISATION

!**   Interface.
!     ----------
!        *CALL* *APL_AROME*

!-----------------------------------------------------------------------

! -   ARGUMENTS D'ENTREE.
! -   INPUT ARGUMENTS.
!     -------------------

! - NOM DES PARAMETRES DE DIMENSIONNEMENT DE LA PHYSIQUE.
! - DIMENSIONS.

! KIDIA, KFDIA : BORNES BOUCLES HORIZONTALES   (IST,IEND DANS CPG).
! KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (IST,IEND IN *CPG*).
! KLON : DIMENSION HORIZONTALE                 (NPROMA DANS CPG).
! KLON : HORIZONTAL DIMENSION                  (NPROMA IN *CPG*).
! KTDIA : DEBUT BOUCLE VERTICALE DANS LA PHYSIQUE.
! KTDIA : START OF THE VERTICAL LOOP IN THE PHYSICS (IF SOME LEVELS ARE
!                     SKIPPED AT THE TOP OF THE MODEL).
! KLEV : FIN BOUCLE VERTICE ET DIMENSION VERTICALE (NFLEVG DANS CPG).
! KLEV : END OF VERTICAL LOOP AND VERTICAL DIMENSION(NFLEVG IN *CPG*).
! KGL1, KGL2 : BORNES BANDES LATITUDES CONCATENEES DANS BOUCLE (1,KLON)
! KGL1, KGL2 : START/END CONCATENATED LATITUDES IN VECTOR OF KLON LENGTH
! KSTEP : TIME STEP NUMBER (starting with zero)
! KSGST : RADIATION FLUX DIMENSION
! PDT : TIME STEP (in s) 
!-----------------------------------------------------------------------
! PGEMU      : SINE OF GEOGRAPHICAL LATITUDE
! PGELAM     :  LONGITUDE
! POROG      : g * OROGRAPHY
! PGM        : MAP FACTOR (used in ALARO convection only)
! PMU0       : COSINUS LOCAL INSTANTANE DE L'ANGLE ZENITHAL SOLAIRE.
! PMU0       : LOCAL COSINE OF INSTANTANEOUS SOLAR ZENITH ANGLE.
! PMU0M      : COSINUS LOCAL MOYEN DE L'ANGLE ZENITHAL.
! PMU0M      : LOCAL COSINE OF AVERAGED SOLAR ZENITH ANGLE.
! PCLON      : cosine of geographical longitude.
! PSLON      : sine of geographical longitude.
! PVO3ABC    : OZONE COEFFICIENTS FOR ARPEGE PROFILES
! PITM        : -ATMOSPHERIC MODEL- LAND-SEA MASK (! MAY BE DIFFERENT FROM THE SURFACE ONE) 
! PAESEA     : AEROSOLS MARINS (SI NVCLIA >= 4)
! PAESEA     : MARINE AEROSOLS (IF NVCLIA >= 4)
! PAELAN     : AEROSOLS CONTINENTAUX (SI NVCLIA >= 4)
! PAELAN     : CONTINENTAL AEROSOLS (IF NVCLIA >= 4)
! PAESOO     : AEROSOLS CARBONES (SI NVCLIA >= 4)
! PAESOO     : SOOT AEROSOLS (IF NVCLIA >= 4)
! PAEDES     : AEROSOLS DESERTIQUES (SI NVCLIA >= 4)
! PAEDES     : DESERT AEROSOLS (IF NVCLIA >= 4)


! FIELDS WITH SUBSCRIPT M FOR TIME T-DT IN 3TL OR T IN 2TL

! PAPHIM     : GEOPOTENTIAL ON HALF-LEVELS
! PAPHIFM    : GEOPOTENTIAL ON FULL-LEVELS
! PAPRSM     : PRESSURE ON HALF LEVELS
! PAPRSFM    : PRESSURE ON FULL LEVELS.
! PRDELPM    : INVERSE OF PDELP 
! PDELPM     : LAYER THICKNESS IN PRESSURE UNITS

! PTM        : TEMPERATURE.
! PQVM        : SPECIFIC HUMIDITY OF WATER VAPOR
! PCPM        : SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR
! PRM         : GAS CONSTANT FOR AIR
! PALPHM      : "alpha" on layers
! PLNPRM      : "delta" on layers

! PQCM        : SPECIFIC HUMIDITY OF CLOUD WATER
! PQIM        : SPECIFIC HUMIDITY OF ICE
! PQRM        : SPECIFIC HUMIDITY OF RAIN
! PQSM        : SPECIFIC HUMIDITY OF SNOW
! PQGM        : SPECIFIC HUMIDITY OF GRAUPEL
! PTKEM       : TURBULENT KINETIC ENERGY
! PSVM        : PASSIVE SCALARS
! PSIGM       : SIGMA FOR SUBGRIDCOND
! PUM         : ZONAL WIND
! PVM         : MERIDIAN WIND
! PWM         : VERTICAL VELOCITY (m/s)

!-----------------------------------------------------------------------
! - INOUT

! PGPAR       : BUFFER FOR 2D FIELDS - CONTAINS PRECIP, ALBEDO, EMISS, TS 
!             : SURFACE FLUXES
! PEMTD       : DOWNWARD LONGWAVE EMISSIVITY
! PEMTU       : UPWARD   LONGWAVE EMISSIVITY
! PTRSO       : SHORTWAVE TRANSMISSIVITY
! PTS         : SURFACE TEMPERATURE
!-----------------------------------------------------------------------
! - OUTPUT (SUBSCRIPT S FOR T+DT)

! PCLFS       : CLOUD FRACTION
! PSIGS       : SIGMA FOR SUBGRIDCOND
! PTENDT      : TEMPERATURE TENDENCY
! PTENDR      : HYDROMETEORE TENDENCIES
! PTENDU      : ZONAL WIND TENDENCY
! PTENDV      : MERIDIAN WIND TENDENCY
! PTENDW      : VERTICAL VELOCITY TENDENCY
! PTENDTKE    : TKE TENDENCY
! PTENDEXT    : PASSIVE SCALARS TENDENCY

!variables used in input for radiation in case no surface scheme is used 

! PALB       : MODEL SURFACE SHORTWAVE ALBEDO.
! PEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY.

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Method
!     ------
!     - convert aladin variables into mesonh variables (level inversion and q to r, t to theta) 
!     - call mesoNH physics and ECMWF radiation scheme
!     - convert mesoNH tendencies to aladin tendencies

!     Auteur.
!     -------
!      S.Malardel et Y. Seity
!      10-03-03
!      big cleaning (18/06/04) S. Malardel and Y. Seity
!      externalisation of surface scheme call + small cleaning (20-07-04) Y.Seity
!     Modifications
!     -------------
!      G. Hello 04-02-06: Add the call of KFB-convection scheme 
!                         for future use in ALARO
!      T.Kovacic 04-05-05: Added ZCVTENDPR and ZCVTENDPRS 
!     End modifications
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F.Bouyssel 04-05-05: New arguments in ACRADIN
!     Y. Seity 30-Sept-2005 Add MNH Chemistry scheme
!     --------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! AROME SPECIFIC
USE YOMMNH   , ONLY : NGPAR , NRR  ,NSV    ,MINPRR ,MINPRS, MINPRG, MACPRR,&
   & MACPRG ,MACPRS,MSFTH  ,MSFU   ,MSFV  , MSFRV , LDIAGWMAX,&
   & NDIAGWMAX,LOSUBG_AUCV,LOSIGMAS,LOSUBG_COND,NSWB_MNH,&
   & MALBDIR  ,MALBSCA ,MVEMIS, MVTS,MSWDIR,MSWDIF,MFRTHDS,&
   & NPRINTFR,NPTP,LSQUALL,NRRI,NRRL,LOWARM,NSPLITR,MUM,MVM,&
   & MTM, MQVM, MPABSM,MPSURF,MZZ,MRHODREF,MSFSV,NREFROI2,NREFROI1,NDTCHEM
USE YOMARPHY , ONLY : LMICRO, LTURB, LGROUND, LKFBCONV, LUSECHEM, LRDUST

! OTHERS
USE YOMCST   , ONLY : RG       ,RCPD     ,RD       ,RATM, RTT, RCW, RCPV,RLVTT,&
   &RCS,RLSTT,RGAMW,RBETW,RALPW,RGAMS,RBETS,RALPS, RGAMD,RBETD,&
   &RALPD,RETV,RV
USE YOERAD   , ONLY : NAER     ,NMODE    ,NRADFR  , NSW, NOZOCL
USE YOERDI   , ONLY : RCARDI
USE YOMPHY   , ONLY : LRAYFM,LO3ABC 
USE YOMDPHY  , ONLY : NVCLIA
USE YOMTOPH  , ONLY : NTQSAT  
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LTWOTL
USE YOMGEM   , ONLY : NGPTOT
USE YOMDIM   , ONLY : NFLEVG
USE YOMRIP   , ONLY : NINDAT,NSSSSS, RSTATI
USE YOM_YGFL , ONLY : NGFL_EXT
USE YOMNSV   , ONLY : NSV_DSTBEG, NSV_DSTEND


IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGL2
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSGST ! Argument NOT used
REAL(KIND=JPRB),INTENT(IN)       :: PDT 
REAL(KIND=JPRB),INTENT(IN)       :: PGEMU(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PGELAM(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PGM(KLON) 
REAL(KIND=JPRB),INTENT(IN)       :: POROG(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PMU0(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PMU0M(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PCLON(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PSLON(KLON)
REAL(KIND=JPRB),INTENT(IN)       :: PVO3ABC(KLON,3) 
REAL(KIND=JPRB),INTENT(IN)       :: PITM(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAESEA(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAELAN(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAESOO(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAEDES(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIM(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIFM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSM(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSFM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELPM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELPM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQVM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCPM(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPHM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPRM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQCM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQIM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQRM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQGM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTKEM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVM(KLON,KLEV,NGFL_EXT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSIGM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPAR(KLON,NGPAR) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTD(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEMTU(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRSO(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTS(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLFS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSIGS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDR(KLON,KLEV,NRR) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDTKE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENDEXT(KLON,KLEV,NGFL_EXT)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEMIS(KLON) 
!*
!     ------------------------------------------------------------------
!     DECLARATION DES TABLEAUX ARGUMENTS
! pour le rayonnement
!!    LOCAL VARIABLES :

!    4D arrays
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2,NRR) :: ZRM,ZRS, ZRSAVE
!    3D arrays
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZZZ,ZZZF,ZPABSM,&
 & ZTHM,ZTHS,ZCIT,ZMFM,ZEXNREFM,ZSIGM,ZSIGS,ZTHSAVE,ZNEBMNH  
REAL(KIND=JPRB), DIMENSION (KLON,KLEV) ::  ZQDM, ZQV,ZGEOSLC

!    2D arrays
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1) :: ZINPRR,ZACPRR,ZINPRS,ZACPRS,ZINPRG,ZACPRG
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1) :: ZLAT, ZLON, ZZENITH, ZZS, ZALB_UV
REAL(KIND=JPRB) :: ZEMIS (KLON)
!    Integers
INTEGER(KIND=JPIM) :: JLEV, JLON, JRR, JGFL
INTEGER(KIND=JPIM) :: IRPROMA, IMODE,JCHA,&
 & JSG,JL, JJ ,JK, JR, IFLUX, IRAD,JW,JMAX,JMIN  
INTEGER(KIND=JPIM) :: ILONMNH   ! useful size of klon arrays for mesonh physics (except surface)

!       Real
REAL(KIND=JPRB) :: ZDT,ZDT2,ZINVDT,ZINVG,ZRSCP,ZINVATM,Z_WMAX,Z_WMIN
REAL(KIND=JPRB) :: ZALBD(KLON,NSW), ZALBP(KLON,NSW)
REAL(KIND=JPRB) :: ZTSURF(KLON)
REAL(KIND=JPRB) :: ZQSAT(KLON,KLEV)
REAL(KIND=JPRB) :: ZLH(KLON,KLEV),ZLSCPE(KLON,KLEV),&
 & ZQW(KLON,KLEV),ZTW(KLON,KLEV),&
 & ZRH(KLON,KLEV)  
REAL(KIND=JPRB) :: ZFRTH(KLON,0:KLEV,KSGST+1)
REAL(KIND=JPRB) :: ZFRSO(KLON,0:KLEV,KSGST+1)
REAL(KIND=JPRB) :: ZFRSODS(KLON),ZFRTHDS(KLON)
REAL(KIND=JPRB) :: ZFSDNN(KLON),ZFSDNV(KLON)
REAL(KIND=JPRB) :: ZQICE(KLON,KLEV), ZQLI(KLON,KLEV)
REAL(KIND=JPRB) :: ZQO3(KLON,0:KLEV),ZKAPM(KLON,KLEV)
REAL(KIND=JPRB) :: ZAER(KLON,KLEV,6)
REAL(KIND=JPRB) :: ZCARDI
REAL(KIND=JPRB) :: ZRAER(NGPTOT,6,KLEV)
REAL(KIND=JPRB) :: ZROZ(NGPTOT,KLEV)
REAL(KIND=JPRB) :: ZCHTIX(NGPTOT+2,KLEV+1)
REAL(KIND=JPRB) :: ZTENT(KLON,KLEV)
REAL(KIND=JPRB) :: ZTRSOD(KLON)
REAL(KIND=JPRB) :: ZCEMTR(KLON,KLEV+1),ZCTRSO(KLON,KLEV+1),ZFRSOC(KLON,2), ZFRTHC(KLON,2) &
 & ,  ZSUDU(KLON)   , ZSDUR(KLON), ZDSRP(KLON)  
REAL(KIND=JPRB) :: ZAESEA(KLON), ZAELAN(KLON), ZAESOO(KLON), ZAEDES(KLON)
REAL(KIND=JPRB) :: ZTM(KLON,KLEV),ZQVM(KLON,KLEV),ZQIM(KLON,KLEV),ZQCM(KLON,KLEV)
REAL(KIND=JPRB) :: ZQRM(KLON,KLEV),ZQSM(KLON,KLEV),ZQGM(KLON,KLEV)
REAL(KIND=JPRB) :: ZCPM(KLON,KLEV),ZRHM(KLON,KLEV)
REAL(KIND=JPRB) :: ZAPHIM(KLON,0:KLEV),ZAPHIFM(KLON,KLEV)
! POUR GROUND 
REAL(KIND=JPRB) :: ZZSFSWDIR (KLON,NSW), ZZSFSWDIF (KLON,NSW)

! AJOUT POUR TURB
!    4D arrays
REAL(KIND=JPRB), DIMENSION (:,:,:,:), ALLOCATABLE  :: ZSVM
REAL(KIND=JPRB), DIMENSION (:,:,:,:), ALLOCATABLE  :: ZSVS

!    3D arrays
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZTHVREFM  ! thetav de l etat de reference dans mésoNH. En 1D, thetavref=thetavM, mais la question concernant la facon d initialiser cette variable dans le 3D reste ouverte. (idem pour RHODREF)
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZRHODREFM, ZRHODJM, ZRHO
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZUM,ZVM,ZWM,ZUS,ZVS,ZWS&
 & ,ZUSAVE,ZVSAVE,ZWSAVE  

REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZTKEM,ZTKES,ZTKESAVE
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,1,KLEV+2) :: ZSRCS 
REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1,KLEV+2) :: ZCVTENDT, ZCVTENDRV,&
                                              & ZCVTENDRC, ZCVTENDRI,ZMFS

REAL(KIND=JPRB), DIMENSION (KFDIA-KIDIA+1) :: ZCVTENDPR, ZCVTENDPRS

REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZEPSM    ! Dissipation of TKE 
                                                     ! (eps) at time t-dt
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE :: ZEPSS   ! Dissipation  
                                                     ! of TKE at time t+dt
!    2D arrays
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE     :: ZSFU  ! surface flux of x and
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE     :: ZSFV  ! y component of wind
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE     :: ZSFTH ! surface flux of theta
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE     :: ZSFRV ! surface flux of vapor
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE   :: ZSFSV ! surface flux of scalars
REAL(KIND=JPRB), DIMENSION(:,:), ALLOCATABLE   :: ZSFCO2 ! surface flux of CO2
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLOLDAER  ! F by default,T to activate old way aerosols initialisation
 ! Ajout pour la chimie
REAL(KIND=JPRB),  DIMENSION(KFDIA-KIDIA+1,1,KLEV+2,NGFL_EXT):: ZSVSAVE
INTEGER (KIND=JPIM) :: IDAY,IYEAR,IMONTH
REAL(KIND=JPRB) :: ZDTCHEM
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE:: ZPIZA_DST !Single scattering
                                             ! albedo of dust (points,lev,wvl)
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE:: ZCGA_DST  !Assymetry factor
                                             ! for dust (points,lev,wvl)
REAL(KIND=JPRB), DIMENSION(:,:,:), ALLOCATABLE:: ZTAUREL_DST !tau/tau_{550} 
                                             !dust (points,lev,wvl)

#include "abor1.intfb.h"
#include "acradin.intfb.h"
#include "actqsat.intfb.h"
#include "bri2acconv.intfb.h"
#include "gpgeo.intfb.h"
#include "gprcp.intfb.h"
#include "radact.intfb.h"
#include "radheat.intfb.h"
#include "suozon.intfb.h"
#include "radaer.intfb.h"
#include "radozc.intfb.h"
#include "aro_rain_ice.h"
#include "aro_turb_mnh.h"
#include "aro_adjust.h"
#include "aro_mnhc.h"
#include "aro_mnhdust.h"


!     ------------------------------------------------------------------
#include "fcttrm.h"

!    ------------------------------------------------------------------
!     1 - Initialisations
!    - --------------------------------------------------------------------
!        1.1 necessary allocations

! necessary if fourth dim = 0
IF (LHOOK) CALL DR_HOOK('APL_AROME',0,ZHOOK_HANDLE)
NSV=0
ALLOCATE(ZSVM  (KFDIA-KIDIA+1,1,KLEV+2,NGFL_EXT)) 
ALLOCATE(ZSVS  (KFDIA-KIDIA+1,1,KLEV+2,NGFL_EXT))

! case  CTURBLEN =/ KEPS (anyway, option KEPS does not work well in MNH)
ALLOCATE(ZEPSM (0,0,0))
ALLOCATE(ZEPSS (0,0,0))

!        1.2 allocations of variables used in more than one parameterization

ALLOCATE(ZSFU  (KFDIA-KIDIA+1,1))         ! surface schemes + turbulence
ALLOCATE(ZSFV  (KFDIA-KIDIA+1,1))
ALLOCATE(ZSFTH (KFDIA-KIDIA+1,1))
ALLOCATE(ZSFRV (KFDIA-KIDIA+1,1))

ALLOCATE(ZSFSV (KFDIA-KIDIA+1,1,NGFL_EXT))
ALLOCATE(ZSFCO2 (KFDIA-KIDIA+1,1))

!         1.3 time step initialisation
!             the mesoNH physics (turb and microphysics) is written for leap frog scheme
!             !!! be carefull for 2TL or 3TL 

IF (LTWOTL) THEN
  ZDT=PDT/2._JPRB
ELSE
  IF (KSTEP/=0) THEN
    ZDT= PDT/2._JPRB
  ELSE
    ZDT=PDT
  ENDIF
ENDIF

ZINVDT=1/PDT

!  SETUP OF TENDENCIES

PTENDT=0.0_JPRB
PTENDU=0.0_JPRB
PTENDV=0.0_JPRB
PTENDW=0.0_JPRB
PTENDR=0.0_JPRB
PTENDTKE=0.0_JPRB
PTENDEXT=0.0_JPRB

!  FIELDS TO BE ADJUSTED (local arrays modified by ac_adjust)

ZQVM=PQVM
ZQIM=PQIM
ZQCM=PQCM
ZQRM=PQRM
ZQSM=PQSM
ZQGM=PQGM
ZTM=PTM
ZAPHIM=PAPHIM
ZAPHIFM=PAPHIFM

!  SIZE OF ARRAY FOR TURB AND Microphysics
ILONMNH=KFDIA-KIDIA+1

!  SETUP

ZQSAT=0.0_JPRB
ZFRSO=0.0_JPRB
ZFRSODS=0.0_JPRB
ZFRTHDS=0.0_JPRB
ZLH=0.0_JPRB
ZLSCPE=0.0_JPRB
ZGEOSLC=0.0_JPRB
ZQW=0.0_JPRB
ZRH=0.0_JPRB
ZTW=0.0_JPRB
ZUM=0.0_JPRB
ZVM=0.0_JPRB
ZWM=0.0_JPRB
ZTHM=293._JPRB
ZRM=0.0_JPRB
ZSVM=0.0_JPRB
ZRHODREFM=1.0_JPRB
ZRHO=1.0_JPRB
ZPABSM=101325._JPRB
ZZZ=0.0_JPRB
ZINPRR=0.0_JPRB
ZINPRS=0.0_JPRB
ZINPRG=0.0_JPRB
ZACPRR=0.0_JPRB
ZACPRS=0.0_JPRB
ZACPRG=0.0_JPRB
ZSFTH=0.0_JPRB
ZSFRV=0.0_JPRB
ZSFCO2=0.0_JPRB
ZSFU=0.0_JPRB
ZSFV=0.0_JPRB
ZEMIS=1.0_JPRB

ZQICE=0.0_JPRB
ZQLI=0.0_JPRB
ZQO3=0.0_JPRB
ZAER=0.0_JPRB
ZCARDI=0.0_JPRB
ZTENT=0.0_JPRB
ZTRSOD=0.0_JPRB
ZCEMTR=0.0_JPRB
ZCTRSO=0.0_JPRB
ZFRSOC=0.0_JPRB
ZFRTHC=0.0_JPRB 
ZSUDU=0.0_JPRB   
ZSDUR=0.0_JPRB
ZDSRP=0.0_JPRB
ZALBD=0.0_JPRB
ZALBP=0.0_JPRB
ZZSFSWDIR=0.0_JPRB
ZZSFSWDIF=0.0_JPRB
ZQV=0.0_JPRB
ZSFU=0.0_JPRB
ZSFV=0.0_JPRB
ZSFTH=0.0_JPRB
ZSFRV=0.0_JPRB
ZSFSV=0.0_JPRB
ZSFCO2=0.0_JPRB
ZNEBMNH=0.0_JPRB
ZSIGS=0.0_JPRB
ZSRCS=0.0_JPRB
ZMFM=0.0_JPRB
ZMFS=0.0_JPRB
ZSIGM=0.0_JPRB
ZSIGS=0.0_JPRB
ZSVM=0.0_JPRB
ZSVS=0.0_JPRB

DO JCHA = 1, 6
  DO JLEV = KTDIA, KLEV
    DO JLON = KIDIA, KFDIA
      ZAER(JLON,JLEV,JCHA)=0.0_JPRB
    ENDDO
  ENDDO
ENDDO

!Aerososls key
LLOLDAER=.FALSE.
!    ------------------------------------------------------------------
!     2 - CHANGEMENTS DE VARIABLES ET INVERSION DES NIVEAUX 
!     --------------------------------------------------------------------
IF (LMICRO.OR.LTURB.OR.LGROUND.OR.LKFBCONV) THEN

  ZINVG=1/RG 
  !initialisation de ZZZ
  DO JLEV = 2 , KLEV+2
    DO JLON = KIDIA,KFDIA
      ZZZ(JLON,1,JLEV)=ZAPHIM(JLON,KLEV+2-JLEV)*ZINVG
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZZZ(JLON,1,1)=2*ZZZ(JLON,1,2)-ZZZ(JLON,1,3)
  ENDDO
  !initialisation de ZZZF
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZZZF(JLON,1,JLEV)=ZAPHIFM(JLON,KLEV+2-JLEV)*ZINVG
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZZZF(JLON,1,1)=1.5_JPRB*ZZZ(JLON,1,2)-0.5_JPRB*ZZZ(JLON,1,3)
    ZZZF(JLON,1,KLEV+2)=ZZZF(JLON,1,KLEV+1)+ (ZZZ(JLON,1,KLEV+2)-ZZZ(JLON,1,KLEV+1))
  ENDDO
   
   !initialisation de qdm (utile localement pour calculer rho  
   !et convertir q en r 
  DO JLEV=1,KLEV
    DO JLON= KIDIA, KFDIA
      ZQDM(JLON,JLEV)=1.-ZQVM(JLON,JLEV)-ZQCM(JLON,JLEV)-ZQRM(JLON,JLEV) &
       & -ZQIM(JLON,JLEV)-ZQSM(JLON,JLEV)-ZQGM(JLON,JLEV)   
    ENDDO
  ENDDO
   
   !initialisation de ZRHODREFM (=qd*zrho) 
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRHO(JLON,1,JLEV)=PAPRSFM(JLON,KLEV+1+1-JLEV)/&
       & (PRM(JLON,KLEV+1+1-JLEV)*ZTM(JLON,KLEV+1+1-JLEV))
      ZRHODREFM(JLON,1,JLEV)=ZRHO(JLON,1,JLEV)*ZQDM(JLON,KLEV+1+1-JLEV)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRHODREFM(JLON,1,1)=ZRHODREFM(JLON,1,2)
    ZRHODREFM(JLON,1,KLEV+2)=ZRHODREFM(JLON,1,KLEV+1)
    ZRHO(JLON,1,1)=ZRHO(JLON,1,2)
    ZRHO(JLON,1,KLEV+2)=ZRHO(JLON,1,KLEV+1)
  ENDDO

  !initialisation de RHODJM 
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRHODJM(JLON,1,JLEV)=PDELPM(JLON,KLEV+1+1-JLEV)*ZINVG
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRHODJM(JLON,1,1) = ZRHODJM(JLON,1,2)
    ZRHODJM(JLON,1,KLEV+2) = ZRHODJM(JLON,1,KLEV+1)
  ENDDO
   
  !initialisation de ZEXNREFM
  ZRSCP=RD/RCPD
  ZINVATM=1/RATM
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZEXNREFM(JLON,1,JLEV)=(PAPRSFM(JLON,KLEV+2-JLEV)*ZINVATM)**(ZRSCP)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZEXNREFM(JLON,1,1)=ZEXNREFM(JLON,1,2)
    ZEXNREFM(JLON,1,KLEV+2)=ZEXNREFM(JLON,1,KLEV+1)
  ENDDO
   
  !initialisation de ZPABSM
  DO JLON = KIDIA,KFDIA
    DO JLEV = 2 , KLEV+1
      ZPABSM(JLON,1,JLEV)=PAPRSFM(JLON,KLEV+1+1-JLEV)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZPABSM(JLON,1,1)= ZPABSM(JLON,1,2)
    ZPABSM(JLON,1,KLEV+2)= ZPABSM(JLON,1,KLEV+1)
  ENDDO

!!! initialisation des variables d etat MNH à t-dt

 ! vent horizontal et TKE
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZUM(JLON,1,JLEV)= PUM(JLON,KLEV+1+1-JLEV)
      ZVM(JLON,1,JLEV)= PVM(JLON,KLEV+1+1-JLEV)
      ZWM(JLON,1,JLEV)= PWM(JLON,KLEV+1+1-JLEV)
      ZTKEM(JLON,1,JLEV)= PTKEM(JLON,KLEV+1+1-JLEV)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZUM(JLON,1,1)= ZUM(JLON,1,2)
    ZUM(JLON,1,KLEV+2)= ZUM(JLON,1,KLEV+1)
    ZVM(JLON,1,1)= ZVM(JLON,1,2)
    ZVM(JLON,1,KLEV+2)= ZVM(JLON,1,KLEV+1)
    ZWM(JLON,1,1)= ZWM(JLON,1,2)
    ZWM(JLON,1,KLEV+2)= ZWM(JLON,1,KLEV+1)
    ZTKEM(JLON,1,1)= ZTKEM(JLON,1,2)
    ZTKEM(JLON,1,KLEV+2)= ZTKEM(JLON,1,KLEV+1)
  ENDDO
  !initialise sigma for subgrid condensation comming
  !from previous time step turbulence scheme
  IF (LOSIGMAS) THEN
    DO JLEV = 2 , KLEV+1
      DO JLON = KIDIA,KFDIA
        ZSIGM(JLON,1,JLEV)= PSIGM(JLON,KLEV+1+1-JLEV)
      ENDDO
    ENDDO
    DO JLON = KIDIA,KFDIA
      ZSIGM(JLON,1,1)= ZSIGM(JLON,1,2)
      ZSIGM(JLON,1,KLEV+2)= ZSIGM(JLON,1,KLEV+1)
    ENDDO
  ENDIF
  !initialise convective mas flux for subgrid condensation comming 
  !from previous time step convection scheme
  IF ( LKFBCONV.AND.LOSUBG_COND.AND..NOT.LOSIGMAS) THEN
    DO JLEV = 2 , KLEV+1
      DO JLON = KIDIA,KFDIA
        ZMFM(JLON,1,JLEV)=PSIGM(JLON,KLEV+1+1-JLEV) 
      ENDDO
    ENDDO
    DO JLON = KIDIA,KFDIA
      ZMFM(JLON,1,1)=ZMFM(JLON,1,2) 
      ZMFM(JLON,1,KLEV+2)= ZMFM(JLON,1,KLEV+1)
    ENDDO
  ENDIF
!!! initialisation des variables d etat MNH à t

  !initialisation de ZTHM
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZTHM(JLON,1,JLEV)=ZTM(JLON,KLEV+1+1-JLEV)/ZEXNREFM(JLON,1,JLEV)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZTHM(JLON,1,1)= ZTHM(JLON,1,2)
    ZTHM(JLON,1,KLEV+2)= ZTHM(JLON,1,KLEV+1)
  ENDDO

  !initialisation de ZRM pour les hydrometeores (ri=qi/qd)
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,1)=ZQVM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,1)=0._JPRB
    ZRM(JLON,1,KLEV+2,1)=0._JPRB
  ENDDO
   
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,2)=ZQCM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,2)=0._JPRB
    ZRM(JLON,1,KLEV+2,2)=0._JPRB
  ENDDO
   
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,3)=ZQRM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,3)=0._JPRB
    ZRM(JLON,1,KLEV+2,3)=0._JPRB
  ENDDO
   
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,4)=ZQIM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,4)=0._JPRB
    ZRM(JLON,1,KLEV+2,4)=0._JPRB
  ENDDO
   
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,5)=ZQSM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,5)=0._JPRB
    ZRM(JLON,1,KLEV+2,5)=0._JPRB
  ENDDO
   
  DO JLEV = 2, KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,JLEV,6)=ZQGM(JLON,KLEV+1+1-JLEV)&
       & /ZQDM(JLON,KLEV+1+1-JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRM(JLON,1,1,6)=0._JPRB
    ZRM(JLON,1,KLEV+2,6)=0._JPRB
  ENDDO

  !initialisation de ZTHVREFM
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZTHVREFM(JLON,1,JLEV)=ZTHM(JLON,1,JLEV)*&
       & (1.+ZRM(JLON,1,JLEV,1)*(RV/RD))/&
       & (1.+ZRM(JLON,1,JLEV,1)+ZRM(JLON,1,JLEV,2)+ZRM(JLON,1,JLEV,3)+&
       & ZRM(JLON,1,JLEV,4)+ZRM(JLON,1,JLEV,5)+ZRM(JLON,1,JLEV,6))  
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZTHVREFM(JLON,1,1)= ZTHVREFM(JLON,1,2)
    ZTHVREFM(JLON,1,KLEV+2)= ZTHVREFM(JLON,1,KLEV+1)
  ENDDO

  !initialisation des scalaires passifs
  IF (NGFL_EXT/=0) THEN
    DO JLON=1,ILONMNH
      DO JLEV=1,KLEV+1
        ZSVM(JLON,1,KLEV+2-JLEV,:)=PSVM(JLON,JLEV,:)
      ENDDO
    ENDDO
    DO JLON=1,ILONMNH
      ZSVM(JLON,1,KLEV+2,:)=ZSVM(JLON,1,KLEV+1,:)
      ZSVM(JLON,1,1,:)=ZSVM(JLON,1,2,:)
    ENDDO
  ENDIF

!!! initialisation des variables d etat MNH a t+dt
!!! division pas le pas de temps
!!!(la multiplication par rhodj est faite plus tard, si necessaire, suivant les parametrisations)   

  ! vent horizontal
  DO JLEV = 2 , KLEV+1
    DO JLON=KIDIA,KFDIA
      ZUS(JLON,1,JLEV)= PUM(JLON,KLEV+1+1-JLEV)*ZINVDT
      ZVS(JLON,1,JLEV)= PVM(JLON,KLEV+1+1-JLEV)*ZINVDT
      ZWS(JLON,1,JLEV)= PWM(JLON,KLEV+1+1-JLEV)*ZINVDT
      ZTKES(JLON,1,JLEV)= PTKEM(JLON,KLEV+1+1-JLEV)*ZINVDT
    ENDDO
  ENDDO
  DO JLON=KIDIA,KFDIA
    ZUS(JLON,1,1)= ZUS(JLON,1,2)
    ZUS(JLON,1,KLEV+2)= ZUS(JLON,1,KLEV+1)
    ZVS(JLON,1,1)= ZVS(JLON,1,2)
    ZVS(JLON,1,KLEV+2)= ZVS(JLON,1,KLEV+1)
    ZWS(JLON,1,1)= ZWS(JLON,1,2)
    ZWS(JLON,1,KLEV+2)= ZWS(JLON,1,KLEV+1)
    ZTKES(JLON,1,1)= ZTKES(JLON,1,2)
    ZTKES(JLON,1,KLEV+2)= ZTKES(JLON,1,KLEV+1)
  ENDDO

  !initialisation de ZTHS
  DO JLEV = 1, KLEV+2
    DO JLON = KIDIA,KFDIA
      ZTHS(JLON,1,JLEV)=ZTHM(JLON,1,JLEV)*ZINVDT
    ENDDO
  ENDDO

  !initialisation de ZRS pour les hydrometeores
  DO JLEV = 1, KLEV+2
    DO JLON=KIDIA,KFDIA
      ZRS(JLON,1,JLEV,1)=ZRM(JLON,1,JLEV,1)*ZINVDT
      ZRS(JLON,1,JLEV,2)=ZRM(JLON,1,JLEV,2)*ZINVDT
      ZRS(JLON,1,JLEV,3)=ZRM(JLON,1,JLEV,3)*ZINVDT
      ZRS(JLON,1,JLEV,4)=ZRM(JLON,1,JLEV,4)*ZINVDT
      ZRS(JLON,1,JLEV,5)=ZRM(JLON,1,JLEV,5)*ZINVDT
      ZRS(JLON,1,JLEV,6)=ZRM(JLON,1,JLEV,6)*ZINVDT
    ENDDO
  ENDDO

!!! Initialisations temporaires d'arguments non-utilises
  !initialisation de ZCIT
  DO JLEV = 1 , KLEV+2
    DO JLON = KIDIA,KFDIA
      ZCIT(JLON,1,JLEV)=0.0_JPRB
    ENDDO
  ENDDO
  
  !initialisation des tableaux de precipitations inst. and cumulated 
  !and surface fluxes for turbulence
  IF(LGROUND) THEN
    DO JLON = KIDIA,KFDIA
      ZINPRR(JLON,1)=PGPAR(JLON,MINPRR)
      ZINPRS(JLON,1)=PGPAR(JLON,MINPRS)
      ZINPRG(JLON,1)=PGPAR(JLON,MINPRG)
      ZACPRR(JLON,1)=PGPAR(JLON,MACPRR)
      ZACPRS(JLON,1)=PGPAR(JLON,MACPRS)
      ZACPRG(JLON,1)=PGPAR(JLON,MACPRG)
      ZSFTH(JLON,1)=PGPAR(JLON,MSFTH)
      ZSFU(JLON,1)=PGPAR(JLON,MSFU)
      ZSFV(JLON,1)=PGPAR(JLON,MSFV)
      ZSFRV(JLON,1)=PGPAR(JLON,MSFRV)
    ENDDO
    IF( MOD(KSTEP+1,NPRINTFR)==0) THEN
      write(NULOUT,*)'sous apl_arome recuperation champs surface'
      WRITE(NULOUT,*)'ZINPRR ZACPRR ZSFTH ZSFU ZSFRV',&
      &ZINPRR(NPTP,1),ZACPRR(NPTP,1),ZSFTH(NPTP,1),ZSFV(NPTP,1),ZSFRV(NPTP,1)
    ENDIF
  ENDIF
  IF(LUSECHEM.OR.LRDUST) THEN
    DO JLON = KIDIA,KFDIA
      DO JGFL = 1,NGFL_EXT
        ZSFSV(JLON,1,JGFL)=PGPAR(JLON,MSFSV+JGFL-1)
      ENDDO
    ENDDO
  ENDIF
  !initialisation des scalaires passifs
  IF (NGFL_EXT/=0) THEN
    DO JLEV = 1, KLEV+2
      DO JLON=KIDIA,KFDIA
        ZSVS(JLON,1,JLEV,:)=ZSVM(JLON,1,JLEV,:)*ZINVDT
      ENDDO
    ENDDO
  ENDIF


ENDIF

!    ------------------------------------------------------------------
!     3 - PRINTS FOR DIAGNOSTICS IF NEEDED
!    ------------------------------------------------------------------
IF (LDIAGWMAX) THEN
  IF (MOD(KSTEP+1,NDIAGWMAX)==0) THEN
  ! calcul de wmax
    DO JLEV = 1 , KLEV
      Z_WMAX=0._JPRB
      Z_WMIN=0._JPRB
      JMAX=0
      JMIN=0
      DO JLON=KIDIA,KFDIA
        IF (PWM(JLON,JLEV)>Z_WMAX) THEN
          Z_WMAX=PWM(JLON,JLEV)
          JMAX=JLON
        ENDIF
        IF (PWM(JLON,JLEV)<Z_WMIN) THEN
          Z_WMIN=PWM(JLON,JLEV)
          JMIN=JLON
        ENDIF
      ENDDO
      WRITE(NULOUT,*)PAPHIFM(JMAX,JLEV)/RG,KSTEP,JMAX,JMIN,Z_WMAX,Z_WMIN,'(Z_WMAX et min en JLEV a NSTEP)'
    ENDDO
  ENDIF
ENDIF

!    ------------------------------------------------------------------
!     4 - ADJUSTMENT (CALLED IF THE MICROPHYSICS IS SWITCH ON) 
!    ------------------------------------------------------------------
IF (LMICRO) THEN

  ZTHSAVE(:,:,:)=ZTHS(:,:,:)
  ZRSAVE=ZRS
  
  CALL ARO_ADJUST (ILONMNH,KLEV,NRR,KSTEP+1,&
   & LOSUBG_COND, LOSIGMAS, LOSUBG_AUCV,&
   & ZDT,ZZZF,&
   & ZRHODJM,&
   & ZEXNREFM,&
   & ZPABSM,&
   & ZTHM,&
   & ZRM,ZSIGM,&
   & ZMFM,&
   & ZTHS,ZRS,&
   & ZSRCS,ZNEBMNH)  
  
  !adjusted zthm and zrm
  DO JLEV = 1, KLEV+2
    DO JLON = KIDIA,KFDIA
      ZTHM(JLON,1,JLEV)=ZTHS(JLON,1,JLEV)*PDT
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZTHM(JLON,1,1)=ZTHS(JLON,1,2)*PDT
    ZTHM(JLON,1,KLEV+2)=ZTHS(JLON,1,KLEV+1)*PDT
  ENDDO

  DO JRR=1,NRR
    DO JLEV = 1, KLEV+2
      DO JLON = KIDIA,KFDIA
        ZRM(JLON,1,JLEV,JRR)=ZRS(JLON,1,JLEV,JRR)*PDT
      ENDDO
    ENDDO
    DO JLON = KIDIA,KFDIA
      ZRM(JLON,1,1,JRR)=ZRS(JLON,1,2,JRR)*PDT
      ZRM(JLON,1,KLEV+2,JRR)=ZRS(JLON,1,KLEV+1,JRR)*PDT
    ENDDO
  ENDDO

  !initialisation de qdm utile pour 
  !convertir tendance de r en tendance de q 
  DO JLEV=1,KLEV
    DO JLON= KIDIA, KFDIA
      ZQDM(JLON,JLEV)=1._JPRB/(1._JPRB+ZRM(JLON,1,KLEV+2-JLEV,1)&
       & +ZRM(JLON,1,KLEV+2-JLEV,2)&
       & +ZRM(JLON,1,KLEV+2-JLEV,3)+ZRM(JLON,1,KLEV+2-JLEV,4)&
       & +ZRM(JLON,1,KLEV+2-JLEV,5)+ZRM(JLON,1,KLEV+2-JLEV,6))  
    ENDDO
  ENDDO

  !reinitialisation des qi
  DO JLEV = 1, KLEV
    DO JLON = KIDIA,KFDIA
      ZQVM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,1)*ZQDM(JLON,JLEV)
      ZQCM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,2)*ZQDM(JLON,JLEV)
      ZQRM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,3)*ZQDM(JLON,JLEV)
      ZQIM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,4)*ZQDM(JLON,JLEV)
      ZQSM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,5)*ZQDM(JLON,JLEV)
      ZQGM(JLON,JLEV)=ZRM(JLON,1,KLEV+1+1-JLEV,6)*ZQDM(JLON,JLEV)
    ENDDO
  ENDDO

  !compute temperature tendency
  DO JLEV = 1 ,KLEV
    DO JLON = KIDIA,KFDIA
      PTENDT(JLON,JLEV)=PTENDT(JLON,JLEV)+(ZTHS(JLON,1,KLEV+2-JLEV)-&
       & ZTHSAVE(JLON,1,KLEV+2-JLEV))*ZEXNREFM(JLON,1,KLEV+2-JLEV)  
    ENDDO
  ENDDO

  !inversion niveaux tendances des ri et conversion en qi en multipliant par qd 
  DO JR=1,6
    DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA
        PTENDR(JLON,JLEV,JR)=PTENDR(JLON,JLEV,JR)   &
         & +(ZRS(JLON,1,KLEV+2-JLEV,JR)         &
         & -ZRSAVE(JLON,1,KLEV+2-JLEV,JR))*ZQDM(JLON,JLEV)  
      ENDDO
    ENDDO
  ENDDO
        
  !modif de R et CP
  CALL GPRCP(KLON,KIDIA,KFDIA,KLEV,&
   & PQ=ZQVM,PQI=ZQIM,PQL=ZQCM,&
   & PQR=ZQRM,PQS=ZQSM,PQG=ZQGM,&
   & PCP=ZCPM,PR=ZRHM,PKAP=ZKAPM)  

  DO JLEV = 1 ,KLEV
    DO JLON = KIDIA,KFDIA
      ZTM(JLON,JLEV)=ZTHM(JLON,1,KLEV+2-JLEV)*ZEXNREFM(JLON,1,KLEV+2-JLEV)
    ENDDO
  ENDDO

  !reinitialisation de ZRHODREFM (=qd*zrho)
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZRHO(JLON,1,JLEV)=PAPRSFM(JLON,KLEV+1+1-JLEV)/&
       & (ZRHM(JLON,KLEV+1+1-JLEV)*ZTM(JLON,KLEV+1+1-JLEV))
      ZRHODREFM(JLON,1,JLEV)=ZRHO(JLON,1,JLEV)*ZQDM(JLON,KLEV+1+1-JLEV)
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZRHODREFM(JLON,1,1)=ZRHODREFM(JLON,1,2)
    ZRHODREFM(JLON,1,KLEV+2)=ZRHODREFM(JLON,1,KLEV+1)
    ZRHO(JLON,1,1)=ZRHO(JLON,1,2)
    ZRHO(JLON,1,KLEV+2)=ZRHO(JLON,1,KLEV+1)
  ENDDO

  !geopotentiel calculation
  CALL GPGEO(KLON,KIDIA,KFDIA,KLEV,ZAPHIM,ZAPHIFM,ZTM,ZRHM,PLNPRM,PALPHM)
   
  !calcul de l'altitude
  DO JLEV = 2 , KLEV+2
    DO JLON = KIDIA,KFDIA
      ZZZ(JLON,1,JLEV)=ZAPHIM(JLON,KLEV+2-JLEV)*ZINVG
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZZZ(JLON,1,1)=2*ZZZ(JLON,1,2)-ZZZ(JLON,1,3)
  ENDDO
  
  !initialisation de ZZZF
  DO JLEV = 2 , KLEV+1
    DO JLON = KIDIA,KFDIA
      ZZZF(JLON,1,JLEV)=ZAPHIFM(JLON,KLEV+2-JLEV)*ZINVG
    ENDDO
  ENDDO
  DO JLON = KIDIA,KFDIA
    ZZZF(JLON,1,1)=1.5_JPRB*ZZZ(JLON,1,2)-0.5_JPRB*ZZZ(JLON,1,3)
    ZZZF(JLON,1,KLEV+2)=ZZZF(JLON,1,KLEV+1)+ (ZZZ(JLON,1,KLEV+2)-ZZZ(JLON,1,KLEV+1))
  ENDDO

ENDIF
!initialisation of PCLFS outside LMICRO to be zero in case LMICRO=F
DO JLEV=1,KLEV
  PCLFS(KIDIA:KFDIA,JLEV)=ZNEBMNH(KIDIA:KFDIA,1,KLEV+2-JLEV) 
ENDDO
!     END ADJUTMENT
!     --------------------------------------------------------------------

!     --------------------------------------------------------------------
!     5 - COMPUTE DUST PROPERTIES FOR RADIATION IF LRDUST=T
!     --------------------------------------------------------------------
IF (LRDUST) THEN
  ALLOCATE(ZPIZA_DST(KLON,KLEV,NSWB_MNH))
  ALLOCATE(ZCGA_DST(KLON,KLEV,NSWB_MNH))
  ALLOCATE(ZTAUREL_DST(KLON,KLEV,NSWB_MNH))
  ZSVSAVE=ZSVS
  ZSVS=ZSVS*PDT
! input dust scalar concentration in ppp from
 CALL ARO_MNHDUST (ZSVS(:,:,:,NSV_DSTBEG:NSV_DSTEND), &
        &            ZZZ,                               &
        &            ZPABSM, ZTHM, ZRHODREFM,           &
        &            ZPIZA_DST, ZCGA_DST, ZTAUREL_DST,  &
        &            NSWB_MNH,                          &
        &            PDT, KSTEP+1)
! return to tendency
! ZSVS(JLON,1,JLEV,:) = ZSVS(JLON,1,JLEV,:) * ZINVDT
   ZSVS=ZSVS*ZINVDT
   DO JGFL=1,NGFL_EXT
     DO JLEV = 1 ,KLEV
       DO JLON = KIDIA,KFDIA
         PTENDEXT(JLON,JLEV,JGFL)=PTENDEXT(JLON,JLEV,JGFL)+&
         & (ZSVS(JLON,1,KLEV+2-JLEV,JGFL)- &
         & ZSVSAVE(JLON,1,KLEV+2-JLEV,JGFL))
       ENDDO
     ENDDO
   ENDDO
ENDIF

!     --------------------------------------------------------------------
!     6 - RADIATION (from ECMWF, but as in ARPEGE : same setup etc) 
!     --------------------------------------------------------------------

IF (LRAYFM) THEN
!     ------------------------------------------------------------------
!     - CALCUL de l'humidite saturante
!     ----------------------------

  CALL ACTQSAT ( KIDIA,KFDIA,KLON,NTQSAT,KLEV,&
   & PAPRSFM, ZCPM, ZQVM, ZTM,&
   & ZGEOSLC, ZLH, ZLSCPE, ZQSAT, ZQW, ZRH, ZTW, 'ACTQSAT')  
     
  ! initialisation des humidités (dans le rayonnement, l'eau liquide nuageuse et
  !la glace sont donnés par des hu par rapport au gaz.
  ! (qi/qa+qv pour ice par ex. C'est donc different de ri ) 
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA 
       ZQICE(JLON,JLEV)=MAX(0.0_JPRB, ZQIM(JLON,JLEV)/ &
        & (1.0_JPRB-ZQIM(JLON,JLEV)-ZQCM(JLON,JLEV)-ZQRM(JLON,JLEV)&
        & -ZQGM(JLON,JLEV)-ZQSM(JLON,JLEV)))
       ZQLI(JLON,JLEV)=MAX(0.0_JPRB, ZQCM(JLON,JLEV)/&
        & (1.0_JPRB-ZQIM(JLON,JLEV)-ZQCM(JLON,JLEV)-ZQRM(JLON,JLEV)&
        & -ZQGM(JLON,JLEV)-ZQSM(JLON,JLEV)))
       ZQV(JLON,JLEV)=MAX(0.0_JPRB, ZQVM(JLON,JLEV)/ &
        & (1.0_JPRB-ZQIM(JLON,JLEV)-ZQCM(JLON,JLEV)-ZQRM(JLON,JLEV)&
        & -ZQGM(JLON,JLEV)-ZQSM(JLON,JLEV)))
    ENDDO
  ENDDO

  ! test de coherence sur le nombre de bandes spectrales entre ce qui sort de la
  ! surface et ce qu'attend le rayonnement
  IF( NSWB_MNH /= NSW) THEN
    CALL ABOR1 (' NSWB_MNH must be equal to NSW !')
  ENDIF

  ! Albedo dans les intervalles, direct (parallel) et diffus (diffuse).
  IF(NSW==6.OR.NSW==1)THEN
    DO JSG=1,NSW
      DO JLON=KIDIA,KFDIA
        IF(LGROUND) THEN 
          ZALBP(JLON,JSG)=PGPAR(JLON,MALBDIR-1+JSG)
          ZALBD(JLON,JSG)=PGPAR(JLON,MALBSCA-1+JSG)
        ELSE
      !pour pouvoir tourner sans la surface
          ZALBD(JLON,JSG)=PALB(JLON) 
          ZALBP(JLON,JSG)=PALB(JLON)
        ENDIF   
      ENDDO
    ENDDO

    DO JLON=KIDIA,KFDIA
      IF (LGROUND) THEN
        ZEMIS(JLON)=PGPAR(JLON,MVEMIS)
        ZTSURF(JLON)=PGPAR(JLON,MVTS)
        ! We fill the Aladin surface temperature field here only to have it
        ! in historic FA files for Fullpos. 
        PTS(JLON)=PGPAR(JLON,MVTS)
        ! protection for E Zone, Where surface scheme send back EMIS and T =0
        ! the protection in aro_ground_paramn is not sufficient !!! WHY ??
        IF (ZEMIS(JLON)==0._JPRB) THEN
          ZEMIS(JLON)=1.0_JPRB
          ZTSURF(JLON)=288.0_JPRB
        ENDIF

      ELSE
        ZTSURF(JLON)=ZTM(JLON,KLEV)
        ZEMIS(JLON)=PEMIS(JLON)
      ENDIF
    ENDDO  
  ELSE
    CALL ABOR1 ('ALBEDO FOR NSW/= 1 or 6 not defined in apl_arome')
  ENDIF
  
  ! intermitant call to radiation scheme 
  IF (MOD(KSTEP,NRADFR) == 0) THEN
    
    !initialisation of aerosols
    ! as in ECMWF (this part will disappear when the way in clim file will be 
    ! validated
    IF(LLOLDAER.AND.NAER/=0) THEN
      !initialisation of half level temperature
      ZCHTIX=300._JPRB
      DO JK = 2,KLEV
        DO JL=KIDIA,KFDIA
          ZCHTIX(JL,JK)=(ZTM(JL,JK-1)*PAPRSFM(JL,JK-1)&
           & *(PAPRSFM(JL,JK)-PAPRSM(JL,JK))&
           & +ZTM(JL,JK)*PAPRSFM(JL,JK)*(PAPRSM(JL,JK)-PAPRSFM(JL,JK-1)))&
           & *(1.0_JPRB/(PAPRSM(JL,JK)*(PAPRSFM(JL,JK)-PAPRSFM(JL,JK-1))))  
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        ZCHTIX(JL,1)=ZTM(JL,1)-PAPRSFM(JL,1)*(ZTM(JL,1)-ZCHTIX(JL,2))&
        & /(PAPRSFM(JL,1)-PAPRSM(JL,2))  
        ZCHTIX(JL,KLEV+1)=ZTSURF(JL)
      ENDDO
      ZRAER=0.0_JPRB
      CALL  RADACT (KIDIA ,KFDIA   , KLON, KTDIA, KLEV,&
       & 1 , NGPTOT , NGPTOT+2  ,0 , 1,&
       & PAPRSM , PGELAM, PGEMU , PCLON , PSLON, ZCHTIX,&
       & ZRAER , ZROZ  )  
   
      DO JJ=1,6
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZAER(JL,JK,JJ)=ZRAER(JL,JJ,JK)
          ENDDO
        ENDDO
      ENDDO
    ENDIF

    !as in Meteo-France ( in clim files)
    IF (.NOT.LLOLDAER) THEN
      IF((NAER /= 0).AND.(NVCLIA < 4)) THEN
          CALL ABOR1('APL_AROME: PB AEROSOLS!')
      ENDIF
      IF(NVCLIA >= 4) THEN
        DO JLON = KIDIA,KFDIA
          ZAESEA(JLON) = PAESEA(JLON)
          ZAELAN(JLON) = PAELAN(JLON)
          ZAESOO(JLON) = PAESOO(JLON)
          ZAEDES(JLON) = PAEDES(JLON)
        ENDDO
      ELSE
        DO JLON = KIDIA,KFDIA
          ZAESEA(JLON) = 0.0_JPRB
          ZAELAN(JLON) = 0.0_JPRB
          ZAESOO(JLON) = 0.0_JPRB
          ZAEDES(JLON) = 0.0_JPRB
        ENDDO
      ENDIF
      IF(LRAYFM.AND.NAER /= 0.AND.((NVCLIA >= 4))) THEN
        CALL RADAER ( KIDIA , KFDIA , KLON  , KTDIA , KLEV,&
         & PAPRSM , PAPRSFM, ZTM    , ZTSURF,&
         & ZAESEA, ZAELAN, ZAESOO, ZAEDES,&
         & ZAER                                 )
      ENDIF
    ENDIF


    ! initialisation de l'Ozone 
    ! comme dans arpege a partir de profils clim si nozocl=2
    IF (NOZOCL==2) THEN
      CALL SUOZON ( KIDIA,KFDIA,KLON,KLEV,ZQO3,.FALSE.,PAPRSM,PRDELPM,&
       & LO3ABC,PVO3ABC )  
    ENDIF
    ! comme au CEP si nozocl=1
    IF (NOZOCL==1) THEN
      CALL RADOZC ( KIDIA, KFDIA , KLON, KTDIA, KLEV, &
      & 1 , NGPTOT , 0,  &
      & PAPRSM , PGEMU, &
      & ZROZ   )
      DO JK=1,KLEV
        DO JL=1,KLON
          ZQO3(JL,JK)=ZROZ(JL,JK)/PDELPM(JL,JK)
        ENDDO
      ENDDO

    ENDIF

       
    ! Appel de l'interface rayonnement
    ZCARDI=RCARDI
    IMODE=NMODE
    IFLUX=0
    IRAD=0
    
    IF (LRDUST) THEN 
      CALL ACRADIN &
       & ( KIDIA , KFDIA,&
       & KLON  , KGL1 , KGL2  , KTDIA , KLEV,&
       & IMODE ,IFLUX,IRAD,&
       & ZALBD , ZALBP, PAPRSM    , PAPRSFM,&
       & ZCARDI, PCLFS , ZQO3(1,1), ZAER,&
       & PDELPM , ZEMIS, PMU0M, ZQV  , ZQSAT,&
       & ZQICE , ZQLI , PITM     , ZTM    , ZTSURF,&
       & PEMTD , PEMTU, PTRSO,ZFRTHC,ZFRTH,ZFRSOC,ZFRSO,&
       & ZZSFSWDIR, ZZSFSWDIF,&
       & ZFSDNN, ZFSDNV,&
       & ZCTRSO, ZCEMTR, ZTRSOD,&
       & 'ACRADIN',&  
       & PPIZA_DST=ZPIZA_DST,PCGA_DST=ZCGA_DST,PTAUREL_DST=ZTAUREL_DST)
    ELSE
      CALL ACRADIN &
       & ( KIDIA , KFDIA,&
       & KLON  , KGL1 , KGL2  , KTDIA , KLEV,&
       & IMODE ,IFLUX,IRAD,&
       & ZALBD , ZALBP, PAPRSM    , PAPRSFM,&
       & ZCARDI, PCLFS , ZQO3(1,1), ZAER,&
       & PDELPM , ZEMIS, PMU0M, ZQV  , ZQSAT,&
       & ZQICE , ZQLI , PITM     , ZTM    , ZTSURF,&
       & PEMTD , PEMTU, PTRSO,ZFRTHC,ZFRTH,ZFRSOC,ZFRSO,&
       & ZZSFSWDIR, ZZSFSWDIF,&
       & ZFSDNN, ZFSDNV,&
       & ZCTRSO, ZCEMTR, ZTRSOD,&
       & 'ACRADIN')  
    ENDIF

    !save SW surface fluxes
    IF(LGROUND) THEN
      IF(NSW==6) THEN
        DO JW=1,NSW
          DO JL=KIDIA,KFDIA
            PGPAR(JL,MSWDIR+JW-1)= ZZSFSWDIR(JL,JW)
            PGPAR(JL,MSWDIF+JW-1)= ZZSFSWDIF(JL,JW)
          ENDDO
        ENDDO
      ENDIF
      IF(NSW==1) THEN
        DO JL=KIDIA,KFDIA
          PGPAR (JL,MSWDIR)= ZFSDNN (JL)+ZFSDNV(JL)
          PGPAR (JL,MSWDIF)=0.0_JPRB
        ENDDO
      ENDIF 
    ENDIF
    
  ENDIF
  
! Radiative fluxes calculation at every time-step
  DO JL=KIDIA,KFDIA
    ZTRSOD(JL) = PEMTU(JL,KLEV)
  ENDDO

  CALL RADHEAT &
   & (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV,&
   & PALB   , PAPRSM  , PAPRSFM , PCLFS,&
   & PDELPM  , ZEMIS  , PEMTD  , PMU0,&
   & ZQICE  , ZQLI   , ZQVM,&
   & ZTENT  , ZTM     , PTRSO  , ZTRSOD , ZTSURF   , PDT,&
   & ZFRSO  , ZFRTH  , ZFRSODS, ZFRTHDS,&
   & ZCEMTR , ZCTRSO , ZFRSOC , ZFRTHC,&
   & ZSUDU  , ZSDUR  , ZDSRP &
   & )  

  !  ------------------------------------------------------------
  !save surface IR flux for surface scheme
  IF(LGROUND) THEN
    DO JL=KIDIA,KFDIA
      PGPAR(JL,MFRTHDS)=ZFRTHDS(JL)
    ENDDO
  ENDIF

  !   Caclul de la tendance de T
  PTENDT(:,:)=PTENDT(:,:)+ZTENT(:,:)
  
  !prints
  IF( MOD(KSTEP+1,NPRINTFR)==0) THEN
    write(NULOUT,*)'sous apl_arome apres rayonnement ZTENT=',ZTENT(NPTP,30:41)
    IF (LGROUND) THEN
      DO JJ=1, NSW
        WRITE(NULOUT,*)'ZSFSWDIR ZSFSWDIR ZFSDNN ZFSDNV ZFRSO',&
         & PGPAR(NPTP,MSWDIR+JJ-1),PGPAR(NPTP,MSWDIF+JJ-1),ZFSDNN(NPTP),&
         & ZFSDNV(NPTP),ZFRSO(NPTP,KLEV,1)  
        WRITE(NULOUT,*)'ZALBD ZALBP',ZALBD(NPTP,JJ),ZALBP(NPTP,JJ)
      ENDDO
    ENDIF
    WRITE(NULOUT,*)ZFSDNN(NPTP),ZFSDNV(NPTP)
    WRITE (NULOUT,*)'TSURF EMIS ZFRTH',ZTSURF(NPTP),ZEMIS(NPTP),ZFRTHDS(NPTP)
  ENDIF
  
ENDIF

!    ------------------------------------------------------------------
!     7 - CONVECTION. 
!     --------------------------------------------------------------------

IF(LKFBCONV) THEN

  ZCVTENDRV(:,:)=0.0_JPRB
  ZCVTENDRC(:,:)=0.0_JPRB
  ZCVTENDRI(:,:)=0.0_JPRB
  ZCVTENDT(:,:)=0.0_JPRB
  ZRSAVE=ZRS
  ZTHSAVE=ZTHS
  CALL BRI2ACCONV(KIDIA,KFDIA,ILONMNH,KLEV,PGM(KIDIA:KFDIA),&
   & ZPABSM,ZZZF,&
   & ZTM(KIDIA:KFDIA,:),&
   & ZRM(:,:,:,1),ZRM(:,:,:,2),&
   & ZRM(:,:,:,4),ZRHODREFM,&
   & ZUM,ZVM,&
   & ZWM,ZMFS,ZCVTENDT,&
   & ZCVTENDRV,ZCVTENDRC,&
   & ZCVTENDRI,ZCVTENDPR,&
   & ZCVTENDPRS&
   & )  

  IF(MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)"Pluie conv au sol", ZCVTENDPR(NPTP),MAXVAL(ZCVTENDPR(:))&
     & ,MINVAL(ZCVTENDPR(:))  
  ENDIF

  DO JLON = KIDIA, KFDIA
    DO JLEV = 1, KLEV
      PTENDT(JLON,JLEV)=PTENDT(JLON,JLEV) + ZCVTENDT(JLON,KLEV+2-JLEV)
      PTENDR(JLON,JLEV,1) = PTENDR(JLON,JLEV,1) + ZCVTENDRV(JLON,KLEV+2-JLEV)&
       & *ZQDM(JLON,JLEV)  
      PTENDR(JLON,JLEV,2) = PTENDR(JLON,JLEV,2) + ZCVTENDRC(JLON,KLEV+2-JLEV)&
       & *ZQDM(JLON,JLEV)  
      PTENDR(JLON,JLEV,4) = PTENDR(JLON,JLEV,4) + ZCVTENDRI(JLON,KLEV+2-JLEV)&
       & *ZQDM(JLON,JLEV)  
    ENDDO
  ENDDO
  DO JLON = KIDIA, KFDIA
    DO JLEV= 1, KLEV+2
      ZRS(JLON,1,JLEV,1)=ZRSAVE(JLON,1,JLEV,1)+ZCVTENDRV(JLON,JLEV)
      ZRS(JLON,1,JLEV,2)=ZRSAVE(JLON,1,JLEV,2)+ZCVTENDRC(JLON,JLEV)
      ZRS(JLON,1,JLEV,4)=ZRSAVE(JLON,1,JLEV,4)+ZCVTENDRI(JLON,JLEV)
    ENDDO
    DO JLEV=2,KLEV+1
      ZTHS(JLON,1,JLEV)=ZTHSAVE(JLON,1,JLEV)+ZCVTENDT(JLON,JLEV)*(RATM/&
       & PAPRSFM(JLON,KLEV+2-JLEV))**(RD/RCPD)  
    ENDDO
    ZTHS(JLON,1,1)=ZTHS(JLON,1,2)
    ZTHS(JLON,1,KLEV+2)=ZTHS(JLON,1,KLEV+1)
  ENDDO
  DO JLON =KIDIA, KFDIA
    ZINPRR(JLON,1)=ZINPRR(JLON,1)+ZCVTENDPR(JLON)-ZCVTENDPRS(JLON)
    ZACPRR(JLON,1)=ZACPRR(JLON,1)+(ZCVTENDPR(JLON)-ZCVTENDPRS(JLON))*PDT
    ZINPRS(JLON,1)=ZINPRS(JLON,1)+ZCVTENDPRS(JLON)
    ZACPRS(JLON,1)=ZACPRS(JLON,1)+ZCVTENDPRS(JLON)*PDT
  ENDDO
  ! avance temporelle et inversion niveau pour ZMFS
  ! on utilise PSIGS pour le flux de masse pour la condensation sous maille 
  ! car PSIGS n est utilise que si LOSIGMAS=T
  IF (LOSUBG_COND.AND..NOT.LOSIGMAS) THEN
    DO JLEV = 1 ,KLEV
      DO JLON = KIDIA,KFDIA
        PSIGS(JLON,JLEV)=ZMFS(JLON,KLEV+2-JLEV)
      ENDDO
    ENDDO
  ENDIF
  IF(MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)"aps CONV, TENRV, TENRC, TENRI"
    DO JLEV=1,KLEV
      WRITE(NULOUT,*)PTENDR(NPTP,JLEV,1),PTENDR(NPTP,JLEV,2),PTENDR(NPTP,JLEV,4)
    ENDDO
  ENDIF

ENDIF

!    ------------------------------------------------------------------
!     8 - SURFACE. 
!     --------------------------------------------------------------------
!CALL OF THIS PARAMETRISATION HAS BEEN EXTERNALIZED UNDER GP_MODEL

!*            IDEALIZED TURBULENT SURFACE FLUXES FOR SQUALL LINE CASE
!                --------------------------------------------------------

IF (LSQUALL.AND.LTURB) THEN
  ! on n'a besoin que d'un flux sur V (U est nul). 
  DO JLON=KIDIA,KFDIA
    IF (ABS(ZVM(JLON,1,2)) <= 1.E-12) THEN
      ZSFV(JLON,1)=0.
    ELSE
      ZSFV(JLON,1)=-(ZVM(JLON,1,2))**2 * (0.4_JPRB  /(LOG(ZZZF(JLON,1,2)/0.2_JPRB) ) )**2&
       & *ZVM(JLON,1,2)/ABS(ZVM(JLON,1,2))  
    ENDIF
  ENDDO
ENDIF

!    ------------------------------------------------------------------
!     9 - TURBULENCE. 
!     --------------------------------------------------------------------
IF (LTURB) THEN

  ! 8.1 sauvegarde pour le calcul des tendances
  ZUSAVE=ZUS
  ZVSAVE=ZVS
  ZWSAVE=ZWS
  ZTHSAVE=ZTHS
  ZRSAVE=ZRS
  ZTKESAVE=ZTKES
  IF (NGFL_EXT/=0) THEN
    ZSVSAVE=ZSVS
  ENDIF

  !prints
  IF(MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)'avant d entrer dans turb sous pal_arome TKE'
    WRITE(NULOUT,*)MAXVAL(ZTKEM(KIDIA:KFDIA,1,2)),MINVAL(ZTKEM(KIDIA:KFDIA,1,2))
    WRITE(NULOUT,*)'avant d entrer dans turb sous pal_arome U'
    WRITE(NULOUT,*)MAXVAL(ZUM(KIDIA:KFDIA,1,2)),MINVAL(ZUM(KIDIA:KFDIA,1,2))
    WRITE(NULOUT,*)'avant d entrer dans turb sous pal_arome V'
    WRITE(NULOUT,*)MAXVAL(ZVM(KIDIA:KFDIA,1,2)),MINVAL(ZVM(KIDIA:KFDIA,1,2))
    WRITE(NULOUT,*)'avant d entrer dans turb sous pal_arome W'
    WRITE(NULOUT,*)MAXVAL(ZWM(KIDIA:KFDIA,1,2)),MINVAL(ZWM(KIDIA:KFDIA,1,2))
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,*)JLEV,ZUM(NPTP,1,JLEV),ZVM(NPTP,1,JLEV)&
      &,ZWM(NPTP,1,JLEV),ZTKEM(NPTP,1,JLEV)
    ENDDO
    WRITE(NULOUT,*)'u v w tke a S'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,*)JLEV,ZUS(NPTP,1,JLEV),ZVS(NPTP,1,JLEV)&
      &,ZWS(NPTP,1,JLEV),ZTKES(NPTP,1,JLEV)
    ENDDO
    WRITE(NULOUT,*)'ZTHS avant turb'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,*)JLEV,ZTHS(NPTP,1,JLEV)
    ENDDO

    WRITE(NULOUT,*)'LOSUBG_COND=',LOSUBG_COND

  ENDIF
 
  ! 8.2 calcul TURB
  CALL ARO_TURB_MNH(ILONMNH,KLEV,NRR, NRRL, NRRI,NGFL_EXT,&
   & KSTEP+1, ZDT,                                       &
   & ZZZ, ZZZF,          &
   & ZRHODJM, ZTHVREFM,&
   & ZRHODREFM, 'M',                  &
   & ZSFTH,ZSFRV,&
   & ZSFSV,ZSFU,ZSFV, &
   & ZPABSM,ZUM,ZVM,&
   & ZWM,ZTKEM,ZEPSM,&
   & ZSVM,ZSRCS,            &
   & ZUM,ZVM,ZWM,&
   & ZTHM,ZRM,    &
   & ZUS,ZVS,ZWS,&
   & ZTHS,ZRS,&
   & ZSVS,ZTKES,&
   & ZEPSS,ZSIGS,LOSUBG_COND      )  

  IF(MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)'u v w a S apres turb'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,*)JLEV,ZUS(NPTP,1,JLEV),ZVS(NPTP,1,JLEV)&
       &,ZWS(NPTP,1,JLEV),ZTKES(NPTP,1,JLEV)
    ENDDO
    WRITE(NULOUT,*)'THS TKES SIGS apres turb'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,*)JLEV,ZTHS(NPTP,1,JLEV),ZTKES(NPTP,1,JLEV)&
       &,ZSIGS(NPTP,1,JLEV)
    ENDDO
  ENDIF

  ! avance temporelle et inversion niveau pour ZSIGS
  IF (LOSIGMAS) THEN
    DO JLEV = 1 ,KLEV
      DO JLON = KIDIA,KFDIA
        PSIGS(JLON,JLEV)=ZSIGS(JLON,1,KLEV+2-JLEV)
      ENDDO
    ENDDO
  ENDIF
  
  !8.3. traitement des sorties pour repasser dans le monde Aladin
  !calcul de tendance et inversion des niveaux pour le vent horizontal et la TKE
           
  DO JLEV = 1 ,KLEV
    DO JLON = KIDIA,KFDIA
      PTENDU(JLON,JLEV)=PTENDU(JLON,JLEV)+(ZUS(JLON,1,KLEV+2-JLEV)-&
       & ZUSAVE(JLON,1,KLEV+2-JLEV))  
      PTENDV(JLON,JLEV)=PTENDV(JLON,JLEV)+(ZVS(JLON,1,KLEV+2-JLEV)-&
       & ZVSAVE(JLON,1,KLEV+2-JLEV))  
      ! for the moment, turbulence do not compute w tendency:
      PTENDW(JLON,JLEV)=0.0_JPRB
      ! PTENDW(JLON,JLEV)+(ZWS(JLON,1,KLEV+2-JLEV)-&
      ! & ZWSAVE(JLON,1,KLEV+2-JLEV))  
      PTENDTKE(JLON,JLEV)=PTENDTKE(JLON,JLEV)+(ZTKES(JLON,1,KLEV+2-JLEV)-&
       & ZTKESAVE(JLON,1,KLEV+2-JLEV))  
    ENDDO
  ENDDO
  
  IF(NGFL_EXT/=0) THEN
    DO JLEV = 1 ,KLEV
      DO JLON = KIDIA,KFDIA
        PTENDEXT(JLON,JLEV,:)=PTENDEXT(JLON,JLEV,:)+(ZSVS(JLON,1,KLEV+2-JLEV,:)-&
         & ZSVSAVE(JLON,1,KLEV+2-JLEV,:))  
      ENDDO
    ENDDO
  ENDIF  

  !conversion de la tendance de theta en tendance de T et inversion niveau 
  DO JLEV = 1 ,KLEV
    DO JLON = KIDIA,KFDIA
      PTENDT(JLON,JLEV)=PTENDT(JLON,JLEV)+(ZTHS(JLON,1,KLEV+2-JLEV)-&
       & ZTHSAVE(JLON,1,KLEV+2-JLEV))*ZEXNREFM(JLON,1,KLEV+2-JLEV)  
    ENDDO
  ENDDO

  !inversion niveaux tendances des ri et conversion en qi en multipliant par qd 
  DO JR=1,NRR
    DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA
        PTENDR(JLON,JLEV,JR)= PTENDR(JLON,JLEV,JR) &
         & +(ZRS(JLON,1,KLEV+2-JLEV,JR)         &
         & -ZRSAVE(JLON,1,KLEV+2-JLEV,JR))*ZQDM(JLON,JLEV)  
      ENDDO
    ENDDO
  ENDDO
  
ENDIF

!    ------------------------------------------------------------------
!     10 - MICROPHYSIQUE. 
!     --------------------------------------------------------------------
IF (LMICRO) THEN

  ZTHSAVE=ZTHS
  ZRSAVE=ZRS
  
  !prints
  IF (MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)'avant rain_ice sous apl_arome'
    WRITE(NULOUT,*)' JLEV        ZZZF      ZZZ      ZRHODREF',&
     & 'ZRHODJ        ZPABSM        ZTHS       ZTHM      '   
    DO JLEV=1,KLEV+1 
      WRITE(NULOUT,'(I2,x,7f15.3)')JLEV,ZZZF(NPTP,1,JLEV),ZZZ(NPTP,1,JLEV),&
       & ZRHODREFM(NPTP,1,JLEV),&
       & ZRHODJM(NPTP,1,JLEV), ZPABSM(NPTP,1,JLEV), ZTHS(NPTP,1,JLEV),&
       & ZTHM(NPTP,1,JLEV)  
    ENDDO 
    WRITE(NULOUT,*)' JLEV         PDELPM        ZPABSM    ZEXNREF   ZSIGS'
    DO JLEV=2,KLEV
      WRITE(NULOUT,'(I2,x,4f15.3)')JLEV, PDELPM(NPTP,KLEV+2-JLEV),&
       & ZPABSM(NPTP,1,JLEV),ZEXNREFM(NPTP,1,JLEV),ZSIGS(NPTP,1,JLEV)  
    ENDDO
    WRITE(NULOUT,*)' JLEV         PTM        PRM       PCPM'
    DO JLEV=1,KLEV
      WRITE(NULOUT,'(I2,x,3f15.3)')JLEV,ZTM(NPTP,KLEV+1-JLEV),&
       & ZRHM(NPTP,KLEV+1-JLEV)&
       & ,ZCPM(NPTP,KLEV+1-JLEV)  
    ENDDO
    WRITE (NULOUT,*)'JLEV  rhoQv  rhoQc   rhoQr   rhoQi   rhoQs   rhoQg'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,'(I2,x,6e11.4)')JLEV,ZRM(NPTP,1,JLEV,1),ZRM(NPTP,1,JLEV,2),&
       & ZRM(NPTP,1,JLEV,3),ZRM(NPTP,1,JLEV,4),ZRM(NPTP,1,JLEV,5),&
       & ZRM(NPTP,1,JLEV,6)  
    ENDDO
    WRITE (NULOUT,*)'JLEV  ZRSQv  ZRSQc   ZRSQr   ZRSQi   ZRSQs   ZRSQg'
    DO JLEV=1,KLEV+2
      WRITE(NULOUT,'(I2,x,6e11.4)')JLEV,ZRS(NPTP,1,JLEV,1),ZRS(NPTP,1,JLEV,2),&
       & ZRS(NPTP,1,JLEV,3),ZRS(NPTP,1,JLEV,4),ZRS(NPTP,1,JLEV,5),&
       & ZRS(NPTP,1,JLEV,6)  
    ENDDO
    WRITE(NULOUT,*)'ZDT=',ZDT
    WRITE(NULOUT,*)'NRR & co',NRR,KSTEP+1,NSPLITR,LOSUBG_COND,&
     & LOSIGMAS, LOSUBG_AUCV,LOWARM  
  ENDIF
  
  ! because of leap-frog time step supposed in mesoNH we have to divide ACPR*
  !  by two before calling AC_RAIN_ICE and multiply after 
  DO JLON=KIDIA,KFDIA
    ZACPRR(JLON,1)=0.5_JPRB*ZACPRR(JLON,1)
    ZACPRS(JLON,1)=0.5_JPRB*ZACPRS(JLON,1)
    ZACPRG(JLON,1)=0.5_JPRB*ZACPRG(JLON,1)
  ENDDO

  CALL ARO_RAIN_ICE (ILONMNH,KLEV,NRR,KSTEP+1,NSPLITR,&
   & LOSUBG_COND, LOSUBG_AUCV,&
   & ZDT,ZZZ ,&
   & ZRHODJM,ZRHODREFM,&
   & ZEXNREFM,&
   & ZPABSM,&
   & ZTHM,ZRM,ZSIGS,&
   & ZTHS,ZRS, &
   & ZCIT,LOWARM,&
   & ZINPRR,ZACPRR,&
   & ZINPRS,ZACPRS,&
   & ZINPRG,ZACPRG)  

  DO JLON=KIDIA,KFDIA
    ZACPRR(JLON,1)=2._JPRB*ZACPRR(JLON,1)
    ZACPRS(JLON,1)=2._JPRB*ZACPRS(JLON,1)
    ZACPRG(JLON,1)=2._JPRB*ZACPRG(JLON,1)
  ENDDO

  !conversion de la tendance de theta en tendance de T et inversion niveau
  DO JLEV = 1 ,KLEV
    DO JLON = KIDIA,KFDIA
      PTENDT(JLON,JLEV)= PTENDT(JLON,JLEV)+(ZTHS(JLON,1,KLEV+2-JLEV)-&
       & ZTHSAVE(JLON,1,KLEV+2-JLEV))*ZEXNREFM(JLON,1,KLEV+2-JLEV)  
    ENDDO
  ENDDO
  
  !inversion niveaux tendances des ri et conversion en qi en multipliant par qd
  DO JR=1,NRR
    DO JLEV=1,KLEV
      DO JLON=KIDIA,KFDIA
        PTENDR(JLON,JLEV,JR)=PTENDR(JLON,JLEV,JR)         &
         & +(ZRS(JLON,1,KLEV+2-JLEV,JR)  &
         & -ZRSAVE(JLON,1,KLEV+2-JLEV,JR))*ZQDM(JLON,JLEV)  
      ENDDO
    ENDDO
  ENDDO
        
  !prints    
  IF(MOD(KSTEP+1,NPRINTFR)==0) THEN
    WRITE(NULOUT,*)'PTENDT en sortie de rain_ice'
    WRITE(NULOUT,*)'ZTHS en sortie de rain_ice'
    DO JLEV=1,KLEV
      WRITE(NULOUT,*)PTENDT(NPTP,JLEV),ZTHS(NPTP,1,JLEV)
    ENDDO
    WRITE (NULOUT,*)'JLEV  ZTENDQv  ZTZNDQc   ZTENDQr   ZTENDQi'&
     & ,'ZTENDQs   ZTENDQg'  
    DO JLEV=1,KLEV
      WRITE(NULOUT,'(I2,x,6e11.4)')JLEV,PTENDR(NPTP,JLEV,1),&
       & PTENDR(NPTP,JLEV,2),&
       & PTENDR(NPTP,JLEV,3),PTENDR(NPTP,JLEV,4),PTENDR(NPTP,JLEV,5),&
       & PTENDR(NPTP,JLEV,6)  
    ENDDO
    WRITE (NULOUT,*) 'ZSRCS et ZNEBMNH',MAXVAL(ZSRCS),MAXVAL(ZNEBMNH) 
  ENDIF
  
ENDIF

!    ------------------------------------------------------------------
!     11 - SAVE FIELDS FOR EXT. SURFACE.
!     --------------------------------------------------------------------

! sauvegarde des champs de precipitations
IF(LGROUND) THEN
  DO JLON = KIDIA, KFDIA
    PGPAR(JLON,MINPRR)=ZINPRR(JLON,1)
    PGPAR(JLON,MACPRR)=ZACPRR(JLON,1)
    PGPAR(JLON,MINPRS)=ZINPRS(JLON,1)
    PGPAR(JLON,MACPRS)=ZACPRS(JLON,1)
    PGPAR(JLON,MINPRG)=ZINPRG(JLON,1)
    PGPAR(JLON,MACPRG)=ZACPRG(JLON,1)
  ENDDO

  ! save fields for externalized surface call in gp_model.
  DO JLON = KIDIA, KFDIA 
    PGPAR(JLON,MUM)= PUM(JLON,NFLEVG)
    PGPAR(JLON,MVM)= PVM(JLON,NFLEVG)
    PGPAR(JLON,MTM)= ZTM (JLON,NFLEVG)
    PGPAR(JLON,MQVM)= ZRM(JLON,1,2,1)
    PGPAR(JLON,MPABSM)= PAPRSFM(JLON,NFLEVG)
    PGPAR(JLON,MPSURF)= PAPRSM(JLON,NFLEVG)
    PGPAR(JLON,MZZ)= 0.5_JPRB*(ZAPHIM(JLON,NFLEVG-1)-ZAPHIM(JLON,NFLEVG))*ZINVG
    PGPAR(JLON,MRHODREF)= ZRHO(JLON,1,2)
  ENDDO
ENDIF

!    ------------------------------------------------------------------
!     12 - CALL CHEMICAL SCHEME.
!     --------------------------------------------------------------------
IF (LUSECHEM) THEN
  !Attention, pour le moment, on passe a la chimie uniquement la date initiale
  !du run (la seule disponible actuellement dans Aladin).
  !(C'est ce qu'on a fait aussi pour la surface (cf aro_ground_param.mnh))
  !Si on veut passer la vraie date a chaque pas de temps, il faut installer
  !une routine capable de faire avancer la date. Il en existe une dans mesonh.
  !
  ! ANNEE
  !
  IYEAR = NINDAT / 10000
  ! MOIS
  !
  IMONTH = (NINDAT - 10000*IYEAR ) / 100
  ! JOUR DU MOIS
  !
  IDAY = NINDAT - 10000*IYEAR - 100*IMONTH

  ZSVSAVE=ZSVS
  
  DO JLON = KIDIA,KFDIA
    ZLAT(JLON,1) = 180. * ASIN(PGEMU(JLON)) / (2.*ASIN(1.))
    ZLON(JLON,1) = 180. * PGELAM(JLON) / (2.*ASIN(1.))
    ZZENITH(JLON,1) = ACOS( PMU0(JLON) )
    ZZS(JLON,1)=POROG(JLON)/RG
    ZALB_UV(JLON,1)=PGPAR(JLON,MALBDIR)
  ENDDO

  IF ( (INT(MOD(KSTEP+1, NDTCHEM)) == 0) .OR. ((KSTEP+1) == 1) ) THEN
    ZDTCHEM = PDT * REAL(NDTCHEM,JPRB)
    ZSVS    = ZSVS / REAL(NDTCHEM,JPRB)
    CALL ARO_MNHC(ZSVS, ZRHODREFM, ZDTCHEM,  &
             & ZTHM, ZPABSM,             &
             & ZRHODJM,ZRM, ZLAT, ZLON,  &
             & ZALB_UV,ZZS, ZZENITH, ZZZ, &
             & IYEAR,IMONTH,IDAY, REAL(NSSSSS,JPRB)+RSTATI,  &
             & ILONMNH,KLEV,NGFL_EXT, NRR,        &
             & KSTEP+1, NULOUT )
    ZSVS    = ZSVS * REAL(NDTCHEM,JPRB)
  ENDIF
  !inversion niveau de la tendance des scalaires passifs
  DO JGFL=1,NGFL_EXT
    DO JLEV = 1 ,KLEV
      DO JLON = KIDIA,KFDIA
        PTENDEXT(JLON,JLEV,JGFL)=PTENDEXT(JLON,JLEV,JGFL)+&
        &(ZSVS(JLON,1,KLEV+2-JLEV,JGFL)- &
        & ZSVSAVE(JLON,1,KLEV+2-JLEV,JGFL)) 
      ENDDO
    ENDDO
  ENDDO  
ENDIF
IF ((LGROUND).AND.((LUSECHEM).OR.(LRDUST))) THEN
    DO JLON = KIDIA,KFDIA
      DO JGFL = 1,NGFL_EXT
        PGPAR(JLON,MSFSV+JGFL-1)=PSVM(JLON,NFLEVG,JGFL)
      ENDDO
    ENDDO
ENDIF


!    ------------------------------------------------------------------
!     13 - FINAL CALCULATIONS.
!     --------------------------------------------------------------------



!forcage pour declancher la ligne de grain 
IF (LSQUALL) THEN
  IF (LTWOTL) THEN
    ZDT2=2*ZDT
  ELSE
    ZDT2=ZDT
  ENDIF
  IF((KSTEP+1)*ZDT2 < 600.) THEN
    WRITE(NULOUT, *)'refroidissement impose de',NREFROI1,' a ',NREFROI2
    DO JLON=NREFROI1,NREFROI2
      DO JLEV=KLEV,KLEV-20,-1
        PTENDT(JLON,JLEV)=-0.01_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

! necessary desallocations

! necessary if fourth dim = 0
DEALLOCATE(ZSVM ) 
DEALLOCATE(ZSVS )

! case  CTURBLEN =/ KEPS (anyway, option KEPS does not work well in MNH)
DEALLOCATE(ZEPSM )
DEALLOCATE(ZEPSS )

!  deallocations of variables used in more than one parameterization
DEALLOCATE(ZSFU  )         ! surface schemes + turbulence
DEALLOCATE(ZSFV  )
DEALLOCATE(ZSFTH )
DEALLOCATE(ZSFRV )

DEALLOCATE(ZSFSV )
DEALLOCATE(ZSFCO2)
IF (LRDUST) THEN
  DEALLOCATE(ZPIZA_DST)
  DEALLOCATE(ZCGA_DST)
  DEALLOCATE(ZTAUREL_DST)
ENDIF

IF (LHOOK) CALL DR_HOOK('APL_AROME',1,ZHOOK_HANDLE)

END SUBROUTINE APL_AROME

