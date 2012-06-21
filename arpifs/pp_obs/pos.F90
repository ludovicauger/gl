SUBROUTINE POS(CDCONF,KST,KND,PXLEV,KOPLEV,&
 &PVAH,PVBH,KFPLEV,PXORO,PTSI,PXTSO,&
 &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
 &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
 &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
 &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
 &PGPP,KFLDSPP,PAUX,KFLDAUX,&
 &PEXTRA)

!**** *POS* - post-processing

!     PURPOSE.
!     -------
!           Post-processing calculations.

!**   INTERFACE.
!     ---------
!        *CALL* *POS(...)

!        EXPLICIT ARGUMENTS :
!        ------------------
!            INPUT :
!   --  control variables ---
!        CDCONF    : configuration of work
!                    'B' <=> Pressure                 level pp.
!                    'H' <=> Height (above orography) level pp.
!                    'T' <=> Potential temperature    level pp.
!                    'V' <=> Potential vorticity      level pp.
!                    'M' <=> Model                    level pp.
!                    'S' <=> Eta                      level pp.
!        KST    : first point to post-process 
!        KND      : last point to post-process 
!        PXLEV     : array containing the pp levels (in P,H,PV,TH or s)
!        KOPLEV    : number of post-processing levels
!        KFLDSPP   : number of fields to be spectrally fitted
!        KFLDAUX   : number of fields to remain grid point
!            For APACHE :
!        PVAH      : output vertical function *A*
!        PVBH      : output vertical function *B*
!        KFPLEV    : number of output vertical levels
!        PXORO     : external orography ("interpolated")
!        PTSI      : input surface temperature
!        PXTSO     : output surface temperature
!             -----------
!   --  model variables ---
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PVIDT0    : divergence  time t
!        PVORT0    : vorticity  time t
!        PSVT0     : passiv scalars time t
!        PSPT0     : surface pressure variable time t
!        PLT0      : liquid water time t
!        PIT0      : snow time t
!        PAT0      : cloud fraction time t
!        PO3T0     : ozone mixing ratio time t
!        PSPD0     : Scaled Pressure Departure time t
!        PSVD0     : Scaled Vertical Divergence time t
!        PEVT0     : <eta dot * dp/deta> on top of the atmosphere time t
!        PEXTRA    : extra input fields
!   --  Grid point help arrays
!        POROG     : Orography
!        PRCORI    : Coriolis force
!        PGM       : Map factor
!   --  longitudinal derivatives ---
!        PTT0L     : temperature time t
!        PSPT0L    : surface pressure variable time t
!        PUT0L     : longitudl gradient of u compenent
!        PVT0L     : longitudl gradient of v component
!        POROGL    : orography
!   --  meridional derivatives ---
!        PTT0M     : temperature time t
!        PSPT0M    : surface pressure variable time t
!        POROGM    : orography
!            OUTPUT (post-processed fields) :
!        PGPP      : fields to be spectrally fitted
!        PAUX     : fields to remain gridpoint

!     EXTERNALS.
!     ---------
!          GPPREF  - compute full level pressures
!          GPPREH  - compute half level pressures
!          GPXYB   - compute auxillary variables
!          GPGEO   - compute full level and half level geopotential
!          GPPVO   - compute full level potential vorticity and temperature
!          CTSTAR  - compute t-star
!          PPINIT  - prepare for interpolations in P
!          PPINITZ - prepare for interpolations in Z
!          PPFLEV  - find levels if interpolations in P
!          FPPS    - compute pressure from geopotential
!          PPLTP   - compute pp pressure level from pp pot. vorticity level
!          PPLTETA - compute pp pressure level from pp pot. temperature level
!          PPUV    - postprocess winds
!          PPT     - postprocess T
!          PPQ     - postprocess Q
!          PPGEOP  - postprocess geopotential
!          PPRH    - postprocess relative humidity
!          PPVVEL  - postprocess vertical velocity
!          PPPMER  - postprocess mean sea level pressure
!          PPTHPW  - postprocess theta'w
!          PP2DINT - post-process other fields

!     MODIFICATIONS.
!     -------------
!        ORIGINAL : 88-02-04
!        Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!        Modified 92-02-01 by M.Hamrud (IO scheme)
!        Modified spring 92, C.Periard and A.Joly : 'modern fields'
!        Modified 93-02-24 by E.Andersson (GPPREF/H)
!        Modified 93-06-01 M.Hamrud (CTSTAR called with T(.,NFLEV-1)
!        Modified 94-07-19 R. El Khatib (Flexibility for Full-POS,
!                 cleanings and configurations H, V, T, S and M)
!        Modified 95-10-01 MPP Group Distributed Memory version
!        Modified 95-11-09 R. El Khatib (pp. of equivalent potential temperature)
!        Modified 96-02-08 R. El Khatib (Model variable Ps or Log(Ps) instead of Ps)
!        Modified 97-02-25 R. El Khatib (call PP2DINT for pp of T on PV levels)
!        Modified 97-06-10 N.Wedi extended the upper air fields used in FPOS
!        R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 97-12-23 ZEVT0 ,LRUBC in GPCTY
!        R. El Khatib : 98_12-10 cleanup liquid water & ice
!        D.Dent       : 99-05-06 Support for log surface pressure 
!        R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps), LFPRH100
!        K. YESSAD    : 99-11-15 Add dummy "zpsdvbc" in "gpcty".
!        R. El Khatib : 99-12-09 Vertical velocity at the bottom of the 
!                   atmosphere computed from the wind at the lowest full level
!        R. El Khatib : 00-08-16 modified PPLETA ; PPZHLEV+PPPS replaced by FPPS
!        R. El Khatib : 00-09-28 derived types + total water vapour
!        D. Dent      : 00-04-12 Computation of Montgomery geopotential
!        R. El Khatib : 01-01-05 iso t=0 + iso t'w=0
!        R. El Khatib : 01-03-28 Redefinition of QFPTYPE%ILED + secondary pointer %IGT1
!        R. El Khatib : 01-08-07 Pruning options
!        R. El Khatib : 03-01-06 Computations savings and protections - happy new year
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!        F. Vana      : 02-07-03 Virtual potential temperature
!        R. El Khatib : 02-09-04 Iso -10 Celsius
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSFSU  ,JPOSVX2
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPPM     ,LVOR     ,&
           &LUVDER   ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,LGPO3    ,&
           &LSPQ     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMCT0   , ONLY : LFPART2  ,LNHDYN   ,LSPRT
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : SITLAF   ,SIDPHI
USE YOMDYNA  , ONLY : NVDVAR   ,NPDVAR
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCST   , ONLY : RG       ,RATM     ,RD       ,RV       ,RCPD     ,&
           &RKAPPA   ,RTT
USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP
USE YOMDPHY  , ONLY : NVEXTR   ,NCEXTR
USE YOMCVER  , ONLY : LVERTFE
USE YOMFPC   , ONLY : LFPLOSP  ,LFPRH100 ,CFPFMT   ,FPBL     ,LFPQ
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_ABS  ,TFP_CLF  ,TFP_DIV  ,TFP_ETH  ,TFP_FIS  ,&
           &TFP_FOL  ,TFP_FSU  ,TFP_FUA  ,TFP_GM   ,TFP_KHI  ,TFP_LNSP ,&
           &TFP_MG   ,TFP_MOCO ,TFP_MSL  ,TFP_O3MX ,TFP_PCAO ,TFP_PD   ,&
           &TFP_PJET ,TFP_PSI  ,TFP_PV   ,TFP_P    ,TFP_Q    ,TFP_HU   ,&
           &TFP_SCVA ,TFP_SHD  ,TFP_SP   ,TFP_STD  ,TFP_S    ,TFP_TCAO ,&
           &TFP_TH   ,TFP_THPW ,TFP_T    ,TFP_UJET ,TFP_U    ,TFP_VD   ,&
           &TFP_VJET ,TFP_VOR  ,TFP_VV   ,TFP_VW   ,TFP_V    ,TFP_WND  ,&
           &TFP_TWV  ,TFP_WWS  ,TFP_W    ,TFP_Z    ,TFP_PT0B ,TFP_HT0B ,&
           &TFP_HTPW ,TFP_IET  ,TFP_PT1B ,TFP_HT1B
USE YOMPHYDS , ONLY : NVEXTRAGB 

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KST, KND, KOPLEV, KFPLEV, KFLDSPP, KFLDAUX

CHARACTER*1 CDCONF


!     ==== CONTROL VARIABLES  ===

REAL_B ::    PXLEV(KOPLEV)
REAL_B ::    PVAH(0:KFPLEV), PVBH(0:KFPLEV)

!     ==== MODEL VARIABLES  ===

REAL_B :: PUT0  (NPROMA,NFLEVG), PUT0L (NPROMA,NFLEVG)
REAL_B :: PVT0  (NPROMA,NFLEVG), PVT0L (NPROMA,NFLEVG)
REAL_B :: PVIDT0(NPROMA,NFLEVG), PVORT0(NPROMA,NFLEVG)
REAL_B :: PTT0  (NPROMA,NFLEVG), PQT0  (NPROMA,NFLEVG)
REAL_B :: PLT0  (NPROMA,NFLEVG), PIT0  (NPROMA,NFLEVG)
REAL_B :: PTT0L (NPROMA,NFLEVG), PTT0M (NPROMA,NFLEVG)
REAL_B :: PQT0L (NPROMA,NFLEVG), PQT0M (NPROMA,NFLEVG)
REAL_B :: PLT0L (NPROMA,NFLEVG), PLT0M (NPROMA,NFLEVG)
REAL_B :: PIT0L (NPROMA,NFLEVG), PIT0M (NPROMA,NFLEVG)
REAL_B :: PSPD0 (NPROMA,NFLEVG), PSVD0 (NPROMA,NFLEVG)
REAL_B :: PAT0  (NPROMA,NFLEVG), PO3T0 (NPROMA,NFLEVG) 
REAL_B :: PSVT0 (NPROMA,NFLEVG,NFPASS)

REAL_B :: PSPT0(NPROMA), PSPT0L(NPROMA), PSPT0M(NPROMA)
REAL_B :: POROG(NPROMA), PRCORI(NPROMA), PGM(NPROMA)
REAL_B :: POROGL(NPROMA),POROGM(NPROMA)
REAL_B :: PXORO(NPROMA), PXTSO (NPROMA), ZXTSC(NPROMA)
REAL_B :: PTSI (NPROMA), PEVT0 (NPROMA)

REAL_B ::    PEXTRA(NPROMA,NCEXTR,NVEXTR)

!     ==== POST-PROCESSED FIELDS ===

REAL_B :: PGPP(NPROMA,KFLDSPP), PAUX(NPROMA,KFLDAUX)

!     ==== WORKING ARRAYS FOR INTERPOLATIONS ===

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES
!     ZGEOPH, ZGEOPF : HALF LEVEL, FULL LEVEL GEOPOTENTIALS
!     ZPRES, ZLNPRES : PP. PRESSURES, LN OF PP.PRESSURES
!     ZGEOP          : PP. GEOPOTENTIALS
!     ZPXP : HALF,FULL AND LN HALF,FULL LEVEL PRESSURES or GEOPOTENTIALS
!     ZPXPD: 1./D(P) AND 1./D(LN(P)) or 1./D(Z) AND 1./D(LN(Z))

REAL_B ::    ZPRESH(NPROMA,0:NFLEVG),  ZPRESF (NPROMA,NFLEVG)
REAL_B ::    ZGEOPH(NPROMA,0:NFLEVG),  ZGEOPF (NPROMA,0:NFLEVG)
REAL_B ::    ZPRES (NPROMA,KOPLEV),   ZLNPRES(NPROMA,KOPLEV)
REAL_B ::    ZGEOP (NPROMA,KOPLEV),    ZRPRESF(NPROMA,NFLEVG)
REAL_B ::    ZPXPD (NPROMA,0:NFLEVG,NPPM), ZPXP(NPROMA,0:NFLEVG,NPPM)

REAL_B ::    ZDELP (NPROMA,NFLEVG), ZRDELP(NPROMA,NFLEVG)
REAL_B ::    ZLNPR (NPROMA,NFLEVG), ZRPRE (NPROMA,NFLEVG)
REAL_B ::    ZRPP  (NPROMA,NFLEVG), ZALPH (NPROMA,NFLEVG)
REAL_B ::    ZRTGR (NPROMA,NFLEVG)
REAL_B ::    ZOROGL(NPROMA),        ZOROGM(NPROMA)

INTEGER_M :: ILEVB(NPROMA,KOPLEV,NPPM)
INTEGER_M :: ILEVBH(NPROMA,KOPLEV,NPPM,0:1)
LOGICAL LLBELO(NPROMA,KOPLEV),   LLBLOW(KOPLEV)
LOGICAL LLBELS(NPROMA,KOPLEV),   LLBLES(KOPLEV)
LOGICAL LLBELOH(NPROMA,KOPLEV,0:1), LLBLOWH(KOPLEV,0:1)
LOGICAL LLBELSH(NPROMA,KOPLEV,0:1), LLBLESH(KOPLEV,0:1)

!     === LOCAL MODEL VARIABLES (full levels, except ZWWT0 : half levels) ==

REAL_B ::    ZUT0  (NPROMA,0:NFLEVG),    ZVT0  (NPROMA,0:NFLEVG)
REAL_B ::    ZTT0  (NPROMA,0:NFLEVG),    ZQT0  (NPROMA,0:NFLEVG)
REAL_B ::    ZLT0  (NPROMA,0:NFLEVG),    ZIT0  (NPROMA,0:NFLEVG)
REAL_B ::    ZPDT0 (NPROMA,0:NFLEVG),    ZWWT0 (NPROMA,0:NFLEVG)
REAL_B ::    ZVIDT0(NPROMA,0:NFLEVG),    ZVORT0(NPROMA,0:NFLEVG)
REAL_B ::    ZAT0  (NPROMA,0:NFLEVG),    ZO3T0 (NPROMA,0:NFLEVG)
REAL_B ::    ZSVT0 (NPROMA,0:NFLEVG,NFPASS)

REAL_B ::    ZUT0L(NPROMA,0:NFLEVG), ZVT0L(NPROMA,0:NFLEVG)

REAL_B ::    ZTT0L(NPROMA,NFLEVG),     ZTT0M(NPROMA,NFLEVG)
REAL_B ::    ZQT0L(NPROMA,NFLEVG),     ZQT0M(NPROMA,NFLEVG)

REAL_B ::    ZSPL(NPROMA),            ZSPM(NPROMA)

REAL_B ::    ZTSTAR(NPROMA),          ZT0(NPROMA)

!     ZTOUP : potential vorticity
!     ZTETA : potential temperature
!     ZEPTH : equivalent potential temperature
!     ZIBET : virtual potential temperature
!     ZSTDF : stretching deformation
!     ZSHDF : shearing deformation

REAL_B ::    ZTOUP(NPROMA,0:NFLEVG),   ZTETA(NPROMA,0:NFLEVG)
REAL_B ::    ZSTDF(NPROMA,0:NFLEVG),   ZSHDF(NPROMA,0:NFLEVG)
REAL_B ::    ZEPTH(NPROMA,0:NFLEVG),   ZIBET(NPROMA,0:NFLEVG)

REAL_B ::    ZKAP0(NPROMA,NFLEVG),     ZVDT0(NPROMA,NFLEVG)
REAL_B ::    ZR0  (NPROMA,NFLEVG),     ZCP0 (NPROMA,NFLEVG)

!     ==== LOCAL POST-PROCESSED FIELDS  ===

REAL_B ::    ZPPUPP (NPROMA,KOPLEV),   ZPPVPP (NPROMA,KOPLEV)
REAL_B ::    ZPPTPP (NPROMA,KOPLEV),   ZPPQPP (NPROMA,KOPLEV)
REAL_B ::    ZPPHI  (NPROMA,KOPLEV),   ZPPHRL (NPROMA,KOPLEV)
REAL_B ::    ZPPVVE (NPROMA,KOPLEV),   ZPPSVPP(NPROMA,KOPLEV,NFPASS)
REAL_B ::    ZPPLPP (NPROMA,KOPLEV),   ZPPTHPW(NPROMA,KOPLEV)
REAL_B ::    ZPPIPP (NPROMA,KOPLEV),   ZPPAPP (NPROMA,KOPLEV)
REAL_B ::    ZPPPDEP(NPROMA,KOPLEV),   ZPPVDIV(NPROMA,KOPLEV)
REAL_B ::    ZPPWIND(NPROMA,KOPLEV),   ZPPTETA(NPROMA,KOPLEV)
REAL_B ::    ZPPEPTH(NPROMA,KOPLEV),   ZPPSTDF(NPROMA,KOPLEV)
REAL_B ::    ZPPSHDF(NPROMA,KOPLEV),   ZPPPOTV(NPROMA,KOPLEV)
REAL_B ::    ZPPUAP (NPROMA,KOPLEV),   ZPPIBET(NPROMA,KOPLEV)
REAL_B ::    ZPPPDIV(NPROMA,KOPLEV),   ZPPPVOR(NPROMA,KOPLEV)
REAL_B ::    ZPPWVEL(NPROMA,KOPLEV),   ZPPO3PP(NPROMA,KOPLEV)
REAL_B ::    ZPMG   (NPROMA,KOPLEV),   ZPPPABS(NPROMA,KOPLEV)

REAL_B,ALLOCATABLE :: ZPPFUA(:,:,:), ZPPFSU(:,:)
REAL_B,ALLOCATABLE :: ZEXTRA(:,:)

REAL_B ::    ZPPPMER(NPROMA),          ZFOLDIN(NPROMA)
REAL_B ::    ZUJET  (NPROMA),          ZVJET  (NPROMA)
REAL_B ::    ZPJET  (NPROMA),          ZPICAO (NPROMA)
REAL_B ::    ZTICAO (NPROMA),          ZPPSP  (NPROMA)
REAL_B ::    ZMOCO  (NPROMA),          ZPPTWV (NPROMA)
REAL_B ::    ZPT0B  (NPROMA),          ZHT0B  (NPROMA)
REAL_B ::    ZPT1B  (NPROMA),          ZHT1B  (NPROMA)
REAL_B ::    ZHTPW  (NPROMA)

!     ==== OTHER VARIABLES  ===

REAL_B ::    ZWORK(NPROMA), ZLNWORK(NPROMA)
REAL_B ::    ZEVEL (NPROMA,0:NFLEVG), ZVVEL (NPROMA,NFLEVG)
REAL_B ::    ZPSDIV(NPROMA,0:NFLEVG)
REAL_B ::    ZPSDVBC(NPROMA,0:NFLEVG)
REAL_B ::    ZDIVDP(NPROMA,NFLEVG)
REAL_B ::    ZES   (NPROMA,NFLEVG), ZRHF (NPROMA,NFLEVG)

!     ZPPWVELH : true vertical velocity post-processed at half-levels of pp.
!                ZPPWVELH(.,JLEV,0) : half level above full level JLEV
!                ZPPWVELH(.,JLEV,1) : half level below full level JLEV
!     ZPH      : half level pressures of pp. (same rule as above)
REAL_B ::    ZPPWVELH(NPROMA,KOPLEV,0:1)
REAL_B ::    ZPH     (NPROMA,KOPLEV,0:1)

REAL_B :: ZGPHL (NPROMA,0:NFLEVG), ZGPHM (NPROMA,0:NFLEVG)
REAL_B :: ZRT(NPROMA,NFLEVG)
REAL_B :: ZRTL(NPROMA,NFLEVG)
REAL_B :: ZRTM(NPROMA,NFLEVG)
REAL_B :: ZTPW0(NPROMA,NFLEVG) ! Model level T'w

!     LOCAL INTEGER SCALARS
INTEGER_M :: IHILEV, ILEVM, ILOLEV, IPOL, IPOL2,INFUA,ILOC,ILOCU,ILOCV,&
             &IPTR, ISLCT, JH, JL, JLEV, JLEVP, JROF, JVAR, INFSU, I, ILPT,&
             &IPROMVC, JVEXTR, ILEVP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL, LLAERO, LLDIV0, LLEXTR, LLVERCOR, &
           &LLHUM, LLICE, LLLSCVA, LLNIVP, LLTDER, LLUVDER, &
           &LLVOR0, LLWAT, LLTOP

LOGICAL :: LL_SP      ! surface pressure
LOGICAL :: LL_LNSP    ! log. surface pressure
LOGICAL :: LL_MSL     ! mean sea level pressure
LOGICAL :: LL_FOL     ! tropopause folding ind.
LOGICAL :: LL_UJET    ! ICAO U component of the jet
LOGICAL :: LL_VJET    ! ICAO V component of the jet
LOGICAL :: LL_PJET    ! ICAO pressure at jet level
LOGICAL :: LL_PCAO    ! ICAO tropopause pressure
LOGICAL :: LL_TCAO    ! ICAO tropopause temperature
LOGICAL :: LL_WWS     ! surface vertical velocity
LOGICAL :: LL_PT0B    ! Pressure of iso-T=0 celsius, from bottom
LOGICAL :: LL_HT0B    ! height of iso-T=0 celsius, from bottom
LOGICAL :: LL_PT1B    ! Pressure of iso-T=-10 celsius, from bottom
LOGICAL :: LL_HT1B    ! height of iso-T=-10 celsius, from bottom
LOGICAL :: LL_HTPW    ! height of iso-T'w=0 Kelvin, from bottom
LOGICAL :: LL_PPUV    ! Wind vector
LOGICAL :: LL_T       ! temperature
LOGICAL :: LL_Z       ! geopotential
LOGICAL :: LL_VV      ! vertical velocity omega
LOGICAL :: LL_Q       ! specific humidity
LOGICAL :: LL_HU      ! relative humidity
LOGICAL :: LL_W       ! liquid water
LOGICAL :: LL_S       ! snow
LOGICAL :: LL_CLF     ! cloud fraction
LOGICAL :: LL_O3MX    ! ozone mixing ratio
LOGICAL :: LL_THPW    ! theta'w
LOGICAL :: LL_WND     ! wind velocity
LOGICAL :: LL_DIV     ! Divergence
LOGICAL :: LL_VOR     ! Relative Vorticity
LOGICAL :: LL_ABS     ! Absolute Vorticity
LOGICAL :: LL_TH      ! Potential temperature
LOGICAL :: LL_ETH     ! Equivalent pot. temperature
LOGICAL :: LL_IET     ! Virtual potential temperature
LOGICAL :: LL_STD     ! Stretching Deformation
LOGICAL :: LL_SHD     ! Shearing Deformation
LOGICAL :: LL_PV      ! Potential Vorticity
LOGICAL :: LL_TWV     ! Total water vapour
LOGICAL :: LL_P       ! Pressure
LOGICAL :: LL_MG      ! Montgomery potential
LOGICAL :: LL_MOCO    ! Moisture convergence
LOGICAL :: LL_PD      ! n.-h. pressure departure 
LOGICAL :: LL_VD      ! vertical divergence 
LOGICAL :: LL_VW      ! true vertical velocity w
LOGICAL :: LL_SCVA(NFPASS) ! passive scalar
LOGICAL :: LL_FUA(JPOSVX2) ! Free upper air fields
LOGICAL :: LL_FSU(JPOSFSU) ! Free surface fields

!     LOCAL REAL SCALARS
REAL_B :: Z1SRG, ZDUM, ZMDTDZSG, ZRHMAX, ZRHMIN, ZTROPO, ZXTEMP
! * useless dummy arguments if "lvercor=.f.":
REAL_B :: ZRCORIC,ZVCRSSA0F,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,ZVCRSSA0FL,ZVCRSSA0FM

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

LL_SP   = QFPTYPE%LL(TFP_SP%ICOD)
LL_LNSP = QFPTYPE%LL(TFP_LNSP%ICOD)
LL_MSL  = QFPTYPE%LL(TFP_MSL%ICOD)
LL_FOL  = QFPTYPE%LL(TFP_FOL%ICOD)
LL_UJET = QFPTYPE%LL(TFP_UJET%ICOD)
LL_VJET = QFPTYPE%LL(TFP_VJET%ICOD)
LL_PJET = QFPTYPE%LL(TFP_PJET%ICOD)
LL_PCAO = QFPTYPE%LL(TFP_PCAO%ICOD)
LL_TCAO = QFPTYPE%LL(TFP_TCAO%ICOD)
LL_WWS  = QFPTYPE%LL(TFP_WWS%ICOD)
LL_PT0B = QFPTYPE%LL(TFP_PT0B%ICOD)
LL_HT0B = QFPTYPE%LL(TFP_HT0B%ICOD)
LL_PT1B = QFPTYPE%LL(TFP_PT1B%ICOD)
LL_HT1B = QFPTYPE%LL(TFP_HT1B%ICOD)
LL_HTPW = QFPTYPE%LL(TFP_HTPW%ICOD)
LL_PPUV = QFPTYPE%LL(TFP_U%ICOD) .OR. QFPTYPE%LL(TFP_V%ICOD) .OR. &
 &(QFPTYPE%LL(TFP_VOR%ICOD).AND.(QFPTYPE%ILED(TFP_VOR%ICOD) /= 0)) .OR. &
 &(QFPTYPE%LL(TFP_DIV%ICOD).AND.(QFPTYPE%ILED(TFP_DIV%ICOD) /= 0)) .OR. &
 &(QFPTYPE%LL(TFP_ABS%ICOD).AND.(QFPTYPE%ILED(TFP_ABS%ICOD) /= 0)) .OR. &
 &QFPTYPE%LL(TFP_KHI%ICOD) .OR. QFPTYPE%LL(TFP_PSI%ICOD)
LL_T    = QFPTYPE%LL(TFP_T%ICOD)
LL_Z    = QFPTYPE%LL(TFP_Z%ICOD)
LL_VV   = QFPTYPE%LL(TFP_VV%ICOD)
LL_Q    = QFPTYPE%LL(TFP_Q%ICOD)
LL_HU   = QFPTYPE%LL(TFP_HU%ICOD)
LL_W    = QFPTYPE%LL(TFP_W%ICOD)
LL_S    = QFPTYPE%LL(TFP_S%ICOD)
LL_CLF  = QFPTYPE%LL(TFP_CLF%ICOD)
LL_O3MX = QFPTYPE%LL(TFP_O3MX%ICOD)
LL_THPW = QFPTYPE%LL(TFP_THPW%ICOD)
LL_WND  = QFPTYPE%LL(TFP_WND%ICOD)
LL_DIV  = QFPTYPE%LL(TFP_DIV%ICOD).AND.(QFPTYPE%ILED(TFP_DIV%ICOD) == 0)
LL_VOR  = QFPTYPE%LL(TFP_VOR%ICOD).AND.(QFPTYPE%ILED(TFP_VOR%ICOD) == 0)
LL_ABS  = QFPTYPE%LL(TFP_ABS%ICOD).AND.(QFPTYPE%ILED(TFP_ABS%ICOD) == 0)
LL_TH   = QFPTYPE%LL(TFP_TH%ICOD)
LL_ETH  = QFPTYPE%LL(TFP_ETH%ICOD)
LL_IET  = QFPTYPE%LL(TFP_IET%ICOD)
LL_STD  = QFPTYPE%LL(TFP_STD%ICOD)
LL_SHD  = QFPTYPE%LL(TFP_SHD%ICOD)
LL_PV   = QFPTYPE%LL(TFP_PV%ICOD)
LL_TWV  = QFPTYPE%LL(TFP_TWV%ICOD)
LL_P    = QFPTYPE%LL(TFP_P%ICOD)
LL_MG   = QFPTYPE%LL(TFP_MG%ICOD)
LL_MOCO = QFPTYPE%LL(TFP_MOCO%ICOD)
LL_PD   = QFPTYPE%LL(TFP_PD%ICOD)
LL_VD   = QFPTYPE%LL(TFP_VD%ICOD)
LL_VW   = QFPTYPE%LL(TFP_VW%ICOD)
DO JVAR=1,NFPASS
  LL_SCVA(JVAR) = QFPTYPE%LL(TFP_SCVA(JVAR)%ICOD)
ENDDO
DO JVAR=1,JPOSVX2
  LL_FUA(JVAR) = QFPTYPE%LL(TFP_FUA(JVAR)%ICOD)
ENDDO
DO JVAR=1,JPOSFSU
  LL_FSU(JVAR) = QFPTYPE%LL(TFP_FSU(JVAR)%ICOD)
ENDDO

!*    1.1  ARRAYS INITIALIZATIONS. DON'T DO DERIVATIVES IF THEY ARE
!*         NOT NEEDED BECAUSE THEY MIGHT NOT BE ALLOCATED.

LLTDER = LL_FOL .OR. LL_PV .OR. LL_TH .OR. LL_ETH .OR. LL_IET .OR.&
         &LL_VD .OR. LL_VW .OR. LL_WWS .OR.&
         &CDCONF == 'V' .OR. CDCONF == 'T'
LLUVDER= LL_STD .OR. LL_SHD
LLDIV0 = LL_DIV .OR. LL_STD .OR. LL_SHD .OR. LL_VV .OR. LL_VW .OR. LL_VD .OR.&
 &LL_MOCO
LLVOR0 = LL_VOR .OR. LLTDER .OR. LL_STD .OR. LL_SHD
LLAERO = LL_UJET .OR. LL_VJET .OR. LL_PJET .OR. LL_PCAO .OR. LL_TCAO

! --- Relaxation of thin layer hypothesis not yet coded ----------------------
LLVERCOR=.FALSE.
IPROMVC=1
! ----------------------------------------------------------------------------

IF (LLUVDER .AND. .NOT.LUVDER) THEN
  CALL ABOR1 ('POS INTERNAL ERROR ON LUVDER')
ENDIF
IF (LLVOR0.AND. .NOT.LVOR) THEN
  CALL ABOR1 ('POS INTERNAL ERROR ON LVOR')
ENDIF
IF (LNHDYN) THEN
  IF (.NOT.(NPDVAR == 0 .AND. NVDVAR == 0)) THEN
    CALL ABOR1 ('POS NOT READY FOR (NPDVAR,NVDVAR) /= (0,0)')
  ENDIF
ENDIF

DO JLEV = 1 , NFLEVG
  DO JROF = KST , KND

    ZUT0(JROF,JLEV) = PUT0(JROF,JLEV) * PGM(JROF)
    ZVT0(JROF,JLEV) = PVT0(JROF,JLEV) * PGM(JROF)
    IF (LLUVDER) THEN
      ZUT0L(JROF,JLEV) = PUT0L(JROF,JLEV)*PGM(JROF)*PGM(JROF)
      ZVT0L(JROF,JLEV) = PVT0L(JROF,JLEV)*PGM(JROF)*PGM(JROF)
    ENDIF
    IF (LLDIV0) THEN
      ZVIDT0(JROF,JLEV) = PVIDT0(JROF,JLEV)*PGM(JROF)*PGM(JROF)
    ENDIF
    IF (LLVOR0) THEN
      ZVORT0(JROF,JLEV) = PVORT0(JROF,JLEV)*PGM(JROF)*PGM(JROF)
    ENDIF

    ZTT0(JROF,JLEV) = PTT0(JROF,JLEV)
    IF (LLTDER) THEN
      ZTT0L (JROF,JLEV) = PTT0L (JROF,JLEV) * PGM(JROF)
      ZTT0M (JROF,JLEV) = PTT0M (JROF,JLEV) * PGM(JROF)
    ENDIF

    IF (LGPQ.OR.LSPQ) THEN
      ZQT0(JROF,JLEV) = PQT0(JROF,JLEV)
    ELSE
      ZQT0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LL_VD .OR. LL_VW .OR. LL_WWS .OR. LL_MOCO) THEN
      IF (LGPQ.OR.LSPQ) THEN
        ZQT0L(JROF,JLEV) = PQT0L(JROF,JLEV) * PGM(JROF)
        ZQT0M(JROF,JLEV) = PQT0M(JROF,JLEV) * PGM(JROF)
      ELSE
        ZQT0L(JROF,JLEV) = _ZERO_
        ZQT0M(JROF,JLEV) = _ZERO_
      ENDIF
    ENDIF
    IF (LGPL.OR.LSPL) THEN
      ZLT0(JROF,JLEV) = PLT0(JROF,JLEV)
    ELSE
      ZLT0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LGPI.OR.LSPI) THEN
      ZIT0(JROF,JLEV) = PIT0(JROF,JLEV)
    ELSE
      ZIT0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LGPA.OR.LSPA) THEN
      ZAT0(JROF,JLEV) = PAT0(JROF,JLEV)
    ELSE
      ZAT0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LGPO3.OR.LSPO3) THEN
      ZO3T0(JROF,JLEV) = PO3T0(JROF,JLEV)
    ELSE
      ZO3T0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LL_PD) THEN
      IF (LNHDYN) THEN
        IF (LFPART2) THEN
          ZPDT0(JROF,JLEV) = PSPD0(JROF,JLEV)
        ELSE
          ZPDT0(JROF,JLEV) = PSPD0(JROF,JLEV) * SITLAF(JLEV)
        ENDIF
      ELSE
        ZPDT0(JROF,JLEV) = _ZERO_
      ENDIF
    ENDIF
  ENDDO
ENDDO

DO JROF = KST , KND
  ZOROGL(JROF)=POROGL(JROF) * PGM(JROF)
  ZOROGM(JROF)=POROGM(JROF) * PGM(JROF)
ENDDO


!*      1.2.1a  PRELIMINAR COMPUTATION OF Cp, R AND R/Cp FROM Q

IF (LL_MG .OR. LL_Z .OR. CDCONF == 'H' .OR. LLTDER .OR.&
           &LLAERO .OR. LL_T .OR. LL_THPW .OR. LL_MOCO) THEN
  CALL GPRCP (NPROMA,KST,KND,NFLEVG,&
   &ZQT0(1,1),ZIT0(1,1),ZLT0(1,1),ZCP0,ZR0,ZKAP0)
ENDIF


!*      1.2.1b  PRELIMINAR COMPUTATION OF RT and its horizontal derivatives

IF (LL_VD.OR.LL_VW.OR.LL_WWS) THEN
  CALL GPRT (LSPRT,NPROMA,KST,KND,NFLEVG,RD,RV,&
   &ZR0,ZTT0(1,1),ZTT0L(1,1),ZTT0M(1,1),ZQT0L(1,1),ZQT0M(1,1),&
   &ZRT,ZRTL,ZRTM,'GPRT')
ENDIF


!*      1.2.2   MODEL LEVEL PRESSURES

DO JROF = KST , KND
  ZPRESH(JROF,NFLEVG) = EXP(PSPT0(JROF))
  IF (LL_VV .OR. LLTDER) THEN
    ZSPL(JROF) = ZPRESH(JROF,NFLEVG)*PSPT0L(JROF)*PGM(JROF)
    ZSPM(JROF) = ZPRESH(JROF,NFLEVG)*PSPT0M(JROF)*PGM(JROF)
  ENDIF
ENDDO
CALL GPPREH (NPROMA,KST,KND,NFLEVG,VAH,VBH,ZPRESH)
CALL GPXYB (NPROMA,KST,KND,NFLEVG,VDELB,VC,ZPRESH,&
            &ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
CALL GPPREF (NPROMA,KST,KND,NFLEVG,VAH,VBH,ZALPH,ZPRESH,ZPRESF)

IF(LVERTFE) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = KST , KND
      ZRPRESF(JROF,JLEV)=_ONE_/ZPRESF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF


!*      1.2.3   GRADIENT OF GEOPOTENTIAL AT HALF LEVELS

IF (LL_VD.OR.LL_VW.OR.LL_WWS) THEN
  CALL EGPHI(NPROMA,KST,KND,NFLEVG,VC,VBH &
   &,ZRT   ,ZRTL  ,ZRTM  ,ZSPL ,ZSPM &
   &,ZRPRE ,ZRPP  ,ZLNPR ,ZALPH,ZOROGL,ZOROGM &
   &,ZGPHL ,ZGPHM)
ENDIF


!*      1.2.4   SURFACE VERTICAL VELOCITY

IF (LL_VD.OR.LL_VW.OR.LL_WWS) THEN
  Z1SRG=_ONE_/RG
  DO JROF = KST , KND
    ZWWT0(JROF,NFLEVG)=(ZUT0(JROF,NFLEVG)*ZGPHL(JROF,NFLEVG)+&
     &ZVT0(JROF,NFLEVG)*ZGPHM(JROF,NFLEVG))&
     &*Z1SRG
  ENDDO
ENDIF


!*      1.2.5   INTEGRATION OF HYDROSTATIC

IF (LL_VD.OR.LL_VW.OR.(LL_VV.AND.(CDCONF == 'M'))) THEN
  CALL GPCTY (LLVERCOR,NPROMA,IPROMVC,KST,KND,NFLEVG,VDELB,VBH,ZUT0(1,1),&
   &ZVT0(1,1),ZVIDT0(1,1),PEVT0,.FALSE.,ZDELP,ZRDELP,ZLNPR,ZALPH,&
   &ZRTGR,ZSPL,ZSPM,&
   &ZVCRSSA0F,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,ZVCRSSA0FL,ZVCRSSA0FM,&
   &ZEVEL,ZVVEL,ZPSDIV,ZPSDVBC,ZDIVDP,ZPRESF,&
   &'GPCTY')
ENDIF


!*      1.2.6   VERTICAL DIVERGENCE

IF (LL_VD.OR.LL_VW) THEN
  IF (LNHDYN) THEN
    IF (LFPART2) THEN
      ZVDT0(KST:KND,1:NFLEVG)=PSVD0(KST:KND,1:NFLEVG)
    ELSE
      DO JLEV = 1 , NFLEVG
        ZVDT0(KST:KND,JLEV)=PSVD0(KST:KND,JLEV)*SIDPHI(JLEV)
      ENDDO
    ENDIF
  ELSE
    CALL EVERDIA(NPROMA,KST,KND,ZUT0(1,1),ZVT0(1,1),&
     &ZVIDT0(1,1),ZVVEL,ZGPHL,ZGPHM,ZLNPR,&
     &ZALPH,ZRT,ZKAP0,ZVDT0)
    DO JLEV = 1 , NFLEVG
      DO JROF = KST , KND
        ZVDT0(JROF,JLEV) = ZVDT0(JROF,JLEV)*ZRT(JROF,JLEV)*ZLNPR(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF


!*      1.2.7   VERTICAL VELOCITY (UPPER HALF LEVELS)

IF (LL_VD.OR.LL_VW) THEN
  DO JLEV = NFLEVG, 1, -1
    DO JROF = KST , KND
      ZWWT0(JROF,JLEV-1)=ZWWT0(JROF,JLEV)+ZVDT0(JROF,JLEV)*Z1SRG
    ENDDO
  ENDDO
ENDIF

!*      1.2.8  PASSIVE SCALARS 

DO JVAR = 1 , NFPASS
  IF (LL_SCVA(JVAR)) THEN
    DO JLEV = 1 , NFLEVG
      DO JROF = KST , KND
        ZSVT0(JROF,JLEV,JVAR) = PSVT0(JROF,JLEV,JVAR)
      ENDDO
    ENDDO
  ENDIF
ENDDO

!*    1.2.9  INITIALIZATION OF THE LOCAL PP FIELD ARRAYS

IF(NVEXTR > 0) THEN
  ALLOCATE(ZEXTRA(NPROMA,0:NFLEVG))
ENDIF

INFUA=COUNT(LL_FUA)
INFSU=COUNT(LL_FSU)
ALLOCATE(ZPPFUA(NPROMA,KOPLEV,INFUA))
ALLOCATE(ZPPFSU(NPROMA,INFSU))

ZPPPMER(:)  =_ZERO_
ZFOLDIN(:)  =_ZERO_
ZUJET  (:)  =_ZERO_
ZVJET  (:)  =_ZERO_
ZPJET  (:)  =_ZERO_
ZPICAO (:)  =_ZERO_
ZTICAO (:)  =_ZERO_
ZPPSP  (:)  =_ZERO_
ZMOCO  (:)  =_ZERO_
ZPPTWV (:)  =_ZERO_
ZPT0B  (:)  =_ZERO_
ZHT0B  (:)  =_ZERO_
ZPT1B  (:)  =_ZERO_
ZHT1B  (:)  =_ZERO_
ZHTPW  (:)  =_ZERO_
ZPPUPP (:,:)=_ZERO_
ZPPVPP (:,:)=_ZERO_
ZPPTPP (:,:)=_ZERO_
ZPPQPP (:,:)=_ZERO_
ZPPHI  (:,:)=_ZERO_
ZPMG   (:,:)=_ZERO_
ZPPHRL (:,:)=_ZERO_
ZPPVVE (:,:)=_ZERO_
ZPPLPP (:,:)=_ZERO_
ZPPTHPW(:,:)=_ZERO_
ZPPIPP (:,:)=_ZERO_
ZPPAPP (:,:)=_ZERO_
ZPPO3PP(:,:)=_ZERO_
ZPPPDEP(:,:)=_ZERO_
ZPPVDIV(:,:)=_ZERO_
ZPPWVEL(:,:)=_ZERO_
ZPPWIND(:,:)=_ZERO_
ZPPTETA(:,:)=_ZERO_
ZPPEPTH(:,:)=_ZERO_
ZPPIBET(:,:)=_ZERO_
ZPPSTDF(:,:)=_ZERO_
ZPPSHDF(:,:)=_ZERO_
ZPPPOTV(:,:)=_ZERO_
ZPPUAP (:,:)=_ZERO_
ZPPPDIV(:,:)=_ZERO_
ZPPPVOR(:,:)=_ZERO_
ZPPPABS(:,:)=_ZERO_
ZPPFSU (:,:)=_ZERO_
ZPPSVPP(:,:,:)=_ZERO_
ZPPFUA (:,:,:)=_ZERO_

!*    1.3   COMPUTE MODEL VARIABLES


!*      1.3.1    MODEL LEVEL GEOPOTENTIALS

IF ( CDCONF == 'H' .OR. LLAERO .OR. LL_MOCO .OR. LL_HT0B .OR. LL_HT1B .OR.&
     &( (CDCONF == 'V'.OR.CDCONF == 'M').AND.LL_Z ) ) THEN
  DO JROF = KST , KND
    ZGEOPH(JROF,NFLEVG)=POROG(JROF)
  ENDDO
  CALL GPGEO (NPROMA,KST,KND,NFLEVG,ZGEOPH,ZGEOPF(1,1),&
   &ZTT0(1,1),ZR0,ZLNPR,ZALPH)
ENDIF

!*      1.3.2   MODEL LEVEL POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE

IF (CDCONF == 'V' .OR. CDCONF == 'T' .OR. LLTDER) THEN
  CALL GPPVO (LLVERCOR,NPROMA,IPROMVC,KST,KND,NFLEVG,&
   &ZPRESF,ZRDELP,ZKAP0,PRCORI,ZRCORIC,&
   &ZVCRSSA0F,ZVCASRS0F,&
   &ZVORT0(1,1),ZUT0(1,1),ZVT0(1,1),ZTT0(1,1),&
   &ZTT0M,ZTT0L,ZPRESH(1,NFLEVG),ZSPM,ZSPL,&
   &ZTOUP(1,1),ZTETA(1,1),&
   &'GPPVO')
ENDIF

!*      1.3.3   MODEL LEVEL DEFORMATIONS

IF ( LLUVDER ) THEN
  DO JLEV = 1 , NFLEVG
    DO JROF = KST , KND
      ZSTDF(JROF,JLEV) = ZUT0L(JROF,JLEV)- _HALF_*ZVIDT0(JROF,JLEV)
      ZSHDF(JROF,JLEV) = ZVT0L(JROF,JLEV)- _HALF_*ZVORT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!*      1.3.4   MODEL LEVEL EQUIVALENT POTENTIAL TEPERATURE

IF (LL_ETH) THEN
  CALL GPEPT (NPROMA,KST,KND,NFLEVG,ZTETA(1,1),ZTT0(1,1),&
   &ZPRESF,ZEPTH(1,1))
ENDIF

!*      1.3.5   MODEL LEVEL VIRTUAL POTENTIAL TEMPERATURE

IF (LL_IET) THEN
  CALL GPIET (NPROMA,KST,KND,NFLEVG,ZQT0(1,1),ZTT0(1,1),ZCP0,&
   &ZPRESF,ZIBET(1,1))
ENDIF

!*    1.4   PREPARE FOR INTERPOLATIONS.

!*      1.4.1    COMPUTE SURFACE TEMPERATURE AND LAPSE RATE.

IF (LL_MOCO.OR.LL_MG.OR.LL_T.OR.LL_THPW.OR.LL_Z.OR.LL_MSL.OR.CDCONF == 'H') &
 &THEN
  CALL CTSTAR (NPROMA,KST,KND,ZTT0(1,NLEXTRAP)&
   &,ZPRESH(1,NFLEVG),ZPRESF(1,NLEXTRAP)&
   &,POROG,ZTSTAR,ZT0)
ENDIF

!*      1.4.2   COMPUTE POST-PROCESSING LEVELS

LLNIVP=.TRUE.
IF (CDCONF == 'B') THEN
  DO JLEVP = 1, KOPLEV
    DO JROF = KST, KND
      ZPRES(JROF,JLEVP) = PXLEV(JLEVP)
      ZLNPRES(JROF,JLEVP) = LOG(PXLEV(JLEVP))
    ENDDO
  ENDDO
ELSEIF (CDCONF == 'H') THEN
  DO JLEVP = 1 , KOPLEV
    DO JROF = KST , KND
      ZGEOP(JROF,JLEVP) = RG*PXLEV(JLEVP)+POROG(JROF)
    ENDDO
  ENDDO
  CALL FPPS(NPROMA,KST,KND,KOPLEV,POROG,ZGEOP,ZTT0(1,1),ZQT0(1,1),&
   &ZIT0(1,1),ZLT0(1,1),ZPRESH(1,NFLEVG),PTSI,ZPRES)
  DO JLEVP = 1 , KOPLEV
    DO JROF = KST , KND
      ZLNPRES(JROF,JLEVP) = LOG(ZPRES(JROF,JLEVP))
    ENDDO
  ENDDO
ELSEIF (CDCONF == 'V') THEN
  DO JLEVP = 1 , KOPLEV
    CALL PPLTP (NPROMA,KST,KND,NFLEVG,ZPRESF,&
     &ZTOUP(1,1),PXLEV(JLEVP),.FALSE.,PRCORI,&
     &ZPRES(1,JLEVP),ZLNPRES(1,JLEVP),&
     &ZWORK)
  ENDDO
ELSEIF (CDCONF == 'T') THEN
  DO JLEVP = 1 , KOPLEV
    CALL PPLTETA (NPROMA,KST,KND,NFLEVG,ZPRESF,ZTETA(1,1),&
     &PXLEV(JLEVP),ZPRES(1,JLEVP),ZLNPRES(1,JLEVP))
  ENDDO
ELSEIF (CDCONF == 'S') THEN
  IF (LFPART2) THEN
    IF (KFPLEV /= KOPLEV) THEN
      CALL ABOR1('ETA LEVELS SELECTION IMPOSSIBLE')
    ENDIF
    LLNIVP=.FALSE.
  ELSE
    CALL PPLETA (NPROMA,KST,KND,KFPLEV,KOPLEV,PXLEV,PVAH,PVBH,&
     &ZPRESH(1,NFLEVG),ZPRES,ZPH(1,1,1),ZPH(1,1,0))
    DO JLEVP = 1 , KOPLEV
      DO JROF = KST , KND
        ZLNPRES(JROF,JLEVP) = LOG(ZPRES(JROF,JLEVP))
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      1.4.3   SET UP HELP-ARRAYS FOR VERTICAL INTERPOLATION

IF (CDCONF /= 'M') THEN
  CALL PPINIT (NPROMA,KST,KND,NFLEVG,ZPRESH,ZPRESF,ZPXP,ZPXPD)
ENDIF

!*      1.4.4   FIND MODEL LEVEL UNDER SPECIFIED OUTPUT LEVELS

IF ( CDCONF /= 'M' .AND.&
     &((CDCONF /= 'H'.AND.CDCONF /= 'S').OR..NOT.LFPART2) ) THEN
  CALL PPFLEV (NPROMA,KST,KND,NFLEVG,KOPLEV,ZPRES,ZPRESH,&
   &ZPRESF,ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
  IF (LL_VD.AND.CDCONF == 'S') THEN
    DO JH=0,1
      CALL PPFLEV(NPROMA,KST,KND,NFLEVG,KOPLEV,&
       &ZPH(1,1,JH),ZPRESH,ZPRESF,&
       &ILEVBH(1,1,1,JH),LLBELOH(1,1,JH),&
       &LLBELSH(1,1,JH),LLBLOWH(1,JH),LLBLESH(1,JH))
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       2.    POST-PROCESSING.
!              ---------------

!*    2.1   TRADITIONAL FIELDS

IF ((CDCONF /= 'H'.AND.CDCONF /= 'S').OR..NOT.LFPART2) THEN

!*      2.1.1   WINDS :

  IF (LL_PPUV.OR.LL_WND) THEN
    ILOLEV=1
    IF (CDCONF /= 'M') THEN
      CALL PPUV (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,LLBELO,LLBLOW,&
       &ZLNPRES,ZPXP,ZPXPD,ZUT0,ZVT0,&
       &ZPPUPP,ZPPVPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPUPP(JL,JLEVP)=ZUT0(JL,ILEVM)
          ZPPVPP(JL,JLEVP)=ZVT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.2    TEMPERATURE :

  IF (LL_T.OR.LL_THPW) THEN
    IF (CDCONF == 'V') THEN
!     Do not use PPT because it contains an implicit definition of
!     the tropopause
      ILOLEV=1
      IHILEV=KOPLEV
      ISLCT=2
      CALL PP2DINT(NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
       &ZPXP,ZPXPD,ZTT0,ZPPTPP)
    ELSEIF (CDCONF /= 'M') THEN
      LL=.TRUE.
      CALL PPT (NPROMA,KST,KND,NFLEVG,KOPLEV,1,ILEVB,&
       &ZPRES,ZLNPRES,LLBELO,LLBELS,LLBLOW,LLBLES,LL,&
       &POROG,ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZTT0,ZPPTPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPTPP(JL,JLEVP)=ZTT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.3   SPECIFIC HUMIDITY,CLOUD WATER,CLOUD ICE,CLOUD FRACTION and
!*              OZONE MIXING RATIO:

  IF (LL_Q.OR.LL_THPW) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZQT0,&
       &ZPPQPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPQPP(JL,JLEVP)=ZQT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF (LL_W.OR.LL_THPW) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZLT0,&
       &ZPPLPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPLPP(JL,JLEVP)=ZLT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF (LL_S.OR.LL_THPW) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZIT0,&
       &ZPPIPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPIPP(JL,JLEVP)=ZIT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF (LL_CLF) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZAT0,&
       &ZPPAPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPAPP(JL,JLEVP)=ZAT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF (LL_O3MX) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZO3T0,&
       &ZPPO3PP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPO3PP(JL,JLEVP)=ZO3T0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.4    SCALAR VARIABLES :

  DO JVAR = 1 , NFPASS
    IF (LL_SCVA(JVAR)) THEN
      IF (CDCONF /= 'M') THEN
        CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,1,&
         &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,&
         &ZSVT0(1,0,JVAR),ZPPSVPP(1,1,JVAR))
      ELSE
        DO JLEVP = 1 , KOPLEV
          ILEVM=INT(PXLEV(JLEVP))
          DO JL = KST , KND
            ZPPSVPP(JL,JLEVP,JVAR)=ZSVT0(JL,ILEVM,JVAR)
          ENDDO
        ENDDO
      ENDIF
    ENDIF
  ENDDO

!*      2.1.5    UPPER AIR PRESSURE :

  IF (LL_P.AND.CDCONF /= 'B') THEN
    IF (CDCONF /= 'M') THEN
      DO JLEVP = 1 , KOPLEV
        DO JROF = KST , KND
          ZPPUAP (JROF,JLEVP)=ZPRES(JROF,JLEVP)
        ENDDO
      ENDDO
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPUAP(JL,JLEVP)=ZPRESF(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.6    SURFACE PRESSURE :

  IF ( LL_SP.OR.LL_LNSP ) THEN
    DO JROF = KST , KND
      ZPPSP(JROF) = EXP(PSPT0(JROF))
    ENDDO
  ENDIF

!*      2.1.7   PRESSURE DEPARTURE :

  IF (LL_PD) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,&
       &ZPDT0,ZPPPDEP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPPDEP(JL,JLEVP)=ZPDT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.8   TRUE VERTICAL VELOCITY W :

  IF (LL_VW) THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=1
    IF (CDCONF /= 'M') THEN
      CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,&
       &ILOLEV,IHILEV,ILEVB,ISLCT,LLBELS,LLBLES,&
       &ZPRES,ZPXP,ZPXPD,ZWWT0,ZPPWVEL)
    ELSE
!            ****** this is an internal configuration *********
!            ****** ZPPWVEL is filled with upper half level values ******* 
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPWVEL(JL,JLEVP)=ZWWT0(JL,ILEVM-1)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.9   VERTICAL DIVERGENCE : 

  IF (LL_VD) THEN
    IF (CDCONF == 'S') THEN
      ILOLEV=1
      IHILEV=KOPLEV
      ISLCT=1
      DO JH=0,1
        CALL PP2DINT(NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
         &IHILEV,ILEVBH(1,1,1,JH),ISLCT,&
         &LLBELSH(1,1,JH),LLBLESH(1,JH),ZPH(1,1,JH),&
         &ZPXP,ZPXPD,ZWWT0,ZPPWVELH(1,1,JH))
      ENDDO
      DO JLEVP=1,KOPLEV
        DO JROF = KST, KND
          ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)&
           &-ZPPWVELH(JROF,JLEVP,0))
        ENDDO
      ENDDO
    ELSEIF (CDCONF /= 'M') THEN
      CALL ABOR1('VERT. DIVERGENCE IS COMPUTABLE ONLY ON ETA LEVELS')
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KST , KND
          ZPPVDIV(JL,JLEVP)=ZVDT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

ELSE
  LLLSCVA=ANY(LL_SCVA)
  IF (LL_PPUV.OR.LL_WND.OR.LL_T.OR.LL_THPW.OR.&
   &LL_PD.OR.LL_VD.OR.LL_VW.OR.LL_Q.OR.LL_W.OR.LL_S.OR.&
   &LL_CLF.OR.LL_O3MX.OR.LL_P.OR.LLLSCVA) THEN
    ZMDTDZSG = -RDTDZ1/RG
    LLHUM=LL_Q.OR.LL_THPW
    LLWAT=LL_W.OR.LL_THPW
    LLICE=LL_S.OR.LL_THPW
    CALL APACHE(LLNIVP,NPROMA,KST,KND,NFLEVG,KOPLEV,ZTT0,&
     &ZQT0,ZUT0,ZVT0,ZPRESH(1,NFLEVG),PXORO,VAH,VBH,&
     &ZLT0,ZIT0,ZAT0,ZO3T0,ZPDT0,ZWWT0,LL_PD,LL_VD,LL_VW,&
     &LLHUM,LLWAT,LLICE,LL_CLF,LL_O3MX,&
     &ZPPTPP,ZPPQPP,ZPPUPP,ZPPVPP,ZPPSP,POROG,PVAH,&
     &PVBH,ZPPLPP,ZPPIPP,ZPPAPP,ZPPO3PP,ZPPPDEP,ZPPWVELH,&
     &ZPPWVEL,ZPPHI,ZPPHRL,ZDUM,.FALSE.,ZPPUAP,ZPH,&
     &PTSI,PXTSO,ZXTSC,FPBL,RATM,LFPQ,ZMDTDZSG)
!        APACHE returns ZPPSP=surface pressure (NOT log surface pressure)
!        (of course, like POS itself)
    IF (LL_VD) THEN
      DO JLEVP=1,KOPLEV
        DO JROF = KST, KND
          ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)&
           &-ZPPWVELH(JROF,JLEVP,0))
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDIF

!*      2.1.7   GEOPOTENTIAL & MONTGOMERY POTENTIAL

IF (LL_Z .OR. LL_MG) THEN
  IF (CDCONF == 'B'.OR.CDCONF == 'T'.OR.CDCONF == 'S') THEN
    ILOLEV=1
    LLEXTR=.TRUE.
    CALL PPGEOP (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,ZLNPRES,&
     &LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,&
     &ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZLNPR,ZALPH,ZTT0,&
     &ZPPHI)
  ELSEIF (CDCONF == 'V') THEN
!          Do not use PPGEOP because it contains an implicit definition of
!          the tropopause
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZGEOPF,ZPPHI)
  ELSEIF (CDCONF == 'M') THEN
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPHI(JL,JLEVP)=ZGEOPF(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
  IF(LL_MG) THEN
    DO JLEVP = 1 , KOPLEV
      DO JL = KST , KND
        ZPMG(JL,JLEVP)=ZPPHI(JL,JLEVP)+&
         & RCPD*PXLEV(JLEVP)*((ZPRES(JL,JLEVP)/RATM)**RKAPPA)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.1.8   RELATIVE HUMIDITY :

IF (LL_HU) THEN
  ZRHMAX=_ONE_
  ZRHMIN=_ZERO_
  IF (CDCONF /= 'M') THEN
    ILOLEV = 1
    CALL PPRH(.FALSE.,NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,&
     &ZPXP,ZPXPD,ZQT0,ZTT0,&
     &ZPPHRL)
  ELSE
    CALL GPRH (.FALSE.,NPROMA,KST,KND,NFLEVG,ZRHMAX,ZRHMIN,&
     &ZQT0(1,1),ZTT0(1,1),ZPRESF,ZES,ZRHF)
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPHRL(JL,JLEVP)=ZRHF(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
  IF (LFPRH100) THEN
!   convert relative humidity field to percent
    DO JLEVP = 1 , KOPLEV
      DO JL = KST , KND
        ZPPHRL(JL,JLEVP)=ZPPHRL(JL,JLEVP)*100.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.1.9   VERTICAL VELOCITY :

IF (LL_VV) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV = 1
    CALL PPVVEL (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,LLBELO,LLBLOW,LLBELS,LLBLES,&
     &ZPXP,ZPXPD,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,&
     &ZUT0,ZVT0,ZVIDT0(1,1),ZSPL,ZSPM,PEVT0,&
     &ZPPVVE,.FALSE.,ZRPRESF)
  ELSE
    CALL GPCTY (LLVERCOR,NPROMA,IPROMVC,KST,KND,NFLEVG,VDELB,VBH,ZUT0(1,1),&
     &ZVT0(1,1),ZVIDT0(1,1),PEVT0,.FALSE.,ZDELP,ZRDELP,ZLNPR,ZALPH,&
     &ZRTGR,ZSPL,ZSPM,&
     &ZVCRSSA0F,ZVCRSSA0H,ZVCASRS0F,ZVCASRS0H,ZVCRSSA0FL,ZVCRSSA0FM,&
     &ZEVEL,ZVVEL,ZPSDIV,ZPSDVBC,ZDIVDP,ZRPRESF,&
     &'GPCTY')
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPVVE(JL,JLEVP)=ZPXP(JL,ILEVM,2)*ZVVEL(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.1.10   MOISTURE CONVERGENCE :

IF (LL_MOCO) THEN
!  CALL MOCONI (KST,KND,ZPRESH(1,NFLEVG),ZPRESF,ZDELP,ZUT0(1,1),ZVT0(1,1),&
!   &ZVIDT0(1,1),ZQT0(1,1),ZQT0L,ZQT0M,ZGEOPF(1,1),ZGEOPH,ZR0,ZTT0(1,1),&
!   &ZTSTAR,PGCLP,ZMOCO)
ENDIF

!*      2.1.10   MSL PRESSURE :

IF (LL_MSL) THEN
  CALL PPPMER (NPROMA,KST,KND,ZPRESH(1,NFLEVG),POROG,ZTSTAR,ZT0,ZPPPMER)
ENDIF

!*    2.2   MODERN DYNAMICAL METEOROLOGY FIELDS

!*      2.2.1   POTENTIAL VORTICITY

IF (LL_PV.AND.CDCONF /= 'V') THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZTOUP,ZPPPOTV)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPPOTV(JL,JLEVP)=ZTOUP(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.2.2   POTENTIAL TEMPERATURE

IF (LL_TH.AND.CDCONF /= 'T') THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZTETA,ZPPTETA)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPTETA(JL,JLEVP)=ZTETA(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.2.3   EQUIVALENT POTENTIAL TEMPERATURE

IF (LL_ETH) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZEPTH,ZPPEPTH)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPEPTH(JL,JLEVP)=ZEPTH(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.2.4   STRETCHING DEFORMATION

IF (LL_STD) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZSTDF,ZPPSTDF)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPSTDF(JL,JLEVP)=ZSTDF(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.2.5   SHEARING DEFORMATION

IF (LL_SHD) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZSHDF,ZPPSHDF)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPSHDF(JL,JLEVP)=ZSHDF(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.2.6   TOTAL WATER VAPOUR

IF (LL_TWV) THEN
  Z1SRG=_ONE_/RG
  DO JLEVP=1,NFLEVG
    DO JL  = KST, KND
      ZPPTWV(JL)=ZPPTWV(JL)+ZQT0(JL,JLEVP)*ZDELP(JL,JLEVP)*Z1SRG
    ENDDO
  ENDDO
ENDIF

!*      2.2.7   TROPOPAUSE FOLDING INDICATOR

IF (LL_FOL) THEN
  ZTROPO=2.E-6_JPRB ! THIS IS ANOTHER INTERNAL DEFINITION OF THE TROPOPAUSE !
  CALL PPLTP (NPROMA,KST,KND,NFLEVG,ZPRESF,&
   &ZTOUP(1,1),ZTROPO,.TRUE.,PRCORI,&
   &ZWORK,ZLNWORK,ZFOLDIN)
ENDIF

!*      2.2.8   VIRTUAL POTENTIAL TEMPERATURE

IF (LL_IET) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZIBET,ZPPIBET)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPIBET(JL,JLEVP)=ZIBET(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*    2.3   OTHER FIELDS

!*      2.3.1   MOIST IRREVERSIBLE ADIABATIC POTENTIAL TEMPERATURE

IF (LL_THPW) THEN
  I=TFP_THPW%ICOD
  DO JL = 1, QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (CDCONF /= 'M') THEN
      CALL PPTHPW(KST,KND,NPROMA,ZPRES(1,ILPT),ZPPTPP(1,ILPT),ZPPQPP(1,ILPT),&
       &ZPPLPP(1,ILPT),ZPPIPP(1,ILPT),ZPPTHPW(1,ILPT))
    ELSE
      ILEVM=INT(PXLEV(ILPT))
      CALL PPTHPW (KST,KND,NPROMA,ZPRESF(1,ILEVM),ZPPTPP(1,ILPT),&
       &ZPPQPP(1,ILPT),ZPPLPP(1,ILPT),ZPPIPP(1,ILPT),ZPPTHPW(1,ILPT))
    ENDIF
  ENDDO
ENDIF

!*      2.3.2   WIND VELOCITY

IF (LL_WND) THEN
  DO JLEVP = 1 , KOPLEV
    DO JROF  = KST , KND
      ZPPWIND(JROF,JLEVP)=SQRT (&
       &ZPPUPP(JROF,JLEVP)*ZPPUPP(JROF,JLEVP)&
       &+ZPPVPP(JROF,JLEVP)*ZPPVPP(JROF,JLEVP) )
    ENDDO
  ENDDO
ENDIF

!*      2.3.3   DIVERGENCE

IF (LL_DIV) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZVIDT0,ZPPPDIV)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPPDIV(JL,JLEVP)=ZVIDT0(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.3.4   VORTICITY

IF (LL_VOR.OR.LL_ABS) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZVORT0,ZPPPVOR)
  ELSE
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KST , KND
        ZPPPVOR(JL,JLEVP)=ZVORT0(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
  IF (LL_ABS) THEN
    IF (CFPFMT == 'MODEL') THEN
      DO JLEVP = 1 , KOPLEV
        ZPPPABS(KST:KND,JLEVP)=ZPPPVOR(KST:KND,JLEVP)+PRCORI(KST:KND)
      ENDDO
    ELSE
!     Coriolis parameter will be added during horizontal interpolations
      DO JLEVP = 1 , KOPLEV
        ZPPPABS(KST:KND,JLEVP)=ZPPPVOR(KST:KND,JLEVP)
      ENDDO
    ENDIF
  ENDIF
ENDIF

!*      2.3.5   ICAO FIELDS

IF (LLAERO) THEN
  IPOL=6
  IPOL2=4
  CALL POAERO(ZGEOPF(1,1),ZTT0(1,1),ZUT0(1,1),ZVT0(1,1),&
   &ZPICAO,ZTICAO,ZUJET,ZVJET,ZPJET,ZPRESF,&
   &NPROMA,KST,KND,NFLEVG,IPOL,IPOL2)
ENDIF

!*      2.3.6 ISO-TEMPERATURE FIELDS

IF (LL_PT0B .OR. LL_HT0B) THEN
  LLTOP=.FALSE.
  ZXTEMP=RTT
  IF (LL_PT0B) THEN
!   Linear interpolation in pressure
    CALL PPLTEMP(NPROMA,KST,KND,NFLEVG,ZPRESF,ZTT0(1,1),ZXTEMP,&
     &ZPRESH(1,NFLEVG),PTSI,LLTOP,ZPT0B)
  ENDIF
  IF (LL_HT0B) THEN
!   Linear interpolation in geopotential
    CALL PPLTEMP(NPROMA,KST,KND,NFLEVG,ZGEOPF(1,1),ZTT0(1,1),ZXTEMP,POROG,&
     &PTSI,LLTOP,ZHT0B)
!   Convert from geopotentials to meters 
    Z1SRG=_ONE_/RG
    ZHT0B(KST:KND)=ZHT0B(KST:KND)*Z1SRG
  ENDIF
ENDIF
IF (LL_PT1B .OR. LL_HT1B) THEN
  LLTOP=.FALSE.
  ZXTEMP=RTT-10._JPRB
  IF (LL_PT1B) THEN
!   Linear interpolation in pressure
    CALL PPLTEMP(NPROMA,KST,KND,NFLEVG,ZPRESF,ZTT0(1,1),ZXTEMP,&
     &ZPRESH(1,NFLEVG),PTSI,LLTOP,ZPT1B)
  ENDIF
  IF (LL_HT1B) THEN
!   Linear interpolation in geopotential
    CALL PPLTEMP(NPROMA,KST,KND,NFLEVG,ZGEOPF(1,1),ZTT0(1,1),ZXTEMP,POROG,&
     &PTSI,LLTOP,ZHT1B)
!   Convert from geopotentials to meters
    Z1SRG=_ONE_/RG
    ZHT1B(KST:KND)=ZHT1B(KST:KND)*Z1SRG
  ENDIF
ENDIF
IF (LL_HTPW) THEN
  DO JL=1,NFLEVG
    CALL PPWETPOINT(KST,KND,NPROMA,ZPRESF(1,JL),ZTT0(1,JL),ZQT0(1,JL),&
       &ZLT0(1,JL),ZIT0(1,JL),ZTPW0(1,JL))
  ENDDO
  LLTOP=.FALSE.
  ZXTEMP=RTT
! Linear interpolation in geopotential ;
! T'w is set uniform from the lowest level to the surface 
  CALL PPLTEMP(NPROMA,KST,KND,NFLEVG,ZGEOPF(1,1),ZTPW0,ZXTEMP,POROG,&
   &ZTPW0(1,NFLEVG),LLTOP,ZHTPW)
! Convert from geopotentials to meters
  Z1SRG=_ONE_/RG
  ZHTPW(KST:KND)=ZHTPW(KST:KND)*Z1SRG
ENDIF

!*    2.4   FREE-USE FIELDS

IF (ANY(LL_FUA)) THEN

! provide vertical post-processing here in pressure with result ZPPFUA
! in general PPQ is used for interpolation in the vertical in pressure

  IF (NVEXTR > 0) THEN
    IF(NCEXTR /= NFLEVG) THEN
      CALL ABOR1 ('POS: NCEXTR /= NFLEVG not allowed with LFPOS=.T.')
    ENDIF
    IF(NVEXTR > JPOSVX2) THEN
      CALL ABOR1 ('POS: JPOSVX2 too small for NVEXTR')
    ENDIF
  ENDIF
  ILOLEV=1
  IPTR=1
  DO JVAR=1,JPOSVX2
    IF (LL_FUA(JVAR)) THEN
      DO JVEXTR=1,NVEXTR
        IF (TFP_FUA(JVAR)%IGRIB == NVEXTRAGB(JVEXTR)) THEN
          DO JLEV = 1 , NCEXTR
            ZEXTRA(KST:KND,JLEV) = PEXTRA(KST:KND,JLEV,JVEXTR)
          ENDDO
          CALL PPQ (NPROMA,KST,KND,NFLEVG,KOPLEV,ILOLEV,&
           &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
           &ZPPFUA(1,1,IPTR))
          IPTR=IPTR+1
          EXIT
        ENDIF
      ENDDO
    ENDIF
  ENDDO

ENDIF

IF (ANY(LL_FSU)) THEN
ENDIF

!     ------------------------------------------------------------------

!*       3.     STORE POST-PROCESSED FIELDS.
!               ----------------------------


I=TFP_U%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
    ENDIF
  ENDDO
ENDIF

I=TFP_V%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
    ENDIF
  ENDDO
ENDIF

I=TFP_T%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPTPP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPTPP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_Z%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPHI(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPHI(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_Q%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPQPP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPQPP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_W%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPLPP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPLPP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_S%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPIPP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPIPP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_CLF%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPAPP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPAPP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_O3MX%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPO3PP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPO3PP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_HU%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPHRL(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPHRL(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_VV%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPVVE(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPVVE(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_MSL%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPPPMER(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPPPMER(KST:KND)
  ENDIF
ENDIF

DO JVAR = 1 , NFPASS
  I=TFP_SCVA(JVAR)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      IF (QFPTYPE%IFIT(I) == 1) THEN
        ILOC=QFPTYPE%IGT1(I,1)+JL-1
        PGPP(KST:KND,ILOC) = ZPPSVPP(KST:KND,ILPT,JVAR)
      ELSE
        ILOC=QFPTYPE%IGPX(I)+JL-1
        PAUX(KST:KND,ILOC) = ZPPSVPP(KST:KND,ILPT,JVAR)
      ENDIF
    ENDDO
  ENDIF
ENDDO

I=TFP_PV%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPPOTV(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPPOTV(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_TH%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPTETA(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPTETA(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_ETH%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPEPTH(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPEPTH(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_IET%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPIBET(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPIBET(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_STD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPSTDF(KST:KND,ILPT)/(PGM(KST:KND)**2)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPSTDF(KST:KND,ILPT)/(PGM(KST:KND)**2)
    ENDIF
  ENDDO
ENDIF

I=TFP_SHD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPSHDF(KST:KND,ILPT)/(PGM(KST:KND)**2)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPSHDF(KST:KND,ILPT)/(PGM(KST:KND)**2)
    ENDIF
  ENDDO
ENDIF

I=TFP_TWV%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPPTWV(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPPTWV(KST:KND)
  ENDIF
ENDIF

I=TFP_FOL%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZFOLDIN(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZFOLDIN(KST:KND)
  ENDIF
ENDIF

I=TFP_THPW%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPTHPW(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPTHPW(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_WND%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPWIND(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPWIND(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_PSI%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    ILOC=QFPTYPE%IGT1(I,1)+JL-1
    PGPP(KST:KND,ILOC) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
  ENDDO
ENDIF

I=TFP_KHI%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    ILOC=QFPTYPE%IGT1(I,1)+JL-1
    PGPP(KST:KND,ILOC) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
  ENDDO
ENDIF

I=TFP_DIV%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF ((QFPTYPE%ILED(I) /= 0).AND.(QFPTYPE%IFIT(I) == 1)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      ILOCU=QFPTYPE%IGT1(I,1)+JL-1
      ILOCV=QFPTYPE%IGT1(I,2)+JL-1
      PGPP(KST:KND,ILOCU) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
      PGPP(KST:KND,ILOCV) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
    ENDDO
  ELSEIF (QFPTYPE%ILED(I) == 0) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      IF (QFPTYPE%IFIT(I) == 1) THEN
        ILOC=QFPTYPE%IGT1(I,1)+JL-1
        PGPP(KST:KND,ILOC) = ZPPPDIV(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ELSE
        ILOC=QFPTYPE%IGPX(I)+JL-1
        PAUX(KST:KND,ILOC) = ZPPPDIV(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ENDIF
    ENDDO
  ELSE
    CALL ABOR1('POS : INTERNAL ERROR ON DIV')
  ENDIF
ENDIF

I=TFP_VOR%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF ((QFPTYPE%ILED(I) /= 0).AND.(QFPTYPE%IFIT(I) == 1)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      ILOCU=QFPTYPE%IGT1(I,1)+JL-1
      ILOCV=QFPTYPE%IGT1(I,2)+JL-1
      PGPP(KST:KND,ILOCU) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
      PGPP(KST:KND,ILOCV) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
    ENDDO
  ELSEIF (QFPTYPE%ILED(I) == 0) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      IF (QFPTYPE%IFIT(I) == 1) THEN
        ILOC=QFPTYPE%IGT1(I,1)+JL-1
        PGPP(KST:KND,ILOC) = ZPPPVOR(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ELSE
        ILOC=QFPTYPE%IGPX(I)+JL-1
        PAUX(KST:KND,ILOC) = ZPPPVOR(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ENDIF
    ENDDO
  ELSE
    CALL ABOR1('POS : INTERNAL ERROR ON VOR')
  ENDIF
ENDIF

I=TFP_ABS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF ((QFPTYPE%ILED(I) /= 0).AND.(QFPTYPE%IFIT(I) == 1)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      ILOCU=QFPTYPE%IGT1(I,1)+JL-1
      ILOCV=QFPTYPE%IGT1(I,2)+JL-1
      PGPP(KST:KND,ILOCU) = ZPPUPP(KST:KND,ILPT)/PGM(KST:KND)
      PGPP(KST:KND,ILOCV) = ZPPVPP(KST:KND,ILPT)/PGM(KST:KND)
    ENDDO
  ELSEIF (QFPTYPE%ILED(I) == 0) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      IF (QFPTYPE%IFIT(I) == 1) THEN
        ILOC=QFPTYPE%IGT1(I,1)+JL-1
        PGPP(KST:KND,ILOC) = ZPPPABS(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ELSE
        ILOC=QFPTYPE%IGPX(I)+JL-1
        PAUX(KST:KND,ILOC) = ZPPPABS(KST:KND,ILPT)/(PGM(KST:KND)**2)
      ENDIF
    ENDDO
  ELSE
    CALL ABOR1('POS : INTERNAL ERROR ON ABS')
  ENDIF
ENDIF

I=TFP_P%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPUAP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPUAP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_MG%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPMG(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPMG(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

IPTR=1
DO JVAR = 1,JPOSVX2
  I=TFP_FUA(JVAR)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILPT=QFPTYPE%ILVP(JL,I)
      IF (QFPTYPE%IFIT(I) == 1) THEN
        ILOC=QFPTYPE%IGT1(I,1)+JL-1
        PGPP(KST:KND,ILOC) = ZPPFUA(KST:KND,ILPT,IPTR)
      ELSE
        ILOC=QFPTYPE%IGPX(I)+JL-1
        PAUX(KST:KND,ILOC) = ZPPFUA(KST:KND,ILPT,IPTR)
      ENDIF
    ENDDO
    IPTR=IPTR+1
  ENDIF
ENDDO

I=TFP_PD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPPDEP(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPPDEP(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF


I=TFP_VD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPVDIV(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPVDIV(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_VW%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILPT=QFPTYPE%ILVP(JL,I)
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)+JL-1
      PGPP(KST:KND,ILOC) = ZPPWVEL(KST:KND,ILPT)
    ELSE
      ILOC=QFPTYPE%IGPX(I)+JL-1
      PAUX(KST:KND,ILOC) = ZPPWVEL(KST:KND,ILPT)
    ENDIF
  ENDDO
ENDIF

I=TFP_UJET%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZUJET(KST:KND)/PGM(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZUJET(KST:KND)/PGM(KST:KND)
  ENDIF
ENDIF

I=TFP_VJET%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZVJET(KST:KND)/PGM(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZVJET(KST:KND)/PGM(KST:KND)
  ENDIF
ENDIF

I=TFP_PJET%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPJET(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPJET(KST:KND)
  ENDIF
ENDIF

I=TFP_PCAO%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPICAO(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPICAO(KST:KND)
  ENDIF
ENDIF

I=TFP_TCAO%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZTICAO(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZTICAO(KST:KND)
  ENDIF
ENDIF

DO JVAR = 1,JPOSFSU
  I=TFP_FSU(JVAR)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    IF (QFPTYPE%IFIT(I) == 1) THEN
      ILOC=QFPTYPE%IGT1(I,1)
      PGPP(KST:KND,ILOC) = ZPPFSU(KST:KND,JVAR)
    ELSE
      ILOC=QFPTYPE%IGPX(I)
      PAUX(KST:KND,ILOC) = ZPPFSU(KST:KND,JVAR)
    ENDIF
  ENDIF
ENDDO

I=TFP_SP%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    IF (LFPLOSP) THEN
      PGPP(KST:KND,ILOC) = LOG(ZPPSP(KST:KND))
    ELSE
      PGPP(KST:KND,ILOC) = ZPPSP(KST:KND)
    ENDIF
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    IF (LFPLOSP) THEN
      PAUX(KST:KND,ILOC) = LOG(ZPPSP(KST:KND))
    ELSE
      PAUX(KST:KND,ILOC) = ZPPSP(KST:KND)
    ENDIF
  ENDIF
ENDIF

I=TFP_LNSP%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = LOG(ZPPSP(KST:KND))
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = LOG(ZPPSP(KST:KND))
  ENDIF
ENDIF

I=TFP_WWS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZWWT0(KST:KND,NFLEVG)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZWWT0(KST:KND,NFLEVG)
  ENDIF
ENDIF

I=TFP_FIS%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = POROG(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = POROG(KST:KND)
  ENDIF
ENDIF

I=TFP_GM%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = PGM(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = PGM(KST:KND)
  ENDIF
ENDIF

I=TFP_MOCO%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZMOCO(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZMOCO(KST:KND)
  ENDIF
ENDIF

I=TFP_PT0B%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPT0B(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPT0B(KST:KND)
  ENDIF
ENDIF

I=TFP_HT0B%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZHT0B(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZHT0B(KST:KND)
  ENDIF
ENDIF

I=TFP_PT1B%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZPT1B(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZPT1B(KST:KND)
  ENDIF
ENDIF

I=TFP_HT1B%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZHT1B(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZHT1B(KST:KND)
  ENDIF
ENDIF

I=TFP_HTPW%ICOD
IF (QFPTYPE%LL(I)) THEN
  IF (QFPTYPE%IFIT(I) == 1) THEN
    ILOC=QFPTYPE%IGT1(I,1)
    PGPP(KST:KND,ILOC) = ZHTPW(KST:KND)
  ELSE
    ILOC=QFPTYPE%IGPX(I)
    PAUX(KST:KND,ILOC) = ZHTPW(KST:KND)
  ENDIF
ENDIF


DEALLOCATE(ZPPFUA)
DEALLOCATE(ZPPFSU)
IF(NVEXTR > 0) THEN
  DEALLOCATE(ZEXTRA)
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE POS
