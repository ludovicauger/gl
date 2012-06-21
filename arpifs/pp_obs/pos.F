      SUBROUTINE POS(CDCONF,KSTART,KEND,PXLEV,KOPLEV,KXPLEV,
     & PBL,LDQ,LDSNOWI,LDSNOWO,PVAH,PVBH,KFPLEV,PXORO,PTSI,PXTSO,PXTSC,
     & LDSP  ,LDMSLP,LDFOL ,LDSU1 ,LDSU2 ,LDSU3 ,LDSU4 ,LDSU5 ,LDWWS ,
     & LDWIND,LDTEMP,LDGEOP,LDVVEL,LDSHUM,LDRHUM,LDSCVA,LDLWAT,LDSNOW,
     & LDCLFR,LDTHPW,LDTETA,LDEPTH,LDSTDF,LDSHDF,LDPOTV,LDWEPV,LDPRES,
     & LDUA01,LDUA02,LDUA03,LDUA04,LDUA05,LDUA06,LDUA07,LDUA08,LDUA09,
     & LDUA10,LDUA11,LDUA12,LDUA13,LDUA14,LDUA15,LDUA16,LDPDEP,LDVDIV,
     & LDWVEL,LDLDIV,LDLVOR,LDHVEL,
     & PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,
     & PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,
     & PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PSPD0 ,
     & PSVD0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,
     & KLEVWIND,KLEVTEMP,KLEVGEOP,KLEVVVEL,KLEVSHUM,KLEVRHUM,KLEVSCVA,
     & KLEVLWAT,KLEVSNOW,KLEVCLFR,KLEVTHPW,KLEVTETA,KLEVEPTH,KLEVSTDF,
     & KLEVSHDF,KLEVPOTV,KLEVWEPV,KLEVPRES,KLEVUA01,KLEVUA02,KLEVUA03,
     & KLEVUA04,KLEVUA05,KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,
     & KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,KLEVUA16,KLEVPDEP,
     & KLEVVDIV,KLEVWVEL,KLEVDIVE,KLEVVORT,KLEVHVEL,
     & KLVPWIND,KLVPTEMP,KLVPGEOP,KLVPVVEL,KLVPSHUM,KLVPRHUM,KLVPSCVA,
     & KLVPLWAT,KLVPSNOW,KLVPCLFR,KLVPTHPW,KLVPTETA,KLVPEPTH,KLVPSTDF,
     & KLVPSHDF,KLVPPOTV,KLVPWEPV,KLVPPRES,KLVPUA01,KLVPUA02,KLVPUA03,
     & KLVPUA04,KLVPUA05,KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,
     & KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,KLVPUA16,KLVPPDEP,
     & KLVPVDIV,KLVPWVEL,KLVPDIVE,KLVPVORT,KLVPHVEL,
     & PSP  ,PSPPP,PFOL ,PSU01,PSU02,PSU03,PSU04,PSU05,PWWS ,
     & PUPP ,PVPP ,PTPP ,PHI  ,PVVE ,PQPP ,PHRL ,PSVPP,PLPP ,PIPP ,
     & PAPP ,PTHPW,PTETA,PEPTH,PSTDF,PSHDF,PPOTV,PWEPV,PUAP ,PUA01,
     & PUA02,PUA03,PUA04,PUA05,PUA06,PUA07,PUA08,PUA09,PUA10,PUA11,
     & PUA12,PUA13,PUA14,PUA15,PUA16,PPDEP,PVDIV,PWVEL,PPDIV,PPVOR,
     & PWIND,
     & PEXTRA)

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
!        KSTART    : first point to post-process 
!        KEND      : last point to post-process 
!        PXLEV     : array containing the pp levels (in P,H,PV,TH or s)
!        KOPLEV    : number of post-processing levels
!        KXPLEV    : max. number of pp levels
!            For APACHE :
!        PBL       : depth of the PBL
!        LDQ       : .TRUE. if Q is interpolated rather than RH
!        LDSNOWI   : .TRUE. if snow in input
!        LDSNOWO   : .TRUE. if snow in output
!        PVAH      : output vertical function *A*
!        PVBH      : output vertical function *B*
!        KFPLEV    : number of output vertical levels
!        PXORO     : external orography ("interpolated")
!        PTSI      : input surface temperature
!        PXTSO     : output surface temperature
!        PXTSC     : input surface temperature with output altitude correction
!             -----------
!        LDSP      : .TRUE. if pp of surface pressure
!        LDMSLP    : .TRUE. if pp of mean sea level pressure
!        LDFOL     : .TRUE. if pp of tropopause folding ind.
!        LDSU1     : .TRUE. if pp of ICAO U component of the jet
!        LDSU2     : .TRUE. if pp of ICAO V component of the jet
!        LDSU3     : .TRUE. if pp of ICAO pressure at jet level
!        LDSU4     : .TRUE. if pp of ICAO tropopause pressure
!        LDSU5     : .TRUE. if pp of ICAO tropopause temperature
!        LDWWS     : .TRUE. if pp of surface vertical velocity
!        LDWIND    : .TRUE. if pp of wind
!        LDTEMP    : .TRUE. if pp of temperature
!        LDGEOP    : .TRUE. if pp of geopotential
!        LDVVEL    : .TRUE. if pp of vertical velocity omega
!        LDSHUM    : .TRUE. if pp of specific humidity
!        LDRHUM    : .TRUE. if pp of relative humidity
!        LDSCVA    : .TRUE. if pp of passive scalar
!        LDLWAT    : .TRUE. if pp of liquid water
!        LDSNOW    : .TRUE. if pp of snow
!        LDCLFR    : .TRUE. if pp of cloud fraction
!        LDTHPW    : .TRUE. if pp of theta'w
!        LDHVEL    : .TRUE. if pp of wind     velocity
!        LDLDIV    : .TRUE. if pp of Divergence
!        LDLVOR    : .TRUE. if pp of Vorticity
!        LDTETA    : .TRUE. if pp of Potential temperature
!        LDEPTH    : .TRUE. if pp of Equivalent pot. temperature
!        LDSTDF    : .TRUE. if pp of Stretching Deformation
!        LDSHDF    : .TRUE. if pp of Shearing Deformation
!        LDPOTV    : .TRUE. if pp of Potential Vorticity
!        LDWEPV    : .TRUE. if pp of Wet Potential Vorticity
!        LDPRES    : .TRUE. if pp of Pressure
!        LDUA01    : .TRUE. if pp of upper air field nr 1
!        LDUA02    : .TRUE. if pp of upper air field nr 2
!        LDUA03    : .TRUE. if pp of upper air field nr 3
!        LDUA04    : .TRUE. if pp of upper air field nr 4
!        LDUA05    : .TRUE. if pp of upper air field nr 5
!        LDUA06    : .TRUE. if pp of upper air field nr 6
!        LDUA07    : .TRUE. if pp of upper air field nr 7
!        LDUA08    : .TRUE. if pp of upper air field nr 8
!        LDUA09    : .TRUE. if pp of upper air field nr 9
!        LDUA10    : .TRUE. if pp of upper air field nr 10
!        LDUA11    : .TRUE. if pp of upper air field nr 11
!        LDUA12    : .TRUE. if pp of upper air field nr 12
!        LDUA13    : .TRUE. if pp of upper air field nr 13
!        LDUA14    : .TRUE. if pp of upper air field nr 14
!        LDUA15    : .TRUE. if pp of upper air field nr 15
!        LDUA16    : .TRUE. if pp of upper air field nr 16
!        LDPDEP    : .TRUE. if pp of n.-h. pressure departure 
!        LDVDIV    : .TRUE. if pp of vertical divergence 
!        LDWVEL    : .TRUE. if pp of true vertical velocity w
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
!        PSPD0     : Scaled Pressure Departure time t
!        PSVD0     : Scaled Vertical Divergence time t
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
!   --  output fields vertical dimensionning and level pointers ---
!        KLEVWIND, KLVPWIND :  wind
!        KLEVTEMP, KLVPTEMP :  temperature
!        KLEVGEOP, KLVPGEOP :  geopotential
!        KLEVVVEL, KLVPVVEL :  vertical velocity omega
!        KLEVSHUM, KLVPSHUM :  specific humidity
!        KLEVRHUM, KLVPRHUM :  relative humidity
!        KLEVSCVA, KLVPSCVA :  passive scalar
!        KLEVLWAT, KLVPLWAT :  liquid water
!        KLEVSNOW, KLVPSNOW :  snow
!        KLEVCLFR, KLVPCLFR :  cloud fraction
!        KLEVTHPW, KLVPTHPW :  Theta'w
!        KLEVDIVE, KLVPDIVE :  Divergence
!        KLEVVORT, KLVPVORT :  Vorticity
!        KLEVTETA, KLVPTETA :  Potential temperature
!        KLEVEPTH, KLVPEPTH :  Equivalent potential temperature
!        KLEVSTDF, KLVPSTDF :  Stretching Deformation
!        KLEVSHDF, KLVPSHDF :  Shearing Deformation
!        KLEVPOTV, KLVPPOTV :  Potential Vorticity
!        KLEVWEPV, KLVPWEPV :  Wet Potential Vorticity
!        KLEVPRES, KLVPPRES :  Pressure
!        KLEVUA01, KLVPUA01 :  Upper air field nr 01
!        KLEVUA02, KLVPUA02 :  Upper air field nr 02
!        KLEVUA03, KLVPUA03 :  Upper air field nr 03
!        KLEVUA04  KLVPUA04 :  Upper air field nr 04
!        KLEVUA05  KLVPUA05 :  Upper air field nr 05
!        KLEVUA06  KLVPUA06 :  Upper air field nr 06
!        KLEVUA07  KLVPUA07 :  Upper air field nr 07
!        KLEVUA08  KLVPUA08 :  Upper air field nr 08
!        KLEVUA09  KLVPUA09 :  Upper air field nr 09
!        KLEVUA10  KLVPUA10 :  Upper air field nr 10
!        KLEVUA11  KLVPUA11 :  Upper air field nr 11
!        KLEVUA12  KLVPUA12 :  Upper air field nr 12
!        KLEVUA13  KLVPUA13 :  Upper air field nr 13
!        KLEVUA14  KLVPUA14 :  Upper air field nr 14
!        KLEVUA15  KLVPUA15 :  Upper air field nr 15
!        KLEVUA16  KLVPUA16 :  Upper air field nr 16
!        KLEVPDEP, KLVPPDEP :  n.-h. pressure departure
!        KLEVVDIV, KLVPVDIV :  vertical divergence  
!        KLEVWVEL, KLVPWVEL :  true vertical velocity w
!        KLEVHVEL, KLVPHVEL :  horizontal velocity

!            OUTPUT (post-processed fields) :
!        PUPP      : zonal wind
!        PVPP      : meridional wind
!        PTPP      : temperature
!        PQPP      : specific humidity
!        PHI       : geopotential
!        PHRL      : relative humidity
!        PVVE      : vertical velocity omega
!        PSVPP     : passiv scalars
!        PSPPP     : msl pressure
!        PLPP      : liquid water
!        PIPP      : snow
!        PAPP      : cloud fraction
!        PAPP      : Theta'w
!        PFOL      : tropopause folding indicator
!        PSU01     : surface field nr 01
!        PSU02     : surface field nr 02
!        PSU03     : surface field nr 03
!        PSU04     : surface field nr 04
!        PSU05     : surface field nr 05
!        PWWS      : surface vertical velocity
!        PTETA     : Potential temperature
!        PEPTH     : Equivalent pot. temperature
!        PSTDF     : Stretching Deformation
!        PSHDF     : Shearing Deformation
!        PPOTV     : Potential Vorticity
!        PWEPV     : Wet Potential Vorticity
!        PUAP      : Pressure
!        PUA01     : upper air field nr 1
!        PUA02     : upper air field nr 2
!        PUA03     : upper air field nr 3
!        PUA04     : upper air field nr 4
!        PUA05     : upper air field nr 5
!        PUA06     : upper air field nr 6
!        PUA07     : upper air field nr 7
!        PUA08     : upper air field nr 8
!        PUA09     : upper air field nr 9
!        PUA10     : upper air field nr 10
!        PUA11     : upper air field nr 11
!        PUA12     : upper air field nr 12
!        PUA13     : upper air field nr 13
!        PUA14     : upper air field nr 14
!        PUA15     : upper air field nr 15
!        PUA16     : upper air field nr 16
!        PPDEP     : n.-h. pressure departure
!        PVDIV     : vertical divergence 
!        PVDIV     : true vertical velocity w
!        PPDIV     : Divergence
!        PPVOR     : Vorticity
!        PWIND     : Wind velocity
!        PSP       : surface pressure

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
!          PPZHLEV - find levels if interpolations in Z
!          PPPS    - postprocess surface  pressure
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
!    R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 97-12-23 ZEVT0 ,LRUBC in GPCTY
!        R. El Khatib : 98_12-10 cleanup liquid water & ice
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPPM     ,
     &            LVOR     ,LUVDER   ,LGPQ     ,LGPL     ,LGPI     ,
     &            LGPA     ,LSPQ     ,LSPL     ,LSPI     ,LSPA     
      USE YOMCT0   , ONLY : LFPART2  ,LNHDYN   ,LSPRT    ,LRUBC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
      USE YOMCST   , ONLY : RG       ,RATM     ,RD       ,RV
      USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP 
      USE YOMDPHY  , ONLY : NVEXTR   ,NCEXTR

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ==== CONTROL VARIABLES  ===

      LOGICAL LDSCVA(NFPASS)
      REAL    PXLEV(KOPLEV)
      INTEGER KLEVSCVA(NFPASS)
      REAL    PVAH(0:KFPLEV), PVBH(0:KFPLEV)

      INTEGER KLVPWIND(KLEVWIND), KLVPTEMP(KLEVTEMP), KLVPGEOP(KLEVGEOP)
      INTEGER KLVPVVEL(KLEVVVEL), KLVPSHUM(KLEVSHUM), KLVPRHUM(KLEVRHUM)
      INTEGER KLVPSCVA(KXPLEV,NFPASS)
      INTEGER KLVPLWAT(KLEVLWAT), KLVPSNOW(KLEVSNOW), KLVPCLFR(KLEVCLFR)
      INTEGER KLVPTHPW(KLEVTHPW), KLVPTETA(KLEVTETA), KLVPEPTH(KLEVEPTH)
      INTEGER KLVPSTDF(KLEVSTDF), KLVPSHDF(KLEVSHDF), KLVPPOTV(KLEVPOTV)
      INTEGER KLVPWEPV(KLEVWEPV), KLVPPRES(KLEVPRES), KLVPUA01(KLEVUA01)
      INTEGER KLVPUA02(KLEVUA02), KLVPUA03(KLEVUA03), KLVPUA04(KLEVUA04)
      INTEGER KLVPUA05(KLEVUA05), KLVPUA06(KLEVUA06), KLVPUA07(KLEVUA07)
      INTEGER KLVPUA08(KLEVUA08), KLVPUA09(KLEVUA09), KLVPUA10(KLEVUA10)
      INTEGER KLVPUA11(KLEVUA11), KLVPUA12(KLEVUA12), KLVPUA13(KLEVUA13)
      INTEGER KLVPUA14(KLEVUA14), KLVPUA15(KLEVUA15), KLVPUA16(KLEVUA16)
      INTEGER KLVPPDEP(KLEVPDEP), KLVPVDIV(KLEVVDIV), KLVPWVEL(KLEVWVEL)
      INTEGER KLVPDIVE(KLEVDIVE), KLVPVORT(KLEVVORT), KLVPHVEL(KLEVHVEL)

!     ==== MODEL VARIABLES  ===

      REAL PUT0  (NPROMA,NFLEVG), PUT0L (NPROMA,NFLEVG) 
      REAL PVT0  (NPROMA,NFLEVG), PVT0L (NPROMA,NFLEVG)
      REAL PVIDT0(NPROMA,NFLEVG), PVORT0(NPROMA,NFLEVG)
      REAL PTT0  (NPROMA,NFLEVG), PQT0  (NPROMA,NFLEVG)
      REAL PLT0  (NPROMA,NFLEVG), PIT0  (NPROMA,NFLEVG)
      REAL PTT0L (NPROMA,NFLEVG), PTT0M (NPROMA,NFLEVG)
      REAL PQT0L (NPROMA,NFLEVG), PQT0M (NPROMA,NFLEVG)
      REAL PLT0L (NPROMA,NFLEVG), PLT0M (NPROMA,NFLEVG)
      REAL PIT0L (NPROMA,NFLEVG), PIT0M (NPROMA,NFLEVG)
      REAL PSPD0 (NPROMA,NFLEVG), PSVD0 (NPROMA,NFLEVG)
      REAL PAT0  (NPROMA,NFLEVG), PSVT0 (NPROMA,NFLEVG,NFPASS)

      REAL PSPT0(NPROMA), PSPT0L(NPROMA), PSPT0M(NPROMA)
      REAL POROG(NPROMA), PRCORI(NPROMA), PGM(NPROMA)
      REAL POROGL(NPROMA),POROGM(NPROMA)
      REAL PXORO(NPROMA), PXTSO (NPROMA), PXTSC(NPROMA)
      REAL PTSI (NPROMA)

      REAL    PEXTRA(NPROMA,NCEXTR,NVEXTR)

!     ==== POST-PROCESSED FIELDS ===

      REAL    PUPP (NPROMA,KLEVWIND),   PVPP (NPROMA,KLEVWIND)
      REAL    PTPP (NPROMA,KLEVTEMP),   PQPP (NPROMA,KLEVSHUM)
      REAL    PHI  (NPROMA,KLEVGEOP),   PHRL (NPROMA,KLEVRHUM)
      REAL    PVVE (NPROMA,KLEVVVEL),   PSVPP(NPROMA,KXPLEV,NFPASS)
      REAL    PLPP (NPROMA,KLEVLWAT),   PTHPW(NPROMA,KLEVTHPW)
      REAL    PIPP (NPROMA,KLEVSNOW),   PAPP (NPROMA,KLEVCLFR)
      REAL    PWIND(NPROMA,KLEVHVEL),   PTETA(NPROMA,KLEVTETA)
      REAL    PEPTH(NPROMA,KLEVEPTH),   PSTDF(NPROMA,KLEVSTDF)
      REAL    PSHDF(NPROMA,KLEVSHDF),   PPOTV(NPROMA,KLEVPOTV)
      REAL    PWEPV(NPROMA,KLEVWEPV),   PUAP (NPROMA,KLEVPRES)
      REAL    PUA01(NPROMA,KLEVUA01),   PUA02(NPROMA,KLEVUA02)
      REAL    PUA03(NPROMA,KLEVUA03),   PUA04(NPROMA,KLEVUA04)
      REAL    PUA05(NPROMA,KLEVUA05),   PUA06(NPROMA,KLEVUA06)
      REAL    PUA07(NPROMA,KLEVUA07),   PUA08(NPROMA,KLEVUA08)
      REAL    PUA09(NPROMA,KLEVUA09),   PUA10(NPROMA,KLEVUA10)
      REAL    PUA11(NPROMA,KLEVUA11),   PUA12(NPROMA,KLEVUA12)
      REAL    PUA13(NPROMA,KLEVUA13),   PUA14(NPROMA,KLEVUA14)
      REAL    PUA15(NPROMA,KLEVUA15),   PUA16(NPROMA,KLEVUA16)
      REAL    PPDIV(NPROMA,KLEVDIVE),   PPVOR(NPROMA,KLEVVORT)
      REAL    PPDEP(NPROMA,KLEVPDEP),   PVDIV(NPROMA,KLEVVDIV)
      REAL    PWVEL(NPROMA,KLEVWVEL)

      REAL    PSPPP(NPROMA)         ,   PFOL (NPROMA)
      REAL    PSU01(NPROMA)         ,   PSU02(NPROMA)
      REAL    PSU03(NPROMA)         ,   PSU04(NPROMA)
      REAL    PSU05(NPROMA)         ,   PSP  (NPROMA)
      REAL    PWWS (NPROMA)

!     ==== WORKING ARRAYS FOR INTERPOLATIONS ===

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES
!     ZGEOPH, ZGEOPF : HALF LEVEL, FULL LEVEL GEOPOTENTIALS
!     ZPRES, ZLNPRES : PP. PRESSURES, LN OF PP.PRESSURES
!     ZGEOP          : PP. GEOPOTENTIALS
!     ZPXP : HALF,FULL AND LN HALF,FULL LEVEL PRESSURES or GEOPOTENTIALS
!     ZPXPD: 1./D(P) AND 1./D(LN(P)) or 1./D(Z) AND 1./D(LN(Z))

      REAL    ZPRESH(NPROMA,0:NFLEVG),  ZPRESF (NPROMA,NFLEVG)
      REAL    ZGEOPH(NPROMA,0:NFLEVG),  ZGEOPF (NPROMA,0:NFLEVG)
      REAL    ZPRES (NPROMA,KOPLEV),   ZLNPRES(NPROMA,KOPLEV)
      REAL    ZGEOP (NPROMA,KOPLEV)
      REAL    ZPXPD (NPROMA,0:NFLEVG,NPPM), ZPXP(NPROMA,0:NFLEVG,NPPM)

      REAL    ZDELP (NPROMA,NFLEVG), ZRDELP(NPROMA,NFLEVG)
      REAL    ZLNPR (NPROMA,NFLEVG), ZRPRE (NPROMA,NFLEVG)
      REAL    ZRPP  (NPROMA,NFLEVG), ZALPH (NPROMA,NFLEVG)
      REAL    ZRTGR (NPROMA,NFLEVG)
      REAL    ZOROGL(NPROMA),        ZOROGM(NPROMA)

      INTEGER ILEVB(NPROMA,KOPLEV,NPPM)
      INTEGER ILEVBH(NPROMA,KOPLEV,NPPM,0:1)
      LOGICAL LLBELO(NPROMA,KOPLEV),   LLBLOW(KOPLEV)
      LOGICAL LLBELS(NPROMA,KOPLEV),   LLBLES(KOPLEV)
      LOGICAL LLBELOH(NPROMA,KOPLEV,0:1), LLBLOWH(KOPLEV,0:1) 
      LOGICAL LLBELSH(NPROMA,KOPLEV,0:1), LLBLESH(KOPLEV,0:1)

!     === LOCAL MODEL VARIABLES (full levels, except ZWWT0 : half levels) ==

      REAL    ZUT0  (NPROMA,0:NFLEVG),    ZVT0  (NPROMA,0:NFLEVG)
      REAL    ZTT0  (NPROMA,0:NFLEVG),    ZQT0  (NPROMA,0:NFLEVG)
      REAL    ZLT0  (NPROMA,0:NFLEVG),    ZIT0  (NPROMA,0:NFLEVG)
      REAL    ZPDT0 (NPROMA,0:NFLEVG),    ZWWT0 (NPROMA,0:NFLEVG)
      REAL    ZVIDT0(NPROMA,0:NFLEVG),    ZVORT0(NPROMA,0:NFLEVG)
      REAL    ZAT0  (NPROMA,0:NFLEVG)
      REAL    ZSVT0 (NPROMA,0:NFLEVG,NFPASS)

      REAL    ZUT0L(NPROMA,0:NFLEVG), ZVT0L(NPROMA,0:NFLEVG)

      REAL    ZTT0L(NPROMA,NFLEVG),     ZTT0M(NPROMA,NFLEVG)
      REAL    ZQT0L(NPROMA,NFLEVG),     ZQT0M(NPROMA,NFLEVG)

      REAL    ZSPL(NPROMA),            ZSPM(NPROMA)

      REAL    ZTSTAR(NPROMA),          ZT0(NPROMA)

      REAL ZEVT0(NPROMA)

!     ZTOUP : potential vorticity
!     ZTETA : potential temperature
!     ZEPTH : equivalent potential temperature
!     ZSTDF : stretching deformation
!     ZSHDF : shearing deformation

      REAL    ZTOUP(NPROMA,0:NFLEVG),   ZTETA(NPROMA,0:NFLEVG)
      REAL    ZSTDF(NPROMA,0:NFLEVG),   ZSHDF(NPROMA,0:NFLEVG)
      REAL    ZEPTH(NPROMA,0:NFLEVG)

      REAL    ZKAP0(NPROMA,NFLEVG),     ZVDT0(NPROMA,NFLEVG)
      REAL    ZR0  (NPROMA,NFLEVG),     ZCP0 (NPROMA,NFLEVG)

!     ==== LOCAL POST-PROCESSED FIELDS  ===

      REAL    ZPPUPP (NPROMA,KOPLEV),   ZPPVPP (NPROMA,KOPLEV)
      REAL    ZPPTPP (NPROMA,KOPLEV),   ZPPQPP (NPROMA,KOPLEV)
      REAL    ZPPHI  (NPROMA,KOPLEV),   ZPPHRL (NPROMA,KOPLEV)
      REAL    ZPPVVE (NPROMA,KOPLEV),   ZPPSVPP(NPROMA,KOPLEV,NFPASS)
      REAL    ZPPLPP (NPROMA,KOPLEV),   ZPPTHPW(NPROMA,KOPLEV)
      REAL    ZPPIPP (NPROMA,KOPLEV),   ZPPAPP (NPROMA,KOPLEV)
      REAL    ZPPPDEP(NPROMA,KOPLEV),   ZPPVDIV(NPROMA,KOPLEV)
      REAL    ZPPWIND(NPROMA,KOPLEV),   ZPPTETA(NPROMA,KOPLEV)
      REAL    ZPPEPTH(NPROMA,KOPLEV),   ZPPSTDF(NPROMA,KOPLEV)
      REAL    ZPPSHDF(NPROMA,KOPLEV),   ZPPPOTV(NPROMA,KOPLEV)
      REAL    ZPPWEPV(NPROMA,KOPLEV),   ZPPUAP (NPROMA,KOPLEV)
      REAL    ZPPPDIV(NPROMA,KOPLEV),   ZPPPVOR(NPROMA,KOPLEV)
      REAL    ZPPWVEL(NPROMA,KOPLEV)

      REAL,ALLOCATABLE :: ZPPUA01(:,:), ZPPUA02(:,:), ZPPUA03(:,:)
      REAL,ALLOCATABLE :: ZPPUA04(:,:), ZPPUA05(:,:), ZPPUA06(:,:)
      REAL,ALLOCATABLE :: ZPPUA07(:,:), ZPPUA08(:,:), ZPPUA09(:,:)
      REAL,ALLOCATABLE :: ZPPUA10(:,:), ZPPUA11(:,:), ZPPUA12(:,:)
      REAL,ALLOCATABLE :: ZPPUA13(:,:), ZPPUA14(:,:), ZPPUA15(:,:)
      REAL,ALLOCATABLE :: ZPPUA16(:,:)
      REAL,ALLOCATABLE :: ZEXTRA(:,:)

      REAL    ZPPPMER(NPROMA),          ZFOLDIN(NPROMA)
      REAL    ZSU01  (NPROMA),          ZSU02  (NPROMA)
      REAL    ZSU03  (NPROMA),          ZSU04  (NPROMA)
      REAL    ZSU05  (NPROMA),          ZPPSP  (NPROMA)

!     ==== OTHER VARIABLES  ===

      REAL    ZWORK(NPROMA), ZLNWORK(NPROMA)
      REAL    ZEVEL (NPROMA,0:NFLEVG), ZVVEL (NPROMA,NFLEVG)
      REAL    ZPSDIV(NPROMA,0:NFLEVG), ZDIVDP(NPROMA,NFLEVG)
      REAL    ZES   (NPROMA,NFLEVG), ZRHF (NPROMA,NFLEVG)

!     ZPPWVELH : true vertical velocity post-processed at half-levels of pp.
!                ZPPWVELH(.,JLEV,0) : half level above full level JLEV
!                ZPPWVELH(.,JLEV,1) : half level below full level JLEV
!     ZPH      : half level pressures of pp. (same rule as above)
      REAL    ZPPWVELH(NPROMA,KOPLEV,0:1)
      REAL    ZPH     (NPROMA,KOPLEV,0:1)

      REAL ZLHU  (NPROMA,0:NFLEVG), ZLHV  (NPROMA,0:NFLEVG)
      REAL ZGPHL (NPROMA,0:NFLEVG), ZGPHM (NPROMA,0:NFLEVG)
      REAL ZWWW  (NPROMA,NFLEVG)
      REAL ZRT(NPROMA,NFLEVG)
      REAL ZRTL(NPROMA,NFLEVG)
      REAL ZRTM(NPROMA,NFLEVG)
!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

!*    1.1  ARRAYS INITIALIZATIONS. DON'T DO DERIVATIVES IF THEY ARE
!*         NOT NEEDED BECAUSE THEY MIGHT NOT BE ALLOCATED.

      LLTDER = LDFOL  .OR. LDPOTV .OR. LDTETA .OR. LDEPTH .OR.
     &         LDVDIV .OR. LDWVEL .OR. LDWWS  .OR.
     &         CDCONF.EQ.'V' .OR. CDCONF.EQ.'T'
      LLUVDER= LDSTDF .OR. LDSHDF
      LLDIV0 = LDLDIV .OR. LDSTDF .OR. LDSHDF .OR. LDVVEL .OR. 
     &         LDWVEL .OR. LDVDIV
      LLVOR0 = LDLVOR .OR. LLTDER .OR. LDSTDF .OR. LDSHDF
      LLEXTUA = LDUA01.OR.LDUA02.OR.LDUA03.OR.LDUA04.OR.LDUA05.OR.
     &          LDUA06.OR.LDUA07.OR.LDUA08.OR.LDUA09.OR.LDUA10.OR.
     &          LDUA11.OR.LDUA12.OR.LDUA13.OR.LDUA14.OR.LDUA15.OR.
     &          LDUA16

      LLAERO = LDSU1.OR.LDSU2.OR.LDSU3.OR.LDSU4.OR.LDSU5

      IF (LLUVDER .AND. .NOT.LUVDER) THEN
        CALL ABOR1 ('POS INTERNAL ERROR ON LUVDER')
      ENDIF
      IF (LLVOR0 .AND. .NOT.LVOR) THEN
        CALL ABOR1 ('POS INTERNAL ERROR ON LVOR')
      ENDIF

      DO JLEV = 1 , NFLEVG
        DO JROF = KSTART , KEND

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
            ZQT0(JROF,JLEV) = 0.
          ENDIF
          IF (LDVDIV .OR. LDWVEL .OR. LDWWS) THEN
            IF (LGPQ.OR.LSPQ) THEN
              ZQT0L(JROF,JLEV) = PQT0L(JROF,JLEV) * PGM(JROF)
              ZQT0M(JROF,JLEV) = PQT0M(JROF,JLEV) * PGM(JROF)
            ELSE
              ZQT0L(JROF,JLEV) = 0.
              ZQT0M(JROF,JLEV) = 0.
            ENDIF
          ENDIF
          IF (LGPL.OR.LSPL) THEN
            ZLT0(JROF,JLEV) = PLT0(JROF,JLEV)
          ELSE
            ZLT0(JROF,JLEV) = 0.
          ENDIF
          IF (LGPI.OR.LSPI) THEN
            ZIT0(JROF,JLEV) = PIT0(JROF,JLEV)
          ELSE
            ZIT0(JROF,JLEV) = 0.
          ENDIF
          IF (LGPA.OR.LSPA) THEN
            ZAT0(JROF,JLEV) = PAT0(JROF,JLEV)
          ELSE
            ZAT0(JROF,JLEV) = 0. 
          ENDIF
          IF (LDPDEP) THEN
            IF (LNHDYN) THEN
              ZPDT0(JROF,JLEV) = PSPD0(JROF,JLEV) * SITLAF(JLEV)
            ELSE
              ZPDT0(JROF,JLEV) = 0.
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      DO JROF = KSTART , KEND
        ZOROGL(JROF)=POROGL(JROF) * PGM(JROF) 
        ZOROGM(JROF)=POROGM(JROF) * PGM(JROF) 
      ENDDO


!*      1.2.1a  PRELIMINAR COMPUTATION OF Cp, R AND R/Cp FROM Q

      IF (LDGEOP .OR. CDCONF.EQ.'H' .OR. LLTDER .OR. 
     &           LLAERO .OR. LDTEMP .OR. LDTHPW) THEN
        CALL GPRCP (NPROMA,KSTART,KEND,NFLEVG,
     &   ZQT0(1,1),ZIT0(1,1),ZLT0(1,1),ZCP0,ZR0,ZKAP0)
      ENDIF


!*      1.2.1b  PRELIMINAR COMPUTATION OF RT and its horizontal derivatives

      IF (LDVDIV.OR.LDWVEL.OR.LDWWS) THEN
        CALL GPRT (LSPRT,NPROMA,KSTART,KEND,NFLEVG,RD,RV,
     &   ZR0,ZTT0(1,1),ZTT0L(1,1),ZTT0M(1,1),ZQT0L(1,1),ZQT0M(1,1),
     &   ZRT,ZRTL,ZRTM)
      ENDIF


!*      1.2.2   MODEL LEVEL PRESSURES

      IF (NLOSP.EQ.0) THEN
        DO JROF = KSTART , KEND
          ZPRESH(JROF,NFLEVG) = EXP(PSPT0(JROF))
          IF (LDVVEL .OR. LLTDER) THEN
            ZSPL(JROF) = ZPRESH(JROF,NFLEVG)*PSPT0L(JROF)*PGM(JROF)
            ZSPM(JROF) = ZPRESH(JROF,NFLEVG)*PSPT0M(JROF)*PGM(JROF)
          ENDIF
        ENDDO
      ELSE
        DO JROF = KSTART , KEND
          ZPRESH(JROF,NFLEVG) = PSPT0(JROF)
          IF (LDVVEL .OR. LLTDER) THEN
            ZSPL(JROF) = PSPT0L(JROF) * PGM(JROF)
            ZSPM(JROF) = PSPT0M(JROF) * PGM(JROF)
          ENDIF
        ENDDO
      ENDIF
      CALL GPPREH (NPROMA,KSTART,KEND,NFLEVG,VAH,VBH,ZPRESH)
      CALL GPXYB (NPROMA,KSTART,KEND,NFLEVG,VDELB,VC,ZPRESH,
     &            ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
      CALL GPPREF (NPROMA,KSTART,KEND,NFLEVG,VAH,VBH,ZALPH,
     &            ZPRESH,ZPRESF)


!*      1.2.3   GRADIENT OF GEOPOTENTIAL AT HALF LEVELS

      IF (LDWWS.OR.LDVDIV.OR.LDWVEL) THEN
        CALL EGPHI(NPROMA,KSTART,KEND,NFLEVG,VC,VBH
     &          ,ZRT   ,ZRTL  ,ZRTM  ,ZSPL ,ZSPM
     &          ,ZRPRE ,ZRPP  ,ZLNPR ,ZALPH,ZOROGL,ZOROGM
     &          ,ZGPHL ,ZGPHM)
      ENDIF


!*      1.2.4   SURFACE VERTICAL VELOCITY

      IF (LDWWS.OR.LDVDIV.OR.LDWVEL) THEN
        Z1SRG=1./RG
        CALL GPHLWI(NPROMA,KSTART,KEND,ZLNPR,ZALPH,ZWWW)
        CALL GPHLUV(NPROMA,KSTART,KEND,ZUT0(1,1),ZVT0(1,1),
     &             ZLHU,ZLHV,ZWWW)
        DO JROF = KSTART , KEND
          ZWWT0(JROF,NFLEVG)=(ZLHU(JROF,NFLEVG)*ZGPHL(JROF,NFLEVG)+
     &                        ZLHV(JROF,NFLEVG)*ZGPHM(JROF,NFLEVG))
     &                        *Z1SRG
        ENDDO
      ENDIF


!*      1.2.5   INTEGRATION OF HYDROSTATIC

      IF (LDVDIV.OR.LDWVEL.OR.(LDVVEL.AND.(CDCONF.EQ.'M'))) THEN
        CALL GPCTY (NPROMA,KSTART,KEND,NFLEVG,VDELB,VBH,ZUT0(1,1),
     &   ZVT0(1,1),ZVIDT0(1,1),ZEVT0,LRUBC,ZDELP,ZRDELP,ZLNPR,ZALPH,
     &   ZRTGR,ZSPL,ZSPM,ZEVEL,ZVVEL,ZPSDIV,ZDIVDP)
      ENDIF


!*      1.2.6   VERTICAL DIVERGENCE

      IF (LDVDIV.OR.LDWVEL) THEN
        IF (LNHDYN) THEN
          DO JLEV = 1 , NFLEVG
            DO JROF = KSTART , KEND
              ZVDT0(JROF,JLEV) = PSVD0(JROF,JLEV) * SIDPHI(JLEV)
            ENDDO
          ENDDO
        ELSE
          CALL EVERDIA(NPROMA,KSTART,KEND,ZUT0(1,1),ZVT0(1,1),
     &                 ZVIDT0(1,1),ZVVEL,ZGPHL,ZGPHM,ZLNPR,
     &                 ZALPH,ZRT,ZKAP0,ZVDT0)
          DO JLEV = 1 , NFLEVG
            DO JROF = KSTART , KEND
              ZVDT0(JROF,JLEV) = ZVDT0(JROF,JLEV)
     &                          *ZRT(JROF,JLEV)*ZLNPR(JROF,JLEV)
            ENDDO
          ENDDO
        ENDIF
      ENDIF


!*      1.2.7   VERTICAL VELOCITY (UPPER HALF LEVELS)

      IF (LDVDIV.OR.LDWVEL) THEN
        DO JLEV = NFLEVG, 1, -1
          DO JROF = KSTART , KEND
            ZWWT0(JROF,JLEV-1)=ZWWT0(JROF,JLEV)+ZVDT0(JROF,JLEV)*Z1SRG
          ENDDO
        ENDDO
      ENDIF

!*      1.2.8  PASSIVE SCALARS 

      DO JVAR = 1 , NFPASS
        IF (LDSCVA(JVAR)) THEN
          DO JLEV = 1 , NFLEVG
            DO JROF = KSTART , KEND
              ZSVT0(JROF,JLEV,JVAR) = PSVT0(JROF,JLEV,JVAR)
            ENDDO
          ENDDO
        ENDIF
      ENDDO

!*    1.2.9  INITIALIZATION OF THE LOCAL PP FIELD ARRAYS

      IF( LLEXTUA ) THEN
        ALLOCATE(ZEXTRA(NPROMA,0:NFLEVG))
      ENDIF
      
      IF( LDUA01 ) ALLOCATE(ZPPUA01(NPROMA,KOPLEV))
      IF( LDUA02 ) ALLOCATE(ZPPUA02(NPROMA,KOPLEV))
      IF( LDUA03 ) ALLOCATE(ZPPUA03(NPROMA,KOPLEV))
      IF( LDUA04 ) ALLOCATE(ZPPUA04(NPROMA,KOPLEV))
      IF( LDUA05 ) ALLOCATE(ZPPUA05(NPROMA,KOPLEV))
      IF( LDUA06 ) ALLOCATE(ZPPUA06(NPROMA,KOPLEV))
      IF( LDUA07 ) ALLOCATE(ZPPUA07(NPROMA,KOPLEV))
      IF( LDUA08 ) ALLOCATE(ZPPUA08(NPROMA,KOPLEV))
      IF( LDUA09 ) ALLOCATE(ZPPUA09(NPROMA,KOPLEV))
      IF( LDUA10 ) ALLOCATE(ZPPUA10(NPROMA,KOPLEV))
      IF( LDUA11 ) ALLOCATE(ZPPUA11(NPROMA,KOPLEV))
      IF( LDUA12 ) ALLOCATE(ZPPUA12(NPROMA,KOPLEV))
      IF( LDUA13 ) ALLOCATE(ZPPUA13(NPROMA,KOPLEV))
      IF( LDUA14 ) ALLOCATE(ZPPUA14(NPROMA,KOPLEV))
      IF( LDUA15 ) ALLOCATE(ZPPUA15(NPROMA,KOPLEV))
      IF( LDUA16 ) ALLOCATE(ZPPUA16(NPROMA,KOPLEV))

      DO JLEVP = 1 , KOPLEV
        DO JROF  = KSTART , KEND
          ZPPUPP (JROF,JLEVP)=0.
          ZPPVPP (JROF,JLEVP)=0.
          ZPPTPP (JROF,JLEVP)=0.
          ZPPQPP (JROF,JLEVP)=0.
          ZPPHI  (JROF,JLEVP)=0.
          ZPPHRL (JROF,JLEVP)=0.
          ZPPVVE (JROF,JLEVP)=0.
          ZPPLPP (JROF,JLEVP)=0.
          ZPPTHPW(JROF,JLEVP)=0.
          ZPPIPP (JROF,JLEVP)=0.
          ZPPAPP (JROF,JLEVP)=0.
          ZPPPDEP(JROF,JLEVP)=0.
          ZPPVDIV(JROF,JLEVP)=0.
          ZPPWVEL(JROF,JLEVP)=0.
          ZPPWIND(JROF,JLEVP)=0.
          ZPPTETA(JROF,JLEVP)=0.
          ZPPEPTH(JROF,JLEVP)=0.
          ZPPSTDF(JROF,JLEVP)=0.
          ZPPSHDF(JROF,JLEVP)=0.
          ZPPPOTV(JROF,JLEVP)=0.
          ZPPWEPV(JROF,JLEVP)=0.
          ZPPUAP (JROF,JLEVP)=0.
          ZPPPDIV(JROF,JLEVP)=0.
          ZPPPVOR(JROF,JLEVP)=0.
          IF (LDUA01) THEN
            ZPPUA01(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA02) THEN
            ZPPUA02(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA03) THEN
            ZPPUA03(JROF,JLEVP)=0.
          ENDIF          
          IF (LDUA04) THEN
            ZPPUA04(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA05) THEN
            ZPPUA05(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA06) THEN
            ZPPUA06(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA07) THEN
            ZPPUA07(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA08) THEN
            ZPPUA08(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA09) THEN
            ZPPUA09(JROF,JLEVP)=0.
          ENDIF 
          IF (LDUA10) THEN
            ZPPUA10(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA11) THEN
            ZPPUA11(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA12) THEN
            ZPPUA12(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA13) THEN
            ZPPUA13(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA14) THEN
            ZPPUA14(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA15) THEN
            ZPPUA15(JROF,JLEVP)=0.
          ENDIF
          IF (LDUA16) THEN
            ZPPUA16(JROF,JLEVP)=0.
          ENDIF
        ENDDO
      ENDDO

      DO JVAR = 1 , NFPASS
        IF (LDSCVA(JVAR)) THEN
          DO JLEVP = 1 , KOPLEV
            DO JROF  = KSTART , KEND
              ZPPSVPP(JROF,JLEVP,JVAR)=0.
            ENDDO
          ENDDO
        ENDIF
      ENDDO

      DO JROF = KSTART , KEND
        ZPPPMER(JROF)=0.
        ZFOLDIN(JROF)=0.
        ZSU01  (JROF)=0.
        ZSU02  (JROF)=0.
        ZSU03  (JROF)=0.
        ZSU04  (JROF)=0.
        ZSU05  (JROF)=0.
        ZPPSP  (JROF)=0.
      ENDDO

!*    1.3   COMPUTE MODEL VARIABLES


!*      1.3.1    MODEL LEVEL GEOPOTENTIALS

      IF ( CDCONF.EQ.'H' .OR. LLAERO .OR.
     &     ( (CDCONF.EQ.'V'.OR.CDCONF.EQ.'M').AND.LDGEOP ) ) THEN
        DO JROF = KSTART , KEND
          ZGEOPH(JROF,NFLEVG)=POROG(JROF)
        ENDDO
        CALL GPGEO (NPROMA,KSTART,KEND,NFLEVG,ZGEOPH,ZGEOPF(1,1),
     &   ZTT0(1,1),ZR0,ZLNPR,ZALPH)
      ENDIF

!*      1.3.2   MODEL LEVEL POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE

      IF (CDCONF.EQ.'V' .OR. CDCONF.EQ.'T' .OR. LLTDER) THEN
        CALL GPPVO (NPROMA,KSTART,KEND,NFLEVG,
     &   ZPRESF,ZRDELP,ZKAP0,PRCORI,ZVORT0(1,1),
     &   ZUT0(1,1),ZVT0(1,1),ZTT0(1,1),
     &   ZTT0M,ZTT0L,ZPRESH(1,NFLEVG),ZSPM,ZSPL,
     &   ZTOUP(1,1),ZTETA(1,1))
      ENDIF

!*      1.3.3   MODEL LEVEL DEFORMATIONS

      IF ( LLUVDER ) THEN
        DO JLEV = 1 , NFLEVG
          DO JROF = KSTART , KEND
            ZSTDF(JROF,JLEV) = ZUT0L(JROF,JLEV)- 0.5*ZVIDT0(JROF,JLEV)
            ZSHDF(JROF,JLEV) = ZVT0L(JROF,JLEV)- 0.5*ZVORT0(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF

!*      1.3.4   MODEL LEVEL EQUIVALENT POTENTIAL TEPERATURE

      IF (LDEPTH) THEN
        CALL GPEPT (NPROMA,KSTART,KEND,NFLEVG,ZTETA(1,1),ZTT0(1,1),
     &   ZPRESF,ZEPTH(1,1))
      ENDIF

!*    1.4   PREPARE FOR INTERPOLATIONS.

!*      1.4.1    COMPUTE SURFACE TEMPERATURE AND LAPSE RATE.

      IF (LDTEMP.OR.LDTHPW.OR.LDGEOP.OR.LDMSLP.OR.CDCONF.EQ.'H') THEN
        CALL CTSTAR (NPROMA,KSTART,KEND,ZTT0(1,NLEXTRAP)
     &   ,ZPRESH(1,NFLEVG),ZPRESF(1,NLEXTRAP)
     &   ,POROG,ZTSTAR,ZT0)
      ENDIF

!*      1.4.2   COMPUTE POST-PROCESSING LEVELS

      LLNIVP=.TRUE.
      IF (CDCONF.EQ.'B') THEN
        DO JLEVP = 1, KOPLEV
          ZLNPLEV = LOG(PXLEV(JLEVP))
          DO JROF = KSTART, KEND
            ZPRES(JROF,JLEVP) = PXLEV(JLEVP)
            ZLNPRES(JROF,JLEVP) = ZLNPLEV
          ENDDO
        ENDDO
      ELSEIF (CDCONF.EQ.'H') THEN
        CALL PPINITZ (NPROMA,KSTART,KEND,NFLEVG,ZGEOPH,ZGEOPF(1,1)
     &   ,ZPXP,ZPXPD)
        DO JLEVP = 1 , KOPLEV
          DO JROF = KSTART , KEND
            ZGEOP(JROF,JLEVP) = RG*PXLEV(JLEVP)+POROG(JROF)
          ENDDO
        ENDDO
        CALL PPZHLEV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZGEOP,ZGEOPH,
     &   ZGEOPF(1,1),ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
        ILOLEV=1
        ISLCT=1
        LLEXTLI=.FALSE.
        LLEXTR=.FALSE.
        CALL PPPS (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,ILEVB,ISLCT,
     &   LLEXTLI,ZGEOP,LLBELO,LLBELS,LLBLOW,LLBLES,
     &   LLEXTR,POROG,ZGEOPH,ZGEOPF(1,1),ZPXP,ZPXPD,
     &   ZPRESH,ZPRESF,ZTSTAR,ZPRES)
        DO JLEVP = 1 , KOPLEV
          DO JROF = KSTART , KEND
            ZLNPRES(JROF,JLEVP) = LOG(ZPRES(JROF,JLEVP))
          ENDDO
        ENDDO
      ELSEIF (CDCONF.EQ.'V') THEN
        DO JLEVP = 1 , KOPLEV
          CALL PPLTP (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,
     &     ZTOUP(1,1),PXLEV(JLEVP),.FALSE.,PRCORI,
     &     ZPRES(1,JLEVP),ZLNPRES(1,JLEVP),
     &     ZWORK)
        ENDDO
      ELSEIF (CDCONF.EQ.'T') THEN
        DO JLEVP = 1 , KOPLEV
          CALL PPLTETA (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,ZTETA(1,1),
     &     PXLEV(JLEVP),ZPRES(1,JLEVP),ZLNPRES(1,JLEVP))
        ENDDO
      ELSEIF (CDCONF.EQ.'S') THEN
        IF (LFPART2) THEN
          IF (KFPLEV.NE.KOPLEV) THEN
            CALL ABOR1('ETA LEVELS SELECTION IMPOSSIBLE')
          ENDIF
          LLNIVP=.FALSE.
        ELSE
          CALL PPLETA (NPROMA,KSTART,KEND,KOPLEV,PXLEV,PSPT0,ZPRES,
     &     ZLNPRES,NLOSP,ZPH)
        ENDIF
      ENDIF

!*      1.4.3   SET UP HELP-ARRAYS FOR VERTICAL INTERPOLATION

      IF (CDCONF.NE.'M') THEN
        CALL PPINIT (NPROMA,KSTART,KEND,NFLEVG,ZPRESH,ZPRESF,ZPXP
     &   ,ZPXPD)
      ENDIF

!*      1.4.4   FIND MODEL LEVEL UNDER SPECIFIED OUTPUT LEVELS

      IF ( CDCONF.NE.'M' .AND.
     &     ((CDCONF.NE.'H'.AND.CDCONF.NE.'S').OR..NOT.LFPART2) ) THEN
        CALL PPFLEV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZPRES,ZPRESH,
     &   ZPRESF,ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
        IF (LDVDIV.AND.CDCONF.EQ.'S') THEN
          DO JH=0,1
            CALL PPFLEV(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,
     &       ZPH(1,1,JH),ZPRESH,ZPRESF,
     &       ILEVBH(1,1,1,JH),LLBELOH(1,1,JH),
     &       LLBELSH(1,1,JH),LLBLOWH(1,JH),LLBLESH(1,JH))
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       2.    POST-PROCESSING.
!              ---------------

!*    2.1   TRADITIONAL FIELDS

      IF ((CDCONF.NE.'H'.AND.CDCONF.NE.'S').OR..NOT.LFPART2) THEN

!*      2.1.1   WINDS :

        IF (LDWIND.OR.LDHVEL) THEN
          ILOLEV=1
          IF (CDCONF.NE.'M') THEN
            CALL PPUV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,LLBELO,LLBLOW,
     &       ZLNPRES,ZPXP,ZPXPD,ZUT0,ZVT0,
     &       ZPPUPP,ZPPVPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPUPP(JL,JLEVP)=ZUT0(JL,ILEVM)
                ZPPVPP(JL,JLEVP)=ZVT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.2    TEMPERATURE :

        IF (LDTEMP.OR.LDTHPW) THEN
          IF (CDCONF.EQ.'B'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'S') THEN
            LL=.TRUE.
            CALL PPT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,1,ILEVB,
     &       ZPRES,ZLNPRES,LLBELO,LLBELS,LLBLOW,LLBLES,LL,
     &       POROG,ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZTT0,ZPPTPP)
          ELSEIF (CDCONF.EQ.'V') THEN
!            Do not use PPT because it contains an implicit definition of
!            the tropopause
            ILOLEV=1
            IHILEV=KOPLEV
            ISLCT=2
            CALL PP2DINT(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &       ZPXP,ZPXPD,ZTT0,ZPPTPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPTPP(JL,JLEVP)=ZTT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.3   SPECIFIC HUMIDITY,CLOUD WATER,CLOUD ICE,CLOUD FRACTION :

        IF (LDSHUM.OR.LDTHPW) THEN
          IF (CDCONF.NE.'M') THEN
            ILOLEV=1
            CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZQT0,
     &       ZPPQPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPQPP(JL,JLEVP)=ZQT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        IF (LDLWAT.OR.LDTHPW) THEN
          IF (CDCONF.NE.'M') THEN
            ILOLEV=1
            CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZLT0,
     &       ZPPLPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPLPP(JL,JLEVP)=ZLT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        IF (LDSNOW.OR.LDTHPW) THEN
          IF (CDCONF.NE.'M') THEN
            ILOLEV=1
            CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZIT0,
     &       ZPPIPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPIPP(JL,JLEVP)=ZIT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        IF (LDCLFR) THEN
          IF (CDCONF.NE.'M') THEN
            ILOLEV=1
            CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZAT0,
     &       ZPPAPP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPAPP(JL,JLEVP)=ZAT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.4    SCALAR VARIABLES :

        DO JVAR = 1 , NFPASS
          IF (LDSCVA(JVAR)) THEN
            IF (CDCONF.NE.'M') THEN
              CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,1,
     &         ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,
     &         ZSVT0(1,0,JVAR),ZPPSVPP(1,1,JVAR))
            ELSE
              DO JLEVP = 1 , KOPLEV
                ILEVM=INT(PXLEV(JLEVP))
                DO JL = KSTART , KEND
                  ZPPSVPP(JL,JLEVP,JVAR)=ZSVT0(JL,ILEVM,JVAR)
                ENDDO
              ENDDO
            ENDIF
          ENDIF
        ENDDO

!*      2.1.5    UPPER AIR PRESSURE :

        IF (LDPRES.AND.CDCONF.NE.'B') THEN
          IF (CDCONF.NE.'M') THEN
            DO JLEVP = 1 , KLEVPRES
              ILEVP=KLVPPRES(JLEVP)
              DO JROF = KSTART , KEND
                ZPPUAP (JROF,ILEVP)=ZPRES(JROF,ILEVP)
              ENDDO
            ENDDO
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPUAP(JL,JLEVP)=ZPRESF(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.6    SURFACE PRESSURE :

        IF ( LDSP ) THEN
          IF (NLOSP.EQ.0) THEN
            DO JROF = KSTART , KEND
              ZPPSP(JROF) = EXP(PSPT0(JROF))
            ENDDO
          ELSEIF (NLOSP.EQ.1) THEN
            DO JROF = KSTART , KEND
              ZPPSP(JROF) = PSPT0(JROF)
            ENDDO
          ELSE
            CALL ABOR1 ('ERROR NLOSP')
          ENDIF
        ENDIF

!*      2.1.7   PRESSURE DEPARTURE :

        IF (LDPDEP) THEN
          IF (CDCONF.NE.'M') THEN
            ILOLEV=1
            CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &       ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,
     &       ZPDT0,ZPPPDEP)
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPPDEP(JL,JLEVP)=ZPDT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.8   TRUE VERTICAL VELOCITY W :

        IF (LDWVEL) THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=1
          IF (CDCONF.NE.'M') THEN
            CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,
     &       ILOLEV,IHILEV,ILEVB,ISLCT,LLBELS,LLBLES,
     &       ZPRES,ZPXP,ZPXPD,ZWWT0,ZPPWVEL)
          ELSE
!            ****** this is an internal configuration *********
!            ****** ZPPWVEL is filled with upper half level values ******* 
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPWVEL(JL,JLEVP)=ZWWT0(JL,ILEVM-1)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

!*      2.1.9   VERTICAL DIVERGENCE : 

        IF (LDVDIV) THEN
          IF (CDCONF.EQ.'S') THEN
            ILOLEV=1
            IHILEV=KOPLEV
            ISLCT=1
            DO JH=0,1
              CALL PP2DINT(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &         IHILEV,ILEVBH(1,1,1,JH),ISLCT,
     &         LLBELSH(1,1,JH),LLBLESH(1,JH),ZPH(1,1,JH),
     &         ZPXP,ZPXPD,ZWWT0,ZPPWVELH(1,1,JH))
            ENDDO
            DO JLEVP=1,KOPLEV
              DO JROF = KSTART, KEND
                ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)
     &           -ZPPWVELH(JROF,JLEVP,0))
              ENDDO
            ENDDO
          ELSEIF (CDCONF.NE.'M') THEN
            CALL ABOR1
     &       ('VERT. DIVERGENCE IS COMPUTABLE ONLY ON ETA LEVELS')
          ELSE
            DO JLEVP = 1 , KOPLEV
              ILEVM=INT(PXLEV(JLEVP))
              DO JL = KSTART , KEND
                ZPPVDIV(JL,JLEVP)=ZVDT0(JL,ILEVM)
              ENDDO
            ENDDO
          ENDIF
        ENDIF

      ELSE
        LLLSCVA=.FALSE.
        DO JVAR = 1 , NFPASS
          IF (LDSCVA(JVAR)) THEN
            LLLSCVA=.TRUE.
          ENDIF
        ENDDO
        IF (LDWIND.OR.LDHVEL.OR.LDTEMP.OR.LDTHPW.OR.
     &   LDPDEP.OR.LDVDIV.OR.LDWVEL.OR.LDSHUM.OR.LDLWAT.OR.LDSNOW.OR.
     &   LDTHPW.OR.LDCLFR.OR.LDPRES.OR.LLLSCVA) THEN
          ZMDTDZSG = -RDTDZ1/RG
          LLHUM=LDSHUM.OR.LDTHPW
          LLWAT=LDLWAT.OR.LDTHPW
          LLICE=LDSNOW.OR.LDTHPW
          CALL APACHE(LLNIVP,NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZTT0,
     &     ZQT0,ZUT0,ZVT0,ZPRESH(1,NFLEVG),PXORO,VAH,VBH,
     &     ZLT0,ZIT0,ZAT0,ZPDT0,ZWWT0,LDPDEP,LDVDIV,LDWVEL,
     &     LLHUM,LLWAT,LLICE,LDCLFR,
     &     ZPPTPP,ZPPQPP,ZPPUPP,ZPPVPP,ZPPSP,POROG,PVAH,
     &     PVBH,ZPPLPP,ZPPIPP,ZPPAPP,ZPPPDEP,ZPPWVELH,
     &     ZPPWVEL,ZPPHI,ZPPHRL,ZDUM,.FALSE.,ZPPUAP,ZPH,
     &     PTSI,PXTSO,PXTSC,PBL,RATM,LDQ,LDSNOWI,LDSNOWO,
     &     ZMDTDZSG)
          IF (LDVDIV) THEN
            DO JLEVP=1,KOPLEV
              DO JROF = KSTART, KEND
                ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)
     &           -ZPPWVELH(JROF,JLEVP,0))
              ENDDO
            ENDDO
          ENDIF
        ENDIF
      ENDIF

!*      2.1.7   GEOPOTENTIAL :

      IF (LDGEOP) THEN
        IF (CDCONF.EQ.'B'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'S') THEN
          ILOLEV=1
          LLEXTR=.TRUE.
          CALL PPGEOP (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     ILEVB,ZPRES,ZLNPRES,
     &     LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,
     &     ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZLNPR,ZALPH,ZTT0,
     &     ZPPHI)
        ELSEIF (CDCONF.EQ.'V') THEN
!          Do not use PPGEOP because it contains an implicit definition of
!          the tropopause
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZGEOPF,ZPPHI)
        ELSEIF (CDCONF.EQ.'M') THEN
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPHI(JL,JLEVP)=ZGEOPF(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.1.8   RELATIVE HUMIDITY :

      IF (LDRHUM) THEN
        ZRHMAX=1.
        ZRHMIN=0.
        IF (CDCONF.NE.'M') THEN
          ILOLEV = 1
          CALL PPRH (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     ILEVB,ZPRES,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,
     &     ZPXP,ZPXPD,ZQT0,ZTT0,
     &     ZPPHRL)
        ELSE
          CALL GPRH (NPROMA,KSTART,KEND,NFLEVG,ZRHMAX,ZRHMIN,
     &     ZQT0(1,1),ZTT0(1,1),ZPRESF,ZES,ZRHF)
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPHRL(JL,JLEVP)=ZRHF(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.1.9   VERTICAL VELOCITY :

      IF (LDVVEL) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV = 1
          CALL PPVVEL (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     ILEVB,ZPRES,LLBELO,LLBLOW,LLBELS,LLBLES,
     &     ZPXP,ZPXPD,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,
     &     ZUT0,ZVT0,ZVIDT0(1,1),ZSPL,ZSPM,
     &     ZPPVVE)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPVVE(JL,JLEVP)=ZPXP(JL,ILEVM,2)*ZVVEL(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.1.10   MSL PRESSURE :

      IF (LDMSLP) THEN
        CALL PPPMER (NPROMA,KSTART,KEND,ZPRESH(1,NFLEVG),POROG,ZTSTAR,
     &   ZT0,ZPPPMER)
      ENDIF

!*    2.2   MODERN DYNAMICAL METEOROLOGY FIELDS

!*      2.2.1   POTENTIAL VORTICITY

      IF (LDPOTV.AND.CDCONF.NE.'V') THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZTOUP,ZPPPOTV)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPPOTV(JL,JLEVP)=ZTOUP(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.2.2   POTENTIAL TEMPERATURE

      IF (LDTETA.AND.CDCONF.NE.'T') THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZTETA,ZPPTETA)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPTETA(JL,JLEVP)=ZTETA(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.2.3   EQUIVALENT POTENTIAL TEMPERATURE

      IF (LDEPTH) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZEPTH,ZPPEPTH)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPEPTH(JL,JLEVP)=ZEPTH(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.2.4   STRETCHING DEFORMATION

      IF (LDSTDF) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZSTDF,ZPPSTDF)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPSTDF(JL,JLEVP)=ZSTDF(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.2.5   SHEARING DEFORMATION

      IF (LDSHDF) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZSHDF,ZPPSHDF)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPSHDF(JL,JLEVP)=ZSHDF(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.2.6   WET POTENTIAL VORTICITY

      IF (LDWEPV) THEN
      ENDIF

!*      2.2.7   TROPOPAUSE FOLDING INDICATOR

      IF (LDFOL) THEN
        ILEVP=1
        ZTROPO=2.E-6 ! THIS IS ANOTHER INTERNAL DEFINITION OF THE TROPOPAUSE !
        CALL PPLTP (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,
     &   ZTOUP(1,1),ZTROPO,.TRUE.,PRCORI,
     &   ZWORK,ZLNWORK,ZFOLDIN)
      ENDIF

!*    2.3   OTHER FIELDS

!*      2.3.1   MOIST IRREVERSIBLE ADIABATIC POTENTIAL TEMPERATURE

      IF (LDTHPW) THEN
        DO JLEVP = 1 , KLEVTHPW
          ILEVP=KLVPTHPW(JLEVP)
          IF (CDCONF.NE.'M') THEN
            CALL PPTHPW (KSTART,KEND,NPROMA,ZPRES(1,ILEVP),
     &       ZPPTPP(1,ILEVP),ZPPQPP(1,ILEVP),
     &       ZPPLPP(1,ILEVP),ZPPIPP(1,ILEVP),
     &       ZPPTHPW(1,ILEVP))
          ELSE
            ILEVM=INT(PXLEV(ILEVP))
            CALL PPTHPW (KSTART,KEND,NPROMA,ZPRESF(1,ILEVM),
     &       ZPPTPP(1,ILEVP),ZPPQPP(1,ILEVP),
     &       ZPPLPP(1,ILEVP),ZPPIPP(1,ILEVP),
     &       ZPPTHPW(1,ILEVP))
          ENDIF
        ENDDO
      ENDIF

!*      2.3.2   WIND VELOCITY

      IF (LDHVEL) THEN
        DO JLEVP = 1 , KLEVHVEL
          ILEVP=KLVPHVEL(JLEVP)
          DO JROF  = KSTART , KEND
            ZPPWIND(JROF,ILEVP)=SQRT (
     &       ZPPUPP(JROF,ILEVP)*ZPPUPP(JROF,ILEVP)
     &       +ZPPVPP(JROF,ILEVP)*ZPPVPP(JROF,ILEVP) )
          ENDDO
        ENDDO
      ENDIF

!*      2.3.3   DIVERGENCE

      IF (LDLDIV) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZVIDT0,ZPPPDIV)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPPDIV(JL,JLEVP)=ZVIDT0(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*      2.3.4   RELATIVE VORTICITY

      IF (LDLVOR) THEN
        IF (CDCONF.NE.'M') THEN
          ILOLEV=1
          IHILEV=KOPLEV
          ISLCT=2
          CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &     IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,
     &     ZPXP,ZPXPD,ZVORT0,ZPPPVOR)
        ELSE
          DO JLEVP = 1 , KOPLEV
            ILEVM=INT(PXLEV(JLEVP))
            DO JL = KSTART , KEND
              ZPPPDIV(JL,JLEVP)=ZVORT0(JL,ILEVM)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*    2.4   FREE-USE FIELDS

! provide vertical post-processing here in pressure with result ZPPUA*
! in general PPQ is used for interpolation in the vertical in pressure

      IF( LLEXTR .AND. NCEXTR.NE.NFLEVG .AND. NVEXTR.NE.0 ) THEN
        CALL ABOR1 ('POS: NCEXTR.NE.NFLEVG not allowed with LFPOS=.T.')
      ENDIF

      IPTR=1
      IF (LDUA01) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO       
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA01)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA02) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA02)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA03) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA03)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA04) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA04)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA05) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA05)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA06) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA06)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA07) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA07)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA08) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA08)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA09) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA09)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA10) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA10)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA11) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA11)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA12) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA12)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA13) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA13)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA14) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA14)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA15) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA15)
        IPTR=IPTR+1
      ENDIF
      IF (LDUA16) THEN
        ILOLEV=1
        DO JLEV = 1 , NCEXTR
          DO JROF = KSTART , KEND
            ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
          ENDDO
        ENDDO
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,
     &            ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,
     &            ZPPUA16)
        IPTR=IPTR+1
      ENDIF
      IF (LDSU1.OR.LDSU2.OR.LDSU3.OR.LDSU4.OR.LDSU5) THEN
        IF( LECMWF ) THEN

        ELSE
          IPOL=6
          IPOL2=4
          CALL POAERO (ZGEOPF(1,1),ZTT0(1,1),ZUT0(1,1),ZVT0(1,1),
     &                 ZSU04,ZSU05,ZSU01,ZSU02,ZSU03,ZPRESF,
     &                 NPROMA,KSTART,KEND,NFLEVG,IPOL,IPOL2)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
!*       3.     STORE POST-PROCESSED FIELDS.
!               ----------------------------

      IF (LDWIND) THEN 
        DO JLEVP = 1 , KLEVWIND
          DO JROF  = KSTART , KEND
            PUPP(JROF,JLEVP) = ZPPUPP(JROF,KLVPWIND(JLEVP)) / PGM(JROF)
            PVPP(JROF,JLEVP) = ZPPVPP(JROF,KLVPWIND(JLEVP)) / PGM(JROF)
          ENDDO
        ENDDO
      ENDIF

      IF (LDTEMP) THEN
        DO JLEVP = 1 , KLEVTEMP
          DO JROF  = KSTART , KEND
            PTPP(JROF,JLEVP) = ZPPTPP(JROF,KLVPTEMP(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDGEOP) THEN
        DO JLEVP = 1 , KLEVGEOP
          DO JROF  = KSTART , KEND
            PHI(JROF,JLEVP)  = ZPPHI(JROF,KLVPGEOP(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDSHUM) THEN
        DO JLEVP = 1 , KLEVSHUM
          DO JROF  = KSTART , KEND
            PQPP(JROF,JLEVP) = ZPPQPP(JROF,KLVPSHUM(JLEVP))
          ENDDO
        ENDDO
      ENDIF
       
      IF (LDLWAT) THEN
        DO JLEVP = 1 , KLEVLWAT
          DO JROF  = KSTART , KEND
            PLPP(JROF,JLEVP) = ZPPLPP(JROF,KLVPLWAT(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDSNOW) THEN
        DO JLEVP = 1 , KLEVSNOW
          DO JROF  = KSTART , KEND
            PIPP(JROF,JLEVP) = ZPPIPP(JROF,KLVPSNOW(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDCLFR) THEN
        DO JLEVP = 1 , KLEVCLFR
          DO JROF  = KSTART , KEND
            PAPP(JROF,JLEVP) = ZPPAPP(JROF,KLVPCLFR(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDRHUM) THEN
        DO JLEVP = 1 , KLEVRHUM
          DO JROF  = KSTART , KEND
            PHRL(JROF,JLEVP) = ZPPHRL(JROF,KLVPRHUM(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDVVEL) THEN
        DO JLEVP = 1 , KLEVVVEL
          DO JROF  = KSTART , KEND
            PVVE(JROF,JLEVP) = ZPPVVE(JROF,KLVPVVEL(JLEVP))
          ENDDO
        ENDDO
      ENDIF

      IF (LDMSLP) THEN
        DO JROF = KSTART , KEND
          PSPPP(JROF) = ZPPPMER(JROF)
        ENDDO
      ENDIF

      DO JVAR = 1 , NFPASS
        IF (LDSCVA(JVAR)) THEN
          DO JLEVP = 1 , KLEVSCVA(JVAR)
            DO JROF  = KSTART , KEND
              PSVPP(JROF,JLEVP,JVAR) =
     &         ZPPSVPP(JROF,KLVPSCVA(JLEVP,JVAR),JVAR)
            ENDDO
          ENDDO
        ENDIF
      ENDDO    

      DO JLEVP = 1 , KLEVPOTV
        DO JROF  = KSTART , KEND
          PPOTV(JROF,JLEVP) = ZPPPOTV(JROF,KLVPPOTV(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP= 1 , KLEVTETA
        DO JROF = KSTART , KEND
          PTETA(JROF,JLEVP) = ZPPTETA(JROF,KLVPTETA(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP= 1 , KLEVEPTH
        DO JROF = KSTART , KEND
          PEPTH(JROF,JLEVP) = ZPPEPTH(JROF,KLVPEPTH(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVSTDF
        DO JROF  = KSTART , KEND
          PSTDF(JROF,JLEVP) =
     &          ZPPSTDF(JROF,KLVPSTDF(JLEVP))/(PGM(JROF)**2)
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVSHDF
        DO JROF  = KSTART , KEND
          PSHDF(JROF,JLEVP) =
     &          ZPPSHDF(JROF,KLVPSHDF(JLEVP))/(PGM(JROF)**2)
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVWEPV
        DO JROF  = KSTART , KEND
          PWEPV(JROF,JLEVP) = ZPPWEPV(JROF,KLVPWEPV(JLEVP))
        ENDDO
      ENDDO
      IF (LDFOL) THEN
        DO JROF = KSTART , KEND
          PFOL(JROF) = ZFOLDIN(JROF)
        ENDDO
      ENDIF
      DO JLEVP = 1 , KLEVTHPW
        DO JROF  = KSTART , KEND
          PTHPW(JROF,JLEVP) = ZPPTHPW(JROF,KLVPTHPW(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVHVEL
        DO JROF  = KSTART , KEND
          PWIND(JROF,JLEVP) = ZPPWIND(JROF,KLVPHVEL(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVDIVE
        DO JROF  = KSTART , KEND
          PPDIV(JROF,JLEVP) =
     &          ZPPPDIV(JROF,KLVPDIVE(JLEVP))/(PGM(JROF)**2)
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVVORT
        DO JROF  = KSTART , KEND
          PPVOR(JROF,JLEVP) =
     &          ZPPPVOR(JROF,KLVPVORT(JLEVP))/(PGM(JROF)**2)
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVPRES
        DO JROF  = KSTART , KEND
          PUAP (JROF,JLEVP) = ZPPUAP (JROF,KLVPPRES(JLEVP))
        ENDDO
      ENDDO
      IF( LDUA01 ) THEN
        DO JLEVP = 1 , KLEVUA01
          DO JROF  = KSTART , KEND
            PUA01(JROF,JLEVP) = ZPPUA01(JROF,KLVPUA01(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA02 ) THEN
        DO JLEVP = 1 , KLEVUA02
          DO JROF  = KSTART , KEND
            PUA02(JROF,JLEVP) = ZPPUA02(JROF,KLVPUA02(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA03 ) THEN
        DO JLEVP = 1 , KLEVUA03
          DO JROF  = KSTART , KEND
            PUA03(JROF,JLEVP) = ZPPUA03(JROF,KLVPUA03(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA04 ) THEN
        DO JLEVP = 1 , KLEVUA04
          DO JROF  = KSTART , KEND
            PUA04(JROF,JLEVP) = ZPPUA04(JROF,KLVPUA04(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA05 ) THEN
        DO JLEVP = 1 , KLEVUA05
          DO JROF  = KSTART , KEND
            PUA05(JROF,JLEVP) = ZPPUA05(JROF,KLVPUA05(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA06 ) THEN
        DO JLEVP = 1 , KLEVUA06
          DO JROF  = KSTART , KEND
            PUA06(JROF,JLEVP) = ZPPUA06(JROF,KLVPUA06(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA07 ) THEN
        DO JLEVP = 1 , KLEVUA07
          DO JROF  = KSTART , KEND
            PUA07(JROF,JLEVP) = ZPPUA07(JROF,KLVPUA07(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA08 ) THEN
        DO JLEVP = 1 , KLEVUA08
          DO JROF  = KSTART , KEND
            PUA08(JROF,JLEVP) = ZPPUA08(JROF,KLVPUA08(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA09 ) THEN
        DO JLEVP = 1 , KLEVUA09
          DO JROF  = KSTART , KEND
            PUA09(JROF,JLEVP) = ZPPUA09(JROF,KLVPUA09(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA10 ) THEN
        DO JLEVP = 1 , KLEVUA10
          DO JROF  = KSTART , KEND
            PUA10(JROF,JLEVP) = ZPPUA10(JROF,KLVPUA10(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA11 ) THEN
        DO JLEVP = 1 , KLEVUA11
          DO JROF  = KSTART , KEND
            PUA11(JROF,JLEVP) = ZPPUA11(JROF,KLVPUA11(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA12 ) THEN
        DO JLEVP = 1 , KLEVUA12
          DO JROF  = KSTART , KEND
            PUA12(JROF,JLEVP) = ZPPUA12(JROF,KLVPUA12(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA13 ) THEN
        DO JLEVP = 1 , KLEVUA13
          DO JROF  = KSTART , KEND
            PUA13(JROF,JLEVP) = ZPPUA13(JROF,KLVPUA13(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA14 ) THEN
        DO JLEVP = 1 , KLEVUA14
          DO JROF  = KSTART , KEND
            PUA14(JROF,JLEVP) = ZPPUA14(JROF,KLVPUA14(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA15 ) THEN
        DO JLEVP = 1 , KLEVUA15
          DO JROF  = KSTART , KEND
            PUA15(JROF,JLEVP) = ZPPUA15(JROF,KLVPUA15(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      IF( LDUA16 ) THEN
        DO JLEVP = 1 , KLEVUA16
          DO JROF  = KSTART , KEND
            PUA16(JROF,JLEVP) = ZPPUA16(JROF,KLVPUA16(JLEVP))
          ENDDO
        ENDDO
      ENDIF
      DO JLEVP = 1 , KLEVPDEP
        DO JROF  = KSTART , KEND
          PPDEP(JROF,JLEVP) = ZPPPDEP(JROF,KLVPPDEP(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVVDIV
        DO JROF  = KSTART , KEND
          PVDIV(JROF,JLEVP) = ZPPVDIV(JROF,KLVPVDIV(JLEVP))
        ENDDO
      ENDDO
      DO JLEVP = 1 , KLEVWVEL
        DO JROF  = KSTART , KEND
          PWVEL(JROF,JLEVP) = ZPPWVEL(JROF,KLVPWVEL(JLEVP))
        ENDDO
      ENDDO

      IF (LDSU1) THEN
        DO JROF = KSTART , KEND
          PSU01(JROF) = ZSU01(JROF) / PGM(JROF)
        ENDDO
      ENDIF
      IF (LDSU2) THEN
        DO JROF = KSTART , KEND
          PSU02(JROF) = ZSU02(JROF) / PGM(JROF)
        ENDDO
      ENDIF
      IF (LDSU3) THEN
        DO JROF = KSTART , KEND
          PSU03(JROF) = ZSU03(JROF)
        ENDDO
      ENDIF
      IF (LDSU4) THEN
        DO JROF = KSTART , KEND
          PSU04(JROF) = ZSU04(JROF)
        ENDDO
      ENDIF
      IF (LDSU5) THEN
        DO JROF = KSTART , KEND
          PSU05(JROF) = ZSU05(JROF)
        ENDDO
      ENDIF
      IF (LDSP) THEN
        IF (NLOSP.EQ.1) THEN
          DO JROF = KSTART , KEND
            PSP(JROF) = ZPPSP(JROF)
          ENDDO
        ELSE
          DO JROF = KSTART , KEND
            PSP(JROF) = LOG(ZPPSP(JROF))
          ENDDO
        ENDIF
      ENDIF
      IF( LLEXTUA ) THEN
        DEALLOCATE(ZEXTRA)
      ENDIF
      IF (LDWWS) THEN
        DO JROF = KSTART , KEND
          PWWS(JROF) = ZWWT0(JROF,NFLEVG)
        ENDDO
      ENDIF

      IF( LDUA01 ) DEALLOCATE(ZPPUA01)
      IF( LDUA02 ) DEALLOCATE(ZPPUA02)
      IF( LDUA03 ) DEALLOCATE(ZPPUA03)
      IF( LDUA04 ) DEALLOCATE(ZPPUA04)
      IF( LDUA05 ) DEALLOCATE(ZPPUA05)
      IF( LDUA06 ) DEALLOCATE(ZPPUA06)
      IF( LDUA07 ) DEALLOCATE(ZPPUA07)
      IF( LDUA08 ) DEALLOCATE(ZPPUA08)
      IF( LDUA09 ) DEALLOCATE(ZPPUA09)
      IF( LDUA10 ) DEALLOCATE(ZPPUA10)
      IF( LDUA11 ) DEALLOCATE(ZPPUA11)
      IF( LDUA12 ) DEALLOCATE(ZPPUA12)
      IF( LDUA13 ) DEALLOCATE(ZPPUA13)
      IF( LDUA14 ) DEALLOCATE(ZPPUA14)
      IF( LDUA15 ) DEALLOCATE(ZPPUA15)
      IF( LDUA16 ) DEALLOCATE(ZPPUA16)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE POS
