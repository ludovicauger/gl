SUBROUTINE POS(CDCONF,KSTART,KEND,PXLEV,KOPLEV,KXPLEV,&
 &PBL,LDQ,LDSNOWI,LDSNOWO,PVAH,PVBH,KFPLEV,PXORO,PTSI,PXTSO,PXTSC,&
 &LDSP  ,LDLNSP,LDMSLP,LDFOL ,LDSU1 ,LDSU2 ,LDSU3 ,LDSU4 ,LDSU5 ,&
 &LDWWS ,LDWIND,LDTEMP,LDGEOP,LDVVEL,LDSHUM,LDRHUM,LDSCVA,LDLWAT,&
 &LDSNOW,LDCLFR,LDO3  ,LDTHPW,LDTETA,LDEPTH,LDSTDF,LDSHDF,LDPOTV,&
 &LDWEPV,LDPRES,LDUA01,LDUA02,LDUA03,LDUA04,LDUA05,LDUA06,LDUA07,&
 &LDUA08,LDUA09,LDUA10,LDUA11,LDUA12,LDUA13,LDUA14,LDUA15,LDUA16,&
 &LDPDEP,LDVDIV,LDWVEL,LDLDIV,LDLVOR,LDHVEL,&
 &LDMG  ,&
 &PUT0  ,PUT0L ,PVIDT0,PVT0  ,PVT0L ,PVORT0,PTT0  ,PTT0L ,&
 &PTT0M ,PQT0  ,PQT0L ,PQT0M ,PLT0  ,PLT0L ,PLT0M ,PIT0  ,&
 &PIT0L ,PIT0M ,PSPT0 ,PSPT0L,PSPT0M,PSVT0 ,PAT0  ,PO3T0 ,PSPD0 ,&
 &PSVD0 ,PEVT0 ,POROG ,PRCORI,PGM   ,POROGL,POROGM,&
 &KLEVWIND,KLEVTEMP,KLEVGEOP,KLEVVVEL,KLEVSHUM,KLEVRHUM,KLEVSCVA,&
 &KLEVLWAT,KLEVSNOW,KLEVCLFR,KLEVO3MX,KLEVTHPW,KLEVTETA,KLEVEPTH,KLEVSTDF,&
 &KLEVSHDF,KLEVPOTV,KLEVWEPV,KLEVPRES,KLEVUA01,KLEVUA02,KLEVUA03,&
 &KLEVUA04,KLEVUA05,KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,KLEVUA10,&
 &KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,KLEVUA16,KLEVPDEP,&
 &KLEVVDIV,KLEVWVEL,KLEVDIVE,KLEVVORT,KLEVHVEL,&
 &KLEVMG  ,&
 &KLVPWIND,KLVPTEMP,KLVPGEOP,KLVPVVEL,KLVPSHUM,KLVPRHUM,KLVPSCVA,&
 &KLVPLWAT,KLVPSNOW,KLVPCLFR,KLVPO3MX,KLVPTHPW,KLVPTETA,KLVPEPTH,KLVPSTDF,&
 &KLVPSHDF,KLVPPOTV,KLVPWEPV,KLVPPRES,KLVPUA01,KLVPUA02,KLVPUA03,&
 &KLVPUA04,KLVPUA05,KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,KLVPUA10,&
 &KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,KLVPUA16,KLVPPDEP,&
 &KLVPVDIV,KLVPWVEL,KLVPDIVE,KLVPVORT,KLVPHVEL,&
 &KLVPMG  ,&
 &PSP  ,PLNSP,PSPPP,PFOL ,PSU01,PSU02,PSU03,PSU04,PSU05,PWWS ,&
 &PUPP ,PVPP ,PTPP ,PHI  ,PVVE ,PQPP ,PHRL ,PSVPP,PLPP ,PIPP ,&
 &PAPP ,PO3PP,PTHPW,PTETA,PEPTH,PSTDF,PSHDF,PPOTV,PWEPV,PUAP ,PUA01,&
 &PUA02,PUA03,PUA04,PUA05,PUA06,PUA07,PUA08,PUA09,PUA10,PUA11,&
 &PUA12,PUA13,PUA14,PUA15,PUA16,PPDEP,PVDIV,PWVEL,PPDIV,PPVOR,&
 &PWIND,&
 &PMG,&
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
!        LDLNSP    : .TRUE. if pp of log. surface pressure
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
!        LDMG      : .TRUE. if pp of Montgomery geopotential
!        LDVVEL    : .TRUE. if pp of vertical velocity omega
!        LDSHUM    : .TRUE. if pp of specific humidity
!        LDRHUM    : .TRUE. if pp of relative humidity
!        LDSCVA    : .TRUE. if pp of passive scalar
!        LDLWAT    : .TRUE. if pp of liquid water
!        LDSNOW    : .TRUE. if pp of snow
!        LDCLFR    : .TRUE. if pp of cloud fraction
!        LDO3      : .TRUE. if pp of ozone mixing ratio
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
!   --  output fields vertical dimensionning and level pointers ---
!        KLEVWIND, KLVPWIND :  wind
!        KLEVTEMP, KLVPTEMP :  temperature
!        KLEVGEOP, KLVPGEOP :  geopotential
!        KLEVMG  , KLVPMG   :  Montgomery geopotential
!        KLEVVVEL, KLVPVVEL :  vertical velocity omega
!        KLEVSHUM, KLVPSHUM :  specific humidity
!        KLEVRHUM, KLVPRHUM :  relative humidity
!        KLEVSCVA, KLVPSCVA :  passive scalar
!        KLEVLWAT, KLVPLWAT :  liquid water
!        KLEVSNOW, KLVPSNOW :  snow
!        KLEVCLFR, KLVPCLFR :  cloud fraction
!        KLEVO3MX, KLVPO3MX :  ozone mixing ratio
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
!        PMG       : Montgomery geopotential
!        PHRL      : relative humidity
!        PVVE      : vertical velocity omega
!        PSVPP     : passiv scalars
!        PSPPP     : msl pressure
!        PLPP      : liquid water
!        PIPP      : snow
!        PAPP      : cloud fraction
!        PO3PP     : ozone mixing ratio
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
!        PLNSP     : log. surface pressure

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
!        R. El Khatib : 97-06-02  3 NH fields
!        R. El Khatib : 97-12-23 ZEVT0 ,LRUBC in GPCTY
!        R. El Khatib : 98_12-10 cleanup liquid water & ice
!        D.Dent       : 99-05-06 Support for log surface pressure 
!        R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps), LFPRH100
!        K. YESSAD    : 99-11-15 Add dummy "zpsdvbc" in "gpcty".
!        R. El Khatib : 99-12-09 Vertical velocity at the bottom of the 
!                   atmosphere computed from the wind at the lowest full level
!        D. Dent      : 00-04-12 Computation of Montgomery geopotential
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPPM     ,LVOR     ,&
           &LUVDER   ,LGPQ     ,LGPL     ,LGPI     ,LGPA     ,LGPO3    ,&
           &LSPQ     ,LSPL     ,LSPI     ,LSPA     ,LSPO3
USE YOMCT0   , ONLY : LFPART2  ,LNHDYN   ,LSPRT
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : SITLAF   ,SIDPHI   ,NLOSP
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCST   , ONLY : RG       ,RATM     ,RD       ,RV       ,&
           &RCPD     ,RKAPPA
USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP
USE YOMDPHY  , ONLY : NVEXTR   ,NCEXTR
USE YOMFPC   , ONLY : LFPRUBC  ,LFPLOSP  ,LFPRH100

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KFPLEV
INTEGER_M :: KLEVCLFR
INTEGER_M :: KLEVO3MX
INTEGER_M :: KLEVDIVE
INTEGER_M :: KLEVEPTH
INTEGER_M :: KLEVGEOP
INTEGER_M :: KLEVMG  
INTEGER_M :: KLEVHVEL
INTEGER_M :: KLEVLWAT
INTEGER_M :: KLEVPDEP
INTEGER_M :: KLEVPOTV
INTEGER_M :: KLEVPRES
INTEGER_M :: KLEVRHUM
INTEGER_M :: KLEVSHDF
INTEGER_M :: KLEVSHUM
INTEGER_M :: KLEVSNOW
INTEGER_M :: KLEVSTDF
INTEGER_M :: KLEVTEMP
INTEGER_M :: KLEVTETA
INTEGER_M :: KLEVTHPW
INTEGER_M :: KLEVUA01
INTEGER_M :: KLEVUA02
INTEGER_M :: KLEVUA03
INTEGER_M :: KLEVUA04
INTEGER_M :: KLEVUA05
INTEGER_M :: KLEVUA06
INTEGER_M :: KLEVUA07
INTEGER_M :: KLEVUA08
INTEGER_M :: KLEVUA09
INTEGER_M :: KLEVUA10
INTEGER_M :: KLEVUA11
INTEGER_M :: KLEVUA12
INTEGER_M :: KLEVUA13
INTEGER_M :: KLEVUA14
INTEGER_M :: KLEVUA15
INTEGER_M :: KLEVUA16
INTEGER_M :: KLEVVDIV
INTEGER_M :: KLEVVORT
INTEGER_M :: KLEVVVEL
INTEGER_M :: KLEVWEPV
INTEGER_M :: KLEVWIND
INTEGER_M :: KLEVWVEL
INTEGER_M :: KOPLEV
INTEGER_M :: KSTART
INTEGER_M :: KXPLEV

!     DUMMY LOGICAL SCALARS
LOGICAL LDCLFR
LOGICAL LDO3
LOGICAL LDEPTH
LOGICAL LDFOL
LOGICAL LDGEOP
LOGICAL LDMG  
LOGICAL LDHVEL
LOGICAL LDLDIV
LOGICAL LDLNSP
LOGICAL LDLVOR
LOGICAL LDLWAT
LOGICAL LDMSLP
LOGICAL LDPDEP
LOGICAL LDPOTV
LOGICAL LDPRES
LOGICAL LDQ
LOGICAL LDRHUM
LOGICAL LDSHDF
LOGICAL LDSHUM
LOGICAL LDSNOW
LOGICAL LDSNOWI
LOGICAL LDSNOWO
LOGICAL LDSP
LOGICAL LDSTDF
LOGICAL LDSU1
LOGICAL LDSU2
LOGICAL LDSU3
LOGICAL LDSU4
LOGICAL LDSU5
LOGICAL LDTEMP
LOGICAL LDTETA
LOGICAL LDTHPW
LOGICAL LDUA01
LOGICAL LDUA02
LOGICAL LDUA03
LOGICAL LDUA04
LOGICAL LDUA05
LOGICAL LDUA06
LOGICAL LDUA07
LOGICAL LDUA08
LOGICAL LDUA09
LOGICAL LDUA10
LOGICAL LDUA11
LOGICAL LDUA12
LOGICAL LDUA13
LOGICAL LDUA14
LOGICAL LDUA15
LOGICAL LDUA16
LOGICAL LDVDIV
LOGICAL LDVVEL
LOGICAL LDWEPV
LOGICAL LDWIND
LOGICAL LDWVEL
LOGICAL LDWWS

!     DUMMY REAL SCALARS
REAL_B :: PBL


CHARACTER*1 CDCONF


!     ==== CONTROL VARIABLES  ===

LOGICAL LDSCVA(NFPASS)
REAL_B ::    PXLEV(KOPLEV)
INTEGER_M :: KLEVSCVA(NFPASS)
REAL_B ::    PVAH(0:KFPLEV), PVBH(0:KFPLEV)

INTEGER_M :: KLVPWIND(KLEVWIND), KLVPTEMP(KLEVTEMP), KLVPGEOP(KLEVGEOP)
INTEGER_M :: KLVPMG  (KLEVMG)
INTEGER_M :: KLVPVVEL(KLEVVVEL), KLVPSHUM(KLEVSHUM), KLVPRHUM(KLEVRHUM)
INTEGER_M :: KLVPSCVA(KXPLEV,NFPASS)
INTEGER_M :: KLVPLWAT(KLEVLWAT), KLVPSNOW(KLEVSNOW), KLVPCLFR(KLEVCLFR)
INTEGER_M :: KLVPTHPW(KLEVTHPW), KLVPTETA(KLEVTETA), KLVPEPTH(KLEVEPTH)
INTEGER_M :: KLVPSTDF(KLEVSTDF), KLVPSHDF(KLEVSHDF), KLVPPOTV(KLEVPOTV)
INTEGER_M :: KLVPWEPV(KLEVWEPV), KLVPPRES(KLEVPRES), KLVPUA01(KLEVUA01)
INTEGER_M :: KLVPUA02(KLEVUA02), KLVPUA03(KLEVUA03), KLVPUA04(KLEVUA04)
INTEGER_M :: KLVPUA05(KLEVUA05), KLVPUA06(KLEVUA06), KLVPUA07(KLEVUA07)
INTEGER_M :: KLVPUA08(KLEVUA08), KLVPUA09(KLEVUA09), KLVPUA10(KLEVUA10)
INTEGER_M :: KLVPUA11(KLEVUA11), KLVPUA12(KLEVUA12), KLVPUA13(KLEVUA13)
INTEGER_M :: KLVPUA14(KLEVUA14), KLVPUA15(KLEVUA15), KLVPUA16(KLEVUA16)
INTEGER_M :: KLVPPDEP(KLEVPDEP), KLVPVDIV(KLEVVDIV), KLVPWVEL(KLEVWVEL)
INTEGER_M :: KLVPDIVE(KLEVDIVE), KLVPVORT(KLEVVORT), KLVPHVEL(KLEVHVEL)
INTEGER_M :: KLVPO3MX(KLEVO3MX)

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
REAL_B :: PXORO(NPROMA), PXTSO (NPROMA), PXTSC(NPROMA)
REAL_B :: PTSI (NPROMA), PEVT0 (NPROMA)

REAL_B ::    PEXTRA(NPROMA,NCEXTR,NVEXTR)

!     ==== POST-PROCESSED FIELDS ===

REAL_B ::    PUPP (NPROMA,KLEVWIND),   PVPP (NPROMA,KLEVWIND)
REAL_B ::    PTPP (NPROMA,KLEVTEMP),   PQPP (NPROMA,KLEVSHUM)
REAL_B ::    PHI  (NPROMA,KLEVGEOP),   PHRL (NPROMA,KLEVRHUM)
REAL_B ::    PMG  (NPROMA,KLEVMG)
REAL_B ::    PVVE (NPROMA,KLEVVVEL),   PSVPP(NPROMA,KXPLEV,NFPASS)
REAL_B ::    PLPP (NPROMA,KLEVLWAT),   PTHPW(NPROMA,KLEVTHPW)
REAL_B ::    PIPP (NPROMA,KLEVSNOW),   PAPP (NPROMA,KLEVCLFR)
REAL_B ::    PWIND(NPROMA,KLEVHVEL),   PTETA(NPROMA,KLEVTETA)
REAL_B ::    PEPTH(NPROMA,KLEVEPTH),   PSTDF(NPROMA,KLEVSTDF)
REAL_B ::    PSHDF(NPROMA,KLEVSHDF),   PPOTV(NPROMA,KLEVPOTV)
REAL_B ::    PWEPV(NPROMA,KLEVWEPV),   PUAP (NPROMA,KLEVPRES)
REAL_B ::    PUA01(NPROMA,KLEVUA01),   PUA02(NPROMA,KLEVUA02)
REAL_B ::    PUA03(NPROMA,KLEVUA03),   PUA04(NPROMA,KLEVUA04)
REAL_B ::    PUA05(NPROMA,KLEVUA05),   PUA06(NPROMA,KLEVUA06)
REAL_B ::    PUA07(NPROMA,KLEVUA07),   PUA08(NPROMA,KLEVUA08)
REAL_B ::    PUA09(NPROMA,KLEVUA09),   PUA10(NPROMA,KLEVUA10)
REAL_B ::    PUA11(NPROMA,KLEVUA11),   PUA12(NPROMA,KLEVUA12)
REAL_B ::    PUA13(NPROMA,KLEVUA13),   PUA14(NPROMA,KLEVUA14)
REAL_B ::    PUA15(NPROMA,KLEVUA15),   PUA16(NPROMA,KLEVUA16)
REAL_B ::    PPDIV(NPROMA,KLEVDIVE),   PPVOR(NPROMA,KLEVVORT)
REAL_B ::    PPDEP(NPROMA,KLEVPDEP),   PVDIV(NPROMA,KLEVVDIV)
REAL_B ::    PWVEL(NPROMA,KLEVWVEL),   PO3PP(NPROMA,KLEVO3MX)

REAL_B ::    PSPPP(NPROMA)         ,   PFOL (NPROMA)
REAL_B ::    PSU01(NPROMA)         ,   PSU02(NPROMA)
REAL_B ::    PSU03(NPROMA)         ,   PSU04(NPROMA)
REAL_B ::    PSU05(NPROMA)         ,   PSP  (NPROMA)
REAL_B ::    PWWS (NPROMA)         ,   PLNSP(NPROMA)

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
REAL_B ::    ZGEOP (NPROMA,KOPLEV)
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
!     ZSTDF : stretching deformation
!     ZSHDF : shearing deformation

REAL_B ::    ZTOUP(NPROMA,0:NFLEVG),   ZTETA(NPROMA,0:NFLEVG)
REAL_B ::    ZSTDF(NPROMA,0:NFLEVG),   ZSHDF(NPROMA,0:NFLEVG)
REAL_B ::    ZEPTH(NPROMA,0:NFLEVG)

REAL_B ::    ZKAP0(NPROMA,NFLEVG),     ZVDT0(NPROMA,NFLEVG)
REAL_B ::    ZR0  (NPROMA,NFLEVG),     ZCP0 (NPROMA,NFLEVG)

!     ==== LOCAL POST-PROCESSED FIELDS  ===

REAL_B ::    ZPPUPP (NPROMA,KOPLEV),   ZPPVPP (NPROMA,KOPLEV)
REAL_B ::    ZPPTPP (NPROMA,KOPLEV),   ZPPQPP (NPROMA,KOPLEV)
REAL_B ::    ZPPHI  (NPROMA,KOPLEV),   ZPPHRL (NPROMA,KOPLEV)
REAL_B ::    ZPMG   (NPROMA,KOPLEV)
REAL_B ::    ZPPVVE (NPROMA,KOPLEV),   ZPPSVPP(NPROMA,KOPLEV,NFPASS)
REAL_B ::    ZPPLPP (NPROMA,KOPLEV),   ZPPTHPW(NPROMA,KOPLEV)
REAL_B ::    ZPPIPP (NPROMA,KOPLEV),   ZPPAPP (NPROMA,KOPLEV)
REAL_B ::    ZPPPDEP(NPROMA,KOPLEV),   ZPPVDIV(NPROMA,KOPLEV)
REAL_B ::    ZPPWIND(NPROMA,KOPLEV),   ZPPTETA(NPROMA,KOPLEV)
REAL_B ::    ZPPEPTH(NPROMA,KOPLEV),   ZPPSTDF(NPROMA,KOPLEV)
REAL_B ::    ZPPSHDF(NPROMA,KOPLEV),   ZPPPOTV(NPROMA,KOPLEV)
REAL_B ::    ZPPWEPV(NPROMA,KOPLEV),   ZPPUAP (NPROMA,KOPLEV)
REAL_B ::    ZPPPDIV(NPROMA,KOPLEV),   ZPPPVOR(NPROMA,KOPLEV)
REAL_B ::    ZPPWVEL(NPROMA,KOPLEV),   ZPPO3PP(NPROMA,KOPLEV)

REAL_B,ALLOCATABLE :: ZPPUA01(:,:), ZPPUA02(:,:), ZPPUA03(:,:)
REAL_B,ALLOCATABLE :: ZPPUA04(:,:), ZPPUA05(:,:), ZPPUA06(:,:)
REAL_B,ALLOCATABLE :: ZPPUA07(:,:), ZPPUA08(:,:), ZPPUA09(:,:)
REAL_B,ALLOCATABLE :: ZPPUA10(:,:), ZPPUA11(:,:), ZPPUA12(:,:)
REAL_B,ALLOCATABLE :: ZPPUA13(:,:), ZPPUA14(:,:), ZPPUA15(:,:)
REAL_B,ALLOCATABLE :: ZPPUA16(:,:)
REAL_B,ALLOCATABLE :: ZEXTRA(:,:)

REAL_B ::    ZPPPMER(NPROMA),          ZFOLDIN(NPROMA)
REAL_B ::    ZSU01  (NPROMA),          ZSU02  (NPROMA)
REAL_B ::    ZSU03  (NPROMA),          ZSU04  (NPROMA)
REAL_B ::    ZSU05  (NPROMA),          ZPPSP  (NPROMA)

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

!     LOCAL INTEGER SCALARS
INTEGER_M :: IHILEV, ILEVM, ILEVP, ILOLEV, IPOL, IPOL2,&
             &IPTR, ISLCT, JH, JL, JLEV, JLEVP, JROF, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL, LLAERO, LLDIV0, LLEXTLI, LLEXTR, LLEXTUA,&
           &LLHUM, LLICE, LLLSCVA, LLNIVP, LLTDER, LLUVDER, &
           &LLVOR0, LLWAT

!     LOCAL REAL SCALARS
REAL_B :: Z1SRG, ZDUM, ZLNPLEV, ZMDTDZSG, ZRHMAX, ZRHMIN, ZTROPO

!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ---------------

!*    1.1  ARRAYS INITIALIZATIONS. DON'T DO DERIVATIVES IF THEY ARE
!*         NOT NEEDED BECAUSE THEY MIGHT NOT BE ALLOCATED.

LLTDER = LDFOL  .OR. LDPOTV .OR. LDTETA .OR. LDEPTH .OR.&
         &LDVDIV .OR. LDWVEL .OR. LDWWS  .OR.&
         &CDCONF == 'V' .OR. CDCONF == 'T'
LLUVDER= LDSTDF .OR. LDSHDF
LLDIV0 = LDLDIV .OR. LDSTDF .OR. LDSHDF .OR. LDVVEL .OR. LDWVEL .OR. LDVDIV
LLVOR0 = LDLVOR .OR. LLTDER .OR. LDSTDF .OR. LDSHDF
LLEXTUA = LDUA01.OR.LDUA02.OR.LDUA03.OR.LDUA04.OR.LDUA05.OR.&
          &LDUA06.OR.LDUA07.OR.LDUA08.OR.LDUA09.OR.LDUA10.OR.&
          &LDUA11.OR.LDUA12.OR.LDUA13.OR.LDUA14.OR.LDUA15.OR.&
          &LDUA16

LLAERO = LDSU1.OR.LDSU2.OR.LDSU3.OR.LDSU4.OR.LDSU5

IF (LLUVDER .AND. .NOT.LUVDER) THEN
  CALL ABOR1 ('POS INTERNAL ERROR ON LUVDER')
ENDIF
IF (LLVOR0.AND. .NOT.LVOR) THEN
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
      ZQT0(JROF,JLEV) = _ZERO_
    ENDIF
    IF (LDVDIV .OR. LDWVEL .OR. LDWWS) THEN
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
    IF (LDPDEP) THEN
      IF (LNHDYN) THEN
        ZPDT0(JROF,JLEV) = PSPD0(JROF,JLEV) * SITLAF(JLEV)
      ELSE
        ZPDT0(JROF,JLEV) = _ZERO_
      ENDIF
    ENDIF
  ENDDO
ENDDO

DO JROF = KSTART , KEND
  ZOROGL(JROF)=POROGL(JROF) * PGM(JROF)
  ZOROGM(JROF)=POROGM(JROF) * PGM(JROF)
ENDDO


!*      1.2.1a  PRELIMINAR COMPUTATION OF Cp, R AND R/Cp FROM Q

IF (LDGEOP .OR. LDMG .OR. CDCONF == 'H' .OR. LLTDER .OR.&
           &LLAERO .OR. LDTEMP .OR. LDTHPW) THEN
  CALL GPRCP (NPROMA,KSTART,KEND,NFLEVG,&
   &ZQT0(1,1),ZIT0(1,1),ZLT0(1,1),ZCP0,ZR0,ZKAP0)
ENDIF


!*      1.2.1b  PRELIMINAR COMPUTATION OF RT and its horizontal derivatives

IF (LDVDIV.OR.LDWVEL.OR.LDWWS) THEN
  CALL GPRT (LSPRT,NPROMA,KSTART,KEND,NFLEVG,RD,RV,&
   &ZR0,ZTT0(1,1),ZTT0L(1,1),ZTT0M(1,1),ZQT0L(1,1),ZQT0M(1,1),&
   &ZRT,ZRTL,ZRTM)
ENDIF


!*      1.2.2   MODEL LEVEL PRESSURES

IF (NLOSP == 0) THEN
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
CALL GPXYB (NPROMA,KSTART,KEND,NFLEVG,VDELB,VC,ZPRESH,&
            &ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
CALL GPPREF (NPROMA,KSTART,KEND,NFLEVG,VAH,VBH,ZALPH,ZPRESH,ZPRESF)


!*      1.2.3   GRADIENT OF GEOPOTENTIAL AT HALF LEVELS

IF (LDWWS.OR.LDVDIV.OR.LDWVEL) THEN
  CALL EGPHI(NPROMA,KSTART,KEND,NFLEVG,VC,VBH &
   &,ZRT   ,ZRTL  ,ZRTM  ,ZSPL ,ZSPM &
   &,ZRPRE ,ZRPP  ,ZLNPR ,ZALPH,ZOROGL,ZOROGM &
   &,ZGPHL ,ZGPHM)
ENDIF


!*      1.2.4   SURFACE VERTICAL VELOCITY

IF (LDWWS.OR.LDVDIV.OR.LDWVEL) THEN
  Z1SRG=_ONE_/RG
  DO JROF = KSTART , KEND
    ZWWT0(JROF,NFLEVG)=(ZUT0(JROF,NFLEVG)*ZGPHL(JROF,NFLEVG)+&
     &ZVT0(JROF,NFLEVG)*ZGPHM(JROF,NFLEVG))&
     &*Z1SRG
  ENDDO
ENDIF


!*      1.2.5   INTEGRATION OF HYDROSTATIC

IF (LDVDIV.OR.LDWVEL.OR.(LDVVEL.AND.(CDCONF == 'M'))) THEN
  CALL GPCTY (NPROMA,KSTART,KEND,NFLEVG,VDELB,VBH,ZUT0(1,1),&
   &ZVT0(1,1),ZVIDT0(1,1),PEVT0,LFPRUBC,ZDELP,ZRDELP,ZLNPR,ZALPH,&
   &ZRTGR,ZSPL,ZSPM,ZEVEL,ZVVEL,ZPSDIV,ZPSDVBC,ZDIVDP)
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
    CALL EVERDIA(NPROMA,KSTART,KEND,ZUT0(1,1),ZVT0(1,1),&
     &ZVIDT0(1,1),ZVVEL,ZGPHL,ZGPHM,ZLNPR,&
     &ZALPH,ZRT,ZKAP0,ZVDT0)
    DO JLEV = 1 , NFLEVG
      DO JROF = KSTART , KEND
        ZVDT0(JROF,JLEV) = ZVDT0(JROF,JLEV)*ZRT(JROF,JLEV)*ZLNPR(JROF,JLEV)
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
    ZPPUPP (JROF,JLEVP)=_ZERO_
    ZPPVPP (JROF,JLEVP)=_ZERO_
    ZPPTPP (JROF,JLEVP)=_ZERO_
    ZPPQPP (JROF,JLEVP)=_ZERO_
    ZPPHI  (JROF,JLEVP)=_ZERO_
    ZPPHRL (JROF,JLEVP)=_ZERO_
    ZPPVVE (JROF,JLEVP)=_ZERO_
    ZPPLPP (JROF,JLEVP)=_ZERO_
    ZPPTHPW(JROF,JLEVP)=_ZERO_
    ZPPIPP (JROF,JLEVP)=_ZERO_
    ZPPAPP (JROF,JLEVP)=_ZERO_
    ZPPO3PP(JROF,JLEVP)=_ZERO_
    ZPPPDEP(JROF,JLEVP)=_ZERO_
    ZPPVDIV(JROF,JLEVP)=_ZERO_
    ZPPWVEL(JROF,JLEVP)=_ZERO_
    ZPPWIND(JROF,JLEVP)=_ZERO_
    ZPPTETA(JROF,JLEVP)=_ZERO_
    ZPPEPTH(JROF,JLEVP)=_ZERO_
    ZPPSTDF(JROF,JLEVP)=_ZERO_
    ZPPSHDF(JROF,JLEVP)=_ZERO_
    ZPPPOTV(JROF,JLEVP)=_ZERO_
    ZPPWEPV(JROF,JLEVP)=_ZERO_
    ZPPUAP (JROF,JLEVP)=_ZERO_
    ZPPPDIV(JROF,JLEVP)=_ZERO_
    ZPPPVOR(JROF,JLEVP)=_ZERO_
    IF (LDUA01) THEN
      ZPPUA01(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA02) THEN
      ZPPUA02(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA03) THEN
      ZPPUA03(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA04) THEN
      ZPPUA04(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA05) THEN
      ZPPUA05(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA06) THEN
      ZPPUA06(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA07) THEN
      ZPPUA07(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA08) THEN
      ZPPUA08(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA09) THEN
      ZPPUA09(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA10) THEN
      ZPPUA10(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA11) THEN
      ZPPUA11(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA12) THEN
      ZPPUA12(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA13) THEN
      ZPPUA13(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA14) THEN
      ZPPUA14(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA15) THEN
      ZPPUA15(JROF,JLEVP)=_ZERO_
    ENDIF
    IF (LDUA16) THEN
      ZPPUA16(JROF,JLEVP)=_ZERO_
    ENDIF
  ENDDO
ENDDO

DO JVAR = 1 , NFPASS
  IF (LDSCVA(JVAR)) THEN
    DO JLEVP = 1 , KOPLEV
      DO JROF  = KSTART , KEND
        ZPPSVPP(JROF,JLEVP,JVAR)=_ZERO_
      ENDDO
    ENDDO
  ENDIF
ENDDO

DO JROF = KSTART , KEND
  ZPPPMER(JROF)=_ZERO_
  ZFOLDIN(JROF)=_ZERO_
  ZSU01  (JROF)=_ZERO_
  ZSU02  (JROF)=_ZERO_
  ZSU03  (JROF)=_ZERO_
  ZSU04  (JROF)=_ZERO_
  ZSU05  (JROF)=_ZERO_
  ZPPSP  (JROF)=_ZERO_
ENDDO

!*    1.3   COMPUTE MODEL VARIABLES


!*      1.3.1    MODEL LEVEL GEOPOTENTIALS

IF ( CDCONF == 'H' .OR. LLAERO .OR.&
     &( (CDCONF == 'V'.OR.CDCONF == 'M').AND.LDGEOP ) ) THEN
  DO JROF = KSTART , KEND
    ZGEOPH(JROF,NFLEVG)=POROG(JROF)
  ENDDO
  CALL GPGEO (NPROMA,KSTART,KEND,NFLEVG,ZGEOPH,ZGEOPF(1,1),&
   &ZTT0(1,1),ZR0,ZLNPR,ZALPH)
ENDIF

!*      1.3.2   MODEL LEVEL POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE

IF (CDCONF == 'V' .OR. CDCONF == 'T' .OR. LLTDER) THEN
  CALL GPPVO (NPROMA,KSTART,KEND,NFLEVG,&
   &ZPRESF,ZRDELP,ZKAP0,PRCORI,ZVORT0(1,1),&
   &ZUT0(1,1),ZVT0(1,1),ZTT0(1,1),&
   &ZTT0M,ZTT0L,ZPRESH(1,NFLEVG),ZSPM,ZSPL,&
   &ZTOUP(1,1),ZTETA(1,1))
ENDIF

!*      1.3.3   MODEL LEVEL DEFORMATIONS

IF ( LLUVDER ) THEN
  DO JLEV = 1 , NFLEVG
    DO JROF = KSTART , KEND
      ZSTDF(JROF,JLEV) = ZUT0L(JROF,JLEV)- _HALF_*ZVIDT0(JROF,JLEV)
      ZSHDF(JROF,JLEV) = ZVT0L(JROF,JLEV)- _HALF_*ZVORT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!*      1.3.4   MODEL LEVEL EQUIVALENT POTENTIAL TEPERATURE

IF (LDEPTH) THEN
  CALL GPEPT (NPROMA,KSTART,KEND,NFLEVG,ZTETA(1,1),ZTT0(1,1),&
   &ZPRESF,ZEPTH(1,1))
ENDIF

!*    1.4   PREPARE FOR INTERPOLATIONS.

!*      1.4.1    COMPUTE SURFACE TEMPERATURE AND LAPSE RATE.

IF (LDTEMP.OR.LDTHPW.OR.LDGEOP.OR.LDMG.OR.LDMSLP.OR.CDCONF == 'H') THEN
  CALL CTSTAR (NPROMA,KSTART,KEND,ZTT0(1,NLEXTRAP)&
   &,ZPRESH(1,NFLEVG),ZPRESF(1,NLEXTRAP)&
   &,POROG,ZTSTAR,ZT0)
ENDIF

!*      1.4.2   COMPUTE POST-PROCESSING LEVELS

LLNIVP=.TRUE.
IF (CDCONF == 'B') THEN
  DO JLEVP = 1, KOPLEV
    ZLNPLEV = LOG(PXLEV(JLEVP))
    DO JROF = KSTART, KEND
      ZPRES(JROF,JLEVP) = PXLEV(JLEVP)
      ZLNPRES(JROF,JLEVP) = ZLNPLEV
    ENDDO
  ENDDO
ELSEIF (CDCONF == 'H') THEN
  CALL PPINITZ (NPROMA,KSTART,KEND,NFLEVG,ZGEOPH,ZGEOPF(1,1),ZPXP,ZPXPD)
  DO JLEVP = 1 , KOPLEV
    DO JROF = KSTART , KEND
      ZGEOP(JROF,JLEVP) = RG*PXLEV(JLEVP)+POROG(JROF)
    ENDDO
  ENDDO
  CALL PPZHLEV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZGEOP,ZGEOPH,&
   &ZGEOPF(1,1),ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
  ILOLEV=1
  ISLCT=1
  LLEXTLI=.FALSE.
  LLEXTR=.FALSE.
  CALL PPPS (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,ILEVB,ISLCT,&
   &LLEXTLI,ZGEOP,LLBELO,LLBELS,LLBLOW,LLBLES,&
   &LLEXTR,POROG,ZGEOPH,ZGEOPF(1,1),ZPXP,ZPXPD,&
   &ZPRESH,ZPRESF,ZTSTAR,ZPRES)
  DO JLEVP = 1 , KOPLEV
    DO JROF = KSTART , KEND
      ZLNPRES(JROF,JLEVP) = LOG(ZPRES(JROF,JLEVP))
    ENDDO
  ENDDO
ELSEIF (CDCONF == 'V') THEN
  DO JLEVP = 1 , KOPLEV
    CALL PPLTP (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,&
     &ZTOUP(1,1),PXLEV(JLEVP),.FALSE.,PRCORI,&
     &ZPRES(1,JLEVP),ZLNPRES(1,JLEVP),&
     &ZWORK)
  ENDDO
ELSEIF (CDCONF == 'T') THEN
  DO JLEVP = 1 , KOPLEV
    CALL PPLTETA (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,ZTETA(1,1),&
     &PXLEV(JLEVP),ZPRES(1,JLEVP),ZLNPRES(1,JLEVP))
  ENDDO
ELSEIF (CDCONF == 'S') THEN
  IF (LFPART2) THEN
    IF (KFPLEV /= KOPLEV) THEN
      CALL ABOR1('ETA LEVELS SELECTION IMPOSSIBLE')
    ENDIF
    LLNIVP=.FALSE.
  ELSE
    CALL PPLETA (NPROMA,KSTART,KEND,KOPLEV,PXLEV,PSPT0,ZPRES,&
     &ZLNPRES,NLOSP,ZPH)
  ENDIF
ENDIF

!*      1.4.3   SET UP HELP-ARRAYS FOR VERTICAL INTERPOLATION

IF (CDCONF /= 'M') THEN
  CALL PPINIT (NPROMA,KSTART,KEND,NFLEVG,ZPRESH,ZPRESF,ZPXP,ZPXPD)
ENDIF

!*      1.4.4   FIND MODEL LEVEL UNDER SPECIFIED OUTPUT LEVELS

IF ( CDCONF /= 'M' .AND.&
     &((CDCONF /= 'H'.AND.CDCONF /= 'S').OR..NOT.LFPART2) ) THEN
  CALL PPFLEV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZPRES,ZPRESH,&
   &ZPRESF,ILEVB,LLBELO,LLBELS,LLBLOW,LLBLES)
  IF (LDVDIV.AND.CDCONF == 'S') THEN
    DO JH=0,1
      CALL PPFLEV(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,&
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

  IF (LDWIND.OR.LDHVEL) THEN
    ILOLEV=1
    IF (CDCONF /= 'M') THEN
      CALL PPUV (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,LLBELO,LLBLOW,&
       &ZLNPRES,ZPXP,ZPXPD,ZUT0,ZVT0,&
       &ZPPUPP,ZPPVPP)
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
    IF (CDCONF == 'V') THEN
!     Do not use PPT because it contains an implicit definition of
!     the tropopause
      ILOLEV=1
      IHILEV=KOPLEV
      ISLCT=2
      CALL PP2DINT(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
       &ZPXP,ZPXPD,ZTT0,ZPPTPP)
    ELSEIF (CDCONF /= 'M') THEN
      LL=.TRUE.
      CALL PPT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,1,ILEVB,&
       &ZPRES,ZLNPRES,LLBELO,LLBELS,LLBLOW,LLBLES,LL,&
       &POROG,ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZTT0,ZPPTPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KSTART , KEND
          ZPPTPP(JL,JLEVP)=ZTT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.3   SPECIFIC HUMIDITY,CLOUD WATER,CLOUD ICE,CLOUD FRACTION and
!*              OZONE MIXING RATIO:

  IF (LDSHUM.OR.LDTHPW) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZQT0,&
       &ZPPQPP)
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
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZLT0,&
       &ZPPLPP)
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
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZIT0,&
       &ZPPIPP)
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
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZAT0,&
       &ZPPAPP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KSTART , KEND
          ZPPAPP(JL,JLEVP)=ZAT0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

  IF (LDO3) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZO3T0,&
       &ZPPO3PP)
    ELSE
      DO JLEVP = 1 , KOPLEV
        ILEVM=INT(PXLEV(JLEVP))
        DO JL = KSTART , KEND
          ZPPO3PP(JL,JLEVP)=ZO3T0(JL,ILEVM)
        ENDDO
      ENDDO
    ENDIF
  ENDIF

!*      2.1.4    SCALAR VARIABLES :

  DO JVAR = 1 , NFPASS
    IF (LDSCVA(JVAR)) THEN
      IF (CDCONF /= 'M') THEN
        CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,1,&
         &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,&
         &ZSVT0(1,0,JVAR),ZPPSVPP(1,1,JVAR))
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

  IF (LDPRES.AND.CDCONF /= 'B') THEN
    IF (CDCONF /= 'M') THEN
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

  IF ( LDSP.OR.LDLNSP ) THEN
    IF (NLOSP == 0) THEN
      DO JROF = KSTART , KEND
        ZPPSP(JROF) = EXP(PSPT0(JROF))
      ENDDO
    ELSEIF (NLOSP == 1) THEN
      DO JROF = KSTART , KEND
        ZPPSP(JROF) = PSPT0(JROF)
      ENDDO
    ELSE
      CALL ABOR1 ('ERROR NLOSP')
    ENDIF
  ENDIF

!*      2.1.7   PRESSURE DEPARTURE :

  IF (LDPDEP) THEN
    IF (CDCONF /= 'M') THEN
      ILOLEV=1
      CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
       &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,&
       &ZPDT0,ZPPPDEP)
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
    IF (CDCONF /= 'M') THEN
      CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,&
       &ILOLEV,IHILEV,ILEVB,ISLCT,LLBELS,LLBLES,&
       &ZPRES,ZPXP,ZPXPD,ZWWT0,ZPPWVEL)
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
    IF (CDCONF == 'S') THEN
      ILOLEV=1
      IHILEV=KOPLEV
      ISLCT=1
      DO JH=0,1
        CALL PP2DINT(NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
         &IHILEV,ILEVBH(1,1,1,JH),ISLCT,&
         &LLBELSH(1,1,JH),LLBLESH(1,JH),ZPH(1,1,JH),&
         &ZPXP,ZPXPD,ZWWT0,ZPPWVELH(1,1,JH))
      ENDDO
      DO JLEVP=1,KOPLEV
        DO JROF = KSTART, KEND
          ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)&
           &-ZPPWVELH(JROF,JLEVP,0))
        ENDDO
      ENDDO
    ELSEIF (CDCONF /= 'M') THEN
      CALL ABOR1('VERT. DIVERGENCE IS COMPUTABLE ONLY ON ETA LEVELS')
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
  IF (LDWIND.OR.LDHVEL.OR.LDTEMP.OR.LDTHPW.OR.&
   &LDPDEP.OR.LDVDIV.OR.LDWVEL.OR.LDSHUM.OR.LDLWAT.OR.LDSNOW.OR.&
   &LDTHPW.OR.LDCLFR.OR.LDO3.OR.LDPRES.OR.LLLSCVA) THEN
    ZMDTDZSG = -RDTDZ1/RG
    LLHUM=LDSHUM.OR.LDTHPW
    LLWAT=LDLWAT.OR.LDTHPW
    LLICE=LDSNOW.OR.LDTHPW
    CALL APACHE(LLNIVP,NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ZTT0,&
     &ZQT0,ZUT0,ZVT0,ZPRESH(1,NFLEVG),PXORO,VAH,VBH,&
     &ZLT0,ZIT0,ZAT0,ZO3T0,ZPDT0,ZWWT0,LDPDEP,LDVDIV,LDWVEL,&
     &LLHUM,LLWAT,LLICE,LDCLFR,LDO3,&
     &ZPPTPP,ZPPQPP,ZPPUPP,ZPPVPP,ZPPSP,POROG,PVAH,&
     &PVBH,ZPPLPP,ZPPIPP,ZPPAPP,ZPPO3PP,ZPPPDEP,ZPPWVELH,&
     &ZPPWVEL,ZPPHI,ZPPHRL,ZDUM,.FALSE.,ZPPUAP,ZPH,&
     &PTSI,PXTSO,PXTSC,PBL,RATM,LDQ,LDSNOWI,LDSNOWO,&
     &ZMDTDZSG)
!        APACHE returns ZPPSP=surface pressure (NOT log surface pressure)
!        (of course, like POS itself)
    IF (LDVDIV) THEN
      DO JLEVP=1,KOPLEV
        DO JROF = KSTART, KEND
          ZPPVDIV(JROF,JLEVP)=-RG*(ZPPWVELH(JROF,JLEVP,1)&
           &-ZPPWVELH(JROF,JLEVP,0))
        ENDDO
      ENDDO
    ENDIF
  ENDIF
ENDIF

!*      2.1.7   GEOPOTENTIAL :

IF (LDGEOP.OR.LDMG) THEN
  IF (CDCONF == 'B'.OR.CDCONF == 'T'.OR.CDCONF == 'S') THEN
    ILOLEV=1
    LLEXTR=.TRUE.
    CALL PPGEOP (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,ZLNPRES,&
     &LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,POROG,&
     &ZPXP,ZPXPD,ZTSTAR,ZT0,ZR0,ZLNPR,ZALPH,ZTT0,&
     &ZPPHI)
    IF(LDMG.AND.CDCONF == 'T') THEN
      DO JLEVP = 1 , KOPLEV
        DO JL = KSTART , KEND
          ZPMG(JL,JLEVP)=ZPPHI(JL,JLEVP)+&
           & RCPD*PXLEV(JLEVP)*((ZPRES(JL,JLEVP)/RATM)**RKAPPA)
        ENDDO
      ENDDO
    ENDIF
  ELSEIF (CDCONF == 'V') THEN
!          Do not use PPGEOP because it contains an implicit definition of
!          the tropopause
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZGEOPF,ZPPHI)
  ELSEIF (CDCONF == 'M') THEN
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
  ZRHMAX=_ONE_
  ZRHMIN=_ZERO_
  IF (CDCONF /= 'M') THEN
    ILOLEV = 1
    CALL PPRH(.FALSE.,NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,LLBELO,LLBLOW,ZRHMAX,ZRHMIN,&
     &ZPXP,ZPXPD,ZQT0,ZTT0,&
     &ZPPHRL)
  ELSE
    CALL GPRH (.FALSE.,NPROMA,KSTART,KEND,NFLEVG,ZRHMAX,ZRHMIN,&
     &ZQT0(1,1),ZTT0(1,1),ZPRESF,ZES,ZRHF)
    DO JLEVP = 1 , KOPLEV
      ILEVM=INT(PXLEV(JLEVP))
      DO JL = KSTART , KEND
        ZPPHRL(JL,JLEVP)=ZRHF(JL,ILEVM)
      ENDDO
    ENDDO
  ENDIF
  IF (LFPRH100) THEN
!   convert relative humidity field to percent
    DO JLEVP = 1 , KOPLEV
      DO JL = KSTART , KEND
        ZPPHRL(JL,JLEVP)=ZPPHRL(JL,JLEVP)*100.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*      2.1.9   VERTICAL VELOCITY :

IF (LDVVEL) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV = 1
    CALL PPVVEL (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &ILEVB,ZPRES,LLBELO,LLBLOW,LLBELS,LLBLES,&
     &ZPXP,ZPXPD,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,&
     &ZUT0,ZVT0,ZVIDT0(1,1),ZSPL,ZSPM,PEVT0,&
     &ZPPVVE,LFPRUBC)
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
  CALL PPPMER (NPROMA,KSTART,KEND,ZPRESH(1,NFLEVG),POROG,ZTSTAR,ZT0,ZPPPMER)
ENDIF

!*    2.2   MODERN DYNAMICAL METEOROLOGY FIELDS

!*      2.2.1   POTENTIAL VORTICITY

IF (LDPOTV.AND.CDCONF /= 'V') THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZTOUP,ZPPPOTV)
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

IF (LDTETA.AND.CDCONF /= 'T') THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZTETA,ZPPTETA)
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
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZEPTH,ZPPEPTH)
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
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZSTDF,ZPPSTDF)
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
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZSHDF,ZPPSHDF)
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
  ZTROPO=2.E-6_JPRB ! THIS IS ANOTHER INTERNAL DEFINITION OF THE TROPOPAUSE !
  CALL PPLTP (NPROMA,KSTART,KEND,NFLEVG,ZPRESF,&
   &ZTOUP(1,1),ZTROPO,.TRUE.,PRCORI,&
   &ZWORK,ZLNWORK,ZFOLDIN)
ENDIF

!*    2.3   OTHER FIELDS

!*      2.3.1   MOIST IRREVERSIBLE ADIABATIC POTENTIAL TEMPERATURE

IF (LDTHPW) THEN
  DO JLEVP = 1 , KLEVTHPW
    ILEVP=KLVPTHPW(JLEVP)
    IF (CDCONF /= 'M') THEN
      CALL PPTHPW (KSTART,KEND,NPROMA,ZPRES(1,ILEVP),&
       &ZPPTPP(1,ILEVP),ZPPQPP(1,ILEVP),&
       &ZPPLPP(1,ILEVP),ZPPIPP(1,ILEVP),&
       &ZPPTHPW(1,ILEVP))
    ELSE
      ILEVM=INT(PXLEV(ILEVP))
      CALL PPTHPW (KSTART,KEND,NPROMA,ZPRESF(1,ILEVM),&
       &ZPPTPP(1,ILEVP),ZPPQPP(1,ILEVP),&
       &ZPPLPP(1,ILEVP),ZPPIPP(1,ILEVP),&
       &ZPPTHPW(1,ILEVP))
    ENDIF
  ENDDO
ENDIF

!*      2.3.2   WIND VELOCITY

IF (LDHVEL) THEN
  DO JLEVP = 1 , KLEVHVEL
    ILEVP=KLVPHVEL(JLEVP)
    DO JROF  = KSTART , KEND
      ZPPWIND(JROF,ILEVP)=SQRT (&
       &ZPPUPP(JROF,ILEVP)*ZPPUPP(JROF,ILEVP)&
       &+ZPPVPP(JROF,ILEVP)*ZPPVPP(JROF,ILEVP) )
    ENDDO
  ENDDO
ENDIF

!*      2.3.3   DIVERGENCE

IF (LDLDIV) THEN
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZVIDT0,ZPPPDIV)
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
  IF (CDCONF /= 'M') THEN
    ILOLEV=1
    IHILEV=KOPLEV
    ISLCT=2
    CALL PP2DINT (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
     &IHILEV,ILEVB,ISLCT,LLBELO,LLBLOW,ZPRES,&
     &ZPXP,ZPXPD,ZVORT0,ZPPPVOR)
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

IF( NCEXTR /= NFLEVG .AND. NVEXTR /= 0 ) THEN
  CALL ABOR1 ('POS: NCEXTR /= NFLEVG not allowed with LFPOS=.T.')
ENDIF

IPTR=1
IF (LDUA01) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA01)
  IPTR=IPTR+1
ENDIF
IF (LDUA02) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA02)
  IPTR=IPTR+1
ENDIF
IF (LDUA03) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA03)
  IPTR=IPTR+1
ENDIF
IF (LDUA04) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA04)
  IPTR=IPTR+1
ENDIF
IF (LDUA05) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA05)
  IPTR=IPTR+1
ENDIF
IF (LDUA06) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA06)
  IPTR=IPTR+1
ENDIF
IF (LDUA07) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA07)
  IPTR=IPTR+1
ENDIF
IF (LDUA08) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA08)
  IPTR=IPTR+1
ENDIF
IF (LDUA09) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA09)
  IPTR=IPTR+1
ENDIF
IF (LDUA10) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA10)
  IPTR=IPTR+1
ENDIF
IF (LDUA11) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA11)
  IPTR=IPTR+1
ENDIF
IF (LDUA12) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA12)
  IPTR=IPTR+1
ENDIF
IF (LDUA13) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA13)
  IPTR=IPTR+1
ENDIF
IF (LDUA14) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA14)
  IPTR=IPTR+1
ENDIF
IF (LDUA15) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA15)
  IPTR=IPTR+1
ENDIF
IF (LDUA16) THEN
  ILOLEV=1
  DO JLEV = 1 , NCEXTR
    DO JROF = KSTART , KEND
      ZEXTRA(JROF,JLEV) = PEXTRA(JROF,JLEV,IPTR)
    ENDDO
  ENDDO
  CALL PPQ (NPROMA,KSTART,KEND,NFLEVG,KOPLEV,ILOLEV,&
   &ILEVB,ZPRES,LLBELO,LLBLOW,ZPXP,ZPXPD,ZEXTRA,&
   &ZPPUA16)
  IPTR=IPTR+1
ENDIF
IF (LDSU1.OR.LDSU2.OR.LDSU3.OR.LDSU4.OR.LDSU5) THEN
  IF( LECMWF ) THEN

  ELSE
    IPOL=6
    IPOL2=4
    CALL POAERO (ZGEOPF(1,1),ZTT0(1,1),ZUT0(1,1),ZVT0(1,1),&
     &ZSU04,ZSU05,ZSU01,ZSU02,ZSU03,ZPRESF,&
     &NPROMA,KSTART,KEND,NFLEVG,IPOL,IPOL2)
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

IF (LDMG) THEN
  DO JLEVP = 1 , KLEVMG
    DO JROF  = KSTART , KEND
      PMG(JROF,JLEVP)  = ZPMG(JROF,KLVPMG(JLEVP))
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

IF (LDO3) THEN
  DO JLEVP = 1 , KLEVO3MX
    DO JROF  = KSTART , KEND
      PO3PP(JROF,JLEVP) = ZPPO3PP(JROF,KLVPO3MX(JLEVP))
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
        PSVPP(JROF,JLEVP,JVAR) =ZPPSVPP(JROF,KLVPSCVA(JLEVP,JVAR),JVAR)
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
    PSTDF(JROF,JLEVP) =ZPPSTDF(JROF,KLVPSTDF(JLEVP))/(PGM(JROF)**2)
  ENDDO
ENDDO
DO JLEVP = 1 , KLEVSHDF
  DO JROF  = KSTART , KEND
    PSHDF(JROF,JLEVP) =ZPPSHDF(JROF,KLVPSHDF(JLEVP))/(PGM(JROF)**2)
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
    PPDIV(JROF,JLEVP) =ZPPPDIV(JROF,KLVPDIVE(JLEVP))/(PGM(JROF)**2)
  ENDDO
ENDDO
DO JLEVP = 1 , KLEVVORT
  DO JROF  = KSTART , KEND
    PPVOR(JROF,JLEVP) =ZPPPVOR(JROF,KLVPVORT(JLEVP))/(PGM(JROF)**2)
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
  IF (LFPLOSP .AND. NLOSP == 0) THEN
    DO JROF = KSTART , KEND
      PSP(JROF) = LOG(ZPPSP(JROF))
    ENDDO
  ELSE
    DO JROF = KSTART , KEND
      PSP(JROF) = ZPPSP(JROF)
    ENDDO
  ENDIF
ENDIF
IF (LDLNSP) THEN
  IF (.NOT.LFPLOSP .AND. NLOSP == 1) THEN
    DO JROF = KSTART , KEND
      PLNSP(JROF) = ZPPSP(JROF)
    ENDDO
  ELSE
    DO JROF = KSTART , KEND
      PLNSP(JROF) = LOG(ZPPSP(JROF))
    ENDDO
  ENDIF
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
IF( LLEXTUA) DEALLOCATE(ZEXTRA)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE POS
