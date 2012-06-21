SUBROUTINE ENDPOS(KPROMA,KSTART,KPROF,KFLEV,KFPASS,KOPLEV,PXLEV,&
            &KXLEV,&
            &LDWIND,LDTEMP,LDSHUM,LDLWAT,LDSNOW,LDSCVA,LDPRES,&
            &LDSP  ,LDLNSP,LDCLFR,LDO3  ,LDGEOP,LDHVEL,LDTETA,LDTHPW,&
            &LDRHUM,LDEPTH,LDUA01,LDUA02,LDUA03,LDUA04,LDUA05,&
            &LDUA06,LDUA07,LDUA08,LDUA09,LDUA10,LDUA11,LDUA12,&
            &LDUA13,LDUA14,LDUA15,LDUA16,LDPDEP,LDVDIV,LDWVEL,&
            &LDMG  ,&
            &KLEVWIND,KLEVTEMP,KLEVSHUM,KLEVLWAT,KLEVSNOW,KLEVSCVA,&
            &KLEVPRES,KLEVCLFR,KLEVO3MX,KLEVGEOP,KLEVHVEL,KLEVTETA,KLEVTHPW,&
            &KLEVRHUM,KLEVEPTH,KLEVWVEL,KLEVUA01,KLEVUA02,KLEVUA03,&
            &KLEVUA04,KLEVUA05,KLEVUA06,KLEVUA07,KLEVUA08,KLEVUA09,&
            &KLEVUA10,KLEVUA11,KLEVUA12,KLEVUA13,KLEVUA14,KLEVUA15,&
            &KLEVUA16,KLEVPDEP,KLEVVDIV,&
            &KLEVMG  ,&
            &KLVPWIND,KLVPTEMP,KLVPSHUM,KLVPLWAT,KLVPSNOW,KLVPSCVA,&
            &KLVPPRES,KLVPCLFR,KLVPO3MX,KLVPGEOP,KLVPHVEL,KLVPTETA,KLVPTHPW,&
            &KLVPRHUM,KLVPEPTH,KLVPWVEL,KLVPUA01,KLVPUA02,KLVPUA03,&
            &KLVPUA04,KLVPUA05,KLVPUA06,KLVPUA07,KLVPUA08,KLVPUA09,&
            &KLVPUA10,KLVPUA11,KLVPUA12,KLVPUA13,KLVPUA14,KLVPUA15,&
            &KLVPUA16,KLVPPDEP,KLVPVDIV,&
            &KLVPMG  ,&
            &PUT0  ,PVT0  ,PTT0  ,PQT0  ,PLT0  ,PIT0  ,PSVT0,&
            &PUPT0 ,PSPT0 ,PAT0  ,PO3T0 ,PPDEP0,PVDIV0,PWVEL0,PFI0 ,&
            &PUPP ,PVPP ,PTPP ,PQPP ,PLPP ,PIPP ,PSVPP,PUAP ,&
            &PSP  ,PAPP ,PO3PP,PHI  ,PWIND,PTETA,PTHPW,PHRL,PEPTH ,&
            &PMG  ,&
            &PUA01,PUA02,PUA03,PUA04,PUA05,PUA06,PUA07,PUA08,&
            &PUA09,PUA10,PUA11,PUA12,PUA13,PUA14,PUA15,PUA16,&
            &PPDEP,PVDIV,PWVEL,&
            &PVALH,PVBH,POROG,PLNSP)

!**** *ENDPOS* - End of post-processing

!     PURPOSE.
!     --------
!           Finish Post-processing calculations for output height levels
!              or eta levels

!**   INTERFACE.
!     ----------
!        *CALL* *ENDPOS(...)

!        EXPLICIT ARGUMENTS :
!        --------------------
!            INPUT :
!        KPROMA    : horizontal dimension
!        KSTART    : starting index of work
!        KPROF     : depth of work
!        KFLEV     : number of input levels
!        KFPASS    : number of passive scalars in input
!        KOPLEV    : number of post-processing levels
!        KXLEV     : max. number of input levels
!        PXLEV     : array containing the pp levels (in H or s)
!        LDWIND    : .TRUE. if pp of wind components
!        LDTEMP    : .TRUE. if pp of temperature
!        LDSHUM    : .TRUE. if pp of specific humidity
!        LDLWAT    : .TRUE. if pp of liquid water
!        LDSNOW    : .TRUE. if pp of snow
!        LDSCVA    : .TRUE. if pp of passive scalar
!        LDPRES    : .TRUE. if pp of Pressure
!        LDSP      : .TRUE. if pp of surface pressure
!        LDLNSP    : .TRUE. if pp of log. surface pressure
!        LDCLFR    : .TRUE. if pp of cloud fraction
!        LDO3      : .TRUE. if pp of ozone mixing ratio
!        LDGEOP    : .TRUE. if pp of geopotential
!        LDMG      : .TRUE. if pp of Montgomery geopotential
!        LDHVEL    : .TRUE. if pp of wind velocity
!        LDTETA    : .TRUE. if pp of Potential temperature
!        LDTHPW    : .TRUE. if pp of theta'w
!        LDRHUM    : .TRUE. if pp of relative humidity
!        LDEPTH    : .TRUE. if pp of Equivalent pot. temperature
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
!        LDPDEP    : .TRUE. if pp of n.-h. pressure depart
!        LDVDIV    : .TRUE. if pp of vertical divergence 
!        LDWVEL    : .TRUE. if pp of true vertical velocity w 
!   --  model variables ---
!        PUT0      : zonal wind time t
!        PVT0      : meridional wind time t
!        PTT0      : temperature time t
!        PQT0      : humidity time t
!        PLT0      : liquid water time t
!        PIT0      : snow time t
!        PSVT0     : passiv scalars time t
!        PUPT0     : upper air pressure time t
!        PSPT0     : surface pressure variable time t
!        PAT0      : cloud fraction time t
!        PO3T0     : ozone mixing ratio time t
!        PPDEP0    : n.-h. pressure departure time t
!        PVDIV0    : true vertical velocity w time t at half levels
!        PWVEL0    : true vertical velocity w time t at full levels
!        PFI0      : geopotential at model levels
!   --  output fields vertical dimensionning and level pointers ---
!        KLEVWIND, KLVPWIND :  wind components
!        KLEVTEMP, KLVPTEMP :  temperature
!        KLEVSHUM, KLVPSHUM :  specific humidity
!        KLEVLWAT, KLVPLWAT :  liquid water
!        KLEVSNOW, KLVPSNOW :  snow
!        KLEVSCVA, KLVPSCVA :  passive scalar
!        KLEVPRES, KLVPPRES :  Pressure
!        KLEVCLFR, KLVPCLFR :  cloud fraction
!        KLEVO3MX, KLVPO3MX :  ozone mixing ratio
!        KLEVGEOP, KLVPGEOP :  geopotential
!        KLEVMG  , KLVPMG   :  Montgomery geopotential
!        KLEVHVEL, KLVPHVEL :  horizontal velocity
!        KLEVTETA, KLVPTETA :  Potential temperature
!        KLEVTHPW, KLVPTHPW :  Theta'w
!        KLEVRHUM, KLVPRHUM :  relative humidity
!        KLEVEPTH, KLVPEPTH :  Equivalent potential temperature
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
!        PVALH     : "A" coefficients of vertical system
!        PVBH      : "B" coefficients of vertical system
!        POROG     : surface geopotential

!            OUTPUT (post-processed fields) :
!        PUPP      : zonal wind
!        PVPP      : meridional wind
!        PTPP      : temperature
!        PQPP      : specific humidity
!        PLPP      : liquid water
!        PIPP      : snow
!        PSVPP     : passiv scalars
!        PUAP      : Upper air pressure
!        PSP       : Surface pressure
!        PLNSP     : Log. Surface pressure
!        PAPP      : cloud fraction
!        PO3PP     : ozone mixing ratio
!        PHI       : geopotential
!        PMG       : Montgomery geopotential
!        PWIND     : Wind velocity
!        PTETA     : Potential temperature
!        PTHPW     : Theta'w
!        PHRL      : relative humidity
!        PEPTH     : Equivalent pot. temperature
!        PUA01     : Upper air field nr 01
!        PUA02     : Upper air field nr 02
!        PUA03     : Upper air field nr 03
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
!        PWVEL     : true vertical velocity w

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!          GPPREF  - compute full level pressures
!          GPPREH  - compute half level pressures
!          GPXYB   - compute auxillary variables
!          GPGEO   - compute full level and half level geopotential
!          GPTET   - compute full level potential vorticity and temperature
!          GPRH    - compute full level relative humidity
!          PPTHPW  - postprocess theta'w
!          PPEPTH  - postprocess equivalent potential temperature

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-13 R. El Khatib (pp of equivalent pot. temperature)
!        Modified : 99-05-06 D.Dent       (support for log surface pressure) 
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps), LFPRH100
!       D. Dent   :  00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : LGPQ     ,LGPL     ,LGPI     ,LSPQ     ,LSPL     ,LSPI
USE YOMFPC   , ONLY : LFPLOSP  ,LFPRH100
USE YOMDYN   , ONLY : NLOSP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KFPASS
INTEGER_M :: KLEVCLFR
INTEGER_M :: KLEVO3MX
INTEGER_M :: KLEVEPTH
INTEGER_M :: KLEVGEOP
INTEGER_M :: KLEVMG  
INTEGER_M :: KLEVHVEL
INTEGER_M :: KLEVLWAT
INTEGER_M :: KLEVPDEP
INTEGER_M :: KLEVPRES
INTEGER_M :: KLEVRHUM
INTEGER_M :: KLEVSHUM
INTEGER_M :: KLEVSNOW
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
INTEGER_M :: KLEVWIND
INTEGER_M :: KLEVWVEL
INTEGER_M :: KOPLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART
INTEGER_M :: KXLEV

!     DUMMY LOGICAL SCALARS
LOGICAL LDCLFR
LOGICAL LDO3
LOGICAL LDEPTH
LOGICAL LDGEOP
LOGICAL LDMG  
LOGICAL LDHVEL
LOGICAL LDLNSP
LOGICAL LDLWAT
LOGICAL LDPDEP
LOGICAL LDPRES
LOGICAL LDRHUM
LOGICAL LDSHUM
LOGICAL LDSNOW
LOGICAL LDSP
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
LOGICAL LDWIND
LOGICAL LDWVEL



!     ==== CONTROL VARIABLES  ===

LOGICAL LDSCVA(KFPASS)
REAL_B ::    PXLEV(KOPLEV)
INTEGER_M :: KLEVSCVA(KFPASS)

INTEGER_M :: KLVPWIND(KLEVWIND), KLVPTEMP(KLEVTEMP), KLVPGEOP(KLEVGEOP)
INTEGER_M :: KLVPMG  (KLEVMG  )
INTEGER_M :: KLVPSHUM(KLEVSHUM), KLVPRHUM(KLEVRHUM), KLVPPRES(KLEVPRES)
INTEGER_M :: KLVPLWAT(KLEVLWAT), KLVPSNOW(KLEVSNOW), KLVPCLFR(KLEVCLFR)
INTEGER_M :: KLVPTHPW(KLEVTHPW), KLVPTETA(KLEVTETA), KLVPEPTH(KLEVEPTH)
INTEGER_M :: KLVPUA01(KLEVUA01), KLVPUA02(KLEVUA02), KLVPUA03(KLEVUA03)
INTEGER_M :: KLVPUA04(KLEVUA04)
INTEGER_M :: KLVPUA05(KLEVUA05), KLVPUA06(KLEVUA06), KLVPUA07(KLEVUA07)
INTEGER_M :: KLVPUA08(KLEVUA08), KLVPUA09(KLEVUA09), KLVPUA10(KLEVUA10)
INTEGER_M :: KLVPUA11(KLEVUA11), KLVPUA12(KLEVUA12), KLVPUA13(KLEVUA13)
INTEGER_M :: KLVPUA14(KLEVUA14), KLVPUA15(KLEVUA15), KLVPUA16(KLEVUA16)
INTEGER_M :: KLVPPDEP(KLEVPDEP), KLVPVDIV(KLEVVDIV), KLVPWVEL(KLEVWVEL)
INTEGER_M :: KLVPO3MX(KLEVO3MX)

INTEGER_M :: KLVPHVEL(KLEVHVEL), KLVPSCVA(KOPLEV,KFPASS)

!     ==== PRE-PROCESSED VARIABLES  ===

REAL_B ::    PUT0  (KPROMA,KFLEV),       PVT0  (KPROMA,KFLEV)
REAL_B ::    PTT0  (KPROMA,KFLEV),       PQT0  (KPROMA,KFLEV)
REAL_B ::    PLT0  (KPROMA,KFLEV),       PIT0  (KPROMA,KFLEV)
REAL_B ::    PUPT0 (KPROMA,KFLEV),       PAT0  (KPROMA,KFLEV)
REAL_B ::    PPDEP0(KPROMA,KFLEV),       PWVEL0(KPROMA,KFLEV)
REAL_B ::    PVDIV0(KPROMA,KFLEV),       PFI0  (KPROMA,KFLEV)
REAL_B ::    PSVT0 (KPROMA,KXLEV,KFPASS),PO3T0 (KPROMA,KFLEV)
REAL_B ::    PSPT0 (KPROMA)

!     ==== POST-PROCESSED FIELDS ===

REAL_B ::    PUPP (KPROMA,KLEVWIND),   PVPP (KPROMA,KLEVWIND)
REAL_B ::    PTPP (KPROMA,KLEVTEMP),   PQPP (KPROMA,KLEVSHUM)
REAL_B ::    PHI  (KPROMA,KLEVGEOP),   PHRL (KPROMA,KLEVRHUM)
REAL_B ::    PMG  (KPROMA,KLEVMG  )
REAL_B ::    PSVPP(KPROMA,KOPLEV,KFPASS)
REAL_B ::    PLPP (KPROMA,KLEVLWAT),   PTHPW(KPROMA,KLEVTHPW)
REAL_B ::    PIPP (KPROMA,KLEVSNOW),   PAPP (KPROMA,KLEVCLFR)
REAL_B ::    PWIND(KPROMA,KLEVHVEL),   PTETA(KPROMA,KLEVTETA)
REAL_B ::    PEPTH(KPROMA,KLEVEPTH),   PUAP (KPROMA,KLEVPRES)
REAL_B ::    PUA01(KPROMA,KLEVUA01),   PUA02(KPROMA,KLEVUA01)
REAL_B ::    PUA03(KPROMA,KLEVUA03),   PUA04(KPROMA,KLEVUA04)
REAL_B ::    PUA05(KPROMA,KLEVUA05),   PUA06(KPROMA,KLEVUA06)
REAL_B ::    PUA07(KPROMA,KLEVUA07),   PUA08(KPROMA,KLEVUA08)
REAL_B ::    PUA09(KPROMA,KLEVUA09),   PUA10(KPROMA,KLEVUA10)
REAL_B ::    PUA11(KPROMA,KLEVUA11),   PUA12(KPROMA,KLEVUA12)
REAL_B ::    PUA13(KPROMA,KLEVUA13),   PUA14(KPROMA,KLEVUA14)
REAL_B ::    PUA15(KPROMA,KLEVUA15),   PUA16(KPROMA,KLEVUA16)
REAL_B ::    PPDEP(KPROMA,KLEVPDEP),   PVDIV(KPROMA,KLEVVDIV)
REAL_B ::    PWVEL(KPROMA,KLEVWVEL),   PO3PP(KPROMA,KLEVO3MX)

REAL_B ::    PSP(KPROMA)
REAL_B ::    PLNSP(KPROMA)

!     ==== OTHER VARIABLES  ===

REAL_B ::    ZES   (KPROMA,KFLEV), ZRHF (KPROMA,KFLEV)
REAL_B ::    ZTETA (KPROMA,KFLEV), ZKAP0(KPROMA,KFLEV)
REAL_B ::    ZR0   (KPROMA,KFLEV), ZCP0 (KPROMA,KFLEV)

REAL_B ::    ZPPQPP (KPROMA,KOPLEV),   ZPPLPP(KPROMA,KOPLEV)
REAL_B ::    ZPPIPP (KPROMA,KOPLEV)

REAL_B ::    ZPRESH(KPROMA,0:KFLEV)
REAL_B ::    ZDELP (KPROMA,KFLEV), ZRDELP(KPROMA,KFLEV)
REAL_B ::    ZLNPR (KPROMA,KFLEV), ZRPRE (KPROMA,KFLEV)
REAL_B ::    ZRPP  (KPROMA,KFLEV), ZALPH (KPROMA,KFLEV)
REAL_B ::    ZPRESF(KPROMA,KFLEV)
REAL_B ::    ZRTGR (KPROMA,KFLEV)
REAL_B ::    ZVDELB(KFLEV), ZVC(KFLEV), PVALH(0:KFLEV), PVBH(0:KFLEV)
REAL_B ::    POROG(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEVP, JLEVP, JROF, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZRHMAX, ZRHMIN


!     ------------------------------------------------------------------

!*       1.    COMPUTE INPUT VARIABLES
!              -----------------------


!*    1.1     PRELIMINAR COMPUTATION OF Cp, R AND R/Cp FROM Q
IF (LDTETA.OR.LDEPTH) THEN
  CALL GPRCP(KPROMA,KSTART,KPROF,KFLEV,PQT0,PIT0,PLT0,ZCP0,ZR0,ZKAP0)
ENDIF


!*    1.2     RELATIVE HUMIDITY:
IF (LDRHUM) THEN
  ZRHMAX=_ONE_
  ZRHMIN=_ZERO_
  CALL GPRH(.FALSE.,KPROMA,KSTART,KPROF,KFLEV,ZRHMAX,ZRHMIN,&
           &PQT0,PTT0,PUPT0,ZES,ZRHF)
  IF (LFPRH100) THEN
!   convert relative humidity field to percent
    DO JLEVP=1,KLEVRHUM
      DO JROF=KSTART,KPROF
        ZRHF(JROF,KLVPRHUM(JLEVP)) = ZRHF(JROF,KLVPRHUM(JLEVP))*100.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF


!*    1.3     POTENTIAL TEMPERATURE
IF (LDTETA.OR.LDEPTH) THEN
  CALL GPTET(KPROMA,KSTART,KPROF,KFLEV,PUPT0,PTT0,ZKAP0,ZTETA)
ENDIF



!*       3.     TRANSFER OR COMPUTE POST-PROCESSED FIELDS.
!               ------------------------------------------


DO JLEVP=1,KLEVWIND
  DO JROF=KSTART,KPROF
    PUPP(JROF,JLEVP) = PUT0(JROF,KLVPWIND(JLEVP))
    PVPP(JROF,JLEVP) = PVT0(JROF,KLVPWIND(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVTEMP
  DO JROF=KSTART,KPROF
    PTPP(JROF,JLEVP) = PTT0(JROF,KLVPTEMP(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVGEOP
  DO JROF=KSTART,KPROF
    PHI(JROF,JLEVP)  = PFI0(JROF,KLVPGEOP(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVSHUM
  DO JROF=KSTART,KPROF
    PQPP(JROF,JLEVP) = PQT0(JROF,KLVPSHUM(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVLWAT
  DO JROF=KSTART,KPROF
    PLPP(JROF,JLEVP) = PLT0(JROF,KLVPLWAT(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVSNOW
  DO JROF=KSTART,KPROF
    PIPP(JROF,JLEVP) = PIT0(JROF,KLVPSNOW(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVCLFR
  DO JROF=KSTART,KPROF
    PAPP(JROF,JLEVP) = PAT0(JROF,KLVPCLFR(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVO3MX
  DO JROF=KSTART,KPROF
    PO3PP(JROF,JLEVP) = PO3T0(JROF,KLVPO3MX(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVRHUM
  DO JROF=KSTART,KPROF
    PHRL(JROF,JLEVP) = ZRHF(JROF,KLVPRHUM(JLEVP))
  ENDDO
ENDDO

DO JVAR=1,KFPASS
  DO JLEVP=1,KLEVSCVA(JVAR)
    DO JROF=KSTART,KPROF
      PSVPP(JROF,JLEVP,JVAR)=PSVT0(JROF,KLVPSCVA(JLEVP,JVAR),JVAR)
    ENDDO
  ENDDO
ENDDO

DO JLEVP=1,KLEVTETA
  DO JROF=KSTART,KPROF
    PTETA(JROF,JLEVP) = ZTETA(JROF,KLVPTETA(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVTHPW
  ILEVP=KLVPTHPW(JLEVP)

  IF (LGPQ.OR.LSPQ) THEN
    DO JROF=KSTART,KPROF
      ZPPQPP(JROF,JLEVP) = PQT0(JROF,ILEVP)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZPPQPP(JROF,JLEVP)=_ZERO_
    ENDDO
  ENDIF

  IF (LGPL.OR.LSPL) THEN
    DO JROF=KSTART,KPROF
      ZPPLPP(JROF,JLEVP) = PLT0(JROF,ILEVP)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZPPLPP(JROF,JLEVP)=_ZERO_
    ENDDO
  ENDIF

  IF (LGPI.OR.LSPI) THEN
    DO JROF=KSTART,KPROF
      ZPPIPP(JROF,JLEVP) = PIT0(JROF,ILEVP)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZPPIPP(JROF,JLEVP)=_ZERO_
    ENDDO
  ENDIF

  CALL PPTHPW(KSTART,KPROF,KPROMA,PUPT0(1,ILEVP),PTT0(1,ILEVP),&
   &ZPPQPP(1,JLEVP),ZPPLPP(1,JLEVP),ZPPIPP(1,JLEVP),&
   &PTHPW(1,JLEVP))

ENDDO


DO JLEVP=1,KLEVEPTH
  ILEVP=KLVPEPTH(JLEVP)
  CALL GPEPT(KPROMA,KSTART,KPROF,1,ZTETA(1,ILEVP),PTT0(1,ILEVP),&
   &PUPT0(1,ILEVP),PEPTH(1,JLEVP))
ENDDO


DO JLEVP=1,KLEVHVEL
  ILEVP=KLVPHVEL(JLEVP)
  DO JROF=KSTART,KPROF
    PWIND(JROF,ILEVP)=SQRT(PUT0(JROF,ILEVP)*PUT0(JROF,ILEVP)&
     &+PVT0(JROF,ILEVP)*PVT0(JROF,ILEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVPRES
  DO JROF=KSTART,KPROF
    PUAP (JROF,JLEVP) = PUPT0 (JROF,KLVPPRES(JLEVP))
  ENDDO
ENDDO

IF (LDSP) THEN
  DO JROF=KSTART,KPROF
    PSP(JROF) = PSPT0(JROF)
  ENDDO
ENDIF

IF (LDLNSP) THEN
  IF (.NOT.LFPLOSP .AND. NLOSP == 1) THEN
!   PSPT0 contains Ps, PLNSP should contain Ps
    DO JROF=KSTART,KPROF
      PLNSP(JROF) = PSPT0(JROF)
    ENDDO
  ELSE
!   PLNSP should contain Ln(Ps)
    IF (LFPLOSP .AND. NLOSP == 0) THEN
!     PSPT0 contains Ln(Ps)
      DO JROF=KSTART,KPROF
        PLNSP(JROF) = PSPT0(JROF)
      ENDDO
    ELSE
!     PSPT0 contains (Ps)
      DO JROF=KSTART,KPROF
        PLNSP(JROF) = LOG(PSPT0(JROF))
      ENDDO
    ENDIF
  ENDIF
ENDIF

DO JLEVP=1,KLEVPDEP
  DO JROF=KSTART,KPROF
    PPDEP(JROF,JLEVP) = PPDEP0(JROF,KLVPPDEP(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVVDIV
  DO JROF=KSTART,KPROF
    PVDIV(JROF,JLEVP) = PVDIV0(JROF,KLVPVDIV(JLEVP))
  ENDDO
ENDDO

DO JLEVP=1,KLEVWVEL
  DO JROF=KSTART,KPROF
    PWVEL(JROF,JLEVP) = PWVEL0(JROF,KLVPWVEL(JLEVP))
  ENDDO
ENDDO

IF( LDUA01 ) THEN
  DO JLEVP = 1 , KLEVUA01
    DO JROF  = KSTART , KPROF
      PUA01(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA02 ) THEN
  DO JLEVP = 1 , KLEVUA02
    DO JROF  = KSTART , KPROF
      PUA02(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA03 ) THEN
  DO JLEVP = 1 , KLEVUA03
    DO JROF  = KSTART , KPROF
      PUA03(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA04 ) THEN
  DO JLEVP = 1 , KLEVUA04
    DO JROF  = KSTART , KPROF
      PUA04(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA05 ) THEN
  DO JLEVP = 1 , KLEVUA05
    DO JROF  = KSTART , KPROF
      PUA05(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA06 ) THEN
  DO JLEVP = 1 , KLEVUA06
    DO JROF  = KSTART , KPROF
      PUA06(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA07 ) THEN
  DO JLEVP = 1 , KLEVUA07
    DO JROF  = KSTART , KPROF
      PUA07(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA08 ) THEN
  DO JLEVP = 1 , KLEVUA08
    DO JROF  = KSTART , KPROF
      PUA08(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA09 ) THEN
  DO JLEVP = 1 , KLEVUA09
    DO JROF  = KSTART , KPROF
      PUA09(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA10 ) THEN
  DO JLEVP = 1 , KLEVUA10
    DO JROF  = KSTART , KPROF
      PUA10(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA11 ) THEN
  DO JLEVP = 1 , KLEVUA11
    DO JROF  = KSTART , KPROF
      PUA11(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA12 ) THEN
  DO JLEVP = 1 , KLEVUA12
    DO JROF  = KSTART , KPROF
      PUA12(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA13 ) THEN
  DO JLEVP = 1 , KLEVUA13
    DO JROF  = KSTART , KPROF
      PUA13(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA14 ) THEN
  DO JLEVP = 1 , KLEVUA14
    DO JROF  = KSTART , KPROF
      PUA14(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA15 ) THEN
  DO JLEVP = 1 , KLEVUA15
    DO JROF  = KSTART , KPROF
      PUA15(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF
IF( LDUA16 ) THEN
  DO JLEVP = 1 , KLEVUA16
    DO JROF  = KSTART , KPROF
      PUA16(JROF,JLEVP) = _ZERO_
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ENDPOS
