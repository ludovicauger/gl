!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACDIFV3 ( KIDIA, KFDIA, KLON, KTDIA, KLEV, KSTEP, &
 & PAPRS, PAPHI, PAPHIF, PCP, PDELP, PKTROV, PXTROV,         &
 & PR, PRDELP, PCHROV, PXHROV,                               &
 & PNEBQ, PQ, PQL, PQI, PU, PV, PT, PALPH, PLNPR,            &
 & PLML, PTH_FUN, PWW_FUN, PF_EPS,                           &
 & PDIFTS, PDIFTQ, PTKE, PTENDPTKE,                          &
 & PMN2_ES, PMN2_EQ, PMN2_DS, PMN2_DQ,                       &
 & PDIFTQL, PDIFTQI,                                         &
 & PDIFWQ, PDIFWS,                                           &  
 & PFCLL, PFCLN, PFCS, PFEVI, PFEVL, PFEVN,                  &
 & PGZ0, PRTI,                                               &
 & PSC_FEVI, PSC_FEVN, PSC_FCLL, PSC_FCLN,                   &
 & PTSTAR, PTSTAR2, PTSTARQ, PTSTAR2Q )

!-------------------------------------------------------------------------------
! ACDIFV3 - TOM TERMS CORRECTION
!-------------------------------------------------------------------------------

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!       F. Vana and J.-F. Geleyn, February 2011

!     Modifications.
!     --------------
!      J.-F. Geleyn  15-March-2011  option LDIFCONS
!      2011-06: M. Jerczynski - some cleaning to meet norms
!      I. Bastak-Duran, F. Vana 27-Jan-2012 : stabilization
!                            and various fixes
!      I. Bastak-Duran, R. Brozkova 19-Jan-2013 : TOMs computations
!      I. Bastak-Duran 22-October-2014: major rewriting.
!      P. Smerkol         Sep-2016: Cleaning.
!-----------------------------------------------------------------------

!--- INPUT ARGUMENTS -----------------------------------------------------------

! DIMENSIONS

! KIDIA      : START OF HORIZONTAL LOOP
! KFDIA      : END OF HORIZONTAL LOOP
! KLON       : HORIZONTAL DIMENSION
! KTDIA      : START OF THE VERTICAL LOOP IN PHYSICS (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL)
! KLEV       : END OF VERTICAL LOOP AND VERTICAL DIMENSION
! KSTEP      : NUMBER OF CURRENT TIME STEP                       

! PHYSICAL VARIABLES (ALPHABETICALLY FOR EACH CATEGORY)

! 1D 

! PCHROV     : EXCHANGE COEFFICIENT AT SURFACE FOR T AND Q RENORMALIZED WITH DENSITY AND VELOCITY
! PGZ0       : G TIMES ROUGHNESS LENGTH (CURRENT)
! PRTI       : INVERSE OF R*T AT SURFACE
! PSC_FCLL   : see below
! PSC_FCLN   : see below
! PSC_FEVI   : see below
! PSC_FEVN   : see below
! PSC_*      : MULTIPLICATORS FOR CORRESPONDING FLUXES - USED AFTER TOMs FOR UPDATE OF FLUXES
! PXHROV     : ANTI-FIBRILLATION COEFFICIENT FOR PCHROV

! 2D half levels (0:KLEV)

! PAPHI      : GEOPOTENTIAL ON HALF-LEVELS
! PAPRS      : PRESSURE ON HALF-LEVELS
! PF_EPS     : TERM ASSOCIATED WITH MIXING LENGTH CONVERSION L-l_m: F_epsilon
! PKTROV     : VERTICAL EXCHANGE COEFFICIENT FOR T AND Q IN KG/(M*M*S)
! PLML       : 'STATIC' TKE TYPE MIXING LENGTH
! PNEBQ      : Q FOR q_li DIFFUSION
! PMN2_DQ    : d(q_t)/dz
! PMN2_DS    : d(s_sL)/dz
! PMN2_EQ    : E_(q_t,s_sL)
! PMN2_ES    : E_(s_sL)
! PTH_FUN    : T_h - STABILITY FUNCTION FOR TOMs PARAMETERIZATION
! PWW_FUN    : F_ww - STABILITY FUNCTIONS FOR TOMs PARAMETERIZATION
! PXTROV     : ANTI-FIBRILLATION COEFFICIENT FOR PKTROV

! 2D full levels (1:KLEV)

! PALPH      : LOG(PAPRS(JLEV)/PAPRSF(JLEV)) (FOR HYDROSTATICS) (PAPRSF - PRESSURE ON FULL LEVELS)
! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS
! PCP        : SPECIFIC HEAT FOR AIR AT CONSTANT PRESSURE
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS
! PLNPR      : LOG(PAPRS(JLEV)/PAPRS(JLEV-1)) (FOR HYDROSTATICS)
! PR         : GAS CONSTANT FOR AIR
! PRDELP     : INVERSE OF PDELP
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOR
! PQI        : SPECIFIC QUANTITY OF ICE
! PQL        : SPECIFIC QUANTITY OF LIQUID WATER
! PU         : X-COMPONENT OF WIND - not needed in ACDIFV3! 
! PV         : Y-COMPONENT OF WIND - not needed in ACDIFV3!
! PT         : TEMPERATURE

!--- INPUT/OUTPUT ARGUMENTS ----------------------------------------------------

! 1D

! PDIFWQ     : TURBULENT FLUX OF SPECIFIC HUMIDITY (INCLUDING NEGATIVE Q) (LOCAL FROM ARP_GROUND_PARAM)
! PDIFWS     : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY) (LOCAL FROM ARP_GROUND PARAM)
! PFCLL      : LATENT HEAT FLUX OVER LIQUID WATER (OR WET SOIL)
! PFCLN      : LATENT HEAT FLUX OVER SNOW (OR ICE)
! PFCS       : SENSIBLE HEAT FLUX AT SURFACE
! PFEVI      : WATER VAPOR FLUX OVER FROZEN SOIL
! PFEVL      : WATER VAPOR FLUX OVER LIQUID WATER (OR WET SOIL)
! PFEVN      : WATER VAPOR FLUX OVER SNOW (OR ICE) AND FROZEN SOIL

! 2D half levels (0:KLEV)

! PDIFTS     : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY)
! PDIFTQ     : TURBULENT FLUX OF SPECIFIC HUMIDITY (INCLUDING NEGATIVE Q)

! 2D full levels (1:KLEV)

! PTKE       : TURBULENT KINETIC ENERGY
! PTENDPTKE  : TKE TENDENCY (USED BY PSEUDO-PROGNOSTIC TKE SCHEME).

!--- OUTPUT ARGUMENTS ----------------------------------------------------------

! 2D half levels (0:KLEV)

! PDIFTQL    : TURBULENT FLUX OF LIQUID WATER
! PDIFTQI    : TURBULENT FLUX OF ICE
! PTSTAR2    : ? (diagnostic)
! PTSTAR2Q   : ? (diagnostic)

! 2D full levels (1:KLEV)

! PTSTAR     : ? (diagnostic)
! PTSTARQ    : ? (diagnostic)

!----- MODULE IMPORTS ----------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMCST   , ONLY :  &
 & RG       ,RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD    ,RDT
USE YOMPHY   , ONLY : YRPHY
USE YOMPHY0  , ONLY : YRPHY0
USE YOMPHY2  , ONLY : YRPHY2

!------I/O PARAMETER DECLARATIONS ----------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKTROV(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXTROV(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCHROV(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXHROV(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEBQ(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQL(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQI(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTH_FUN(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW_FUN   (KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PF_EPS(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMN2_ES   (KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMN2_EQ   (KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMN2_DS (KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMN2_DQ (KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLML(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFTS(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFTQ(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTKE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENDPTKE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFTQL(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDIFTQI(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFCLL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFCLN(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFCS(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFEVI(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFEVL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFEVN(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFWQ(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIFWS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSC_FEVI(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSC_FEVN(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSC_FCLL(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSC_FCLN(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGZ0(KLON)  
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTI(KLON)  
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSTAR(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSTAR2(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSTARQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSTAR2Q(KLON,0:KLEV) 

!---- LOCAL VARIABLES DECLARATIONS ---------------------------------------------

! iterators
INTEGER(KIND=JPIM) :: JLEV, JLON, JITER
! number of TOMs solver iterations
INTEGER(KIND=JPIM) :: INITER
! switch for diffusion of q_li in retrieving condensates fluxes
REAL(KIND=JPRB)    :: ZCNEBDIFF
! temporaries for preliminary calculations 
REAL(KIND=JPRB)    :: ZTKES, ZTH, ZLV, ZLS, ZCPH, ZTLI, ZICE, ZLIQ, ZEISP, ZELSP, ZQSATI,       &
 &                    ZQSATL, ZDQSATI, ZDQSATL, ZDIFTQC, ZSIGN, ZTKE_CEPS2, ZRTI, ZDPHI,        &
 &                    ZPT_INS0_3, ZPT_INS0S_2, ZPT_INS0Q_2, ZPT_INS0_3Q, ZGAMMA, ZGDT, ZGDTI
REAL(KIND=JPRB)    :: ZTAU_TKE(KLON,0:KLEV), ZT_INSS_2(KLON,0:KLEV), ZT_INS0S_2(KLON,0:KLEV),   &
 &                    ZT_INS0Q_2(KLON,0:KLEV), ZAH_FUN(KLON,0:KLEV), ZRHO(KLON,0:KLEV),         &
 &                    ZT_INS0S_2A1(KLON,0:KLEV),ZT_INS0Q_2A1(KLON,0:KLEV),                      &
 &                    ZT_INS0S_2CR(KLON,0:KLEV),ZT_INS0Q_2CR(KLON,0:KLEV),                      &
 &                    ZPT_INS0_3II(KLON,0:KLEV),ZPT_INS0_1II(KLON,0:KLEV), ZLML(KLON,0:KLEV),   &
 &                    ZTAU3(KLON,0:KLEV), ZL2DFEPS2(KLON, 0:KLEV), ZIL2DFEPS2(KLON,0:KLEV),     &
 &                    ZTAUFEPSDL2(KLON,0:KLEV),ZKTROV(KLON,0:KLEV), ZCOEFA(KLON,0:KLEV),        &
 &                    ZALPHA1(KLON,0:KLEV), ZLVT(KLON,0:KLEV), ZPICE(KLON,0:KLEV)
REAL(KIND=JPRB)    :: ZT_INSS(KLON,KLEV), ZT_INS0S(KLON,KLEV), ZT_INS0Q(KLON,KLEV),             &
 &                    ZT_INSSQ(KLON,KLEV), ZPT_INS0_1(KLON,KLEV), ZFTENDPTKE(KLON,KLEV),        &
 &                    ZIPOI(KLON,KLEV), ZPOID(KLON,KLEV)
! temporaries for preparation for TOMs solver
REAL(KIND=JPRB)    :: ZEPS, ZRAP, ZSEC, ZRAPQ, ZSECQ, ZACVSST, ZIACVSST
REAL(KIND=JPRB)    :: ZXSTEST(KLON), ZXSTESTQ(KLON)
REAL(KIND=JPRB)    :: ZZZ(KLON,0:KLEV), ZTSTAR2(KLON,0:KLEV), ZKTROV2(KLON,0:KLEV),             &
 &                    ZKTROV2Q(KLON,0:KLEV), ZDIFTS2(KLON,0:KLEV),ZDIFTQ2(KLON,0:KLEV),         &
 &                    ZTSTAR2Q(KLON,0:KLEV)
REAL(KIND=JPRB)    :: ZSCG0(KLON,KLEV), ZQCG0(KLON,KLEV), ZTSTAR(KLON,KLEV), ZDIFSO(KLON,KLEV), &
 &                    ZDIFQO(KLON,KLEV), ZDIFSI(KLON,KLEV), ZDIFQI(KLON,KLEV),                  &
 &                    ZXSTAM(KLON,KLEV), ZXSTAP(KLON,KLEV), ZXSTAMQ(KLON,KLEV),                 &
 &                    ZXSTAPQ(KLON,KLEV), ZDELPM(KLON,KLEV), ZDELPP(KLON,KLEV),                 &
 &                    ZDELPMQ(KLON,KLEV), ZDELPPQ(KLON,KLEV), ZTSTARQ(KLON,KLEV),               &
 &                    ZCROSS(KLON,KLEV), ZCROSSQ(KLON,KLEV)
! temporaries for solver
REAL(KIND=JPRB)    :: ZELIM, ZMUL, ZELIMQ, ZMULQ
REAL(KIND=JPRB)    :: ZSUB1(KLON,KLEV), ZSUB1Q(KLON,KLEV), ZN1(KLON,KLEV), ZN2(KLON,KLEV),      &
 &                    ZCORS(KLON,KLEV), ZCORQ(KLON,KLEV)
! temporaries for TOMs corrections to fluxes conversion
REAL(KIND=JPRB)    :: ZD_DIFWQ, ZD_DIFWS
REAL(KIND=JPRB)    :: ZDIFTSTOM(KLON,0:KLEV), ZDIFTQTOM(KLON,0:KLEV)
!temporaries for retrieving the condensates fluxes
REAL(KIND=JPRB)    :: ZQL(KLON), ZQI(KLON), ZDTQFL(KLON), ZDTQFI(KLON)
REAL(KIND=JPRB)    :: ZDUTQL(KLON,0:KLEV), ZDUTQI(KLON,0:KLEV), ZDDTQL(KLON,0:KLEV),            &
 &                    ZDDTQI(KLON,0:KLEV)
! temporaries for upgrading the TKE increment with TOMs corrections influence
REAL(KIND=JPRB)    :: ZTERM_II_1, ZTERM_II_2
! dr hook handle
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!---- INCLUDES -----------------------------------------------------------------

#include "fcttrm.func.h"
#include "fctdoi.func.h"

!---- DR HOOK CALL -------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ACDIFV3',0,ZHOOK_HANDLE)
ASSOCIATE(GCISMIN=>YRPHY0%GCISMIN, VKARMN=>YRPHY0%VKARMN, &
 & ENT_LAMBDA=>YRPHY0%ENT_LAMBDA, RDTFAC=>YRPHY0%RDTFAC, &
 & ETKE_KA2=>YRPHY0%ETKE_KA2, ETKE_KA3=>YRPHY0%ETKE_KA3, &
 & ETKE_BETA_EPS=>YRPHY0%ETKE_BETA_EPS, ETKE_KA1=>YRPHY0%ETKE_KA1, &
 & NUPTKE=>YRPHY0%NUPTKE, C_EPSILON=>YRPHY0%C_EPSILON, &
 & ETKE_CG01=>YRPHY0%ETKE_CG01, ETKE_CG03=>YRPHY0%ETKE_CG03, &
 & ETKE_CG02=>YRPHY0%ETKE_CG02, ALMAV=>YRPHY0%ALMAV, &
 & ETKE_GAMMA_EPS=>YRPHY0%ETKE_GAMMA_EPS, &
 & TSPHY=>YRPHY2%TSPHY, &
 & NDIFFNEB=>YRPHY%NDIFFNEB, LCOEFK_FLX=>YRPHY%LCOEFK_FLX, &
 & LCOEFK_TOMS=>YRPHY%LCOEFK_TOMS, LDIFCONS=>YRPHY%LDIFCONS)

!-------------------------------------------------------------------------------
! I - Initialization of constants
!-------------------------------------------------------------------------------

ZTKE_CEPS2 = C_EPSILON * C_EPSILON * 0.25_JPRB

ZGDT = RG * TSPHY

ZGDTI = 1.0_JPRB / ZGDT

ZEPS = EPSILON(1.0_JPRB) * 1.E+4_JPRB

ZACVSST = 2.0_JPRB                              ! only used in commented out code

ZIACVSST = 1.0_JPRB / ZACVSST                   ! only used in commented out code

ZGAMMA = 1.0_JPRB

IF(NDIFFNEB==0) THEN                            ! switch for diffusion of q_li
  ZCNEBDIFF = 0.0_JPRB
ELSE
  ZCNEBDIFF = 1.0_JPRB
ENDIF

INITER=2                                        ! number of TOMs solver iterations

!-------------------------------------------------------------------------------
! II - preliminary calculations that can be done outside the solver iterations
!-------------------------------------------------------------------------------
! --- calculation of ZPOID = dp/(g*dt) and ZIPOI = (g*dt)/dp used for divergence operator
DO JLEV=KTDIA,KLEV
  DO JLON=KIDIA,KFDIA
    ZPOID(JLON,JLEV)=PDELP(JLON,JLEV)*ZGDTI
    ZIPOI(JLON,JLEV)=PRDELP(JLON,JLEV)*ZGDT
  ENDDO
ENDDO

IF(LCOEFK_TOMS) THEN

  ! --- TKE increment 
  ZFTENDPTKE(KIDIA:KFDIA,KTDIA:KLEV)=PTENDPTKE(KIDIA:KFDIA,KTDIA:KLEV)*TSPHY+PTKE(KIDIA:KFDIA,KTDIA:KLEV)

  ! --- TAU and L calculation - on half levels
  ! standard levels
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZTKES=0.5_JPRB*(ZFTENDPTKE(JLON,JLEV)+ZFTENDPTKE(JLON,JLEV+1))
      ZLML(JLON,JLEV)=PLML(JLON,JLEV)
      ZTAU_TKE(JLON,JLEV)=2.0_JPRB*ZLML(JLON,JLEV)/(sqrt(ZTKES)*C_EPSILON*PF_EPS(JLON,JLEV))
      ZTAU_TKE(JLON,JLEV)=ZTAU_TKE(JLON,JLEV)+ETKE_BETA_EPS*TSPHY                                  ! small tau_epsilon security
      ZTAU_TKE(JLON,JLEV)=ZTAU_TKE(JLON,JLEV)/(1.0_JPRB+ETKE_GAMMA_EPS/TSPHY*ZTAU_TKE(JLON,JLEV))  ! large tau_epsilon security
      ZLML(JLON,JLEV)=ZTAU_TKE(JLON,JLEV)*sqrt(ZTKES)*C_EPSILON/2.0_JPRB*PF_EPS(JLON,JLEV)         ! recalculation with secure tau
    ENDDO
  ENDDO
  ! surface
  ! Here to gain higher consistency between L and E for the lower TOMs solver boundary
  ! The lowest half level is suplied by L and e of the lowest full level (ZLML and ZFTENDPTKE)
  DO JLON=KIDIA,KFDIA
    ZTKES=ZFTENDPTKE(JLON,KLEV)
    ZLML(JLON,KLEV)=PLML(JLON,KLEV)*(PGZ0(JLON)+PAPHIF(JLON,KLEV)-PAPHI(JLON,KLEV))/PGZ0(JLON) 
    ZTAU_TKE(JLON,KLEV)=2.0_JPRB*ZLML(JLON,KLEV)/(sqrt(ZTKES)*C_EPSILON*PF_EPS(JLON,KLEV))
    ZTAU_TKE(JLON,KLEV)=ZTAU_TKE(JLON,KLEV)+ETKE_BETA_EPS*TSPHY                                     ! small tau_epsilon security
    ZTAU_TKE(JLON,KLEV)=ZTAU_TKE(JLON,KLEV)/(1.0_JPRB+ETKE_GAMMA_EPS/TSPHY*ZTAU_TKE(JLON,KLEV))     ! large tau_epsilon security
    ZLML(JLON,KLEV)=ZTAU_TKE(JLON,KLEV)*sqrt(ZTKES)*C_EPSILON/2.0_JPRB*PF_EPS(JLON,KLEV)            ! recalculation with secure tau
  ENDDO
  ! top
  ZTAU_TKE(KIDIA:KFDIA,KTDIA-1)=ZTAU_TKE(KIDIA:KFDIA,KTDIA)
  ZLML(KIDIA:KFDIA,KTDIA-1)=ZLML(KIDIA:KFDIA,KTDIA)

  ! --- DENSITY calculation - on half levels
  ! surface
  DO JLON=KIDIA,KFDIA
    ZRHO(JLON,KLEV)=PAPRS(JLON,KLEV)*PRTI(JLON)
  ENDDO
  ! standard levels
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZRHO(JLON,JLEV)=2._JPRB/(PR(JLON,JLEV)*PT(JLON,JLEV)+PR(JLON,JLEV+1)*PT(JLON,JLEV+1))*PAPRS(JLON,JLEV)
    ENDDO
  ENDDO
  ! top
  ZRHO(KIDIA:KFDIA,KTDIA-1)=ZRHO(KIDIA:KFDIA,KTDIA)

  ! --- T_cr^qs, T_cr^sq, K_cr^qs, K_cr^sq terms calculation - full levels
  ! ----------------------------------------------------------------------------
  ! ZT_INS0S_2A1 = (4/C_epsilon^2)*T_cr^qs      ZT_INS0Q_2A1 = (4/C_epsilon^2)*T_cr^sq
  ! ZT_INS0S_2CR = e_k*K_cr^sq                  ZT_INS0Q_2CR = e_k*K_cr^qs 
  ! ----------------------------------------------------------------------------
  ! temporaries
  DO JLEV=KTDIA-1,KLEV
    DO JLON=KIDIA,KFDIA
      ZTAU3(JLON,JLEV)=ZTAU_TKE(JLON,JLEV)**3
      ZL2DFEPS2(JLON,JLEV)=(ZLML(JLON,JLEV)/PF_EPS(JLON,JLEV))**2
      ZIL2DFEPS2(JLON,JLEV)=1.0_JPRB/ZL2DFEPS2(JLON,JLEV)
      ZTAUFEPSDL2(JLON,JLEV)=(ZTAU_TKE(JLON,JLEV)*PF_EPS(JLON,JLEV)/ZLML(JLON,JLEV))**2
    ENDDO
  ENDDO
  ! standard levels and surface
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZT_INS0S_2A1(JLON,JLEV)=-0.06_JPRB*ETKE_CG01*ETKE_KA1*PMN2_DQ(JLON,JLEV)*ZTAU3(JLON,JLEV)*ZIL2DFEPS2(JLON,JLEV)
      ZT_INS0Q_2A1(JLON,JLEV)=-0.06_JPRB*ETKE_CG01*ETKE_KA1*PMN2_DS(JLON,JLEV)*ZTAU3(JLON,JLEV)*ZIL2DFEPS2(JLON,JLEV)
      ZT_INS0S_2CR(JLON,JLEV)=PWW_FUN(JLON,JLEV)*PMN2_ES(JLON,JLEV)*ZL2DFEPS2(JLON,JLEV)
      ZT_INS0Q_2CR(JLON,JLEV)=PWW_FUN(JLON,JLEV)*PMN2_EQ(JLON,JLEV)*ZL2DFEPS2(JLON,JLEV)
    ENDDO
  ENDDO
  ! top
  !ZT_INS0S_2A1(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
  ZT_INS0S_2A1(KIDIA:KFDIA,KTDIA-1)=ZT_INS0S_2A1(KIDIA:KFDIA,KTDIA)
  !ZT_INS0Q_2A1(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
  ZT_INS0Q_2A1(KIDIA:KFDIA,KTDIA-1)=ZT_INS0Q_2A1(KIDIA:KFDIA,KTDIA)
  ZT_INS0S_2CR(KIDIA:KFDIA,KTDIA-1)=ZT_INS0S_2CR(KIDIA:KFDIA,KTDIA)
  ZT_INS0Q_2CR(KIDIA:KFDIA,KTDIA-1)=ZT_INS0Q_2CR(KIDIA:KFDIA,KTDIA)

  ! --- calculation of temporaries for calculating T** terms later
  ! ----------------------------------------------------------------------------
  ! ZPT_INS0_3II, ZPT_INS0_1II, ZT_INSS_2, ZT_INS0S_2, ZT_INS0Q_2, ZPT_INS0_1,
  ! ZPT_INS0_3, ZPT_INSO_3Q, ZPT_INS0S_2, ZPT_INS0Q_2, ZT_INS0S, ZT_INSOQ, ZT_INSS, ZT_INSSQ
  ! ----------------------------------------------------------------------------
  ! half level quantities - standard levels and surface
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZPT_INS0_3II(JLON,JLEV)=ZRHO(JLON,JLEV)*PWW_FUN(JLON,JLEV)*ZLML(JLON,JLEV)**2
      ZPT_INS0_1II(JLON,JLEV)=ZPT_INS0_3II(JLON,JLEV)/ZTAU_TKE(JLON,JLEV)
    ENDDO
  ENDDO
  ! half level quantities - top
  ZPT_INS0_3II(KIDIA:KFDIA,KTDIA-1)=ZPT_INS0_3II(KIDIA:KFDIA,KTDIA)
  ZPT_INS0_1II(KIDIA:KFDIA,KTDIA-1)=ZPT_INS0_1II(KIDIA:KFDIA,KTDIA)
  ! full level quantities - standard levels and surface
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZT_INSS_2(JLON,JLEV)=ETKE_CG02*ETKE_KA2*ZTKE_CEPS2*ZTKE_CEPS2*ZTAU3(JLON,JLEV)*ZTAU_TKE(JLON,JLEV)                  &
       &                   *ZIL2DFEPS2(JLON,JLEV)/ZRHO(JLON,JLEV)
      ZT_INS0S_2(JLON,JLEV)=PWW_FUN(JLON,JLEV)                                                                            &
       &                    *(-0.06_JPRB*ETKE_CG01*ETKE_KA1*PMN2_ES(JLON,JLEV)*PMN2_DS(JLON,JLEV)*ZTAU3(JLON,JLEV)        &
       &                      +0.3_JPRB*ETKE_CG03*ETKE_KA3*ZTAU_TKE(JLON,JLEV))
      ZT_INS0Q_2(JLON,JLEV)=PWW_FUN(JLON,JLEV)                                                                            &
       &                    *(-0.06_JPRB*ETKE_CG01*ETKE_KA1*PMN2_EQ(JLON,JLEV)*PMN2_DQ(JLON,JLEV)*ZTAU3(JLON,JLEV)        &
       &                      +0.3_JPRB*ETKE_CG03*ETKE_KA3*ZTAU_TKE(JLON,JLEV))
      ZPT_INS0_1(JLON,JLEV)=PRDELP(JLON,JLEV)*(ZPT_INS0_1II(JLON,JLEV)-ZPT_INS0_1II(JLON,JLEV-1))
      ZPT_INS0_3=-PRDELP(JLON,JLEV)*(ZPT_INS0_3II(JLON,JLEV-1)*PMN2_ES(JLON,JLEV-1)                                       &
       &                             -ZPT_INS0_3II(JLON,JLEV)*PMN2_ES(JLON,JLEV))
      ZPT_INS0_3Q=-PRDELP(JLON,JLEV)*(ZPT_INS0_3II(JLON,JLEV-1)*PMN2_EQ(JLON,JLEV-1)                                      &
       &                              -ZPT_INS0_3II(JLON,JLEV)*PMN2_EQ(JLON,JLEV))
      ZPT_INS0S_2=PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*PMN2_DS(JLON,JLEV-1)*ZTAU3(JLON,JLEV-1)*ZIL2DFEPS2(JLON,JLEV-1)       &
       &          +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*PMN2_DS(JLON,JLEV)*ZTAU3(JLON,JLEV)*ZIL2DFEPS2(JLON,JLEV)
      ZPT_INS0Q_2=PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*PMN2_DQ(JLON,JLEV-1)*ZTAU3(JLON,JLEV-1)*ZIL2DFEPS2(JLON,JLEV-1)       &
       &          +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*PMN2_DQ(JLON,JLEV)*ZTAU3(JLON,JLEV)*ZIL2DFEPS2(JLON,JLEV)
      ZT_INS0S(JLON,JLEV)=RG*RG*(-0.06_JPRB*ETKE_CG01*ETKE_KA1*ZPT_INS0S_2*ZPT_INS0_3                                     &
       &                         +0.3_JPRB*ETKE_CG03*ETKE_KA3*ZPT_INS0_1(JLON,JLEV)                                       &
       &                         *(PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*ZTAUFEPSDL2(JLON,JLEV-1)                             &
       &                           +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*ZTAUFEPSDL2(JLON,JLEV)))
      ZT_INS0Q(JLON,JLEV)=RG*RG*(-0.06_JPRB*ETKE_CG01*ETKE_KA1*ZPT_INS0Q_2*ZPT_INS0_3Q                                    &
       &                         +0.3_JPRB*ETKE_CG03*ETKE_KA3*ZPT_INS0_1(JLON,JLEV)                                       &
       &                         *(PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*ZTAUFEPSDL2(JLON,JLEV-1)                             &
       &                           +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*ZTAUFEPSDL2(JLON,JLEV)))
      ZT_INSS(JLON,JLEV)=RG*RG*RG*ETKE_CG02*ETKE_KA2*ZTKE_CEPS2                                                           &
       &                 *(PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)                                                              &
       &                   *ZIL2DFEPS2(JLON,JLEV-1)*ZTAU3(JLON,JLEV-1)*PMN2_ES(JLON,JLEV-1)                               &
       &                   +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))                                                  &
       &                   *ZIL2DFEPS2(JLON,JLEV)*ZTAU3(JLON,JLEV)*PMN2_ES(JLON,JLEV))
      ZT_INSSQ(JLON,JLEV)=RG*RG*RG*ETKE_CG02*ETKE_KA2*ZTKE_CEPS2                                                          &
       &                  *(PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)                                                             &
       &                    *ZIL2DFEPS2(JLON,JLEV-1)*ZTAU3(JLON,JLEV-1)*PMN2_EQ(JLON,JLEV-1)                              &
       &                    +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))                                                 &
       &                    *ZIL2DFEPS2(JLON,JLEV)*ZTAU3(JLON,JLEV)*PMN2_EQ(JLON,JLEV))
    ENDDO
  ENDDO
  ! full level quantities - top
  ZT_INS0S_2(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
  ZT_INS0Q_2(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
  ZT_INSS_2(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB

  ! -------- consistently prolongate the exchange coefficient ZKTROV to surface,
  ! -------- taking into account the dry anti-fibrillation (monotonicity of PXTROV already ensured in ACDIFV1)
  ! ZAH_FUN temporary - standard levels
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZRTI=2._JPRB/(PR(JLON,JLEV)*PT(JLON,JLEV)+PR(JLON,JLEV+1)*PT(JLON,JLEV+1))
      ZDPHI=PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)
      ZAH_FUN(JLON,JLEV)=ETKE_CG03*ETKE_KA3*PTH_FUN(JLON,JLEV)*ZTKE_CEPS2*ZTAU_TKE(JLON,JLEV)/(ZLML(JLON,JLEV))**2 &
       &                 *PKTROV(JLON,JLEV)/(PAPRS(JLON,JLEV)*ZRTI*RG/ZDPHI)
    ENDDO
  ENDDO
  ! ZAH_FUN temporary - top
  ZAH_FUN (KIDIA:KFDIA,KTDIA-1)=ZAH_FUN (KIDIA:KFDIA,KTDIA)
  ! ZAH_FUN temporary - surface
  ZAH_FUN (KIDIA:KFDIA,KLEV)=ZAH_FUN (KIDIA:KFDIA,KLEV-1)
  ! exchange coefficient top
  DO JLON=KIDIA,KFDIA
    ZKTROV(JLON,KTDIA-1)=0.0_JPRB
  ENDDO
  ! exchange coefficient intermediate
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZKTROV(JLON,JLEV)=PKTROV(JLON,JLEV)*PXTROV(JLON,JLEV)
      ZKTROV(JLON,JLEV)=ZKTROV(JLON,JLEV)*TSPHY/(TSPHY+ZGAMMA*ZTAU_TKE(JLON,JLEV)*ZAH_FUN(JLON,JLEV))   ! scaling
    ENDDO
  ENDDO
  ! exchange coefficient surface 
  DO JLON=KIDIA,KFDIA
    ZKTROV(JLON,KLEV)=PCHROV(JLON)*PXHROV(JLON)
    ZKTROV(JLON,KLEV)=ZKTROV(JLON,KLEV)*TSPHY/(TSPHY+ZGAMMA*ZTAU_TKE(JLON,KLEV)*ZAH_FUN(JLON,KLEV))   ! scaling
  ENDDO

ENDIF  ! IF(LCOEFK_TOMS)

! --- preparation for retrieving the condensates fluxes.
IF (LDIFCONS) THEN
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZTH               = (PT(JLON,JLEV)+PT(JLON,JLEV+1))*0.5_JPRB
      ZLV               = FOLH(ZTH,0.0_JPRB)
      ZLS               = FOLH(ZTH,1.0_JPRB)
      ZPICE(JLON,JLEV)  = FONICE(ZTH)
      ZCPH              = (PCP(JLON,JLEV)+PCP(JLON,JLEV+1))*0.5_JPRB
      ZTLI              = ZTH-0.5_JPRB*(ZLV*(PQL(JLON,JLEV)+PQL(JLON,JLEV+1))+ZLS*(PQI(JLON,JLEV)+PQI(JLON,JLEV+1)))/ZCPH
      ZICE              = ZPICE(JLON,JLEV)
      ZLIQ              = 1.0_JPRB-ZICE
      ZLVT(JLON,JLEV)   = ZLV*ZLIQ+ZLS*ZICE
      ZEISP             = FOEW(ZTLI,1.0_JPRB)/PAPRS(JLON,JLEV)
      ZELSP             = FOEW(ZTLI,0.0_JPRB)/PAPRS(JLON,JLEV)
      ZQSATI            = FOQS(ZEISP)
      ZQSATL            = FOQS(ZELSP)
      ZDQSATI           = ZQSATI* FOLH(ZTLI,1.0_JPRB)/(RV*ZTLI*ZTLI*ZCPH)
      ZDQSATL           = ZQSATL* FOLH(ZTLI,0.0_JPRB)/(RV*ZTLI*ZTLI*ZCPH)
      ZALPHA1(JLON,JLEV)= ZLIQ*ZDQSATL+ZICE*ZDQSATI
      ZCOEFA(JLON,JLEV) = ZCNEBDIFF*PNEBQ(JLON,JLEV)/((1.0_JPRB+ZDQSATL*ZLV)*ZLIQ+(1.0_JPRB+ZDQSATI*ZLS)*ZICE)
    ENDDO
  ENDDO
ENDIF

!-------------------------------------------------------------------------------
! III - preparation for the TOMs solver
!-------------------------------------------------------------------------------
! ZTSTAR(KLEV) - T*^(-1)       ZTSTAR2(0:KLEV) - T**
! ZDIFSO(KLEV) - s_sL*-s_sL-   ZDIFQO(KLEV)    - q-t*-q-t-
!-------------------------------------------------------------------------------
IF(LCOEFK_TOMS) THEN
  ! --- saving heat and moisture fluxes on all levels into temporaries 
  ZDIFTS2(KIDIA:KFDIA,KTDIA-1:KLEV)=PDIFTS(KIDIA:KFDIA,KTDIA-1:KLEV)
  ZDIFTQ2(KIDIA:KFDIA,KTDIA-1:KLEV)=PDIFTQ(KIDIA:KFDIA,KTDIA-1:KLEV)

  ! solver iteration loop
  DO JITER=1,INITER

    ! --- calculate s_sL*-s_sL-, q-t*-q-t- (actually -(dt*d(flux)/dz)), store them as increments,
    !     and calculate T*^(-1) and T** and some other temporaries
    !     standard levels and surface
    !cdir unroll=8
    DO JLEV=KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZDIFSO(JLON,JLEV)=ZIPOI(JLON,JLEV)*(PDIFTS(JLON,JLEV-1)-PDIFTS(JLON,JLEV))
        ZDIFQO(JLON,JLEV)=ZIPOI(JLON,JLEV)*(PDIFTQ(JLON,JLEV-1)-PDIFTQ(JLON,JLEV))
        ZDIFSI(JLON,JLEV)=ZDIFSO(JLON,JLEV)
        ZDIFQI(JLON,JLEV)=ZDIFQO(JLON,JLEV)

        ZTSTAR(JLON,JLEV)=ZT_INS0S(JLON,JLEV)+PRDELP(JLON,JLEV)*ZT_INSS(JLON,JLEV)                              &
         &                *(ZDIFTS2(JLON,JLEV-1)*ZTAU_TKE(JLON,JLEV-1)-ZDIFTS2(JLON,JLEV)*ZTAU_TKE(JLON,JLEV))
        ZTSTARQ(JLON,JLEV)=ZT_INS0Q(JLON,JLEV)+PRDELP(JLON,JLEV)*ZT_INSSQ(JLON,JLEV)                            &
         &                 *(ZDIFTQ2(JLON,JLEV-1)*ZTAU_TKE(JLON,JLEV-1)-ZDIFTQ2(JLON,JLEV)*ZTAU_TKE(JLON,JLEV))
        ZXSTAP(JLON,JLEV)=ZTSTAR(JLON,JLEV)+ABS(ZTSTAR(JLON,JLEV))
        ZXSTAM(JLON,JLEV)=ZTSTAR(JLON,JLEV)-ABS(ZTSTAR(JLON,JLEV))
        ZXSTAPQ(JLON,JLEV)=ZTSTARQ(JLON,JLEV)+ABS(ZTSTARQ(JLON,JLEV))
        ZXSTAMQ(JLON,JLEV)=ZTSTARQ(JLON,JLEV)-ABS(ZTSTARQ(JLON,JLEV))
        ! averaging to full levels
        ZCROSS(JLON,JLEV)=PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*ZT_INS0S_2CR(JLON,JLEV-1)                                     &
         &                +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*ZT_INS0S_2CR(JLON,JLEV)
        ZCROSSQ(JLON,JLEV)=PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*ZT_INS0Q_2CR(JLON,JLEV-1)                                    &
         &                +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*ZT_INS0Q_2CR(JLON,JLEV)
        ZTSTAR2(JLON,JLEV)=MAX(0._JPRB,ZT_INS0S_2(JLON,JLEV)-ZT_INSS_2(JLON,JLEV)*PMN2_ES(JLON,JLEV)*ZDIFTS2(JLON,JLEV))
        ZTSTAR2Q(JLON,JLEV)=MAX(0._JPRB,ZT_INS0Q_2(JLON,JLEV)-ZT_INSS_2(JLON,JLEV)*PMN2_EQ(JLON,JLEV)*ZDIFTQ2(JLON,JLEV))
      ENDDO
    ENDDO
    ! top and surface
    ZTSTAR2(KIDIA:KFDIA,KTDIA-1)=ZTSTAR2(KIDIA:KFDIA,KTDIA)
    ZTSTAR2(KIDIA:KFDIA,KLEV)=0.0_JPRB
    ZTSTAR2Q(KIDIA:KFDIA,KTDIA-1)=ZTSTAR2Q(KIDIA:KFDIA,KTDIA)
    ZTSTAR2Q(KIDIA:KFDIA,KLEV)=0.0_JPRB

    ! --- write diagnostic variables
    PTSTAR2(:,:)=ZTSTAR2(:,:)
    PTSTAR(:,:)=ZTSTAR(:,:)
    PTSTAR2Q(:,:)=ZTSTAR2Q(:,:)
    PTSTARQ(:,:)=ZTSTARQ(:,:)

    ! --- calculate a term to simplify the solver (ZZZ) - on half levels
    !     and temporaries ZKTROV2, ZKTROV2Q and update the ZXSTA variables with ZZZ
    ! top
    DO JLON=KIDIA,KFDIA
      ZZZ(JLON,KTDIA-1)=0.0_JPRB
      ZKTROV2(JLON,KTDIA-1)=0.0_JPRB
    ENDDO
    ! standard levels
    DO JLEV=KTDIA,KLEV-1
      DO JLON=KIDIA,KFDIA
        !ZZZ(JLON,JLEV)=0.5_JPRB*ZKTROV(JLON,JLEV)*(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1))/RG*PTH_FUN(JLON,JLEV)
        ! cheat ?!    
        ZZZ(JLON,JLEV)=0.5_JPRB*ZKTROV(JLON,JLEV)*(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1))/RG*PTH_FUN(JLON,JLEV)/TSPHY
        ZKTROV2(JLON,JLEV)=ZKTROV(JLON,JLEV)*(1.0_JPRB+PTH_FUN(JLON,JLEV)*ZTSTAR2(JLON,JLEV)/TSPHY)
        ZKTROV2Q(JLON,JLEV)=ZKTROV(JLON,JLEV)*(1.0_JPRB+PTH_FUN(JLON,JLEV)*ZTSTAR2Q(JLON,JLEV)/TSPHY)
      ENDDO
    ENDDO
    ! surface
    DO JLON=KIDIA,KFDIA
      ! ZZZ(JLON,KLEV)=0.5_JPRB*ZKTROV(JLON,KLEV)*(PAPHIF(JLON,KLEV)-PAPHI(JLON,KLEV))/RG*PTH_FUN(JLON,KLEV)
      ! cheat ?!    
      ZZZ(JLON,KLEV)=0.5_JPRB*ZKTROV(JLON,KLEV)*(PAPHIF(JLON,KLEV)-PAPHI(JLON,KLEV))/RG*PTH_FUN(JLON,KLEV)/TSPHY
      ZKTROV2(JLON,KLEV)=ZKTROV(JLON,KLEV)*(1.0_JPRB+PTH_FUN(JLON,KLEV)*ZTSTAR2(JLON,KLEV)/TSPHY)
      ZKTROV2Q(JLON,KLEV)=ZKTROV(JLON,KLEV)*(1.0_JPRB+PTH_FUN(JLON,KLEV)*ZTSTAR2Q(JLON,KLEV)/TSPHY)
    ENDDO
    ! update ZXSTA variables
    DO JLEV=KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZXSTAP(JLON,JLEV)=ZXSTAP(JLON,JLEV)*ZZZ(JLON,JLEV-1)
        ZXSTAM(JLON,JLEV)=ZXSTAM(JLON,JLEV)*ZZZ(JLON,JLEV)
        ZXSTAPQ(JLON,JLEV)=ZXSTAPQ(JLON,JLEV)*ZZZ(JLON,JLEV-1)
        ZXSTAMQ(JLON,JLEV)=ZXSTAMQ(JLON,JLEV)*ZZZ(JLON,JLEV)
      ENDDO
    ENDDO

    ! --- protection against non-linear instability; sharing the dp resource via a guess
    DO JLON=KIDIA,KFDIA
      ZXSTEST(JLON)=0.0_JPRB
      ZXSTESTQ(JLON)=0.0_JPRB
    ENDDO
    DO JLEV=KLEV-1,KTDIA,-1
      DO JLON=KIDIA,KFDIA
        ZXSTEST(JLON)=ZXSTEST(JLON)+(ZXSTAM(JLON,JLEV)-ZXSTEST(JLON))                                    &
         &            /(1.0_JPRB+(MAX(0.0_JPRB,ZXSTEST(JLON)-ZXSTAM(JLON,JLEV))*PRDELP(JLON,JLEV+1)))
        ZDELPM(JLON,JLEV+1)=MAX(ZEPS*PDELP(JLON,JLEV+1),-ZXSTAM(JLON,JLEV)+ZXSTEST(JLON))
        ZXSTESTQ(JLON)=ZXSTESTQ(JLON)+(ZXSTAMQ(JLON,JLEV)-ZXSTESTQ(JLON))                                &
         &             /(1.0_JPRB+(MAX(0.0_JPRB,ZXSTESTQ(JLON)-ZXSTAMQ(JLON,JLEV))*PRDELP(JLON,JLEV+1)))
        ZDELPMQ(JLON,JLEV+1)=MAX(ZEPS*PDELP(JLON,JLEV+1),-ZXSTAMQ(JLON,JLEV)+ZXSTESTQ(JLON))
      ENDDO
    ENDDO
    DO JLON=KIDIA,KFDIA
      ZXSTEST(JLON)=0.0_JPRB
      ZXSTESTQ(JLON)=0.0_JPRB
    ENDDO
    DO JLEV=KTDIA+1,KLEV
      DO JLON=KIDIA,KFDIA
        ZXSTEST(JLON)=ZXSTEST(JLON)+(ZXSTAP(JLON,JLEV)-ZXSTEST(JLON))                                    &
         &            /(1.0_JPRB+(MAX(0.0_JPRB,ZXSTAP(JLON,JLEV)-ZXSTEST(JLON))*PRDELP(JLON,JLEV-1)))
        ZDELPP(JLON,JLEV-1)=MAX(ZEPS*PDELP(JLON,JLEV-1),ZXSTAP(JLON,JLEV)-ZXSTEST(JLON))
        ZXSTESTQ(JLON)=ZXSTESTQ(JLON)+(ZXSTAPQ(JLON,JLEV)-ZXSTESTQ(JLON))                                &
         &             /(1.0_JPRB+(MAX(0.0_JPRB,ZXSTAPQ(JLON,JLEV)-ZXSTESTQ(JLON))*PRDELP(JLON,JLEV-1)))
        ZDELPPQ(JLON,JLEV-1)=MAX(ZEPS*PDELP(JLON,JLEV-1),ZXSTAPQ(JLON,JLEV)-ZXSTESTQ(JLON))
      ENDDO
    ENDDO
    DO JLEV=KTDIA+1,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZRAP=MAX(ZEPS,MIN(1.0_JPRB-ZEPS,ZDELPM(JLON,JLEV)/(ZDELPM(JLON,JLEV)+ZDELPP(JLON,JLEV))))
        ZDELPM(JLON,JLEV)=PDELP(JLON,JLEV)*ZRAP
        ZDELPP(JLON,JLEV)=PDELP(JLON,JLEV)*(1.0_JPRB-ZRAP)
        ZRAPQ=MAX(ZEPS,MIN(1.0_JPRB-ZEPS,ZDELPMQ(JLON,JLEV)/(ZDELPMQ(JLON,JLEV)+ZDELPPQ(JLON,JLEV))))
        ZDELPMQ(JLON,JLEV)=PDELP(JLON,JLEV)*ZRAPQ
        ZDELPPQ(JLON,JLEV)=PDELP(JLON,JLEV)*(1.0_JPRB-ZRAPQ)
      ENDDO
    ENDDO
    DO JLON=KIDIA,KFDIA
      ZDELPP(JLON,KTDIA)=PDELP(JLON,KTDIA)
      ZDELPM(JLON,KLEV) =PDELP(JLON,KLEV)
      ZDELPPQ(JLON,KTDIA)=PDELP(JLON,KTDIA)
      ZDELPMQ(JLON,KLEV) =PDELP(JLON,KLEV)
    ENDDO

    ! --- protection against non-linear instability; actual symmetric implementation
    DO JLEV=KLEV-1,KTDIA,-1
      DO JLON=KIDIA,KFDIA
        ZSEC=MAX(0.0_JPRB,(ZXSTAM(JLON,JLEV+1)-ZXSTAM(JLON,JLEV))/ZDELPM(JLON,JLEV+1))
        !ZSEC=(1.0_JPRB+ZSEC**ZACVSST)**ZIACVSST
        ZSEC=SQRT(1.0_JPRB+ZSEC*ZSEC)
        ZXSTAM(JLON,JLEV)=ZXSTAM(JLON,JLEV+1)+(ZXSTAM(JLON,JLEV)-ZXSTAM(JLON,JLEV+1))/ZSEC
        ZSECQ=MAX(0.0_JPRB,(ZXSTAMQ(JLON,JLEV+1)-ZXSTAMQ(JLON,JLEV))/ZDELPMQ(JLON,JLEV+1))
        !ZSECQ=(1.0_JPRB+ZSECQ**ZACVSST)**ZIACVSST
        ZSECQ=SQRT(1.0_JPRB+ZSECQ*ZSECQ)
        ZXSTAMQ(JLON,JLEV)=ZXSTAMQ(JLON,JLEV+1)+(ZXSTAMQ(JLON,JLEV)-ZXSTAMQ(JLON,JLEV+1))/ZSECQ
      ENDDO
    ENDDO
    DO JLEV=KTDIA+1,KLEV
      DO JLON=KIDIA,KFDIA
        ZSEC=MAX(0.0_JPRB,(ZXSTAP(JLON,JLEV)-ZXSTAP(JLON,JLEV-1))/ZDELPP(JLON,JLEV-1))
        !ZSEC=(1.0_JPRB+ZSEC**ZACVSST)**ZIACVSST
        ZSEC=SQRT(1.0_JPRB+ZSEC*ZSEC)
        ZXSTAP(JLON,JLEV)=ZXSTAP(JLON,JLEV-1)+(ZXSTAP(JLON,JLEV)-ZXSTAP(JLON,JLEV-1))/ZSEC
        ZSECQ=MAX(0.0_JPRB,(ZXSTAPQ(JLON,JLEV)-ZXSTAPQ(JLON,JLEV-1))/ZDELPPQ(JLON,JLEV-1))
        !ZSECQ=(1.0_JPRB+ZSECQ**ZACVSST)**ZIACVSST
        ZSECQ=SQRT(1.0_JPRB+ZSECQ*ZSECQ)
        ZXSTAPQ(JLON,JLEV)=ZXSTAPQ(JLON,JLEV-1)+(ZXSTAPQ(JLON,JLEV)-ZXSTAPQ(JLON,JLEV-1))/ZSECQ
      ENDDO
    ENDDO

    ! --- RHS of the solvers: ZSCG0 - (S_cg)_0 term     ZQCG0 - (Q_cg)_0 term
    ! top
    DO JLON=KIDIA,KFDIA
      ZSCG0(JLON,KTDIA)=                                                                                        &
       & PRDELP(JLON,KTDIA)*(ZXSTAM(JLON,KTDIA)*ZDIFSO(JLON,KTDIA)+ZXSTAP(JLON,KTDIA+1)*ZDIFSO(JLON,KTDIA+1))   &
       & -RG**2*PRDELP(JLON,KTDIA)*ZTSTAR2(JLON,KTDIA)*ZZZ(JLON,KTDIA)*2.0_JPRB                                 &
       &   *(ZDIFSO(JLON,KTDIA)-ZDIFSO(JLON,KTDIA+1))/(PAPHIF(JLON,KTDIA)-PAPHIF(JLON,KTDIA+1))                 &
       & -RG**2*PRDELP(JLON,KTDIA)*ZT_INS0Q_2A1(JLON,KTDIA)*ZZZ(JLON,KTDIA)*2.0_JPRB                            &
       &   *(ZDIFQI(JLON,KTDIA)*ZCROSSQ(JLON,KTDIA)-ZDIFQI(JLON,KTDIA+1)*ZCROSSQ(JLON,KTDIA+1))                 &
       &   /(PAPHIF(JLON,KTDIA)-PAPHIF(JLON,KTDIA+1))
      ZQCG0(JLON,KTDIA)=                                                                                        &
       & PRDELP(JLON,KTDIA)*(ZXSTAMQ(JLON,KTDIA)*ZDIFQO(JLON,KTDIA)+ZXSTAPQ(JLON,KTDIA+1)*ZDIFQO(JLON,KTDIA+1)) &
       & -RG**2*PRDELP(JLON,KTDIA)*ZTSTAR2Q(JLON,KTDIA)*ZZZ(JLON,KTDIA)*2.0_JPRB                                &
       &   *(ZDIFQO(JLON,KTDIA)-ZDIFQO(JLON,KTDIA+1))/(PAPHIF(JLON,KTDIA)-PAPHIF(JLON,KTDIA+1))                 &
       & -RG**2*PRDELP(JLON,KTDIA)*ZT_INS0S_2A1(JLON,KTDIA)*ZZZ(JLON,KTDIA)*2.0_JPRB                            &
       &   *(ZDIFSI(JLON,KTDIA)*ZCROSS(JLON,KTDIA)-ZDIFSI(JLON,KTDIA+1)*ZCROSS(JLON,KTDIA+1))                   &
       &   /(PAPHIF(JLON,KTDIA)-PAPHIF(JLON,KTDIA+1))
    ENDDO
    ! intermediate
    !cdir unroll=8
    DO JLEV=KTDIA+1,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZSCG0(JLON,JLEV)=                                                                                         &
         & -PRDELP(JLON,JLEV)*(ZXSTAM(JLON,JLEV-1)*ZDIFSO(JLON,JLEV-1)-ZXSTAP(JLON,JLEV+1)*ZDIFSO(JLON,JLEV+1)    &
         &   +(ZXSTAP(JLON,JLEV)-ZXSTAM(JLON,JLEV))*ZDIFSO(JLON,JLEV))                                            &
         & +RG**2*PRDELP(JLON,JLEV)                                                                               &
         &   *(ZTSTAR2(JLON,JLEV-1)*ZZZ(JLON,JLEV-1)*2.0_JPRB                                                     &
         &   *(ZDIFSO(JLON,JLEV-1)-ZDIFSO(JLON,JLEV))/(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))                     &
         &   -ZTSTAR2(JLON,JLEV)*ZZZ(JLON,JLEV)*2.0_JPRB                                                          &
         &   *(ZDIFSO(JLON,JLEV)-ZDIFSO(JLON,JLEV+1))/(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)))                    &
         & +RG**2*PRDELP(JLON,JLEV)                                                                               &
         &   *(ZT_INS0Q_2A1(JLON,JLEV-1)*ZZZ(JLON,JLEV-1)*2.0_JPRB                                                &
         &   *(ZDIFQI(JLON,JLEV-1)*ZCROSSQ(JLON,JLEV-1)-ZDIFQI(JLON,JLEV)*ZCROSSQ(JLON,JLEV))                     &
         &   /(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))                                                             &
         &   -ZT_INS0Q_2A1(JLON,JLEV)*ZZZ(JLON,JLEV)*2.0_JPRB                                                     &
         &   *(ZDIFQI(JLON,JLEV)*ZCROSSQ(JLON,JLEV)-ZDIFQI(JLON,JLEV+1)*ZCROSSQ(JLON,JLEV+1))                     &
         &   /(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)))
        ZQCG0(JLON,JLEV)=                                                                                         &
         & -PRDELP(JLON,JLEV)*(ZXSTAMQ(JLON,JLEV-1)*ZDIFQO(JLON,JLEV-1)-ZXSTAPQ(JLON,JLEV+1)*ZDIFQO(JLON,JLEV+1)  &
         &   +(ZXSTAPQ(JLON,JLEV)-ZXSTAMQ(JLON,JLEV))*ZDIFQO(JLON,JLEV))                                          &
         & +RG**2*PRDELP(JLON,JLEV)                                                                               &
         &   *(ZTSTAR2Q(JLON,JLEV-1)*ZZZ(JLON,JLEV-1)*2.0_JPRB                                                    &
         &   *(ZDIFQO(JLON,JLEV-1)-ZDIFQO(JLON,JLEV))/(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))                     &
         &   -ZTSTAR2Q(JLON,JLEV)*ZZZ(JLON,JLEV)*2.0_JPRB                                                         &
         &   *(ZDIFQO(JLON,JLEV)-ZDIFQO(JLON,JLEV+1))/(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)))                    &
         & +RG**2*PRDELP(JLON,JLEV)                                                                               &
         &   *(ZT_INS0S_2A1(JLON,JLEV-1)*ZZZ(JLON,JLEV-1)*2.0_JPRB                                                &
         &   *(ZDIFSI(JLON,JLEV-1)*ZCROSS(JLON,JLEV-1)-ZDIFSI(JLON,JLEV)*ZCROSS(JLON,JLEV))                       &
         &   /(PAPHIF(JLON,JLEV-1)-PAPHIF(JLON,JLEV))                                                             &
         &   -ZT_INS0S_2A1(JLON,JLEV)*ZZZ(JLON,JLEV)*2.0_JPRB                                                     &
         &   *(ZDIFSI(JLON,JLEV)*ZCROSS(JLON,JLEV)-ZDIFSI(JLON,JLEV+1)*ZCROSS(JLON,JLEV+1))                       &
         &   /(PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)))
      ENDDO
    ENDDO
    ! surface
    DO JLON=KIDIA,KFDIA
      ZSCG0(JLON,KLEV)=                                                                                     &
       & -PRDELP(JLON,KLEV)*(ZXSTAM(JLON,KLEV-1)*ZDIFSO(JLON,KLEV-1)+ZXSTAP(JLON,KLEV)*ZDIFSO(JLON,KLEV))   &
       & +RG**2*PRDELP(JLON,KLEV)*ZTSTAR2(JLON,KLEV-1)*ZZZ(JLON,KLEV-1)*2.0_JPRB                            &
       &   *(ZDIFSO(JLON,KLEV-1)-ZDIFSO(JLON,KLEV))/(PAPHIF(JLON,KLEV-1)-PAPHIF(JLON,KLEV))                 &
       & +RG**2*PRDELP(JLON,KLEV)*ZT_INS0Q_2A1(JLON,KLEV-1)*ZZZ(JLON,KLEV-1)*2.0_JPRB                       &
       &   *(ZDIFQI(JLON,KLEV-1)*ZCROSSQ(JLON,KLEV-1)-ZDIFQI(JLON,KLEV)*ZCROSSQ(JLON,KLEV))                 &
       &   /(PAPHIF(JLON,KLEV-1)-PAPHIF(JLON,KLEV))
      ZQCG0(JLON,KLEV)=                                                                                     &
       & -PRDELP(JLON,KLEV)*(ZXSTAMQ(JLON,KLEV-1)*ZDIFQO(JLON,KLEV-1)+ZXSTAPQ(JLON,KLEV)*ZDIFQO(JLON,KLEV)) &
       & +RG**2*PRDELP(JLON,KLEV)*ZTSTAR2Q(JLON,KLEV-1)*ZZZ(JLON,KLEV-1)*2.0_JPRB                           &
       &   *(ZDIFQO(JLON,KLEV-1)-ZDIFQO(JLON,KLEV))/(PAPHIF(JLON,KLEV-1)-PAPHIF(JLON,KLEV))                 &
       & +RG**2*PRDELP(JLON,KLEV)*ZT_INS0S_2A1(JLON,KLEV-1)*ZZZ(JLON,KLEV-1)*2.0_JPRB                       &
       &   *(ZDIFSI(JLON,KLEV-1)*ZCROSS(JLON,KLEV-1)-ZDIFSI(JLON,KLEV)*ZCROSS(JLON,KLEV))                   &
       &   /(PAPHIF(JLON,KLEV-1)-PAPHIF(JLON,KLEV))
    ENDDO

    !---------------------------------------------------------------------------
    ! IV - TOMs solvers for S and Q
    !---------------------------------------------------------------------------
    ! --- elimination
    ! top
    DO JLON=KIDIA,KFDIA
      ZMUL=1.0_JPRB/(1.0_JPRB+ZIPOI(JLON,KTDIA)*ZKTROV2(JLON,KTDIA)-PRDELP(JLON,KTDIA)*ZXSTAM(JLON,KTDIA))
      ZSUB1(JLON,KTDIA)=ZMUL*(ZIPOI(JLON,KTDIA)*ZKTROV2(JLON,KTDIA)+PRDELP(JLON,KTDIA)*ZXSTAP(JLON,KTDIA+1))
      ZMULQ=1.0_JPRB/(1.0_JPRB+ZIPOI(JLON,KTDIA)*ZKTROV2Q(JLON,KTDIA)-PRDELP(JLON,KTDIA)*ZXSTAMQ(JLON,KTDIA))
      ZSUB1Q(JLON,KTDIA)=ZMULQ*(ZIPOI(JLON,KTDIA)*ZKTROV2Q(JLON,KTDIA)+PRDELP(JLON,KTDIA)*ZXSTAPQ(JLON,KTDIA+1))
      ZN1(JLON,KTDIA)  =ZMUL*ZSCG0(JLON,KTDIA)
      ZN2(JLON,KTDIA)  =ZMULQ*ZQCG0(JLON,KTDIA)
    ENDDO
    ! intermediate - standard levels
    DO JLEV=KTDIA+1,KLEV-1
      DO JLON=KIDIA,KFDIA
        ZELIM=ZIPOI(JLON,JLEV)*ZKTROV2(JLON,JLEV-1)-PRDELP(JLON,JLEV)*ZXSTAM(JLON,JLEV-1)
        ZMUL=1.0_JPRB/(1.0_JPRB-ZELIM*ZSUB1(JLON,JLEV-1)+ZIPOI(JLON,JLEV)*(ZKTROV2(JLON,JLEV-1)+ZKTROV2(JLON,JLEV))      &
         &   -PRDELP(JLON,JLEV)*(ZXSTAM(JLON,JLEV)-ZXSTAP(JLON,JLEV)))
        ZSUB1(JLON,JLEV)=ZMUL*(ZIPOI(JLON,JLEV)*ZKTROV2(JLON,JLEV)+PRDELP(JLON,JLEV)*ZXSTAP(JLON,JLEV+1))
        ZELIMQ=ZIPOI(JLON,JLEV)*ZKTROV2Q(JLON,JLEV-1)-PRDELP(JLON,JLEV)*ZXSTAMQ(JLON,JLEV-1)
        ZMULQ=1.0_JPRB/(1.0_JPRB-ZELIMQ*ZSUB1Q(JLON,JLEV-1)+ZIPOI(JLON,JLEV)*(ZKTROV2Q(JLON,JLEV-1)+ZKTROV2Q(JLON,JLEV)) &
         &    -PRDELP(JLON,JLEV)*(ZXSTAMQ(JLON,JLEV)-ZXSTAPQ(JLON,JLEV)))
        ZSUB1Q(JLON,JLEV)=ZMULQ*(ZIPOI(JLON,JLEV)*ZKTROV2Q(JLON,JLEV)+PRDELP(JLON,JLEV)*ZXSTAPQ(JLON,JLEV+1))
        ZN1(JLON,JLEV)  =ZMUL*(ZSCG0(JLON,JLEV)+ZELIM*ZN1(JLON,JLEV-1))
        ZN2(JLON,JLEV)  =ZMULQ*(ZQCG0(JLON,JLEV)+ZELIMQ*ZN2(JLON,JLEV-1))
      ENDDO
    ENDDO
    ! surface
    DO JLON=KIDIA,KFDIA
      ZELIM=ZIPOI(JLON,KLEV)*ZKTROV2(JLON,KLEV-1)-PRDELP(JLON,KLEV)*ZXSTAM(JLON,KLEV-1)
      ZMUL=1.0_JPRB/(1.0_JPRB-ZELIM*ZSUB1(JLON,KLEV-1)+ZIPOI(JLON,KLEV)*(ZKTROV2(JLON,KLEV-1)+ZKTROV2(JLON,KLEV))      &
       &   +PRDELP(JLON,KLEV)*ZXSTAP(JLON,KLEV))
      ZELIMQ=ZIPOI(JLON,KLEV)*ZKTROV2Q(JLON,KLEV-1)-PRDELP(JLON,KLEV)*ZXSTAMQ(JLON,KLEV-1)
      ZMULQ=1.0_JPRB/(1.0_JPRB-ZELIMQ*ZSUB1Q(JLON,KLEV-1)+ZIPOI(JLON,KLEV)*(ZKTROV2Q(JLON,KLEV-1)+ZKTROV2Q(JLON,KLEV)) &
       &    +PRDELP(JLON,KLEV)*ZXSTAPQ(JLON,KLEV))
      ZN1(JLON,KLEV)  =ZMUL*(ZSCG0(JLON,KLEV)+ZELIM*ZN1(JLON,KLEV-1))
      ZN2(JLON,KLEV)  =ZMULQ*(ZQCG0(JLON,KLEV)+ZELIMQ*ZN2(JLON,KLEV-1))
      ZCORS(JLON,KLEV)=ZN1(JLON,KLEV)
      ZCORQ(JLON,KLEV)=ZN2(JLON,KLEV)
    ENDDO
    ! back-substitution for a standard layer at the top
    DO JLEV=KLEV-1,KTDIA,-1
      DO JLON=KIDIA,KFDIA
        ZN1(JLON,JLEV)  =ZN1(JLON,JLEV)+ZSUB1(JLON,JLEV)*ZN1(JLON,JLEV+1)
        ZN2(JLON,JLEV)  =ZN2(JLON,JLEV)+ZSUB1Q(JLON,JLEV)*ZN2(JLON,JLEV+1)
        ZCORS(JLON,JLEV)=ZN1(JLON,JLEV)
        ZCORQ(JLON,JLEV)=ZN2(JLON,JLEV)
      ENDDO
    ENDDO

    !---------------------------------------------------------------------------
    ! V - converting TOMs corrections of S and q back to fluxes, 
    !     which are then added to the fluxes of vertical diffusion
    !---------------------------------------------------------------------------
    !  upper boundary condition and surface
    ZDIFTSTOM(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
    ZDIFTQTOM(KIDIA:KFDIA,KTDIA-1)=0.0_JPRB
    ! standard levels
    DO JLEV=KTDIA,KLEV
      DO JLON=KIDIA,KFDIA
        ZDIFTSTOM(JLON,JLEV)=ZDIFTSTOM(JLON,JLEV-1)-ZPOID(JLON,JLEV)*ZCORS(JLON,JLEV)
        ZDIFTQTOM(JLON,JLEV)=ZDIFTQTOM(JLON,JLEV-1)-ZPOID(JLON,JLEV)*ZCORQ(JLON,JLEV)
        ZDIFTS2(JLON,JLEV)=PDIFTS(JLON,JLEV)+ZDIFTSTOM(JLON,JLEV)
        ZDIFTQ2(JLON,JLEV)=PDIFTQ(JLON,JLEV)+ZDIFTQTOM(JLON,JLEV)
        ! store increments for next iteration
        ZDIFSI(JLON,JLEV)=ZCORS(JLON,JLEV)+ZDIFSO(JLON,JLEV)
        ZDIFQI(JLON,JLEV)=ZCORQ(JLON,JLEV)+ZDIFQO(JLON,JLEV)
        ! cheat?
        ZDIFSI(JLON,JLEV)=ZDIFSO(JLON,JLEV)
        ZDIFQI(JLON,JLEV)=ZDIFQO(JLON,JLEV)
      ENDDO
    ENDDO

  ENDDO ! end of solver iteration loop

  ! update for surface fluxes
  DO JLON=KIDIA,KFDIA
    ZD_DIFWQ=(ZDIFTQ2(JLON,KLEV)-PDIFTQ(JLON,KLEV))
    ZD_DIFWS=(ZDIFTS2(JLON,KLEV)-PDIFTS(JLON,KLEV))
    PDIFWS(JLON)=PDIFWS(JLON)+ZD_DIFWS
    PFCS(JLON)=PFCS(JLON)+ZD_DIFWS
    PDIFWQ(JLON)=PDIFWQ(JLON)+ZD_DIFWQ
    PFCLL(JLON)=PFCLL(JLON)+ZD_DIFWQ*PSC_FCLL(JLON)
    PFCLN(JLON)=PFCLN(JLON)+ZD_DIFWQ*PSC_FCLN(JLON)
    PFEVI(JLON)=PFEVI(JLON)+ZD_DIFWQ*PSC_FEVI(JLON)
    PFEVN(JLON)=PFEVN(JLON)+ZD_DIFWQ*PSC_FEVN(JLON)
    PFEVL(JLON)=PFEVL(JLON)+ZD_DIFWQ*(1.0_JPRB-PSC_FEVN(JLON))
  ENDDO
  ! update for fluxes in atmosphere
  PDIFTS(KIDIA:KFDIA,KTDIA-1:KLEV)=ZDIFTS2(KIDIA:KFDIA,KTDIA-1:KLEV)
  PDIFTQ(KIDIA:KFDIA,KTDIA-1:KLEV)=ZDIFTQ2(KIDIA:KFDIA,KTDIA-1:KLEV)

ENDIF ! LCOEFK_TOMS

!-------------------------------------------------------------------------------
! VI - Retrieving the condensates fluxes
!      basic fluxes go from [s_L, q_t] to [s, q_v] at the same time
!-------------------------------------------------------------------------------
IF (LDIFCONS) THEN
  ! from "moist and conservative" variables to the "dry" ones
  DO JLEV=KLEV-1,KTDIA,-1
    DO JLON=KIDIA, KFDIA
      ZDIFTQC=ZCOEFA(JLON,JLEV)*(PDIFTQ(JLON,JLEV)-ZALPHA1(JLON,JLEV)*PDIFTS(JLON,JLEV))
      PDIFTS(JLON,JLEV)=PDIFTS(JLON,JLEV)+ZDIFTQC*ZLVT(JLON,JLEV)
      PDIFTQ(JLON,JLEV)=PDIFTQ(JLON,JLEV)-ZDIFTQC
      PDIFTQL(JLON,JLEV)=ZDIFTQC*(1.0_JPRB-ZPICE(JLON,JLEV))
      PDIFTQI(JLON,JLEV)=ZDIFTQC*ZPICE(JLON,JLEV)
    ENDDO
  ENDDO
  DO JLON=KIDIA,KFDIA
    PDIFTQL(JLON,KTDIA-1)=0.0_JPRB
    PDIFTQI(JLON,KTDIA-1)=0.0_JPRB
    PDIFTQL(JLON,KLEV)=0.0_JPRB
    PDIFTQI(JLON,KLEV)=0.0_JPRB
    ZDUTQL(JLON,KLEV)=0.0_JPRB
    ZDUTQI(JLON,KLEV)=0.0_JPRB
    ZDDTQL(JLON,KTDIA-1)=0.0_JPRB
    ZDDTQI(JLON,KTDIA-1)=0.0_JPRB
  ENDDO
  DO JLEV=KLEV,KTDIA+1,-1
    DO JLON=KIDIA,KFDIA
      ZQL(JLON)=PQL(JLON,JLEV)-ZIPOI(JLON,JLEV)*(PDIFTQL(JLON,JLEV)+ZDUTQL(JLON,JLEV)-PDIFTQL(JLON,JLEV-1))
      ZSIGN=MAX(0.0_JPRB,SIGN(1.0_JPRB,-PDIFTQL(JLON,JLEV-1)))
      ZDUTQL(JLON,JLEV-1)=ZSIGN*MIN(MAX(0.0_JPRB,-ZQL(JLON)*ZPOID(JLON,JLEV)),MAX(0.0_JPRB,-PDIFTQL(JLON,JLEV-1)))
      ZQI(JLON)=PQI(JLON,JLEV)-ZIPOI(JLON,JLEV)*(PDIFTQI(JLON,JLEV)+ZDUTQI(JLON,JLEV)-PDIFTQI(JLON,JLEV-1))
      ZSIGN=MAX(0.0_JPRB,SIGN(1.0_JPRB,-PDIFTQI(JLON,JLEV-1)))
      ZDUTQI(JLON,JLEV-1)=ZSIGN*MIN(MAX(0.0_JPRB,-ZQI(JLON)*ZPOID(JLON,JLEV)),MAX(0.0_JPRB,-PDIFTQI(JLON,JLEV-1)))
    ENDDO
  ENDDO
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZQL(JLON)=PQL(JLON,JLEV)-ZIPOI(JLON,JLEV)*(PDIFTQL(JLON,JLEV)-PDIFTQL(JLON,JLEV-1)-ZDDTQL(JLON,JLEV-1))
      ZSIGN=MAX(0.0_JPRB,SIGN(1.0_JPRB,PDIFTQL(JLON,JLEV)))
      ZDDTQL(JLON,JLEV)=ZSIGN*MAX(MIN(0.0_JPRB,ZQL(JLON)*ZPOID(JLON,JLEV)),MIN(0.0_JPRB,-PDIFTQL(JLON,JLEV)))
      ZQI(JLON)=PQI(JLON,JLEV)-ZIPOI(JLON,JLEV)*(PDIFTQI(JLON,JLEV)-PDIFTQI(JLON,JLEV-1)-ZDDTQI(JLON,JLEV-1))
      ZSIGN=MAX(0.0_JPRB,SIGN(1.0_JPRB,PDIFTQI(JLON,JLEV)))
      ZDDTQI(JLON,JLEV)=ZSIGN*MAX(MIN(0.0_JPRB,ZQI(JLON)*ZPOID(JLON,JLEV)),MIN(0.0_JPRB,-PDIFTQI(JLON,JLEV)))
    ENDDO
  ENDDO
  DO JLEV=KTDIA,KLEV-1
    DO JLON=KIDIA,KFDIA
      ZTH               =(PT(JLON,JLEV)+PT(JLON,JLEV+1))*0.5_JPRB
      ZDTQFL(JLON)      =ZDUTQL(JLON,JLEV)+ZDDTQL(JLON,JLEV)
      PDIFTQL(JLON,JLEV)=PDIFTQL(JLON,JLEV)+ZDTQFL(JLON)
      PDIFTQ(JLON,JLEV) =PDIFTQ(JLON,JLEV)-ZDTQFL(JLON)
      PDIFTS(JLON,JLEV) =PDIFTS(JLON,JLEV)+ZDTQFL(JLON)*FOLH(ZTH,0.0_JPRB)
      ZDTQFI(JLON)      =ZDUTQI(JLON,JLEV)+ZDDTQI(JLON,JLEV)
      PDIFTQI(JLON,JLEV)=PDIFTQI(JLON,JLEV)+ZDTQFI(JLON)
      PDIFTQ(JLON,JLEV) =PDIFTQ(JLON,JLEV)-ZDTQFI(JLON)
      PDIFTS(JLON,JLEV) =PDIFTS(JLON,JLEV)+ZDTQFI(JLON)*FOLH(ZTH,1.0_JPRB)
    ENDDO
  ENDDO

ELSE

  DO JLEV=KTDIA-1,KLEV
    DO JLON=KIDIA,KFDIA
      PDIFTQL(JLON,JLEV)=0.0_JPRB
      PDIFTQI(JLON,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

ENDIF

!-------------------------------------------------------------------------------
! VII - Upgrading the TKE increment with TOMs corrections
!-------------------------------------------------------------------------------
IF((.NOT.LCOEFK_FLX).AND.LCOEFK_TOMS.AND.(KSTEP>1)) THEN
  DO JLEV=KTDIA,KLEV
    DO JLON=KIDIA,KFDIA
      ZTERM_II_1=-(PMN2_ES(JLON,JLEV-1)*ZDIFTSTOM(JLON,JLEV-1)+PMN2_EQ(JLON,JLEV-1)*ZDIFTQTOM(JLON,JLEV-1))/ZRHO(JLON,JLEV-1)
      ZTERM_II_2=-(PMN2_ES(JLON,JLEV)*ZDIFTSTOM(JLON,JLEV)+PMN2_EQ(JLON,JLEV)*ZDIFTQTOM(JLON,JLEV))/ZRHO(JLON,JLEV)
      PTENDPTKE(JLON,JLEV)=PTENDPTKE(JLON,JLEV)+TSPHY*(PALPH(JLON,JLEV)/PLNPR(JLON,JLEV)*ZTERM_II_1                           &
       &                   +(1.0_JPRB-PALPH(JLON,JLEV)/PLNPR(JLON,JLEV))*ZTERM_II_2)
    ENDDO
  ENDDO
ENDIF

! ------- DR HOOK --------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ACDIFV3',1,ZHOOK_HANDLE)

END SUBROUTINE ACDIFV3
