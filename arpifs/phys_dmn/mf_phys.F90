SUBROUTINE MF_PHYS &
!---------------------------------------------------------------------
! - INPUT .
 & (KST,KEND,KPCT,KGL1,KGL2,KGL3,KGL4,KOFF,KSTGLO, &
 & LDRETCFOU,LDWRTCFOU0,LDLADNMI,LDLADVI,LDLADVL,LDLDIAB,LDLNHSITER, &
 & PDTPHY, &
 & PGECLO,PGESLO,PGELAM,PGEMU,PGM,POROG,PRCORI, &
 & PUT0,PVT0,PTT0,PQT0,PQT0L,PQT0M,PLT0,PIT0,PSVT0,PDIVT0, &
 & PCP0,PR0,PDELP0,PRDELP0,PHI0,PHIF0,PRE0,PRE0F,PALPH0,PLNPR0, &
 & PVCASRS0F,PVCASRS0H,PVCTS0F, &
 & PUT9,PUT9L,PVT9,PVT9L,PTT9,PQT9,PLT9,PIT9,PSVT9,PSPT9,PDIVT9,PVORT9, &
 & PSPDT9,PSVDT9, &
 & PCP9,PR9,PDELP9,PRDELP9,PHI9,PHIF9,PRE9,PRE9F,PALPH9,PLNPR9, &
 & PKOZO, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PEVEL0,PVVEL0,PSDFI0,PSDVBC0,PVCW0F, &
 & PB1,PB2,PGP,PGP1, &
!---------------------------------------------------------------------
! - OUTPUT .
 & PDHSF, &
 & PCAPE,PCLCC,PCLCH,PCLCL,PCLCM,PCLCT,PCLPH,PCT, &
 & PDIFCQ,PDIFCQN,PDIFCQL,PDIFCS,PDIFTQ,PDIFTQN,PDIFTQL,PDIFTS, &
 & PFCCQL,PFCCQN,PFCHOZ,PFCHSP,PFCLL,PFCLN,PFCQNNG,PFCQLNG,PFCQNG,PFCS, &
 & PFCSQL,PFCSQN,PFEVL,PFEVN,PFEVV,PFGEL,PFGELS,PFLWSP,PFONTE, &
 & PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRMH,PFRSO,PFRSOC,PFRSODS,PFRSOLU, &
 & PFRSOPS,PFRSOPT,PFRTH,PFRTHC,PFRTHDS,PFTR,PNEB, &
 & PQCLS,PQICE,PQLI,PQS, &
 & PRH,PRHCLS,PRUISL,PRUISP,PRUISS, &
 & PSTRCU,PSTRCV,PSTRDU,PSTRDV,PSTRMU,PSTRMV,PSTRTU,PSTRTV, &
 & PUCLS,PVCLS,PTCLS,PUGST,PVGST, &
 & PMOCON,PFDIS, &
 & PFHPCL,PFHPCN,PFHPSL,PFHPSN,PFHSCL,PFHSCN,PFHSSL,PFHSSN, &
 & PTENDU,PTENDV, &
 & PQSOL, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMM   ,NPROMNH  ,&
  &NPROMVC  ,NTCMAX
USE YOMCT0   , ONLY : NSTART   ,LSLAG    ,LTWOTL   ,LNHDYN   ,LVERCOR  ,&
  &NCONF
USE YOMCT3   , ONLY : NSTEP
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2 
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG
USE YOMSNU   , ONLY : XPNUDG
USE YOMIOP   , ONLY : NG3D95   ,NG2D95   ,NG2DS5
USE YOMIOPNH , ONLY : NG3NH95  ,LTRAJNH
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS   ,LOZONE
USE YOMPHY2  , ONLY : TSPHY
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS  ,LRAYSP
USE YOMRCOEF , ONLY : LRCOEF   ,LTLADDIA ,NG3SR    ,NGMTR
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NCSS     ,NVCLIV   ,&
  &NVCLIN   ,NVCLIA   ,NVCLIG   ,NVCLIS   ,NTSSG
USE YOMLDDH  , ONLY : LSDDH
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC
USE YOMFOUTC , ONLY : RFORAB3C ,RFORAB4C ,RFORAB6C ,RFORAB3N ,&
  &RFORAB4N ,RFORAB6N ,RFORAT1C ,RFORAT2C ,RFORAT3C ,&
  &RFORAT4C ,RFORAT5C ,RFORAT1N ,RFORAT2N ,RFORAT3N ,&
  &RFORAT4N ,RFORAT5N ,RFOCOR   ,RFOAC
USE PTRGP0   , ONLY : MTSLNU0  ,MQLINU0  ,MFSNNU0  ,MTRENU0  ,MWRENU0
USE PTRGP9   , ONLY : MTSLNU9  ,MQLINU9  ,MFSNNU9  ,MTRENU9  ,MWRENU9
USE PTRGP1   , ONLY : MTSLNU1  ,MQLINU1  ,MFSNNU1  ,MTRENU1  ,MWRENU1
USE PTRGPD   , ONLY : MVFZ0F   ,MVFZ0RLF ,MVFALBF  ,&
  &MVFALBSF ,MVFEMISF ,MVFGETRL ,MVFITM   ,&
  &MVFVEG   ,MVFVRLAN ,MVFVRLDI ,MVVIVEG  ,&
  &MVVRSMIN ,MVVARG   ,MVVSAB   ,MVVD2    ,MVVLAI   ,&
  &MVVHV    ,MVVZ0H   ,MVPTPC   ,MVPWPC   ,MVNNEBH  ,&
  &MVAESEA  ,MVAELAN  ,MVAEURB  ,MVAEDES  ,MVGICFR  ,&
  &MVGSOUP  ,MVGIRUP  ,MVGCHSS  ,MVGEVAP  ,MVGTAUX  ,&
  &MVGTAUY  ,MVUST    ,MVUSM    ,MVURM    ,MVUSD    ,&
  &MVREMTD  ,MVREMTU  ,MVRTRSW
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,MSLB1T9  ,MSLB1Q9  ,MSLB1L9  ,&
  &MSLB1I9  ,MSLB1SV9 ,MSLB1SP9
USE PTRSLB2  , ONLY : MSLB2U1  ,MSLB2V1  ,MSLB2T1  ,MSLB2Q1  ,MSLB2L1  ,&
  &MSLB2I1  ,MSLB2SV1 ,MSLB2SP1 ,MSLB2VVEL


#ifdef DOC
!**** *MF_PHYS* METEO-FRANCE PHYSICS.
!
!     Purpose.
!     --------
!         Call METEO-FRANCE physics and physical tendencies.
!
!**   Interface.
!     ----------
!        *CALL* *MF_PHYS(...)*
!
!        Explicit arguments :
!        --------------------
!
!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        KPCT      : packet number.
!        KGL1,KGL2 : first and last latitude of computations.
!                    - bounds NGPTOT-packets for DM calculations.
!        KGL3,KGL4 : DM-local first and last latitude of computations
!                    - bounds NPROMA-packets for calculations.
!        KOFF      : index offset between NPROMM-arrays and NBDYSZ-arrays.
!        KSTGLO    : global offset.
!        LDRETCFOU : .T. -> CPPFTTCINV is called.
!        LDWRTCFOU0: .T. -> CPPFTTCDIR is called.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        LDLADVL   : .T. if advection of liquid water.
!        LDLADVI   : .T. if advection of ice.
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLNHSITER: .T. if NH iteration after Bubnova et al. (1995).
!        PDTPHY    : timestep used in the physics.
!        PGECLO    : cosine of geographical longitude.
!        PGESLO    : sine of geographical longitude.
!        PGELAM    : geographical longitude.
!        PGEMU     : sine of geographical latitude.
!        PGM       : mapping factor.
!        POROG     : surface orography.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PUT0      : zonal wind time t.
!        PVT0      : meridian wind time t.
!        PTT0      : temperature at time t.
!        PQT0      : humidity at time t.
!        PQT0L     : zonal derivative of humidity at time t.
!        PQT0M     : meridian derivative of humidity at time t.
!        PLT0      : liquid water at time t.
!        PIT0      : ice at time t.
!        PSVT0     : passive scalars at time t.
!        PDIVT0    : horizontal divergence at time t.
!        PCP0      : "cp" at time t.
!        PR0       : "R" at time t.
!        PDELP0    : pressure depth "delta prehyd" of layers at time t.
!        PRDELP0   : inverse of "delta prehyd" of layers at time t.
!        PHI0      : geopotential height on interlayers at time t.
!        PHIF0     : geopotential height on layers at time t.
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PALPH0    : "alpha" on layers at time t.
!        PLNPR0    : "delta" on layers at time t.
!        PVCASRS0F : "a/rs" on layers at time t.
!        PVCASRS0H : "a/rs" on interlayers at time t.
!        PVCTS0F   : "Ts" on layers at time t (ref temperature for lvercor=t).
!        PUT9      : zonal wind time t-dt.
!        PUT9L     : zonal derivative of zonal wind time t-dt.
!        PVT9      : meridian wind time t-dt.
!        PVT9L     : zonal derivative of meridian wind time t-dt.
!        PTT9      : temperature at time t-dt.
!        PQT9      : humidity at time t-dt.
!        PLT9      : liquid water at time t-dt.
!        PIT9      : ice at time t-dt.
!        PSVT9     : passive scalars at time t-dt.
!        PSPT9     : surface pressure variable at time t-dt.
!        PDIVT9    : horizontal divergence at time t-dt.
!        PVORT9    : vorticity at time t-dt.
!        PSPDT9    : NH variable P-hat at time t-dt.
!        PSVDT9    : NH variable d-hat at time t-dt.
!        PCP9      : "cp" at time t-dt.
!        PR9       : "R" at time t-dt.
!        PDELP9    : pressure depth "delta prehyd" of layers at time t-dt.
!        PRDELP9   : inverse of "delta prehyd" of layers at time t-dt.
!        PHI9      : geopotential height on interlayers at time t-dt.
!        PHIF9     : geopotential height on layers at time t-dt.
!        PRE9      : hydrostatic pressure "prehyd" on interlayers at time t-dt.
!        PRE9F     : hydrostatic pressure "prehyd" on layers at time t-dt.
!        PALPH9    : "alpha" on layers at time t-dt.
!        PLNPR9    : "delta" on layers at time t-dt.
!        PKOZO     : fields for photochemistery of ozon.
!
!     INPUT/OUTPUT:
!     -------------
!        PB2       : buffer 2 (stores data between non lagged and lagged
!                    grid-point computations).
!        PEVEL0    : "etadot d prehyd / d eta" on interlayers at time t.
!        PVVEL0    : "omega/prehyd" on layers at time t.
!        PSDFI0    : vertical integral of divergence with
!                    "lrubc" and with "delta m=1" contributions
!                    for "etadot d prehyd / d eta", and with the
!                    physics of "delta m=1".
!        PSDVBC0   : vertical integral of divergence with
!                    "lrubc" and with "delta m=1" contributions
!                    for "etadot d prehyd / d eta", but without the
!                    physics of "delta m=1".
!        PVCW0F    : "W=Drs/Dt" on layers at time t.
!        PB1       : "SLB1"-buffer, used for interpolations in the SL scheme.
!        PB2       : "SLB2"-buffer.
!        PGP       : surface fields.
!        PGP1      : surface fields at t+dt.
!
!     OUTPUT:
!     -------
!        PDHSF     : distribution of horizontal mean weights used for
!                    simplified radiation scheme.
!        ---------------------- output of aplpar ------------------------------
!        PCAPE     : CAPE.
!        PCLCC     : convective cloud cover (diagnostic).
!        PCLCH     : high cloud cover (diagnostic).
!        PCLCL     : low cloud cover (diagnostic).
!        PCLCM     : medium cloud cover (diagnostic).
!        PCLCT     : total cloud cover (diagnostic).
!        PCLPH     : height (in meters) of the PBL.
!        PCT       : thermical coefficient of soil-vegetation middle.
!        PDIFCQ    : convective flux of specific humidity (not rain/snow).
!        PDIFCQN   : convective flux of solid water (not rain/snow).
!        PDIFCQL   : convective flux of liquid water (not rain/snow).
!        PDIFCS    : convective flux of enthalpy (not rain/snow).
!        PDIFTQ    : turbulent flux (inc. "q" negative) of specific humidity.
!        PDIFTQN   : turbulent flux (inc. "q" negative) of solid water.
!        PDIFTQL   : turbulent flux (inc. "q" negative) of liquid water.
!        PDIFTS    : turbulent flux of enthalpy (or dry static energy).
!        PFCCQL    : convective condensation flux for liquid water.
!        PFCCQN    : convective condensation flux for ice.
!        PFCHOZ    : ozon photo-chemical flux.
!        PFCHSP    : heat flux from surface to deep soil.
!        PFCLL     : latent heat flux over liquid water (or wet soil).
!        PFCLN     : latent heat flux over snow (or ice).
!        PFCQNNG   : pseudo-flux of ice to correct for "qi"<0.
!        PFCQLNG   : pseudo-flux of liquid water to correct for "ql"<0.
!        PFCQNG    : pseudo-flux of water to correct for Q<0.
!        PFCS      : sensible heat flux at surface level.
!        PFCSQL    : stratiform condensation flux for liquid water.
!        PFCSQN    : stratiform condensation flux for ice.
!        PFEVL     : water vapour flux over liquid water (or wet soil).
!        PFEVN     : water vapour flux over snow (or ice) and frozen soil.
!        PFEVV     : evapotranspiration flux.
!        PFGEL     : freezing flux of soil water.
!        PFGELS    : freezing flux of soil water at surface level.
!        PFLWSP    : water flux from surface to deep soil.
!        PFONTE    : water flux corresponding to surface snow melt.
!        PFPLCL    : convective precipitation as rain.
!        PFPLCN    : convective precipitation as snow.
!        PFPLSL    : stratiform precipitation as rain.
!        PFPLSN    : stratiform precipitation as snow.
!        PFRMH     : mesospheric enthalpy flux.
!        PFRSO     : shortwave radiative flux.
!        PFRSOC    : shortwave clear sky radiative flux.
!        PFRSODS   : surface downwards diff. solar flux.
!        PFRSOLU   : downward lunar flux at surface.
!        PFRSOPS   : surface parallel solar flux.
!        PFRSOPT   : top parallel solar flux.
!        PFRTH     : longwave radiative flux.
!        PFRTHC    : longwave clear sky radiative flux.
!        PFRTHDS   : surface downwards IR flux.
!        PFTR      : transpiration flux.
!        PNEB      : fractional cloudiness for radiation.
!        PQCLS     : specific humidity at 2 meters (diagnostic).
!        PQICE     : specific humidity of solid water for radiation.
!        PQLI      : specific humidity of liquid water for radiation.
!        PQS       : specific humidity at surface level.
!        PRH       : relative humidity.
!        PRHCLS    : relative humidity at 2 meters (diagnostic).
!        PRUISL    : run-off flux out the interception water-tank.
!        PRUISP    : run-off flux in soil.
!        PRUISS    : run-off flux at surface level.
!        PSTRCU    : convective flux of momentum "U".
!        PSTRCV    : convective flux of momentum "V".
!        PSTRDU    : gravity wave drag flux "U".
!        PSTRDV    : gravity wave drag flux "V".
!        PSTRMU    : mesospheric flux for "U"-momentum.
!        PSTRMV    : mesospheric flux for "V"-momentum.
!        PSTRTU    : turbulent flux of momentum "U".
!        PSTRTV    : turbulent flux of momentum "V".
!        PUCLS     : U-component of wind at 10 meters (diagnostic).
!        PVCLS     : V-component of wind at 10 meters (diagnostic).
!        PTCLS     : temperature at 2 meters (diagnostic).
!        PUGST     : U-component of gusts (diagnostic).
!        PVGST     : V-component of gusts (diagnostic).
!        ---------------------- end of output of aplpar -----------------------
!        PMOCON    : moisture convergence.
!        PFDIS     : enthalpy flux due to dissipation of kinetic energy. 
!        PFHPCL    : liquid water convective condensation enthalpy flux.
!        PFHPCN    : snow convective condensation enthalpy flux.
!        PFHPSL    : liquid water stratiform condensation enthalpy flux.
!        PFHPSN    : snow stratiform condensation enthalpy flux.
!        PFHSCL    : sensible heat flux due to liquid convective precipitations.
!        PFHSCN    : sensible heat flux due to snow convective precipitations.
!        PFHSSL    : sensible heat flux due to liquid stratiform precipitations.
!        PFHSSN    : sensible heat flux due to snow stratiform precipitations.
!        PTENDU    : "U"-wind tendency due to physics.
!        PTENDV    : "V"-wind tendency due to physics.
!        PQSOL     : surface specific humidity used in case "delta m=1".
!
!     INPUT-TEST
!     ----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.
!
!        Implicit arguments :
!        --------------------
!
!     Method.
!     -------
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!
!     Author.
!     -------
!        2000-12-04: F. Bouyssel & J.M. Piriou
!
!     Modifications.
!     --------------
!      Modified :
!       K. YESSAD and F. BOUYSSEL (FEB 2001): debug code for SL2TL.
!       01-03, mesospheric drag - F. Bouyssel
!       K. YESSAD and F. BOUYSSEL (AUG 2001): strong cleaning.
!       K. YESSAD and F. BOUYSSEL (FEB 2001): debug code for SL2TL.
!       01-03, mesospheric drag - F. Bouyssel
!       01-09-24 R. El Khatib : vectorization-doctorization
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KPCT
INTEGER_M,INTENT(IN)  :: KGL1
INTEGER_M,INTENT(IN)  :: KGL2
INTEGER_M,INTENT(IN)  :: KGL3
INTEGER_M,INTENT(IN)  :: KGL4
INTEGER_M,INTENT(IN)  :: KOFF
INTEGER_M,INTENT(IN)  :: KSTGLO
LOGICAL,INTENT(IN)    :: LDRETCFOU
LOGICAL,INTENT(IN)    :: LDWRTCFOU0
LOGICAL,INTENT(IN)    :: LDLADNMI
LOGICAL,INTENT(IN)    :: LDLADVL
LOGICAL,INTENT(IN)    :: LDLADVI
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLNHSITER
REAL_B,INTENT(IN)     :: PDTPHY
REAL_B,INTENT(IN)     :: PGECLO(NPROMA)
REAL_B,INTENT(IN)     :: PGESLO(NPROMA)
REAL_B,INTENT(IN)     :: PGELAM(NPROMA)
REAL_B,INTENT(IN)     :: PGEMU(NPROMA)
REAL_B,INTENT(IN)     :: PGM(NPROMA)
REAL_B,INTENT(IN)     :: POROG(NPROMA)
REAL_B,INTENT(IN)     :: PRCORI(NPROMA)
REAL_B,INTENT(IN)     :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PDIVT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PCP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PDELP0(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN)     :: PRDELP0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PHI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRE0(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE0F(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PALPH0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLNPR0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PVCASRS0H(NPROMVC,0:NFLEVG)
REAL_B,INTENT(IN)     :: PVCTS0F(NPROMVC,NFLEVG)
REAL_B,INTENT(IN)     :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PUT9L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVT9L(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPT9(NPROMA)
REAL_B,INTENT(IN)     :: PDIVT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVORT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PCP9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PR9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PDELP9(NPROMA,0:NFLEVG+1)
REAL_B,INTENT(IN)     :: PRDELP9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PHI9(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PHIF9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRE9(NPROMA,0:NFLEVG)
REAL_B,INTENT(IN)     :: PRE9F(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PALPH9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLNPR9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PKOZO(NPROMA,NFLEVG*NVCLIS+1)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT)  :: PEVEL0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PVVEL0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSDFI0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PSDVBC0(NPROMA,0:NFLEVG)
REAL_B,INTENT(INOUT)  :: PVCW0F(NPROMVC,NFLEVG)
REAL_B,INTENT(INOUT)  :: PB1(NPROMA,NFLDSLB1)
REAL_B,INTENT(INOUT)  :: PB2(NPROMA,NFLDSLB2)
REAL_B,INTENT(INOUT)  :: PGP(NPROMA,NGP)
REAL_B,INTENT(INOUT)  :: PGP1(NPROMM,NGPP)

! * OUTPUT:
REAL_B,INTENT(OUT)    :: PDHSF(NPROMA)
REAL_B,INTENT(OUT)    :: PCAPE(NPROMM)
REAL_B,INTENT(OUT)    :: PCLCC(NPROMM)
REAL_B,INTENT(OUT)    :: PCLCH(NPROMM)
REAL_B,INTENT(OUT)    :: PCLCL(NPROMM)
REAL_B,INTENT(OUT)    :: PCLCM(NPROMM)
REAL_B,INTENT(OUT)    :: PCLCT(NPROMA)
REAL_B,INTENT(OUT)    :: PCLPH(NPROMM)
REAL_B,INTENT(OUT)    :: PCT(NPROMM)
REAL_B,INTENT(OUT)    :: PDIFCQ(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFCQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFCQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFCS(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFTQ(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFTQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFTQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PDIFTS(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCCQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCCQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCHOZ(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCHSP(NPROMM,NCSS)
REAL_B,INTENT(OUT)    :: PFCLL(NPROMM,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFCLN(NPROMM,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFCQNNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCQLNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCQNG(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCS(NPROMM,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFCSQL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFCSQN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFEVL(NPROMM,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFEVN(NPROMM,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFEVV(NPROMM)
REAL_B,INTENT(OUT)    :: PFGEL(NPROMM)
REAL_B,INTENT(OUT)    :: PFGELS(NPROMM)
REAL_B,INTENT(OUT)    :: PFLWSP(NPROMM)
REAL_B,INTENT(OUT)    :: PFONTE(NPROMM)
REAL_B,INTENT(OUT)    :: PFPLCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFPLCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFPLSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFPLSN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFRMH (NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFRSO(NPROMM,0:NFLEVG,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFRSOC(NPROMM,0:1)
REAL_B,INTENT(OUT)    :: PFRSODS(NPROMM)
REAL_B,INTENT(OUT)    :: PFRSOLU(NPROMM)
REAL_B,INTENT(OUT)    :: PFRSOPS(NPROMM)
REAL_B,INTENT(OUT)    :: PFRSOPT(NPROMM)
REAL_B,INTENT(OUT)    :: PFRTH(NPROMM,0:NFLEVG,NTSSG+1)
REAL_B,INTENT(OUT)    :: PFRTHC(NPROMM,0:1)
REAL_B,INTENT(OUT)    :: PFRTHDS(NPROMM)
REAL_B,INTENT(OUT)    :: PFTR(NPROMM)
REAL_B,INTENT(OUT)    :: PNEB(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PQCLS(NPROMM)
REAL_B,INTENT(OUT)    :: PQICE(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PQLI(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PQS(NPROMA)
REAL_B,INTENT(OUT)    :: PRH(NPROMA,NFLEVG)
REAL_B,INTENT(OUT)    :: PRHCLS(NPROMM)
REAL_B,INTENT(OUT)    :: PRUISL(NPROMM)
REAL_B,INTENT(OUT)    :: PRUISP(NPROMM)
REAL_B,INTENT(OUT)    :: PRUISS(NPROMM)
REAL_B,INTENT(OUT)    :: PSTRCU(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRCV(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRDU(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRDV(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRMU(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRMV(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRTU(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PSTRTV(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PUCLS(NPROMM)
REAL_B,INTENT(OUT)    :: PVCLS(NPROMM)
REAL_B,INTENT(OUT)    :: PTCLS(NPROMM)
REAL_B,INTENT(OUT)    :: PUGST(NPROMM)
REAL_B,INTENT(OUT)    :: PVGST(NPROMM)
REAL_B,INTENT(OUT)    :: PMOCON(NPROMM)
REAL_B,INTENT(OUT)    :: PFDIS(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHPCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHPCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHPSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHPSN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHSCL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHSCN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHSSL(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PFHSSN(NPROMM,0:NFLEVG)
REAL_B,INTENT(OUT)    :: PTENDU(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PTENDV(NPROMM,NFLEVG)
REAL_B,INTENT(OUT)    :: PQSOL(NPROMA)

! * INPUT-TEST:
CHARACTER*3,INTENT(IN):: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IDEBOZ, IDEBOZ1
INTEGER_M :: IFIELDS, IFIELDSS, IFIELDST
INTEGER_M :: IJL
INTEGER_M :: INHFIELDS
INTEGER_M :: IOZONE
INTEGER_M :: JL1, JL2, JLEV
INTEGER_M :: JROF

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: ICLPH(NPROMA)          ! cf. KCLPH in APLPAR.

! * LOCAL REAL ARRAYS:

!     --- UPPER AIR PHYSICAL TENDENCIES.
REAL_B :: ZTENDH(NPROMM,NFLEVG)     ! Enthalpy tendency.
REAL_B :: ZTENDQ(NPROMM,NFLEVG)     ! Moisture tendency.
REAL_B :: ZTENDQI(NPROMM,NFLEVG)    ! Ice tendency.
REAL_B :: ZTENDQL(NPROMM,NFLEVG)    ! Liquid water tendency.

!     --- SURFACE AND DEEP RESERVOIR PHYSICAL TENDENCIES.
REAL_B :: ZTDTS(NPROMM)             ! Surface temperature tendency.
REAL_B :: ZTDTP(NPROMM,NCSS)        ! Deep temperature tendency.
REAL_B :: ZTDWS(NPROMM)             ! Surface water res. tendency.
REAL_B :: ZTDWP(NPROMM)             ! Deep water res. tendency.
REAL_B :: ZTDWL(NPROMM)             ! Interception water res. tendency.
REAL_B :: ZTDSNS(NPROMM)            ! Snow res. tendency. 
REAL_B :: ZTDWPI(NPROMM)            ! Deep ice res. tendency.
REAL_B :: ZTDWSI(NPROMM)            ! Surface ice res. tendency.
REAL_B :: ZTDALBNS(NPROMA)          ! Snow albedo tendency.
REAL_B :: ZTDRHONS(NPROMA)          ! Snow density tendency.

!     --- FLUXES FROM PARAMETERISATIONS AND TENDENCIES COMP.
REAL_B :: ZFP(NPROMM,0:NFLEVG)      ! Total rainfall flux.
REAL_B :: ZFEPFP(NPROMM,0:NFLEVG)   ! Entalpy pseudo-flux rainfall energy.

!     --- MISCELLANEOUS PARAMETERISATIONS, 2D ARRAYS ---
REAL_B :: ZCVGQ(NPROMM,NFLEVG)      ! convergence of humidity ("Kuo" condition).
REAL_B :: ZFHP(NPROMM,0:NFLEVG)     ! Total enthalpy flux + sensible heat flux.
REAL_B :: ZLCVQ(NPROMA,NFLEVG)      ! limited physical contribution to the
                                    ! diagnostic of moisture convergence
                                    ! (remove large scale precip. contrib.).
REAL_B :: ZLSCPE(NPROMM,NFLEVG)     ! cf. PLSCPE in APLPAR.
REAL_B :: ZLH(NPROMM,NFLEVG)        ! cf. PLH in APLPAR.
REAL_B :: ZQW(NPROMM,NFLEVG)        ! cf. PQW in APLPAR.
REAL_B :: ZTSSG(NPROMA,NTSSG)       ! subgrid surface temperature.
                                    ! Rq: ZTSSG seems to be input in APLPAR
                                    ! but not initialized before.
REAL_B :: ZTW(NPROMM,NFLEVG)        ! cf. PTW in APLPAR.

!     --- 1D DIAGNOSTIC FIELDS, SURFACE FLUXES
REAL_B :: ZALB(NPROMM)              ! cf. PALB in APLPAR.
REAL_B :: ZCD(NPROMM)               ! cf. PCD in APLPAR.
REAL_B :: ZCDN(NPROMM)              ! cf. PCDN in APLPAR.
REAL_B :: ZCH(NPROMM)               ! cf. PCH in APLPAR.
REAL_B :: ZEMIS(NPROMM)             ! cf. PEMIS in APLPAR.
REAL_B :: ZFEVI(NPROMM,NTSSG+1)     ! cf. PFEVI in APLPAR.
REAL_B :: ZGZ0(NPROMM)              ! cf. PGZ0 in APLPAR.
REAL_B :: ZGZ0H(NPROMM)             ! cf. PGZ0H in APLPAR.
REAL_B :: ZNEIJ(NPROMM)             ! cf. PNEIJ in APLPAR.
REAL_B :: ZVEG(NPROMM)              ! cf. PVEG in APLPAR.
REAL_B :: ZQSAT(NPROMA,NFLEVG)      ! specific humidity at saturation.
REAL_B :: ZQSATS(NPROMA)            ! cf. PQSATS in APLPAR.
REAL_B :: ZQS1(NPROMM)              ! cf. PQS1 in APLPARS.

!     --- DIAGNOSTIC FIELDS STATE OF SURFACE AIR ---
REAL_B :: ZC1(NPROMM)               ! cf. PC1 in APLPAR.
REAL_B :: ZC2(NPROMM)               ! cf. PC2 in APLPAR.
REAL_B :: ZCPS(NPROMM)              ! cf. PCPS in APLPAR.
REAL_B :: ZLHS(NPROMM)              ! cf. PLHS in APLPAR.
REAL_B :: ZRS(NPROMM)               ! cf. PRS in APLPAR.

!     --- RADIATION COEFFICIENTS FOR SIMPLIFIED PHYSICS IN GRID-POINT ---
REAL_B :: ZRAB3C(NPROMM,NFLEVG) ! clear-sky parallel/diffuse reflectivity.
REAL_B :: ZRAB4C(NPROMM,NFLEVG) ! clear-sky diffuse transmissivity.
REAL_B :: ZRAB6C(NPROMM,NFLEVG) ! clear-sky diffuse reflectivity.
REAL_B :: ZRAB3N(NPROMM,NFLEVG) ! cloudy parallel/diffuse reflectivity.
REAL_B :: ZRAB4N(NPROMM,NFLEVG) ! cloudy diffuse transmissivity.
REAL_B :: ZRAB6N(NPROMM,NFLEVG) ! cloudy diffuse reflectivity.
REAL_B :: ZRAT1C(NPROMM,NFLEVG) ! clear-sky parallel transmissivity.
REAL_B :: ZRAT2C(NPROMM,NFLEVG) ! clear-sky parallel/diffuse transmissivity.
REAL_B :: ZRAT3C(NPROMM,NFLEVG) ! clear-sky parallel/diffuse reflectivity.
REAL_B :: ZRAT4C(NPROMM,NFLEVG) ! clear-sky diffuse transmissivity.
REAL_B :: ZRAT5C(NPROMM,NFLEVG) ! clear-sky diffuse reflectivity.
REAL_B :: ZRAT1N(NPROMM,NFLEVG) ! cloudy parallel transmissivity.
REAL_B :: ZRAT2N(NPROMM,NFLEVG) ! cloudy parallel/diffuse transmissivity.
REAL_B :: ZRAT3N(NPROMM,NFLEVG) ! cloudy parallel/diffuse reflectivity.
REAL_B :: ZRAT4N(NPROMM,NFLEVG) ! cloudy diffuse transmissivity.
REAL_B :: ZRAT5N(NPROMM,NFLEVG) ! cloudy diffuse reflectivity.
REAL_B :: ZCOR(NPROMM,NFLEVG)   ! correction for cloudiness for thermal rad.
REAL_B :: ZAC(NPROMM,(NFLEVG+1)*(NFLEVG+1)) ! Curtis matrix.
REAL_B :: ZAC_HC(NFLEVG+1,NFLEVG+1)         ! horizontally-constant field for ZAC.

!     --- GEOMETRY FOR RADIATION ---
REAL_B :: ZMMU0(NPROMA)  ! mean solar angle (for given day for simpl. rad. scheme)
REAL_B :: ZMU0(NPROMA)   ! local cosine of instantaneous solar zenith angle.
REAL_B :: ZMU0LU(NPROMM) ! local cosine of instantaneous lunar zenith angle.
REAL_B :: ZMU0M(NPROMA)  ! local cosine of averaged solar zenith angle.

!     ------------------------------------------------------------------
!
!     CHECK RELIABILITY OF INPUT ARGUMENTS.
!
IF(CDLOCK /= 'MF_') CALL ABOR1('MF_PHYS: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!
!        1.    Preliminary calculations necessary
!              for complete and simplified physics.
!              ------------------------------------
!

IF (LRAYSP.AND.(NSTEP == 1).AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN
  CALL CPPSOLAN(KST,KEND,PGEMU,PGELAM,ZMMU0)
  IF (.NOT.LSDDH) THEN
    CALL GPINITHER(KST,KEND,PDHSF,KSTGLO)
  ENDIF
ENDIF

IF ((LDLDIAB.OR.LSIMPH).AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN
  CALL CPPHINP(KST,KEND &
   &,PGEMU,PGELAM &
   &,PUT0,PVT0,PQT0,PQT0L,PQT0M,PRDELP0,PEVEL0 &
   &,ZMU0,ZMU0LU,ZMU0M,ZCVGQ)
  ZLCVQ(KST:KEND,1:NFLEVG)=ZCVGQ(KST:KEND,1:NFLEVG)
ENDIF

!    -------------------------------------------------------------------

!
!*       2.    Complete physics.
!              -----------------
!

!
!        2.1  Preliminary calculations necessary for complete physics.
!             --------------------------------------------------------

DO JROF=KST,KEND
  ZQSATS(JROF)=_ZERO_
ENDDO

!* Initialization of indices for the scalar variables which pass through physics
IOZONE=0
IF (LOZONE) THEN
  ! IOZONE: Ozone number
  IOZONE=1
  IF (IOZONE > NFPASS) THEN
    WRITE(NULOUT,*)'*********ERROR ON OZONE INDEX'
    CALL ABOR1('MF_PHYS: ABOR1 CALLED')
  ENDIF
ENDIF

!
!        2.2  Complete physics.
!             -----------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI)) THEN

  ! PAS DE TEMPS DE LA PHYSIQUE (/YOMPHY2/)
  ! Dans le cas des iterations de l'initialisation par modes normaux,
  ! le pas de temps pour la physique ne peux pas etre nul pour APLPAR et
  ! CPATY (par contre c'est bien PDTPHY qui est passe en argument aux autres
  ! sous-prog. de la physique). Ceci est du a l'impossibilite de prendre en
  ! compte des flux qui deviennent infinis pour TSPHY=0 (flux de masse du au
  ! reajustement des sursaturations par exemple...). Mais les tendances phys.
  ! sont bien nulles dans le cas de la configuration 'E' (Modes Normaux).
  ! PHYSICS TIME STEP (/YOMPHY2/)
  ! In case of normal mode initialisation iterations, the physics time
  ! step cannot be zero for APLPAR and CPATY (nevertheless it is PDTPHY
  ! which is passed to other physics subroutines). This is due to the
  ! impossibility to take into account fluxes which are infinite for TSPHY=0
  ! (e.g.: mass flux due to oversaturation...). But the physical tendencies
  ! are indeed zero in configuration 'E' (NMI).

  TSPHY = MAX(PDTPHY,_ONE_)

  ! CALL PARAMETERISATIONS

  DO JROF=KST,KEND
    PGP(JROF,MVFITM)=REAL(NINT(PGP(JROF,MVFITM)),JPRB)
  ENDDO

  IF (LTWOTL) THEN

    CALL APLPAR ( KST    , KEND   , NPROMA ,&
      &1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,&
      &NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART ,&
      &NSTEP  ,&
      &NTSSG  , NCSS   ,&
      &PHI0  , PRE0  , PHIF0 , PRE0F , PALPH0 , PGP(1,&
      &MVVARG)   ,&
      &PGP(1,MVVD2)    ,&
      &PDELP0(1,1),PGP(1,MVVIVEG),PGP(1,MVVLAI)   , PLNPR0 ,&
      &PRDELP0,&
      &PGP(1,MVVRSMIN) , PGP(1,MVVSAB  ) ,&
      &PGP(1,MVVZ0H  ) , PGP(1,MVAESEA ) , PGP(1,MVAELAN ) ,&
      &PGP(1,MVAEURB ) , PGP(1,MVAEDES ) , PRCORI          ,&
      &PGP(1,MVGCHSS ) , PGP(1,MVGEVAP ) , PGP(1,MVGICFR ) ,&
      &PGP(1,MVGIRUP ) , PGP(1,MVGSOUP ) , PGP(1,MVGTAUX ) ,&
      &PGP(1,MVGTAUY ) ,&
      &PUT0   , PVT0   , PTT0   , PQT0   , PIT0   , PLT0   ,&
      &PSVT0  ,&
      &PCP0   , ZCVGQ  , PR0    , PKOZO  , ZTSSG  ,&
      &PGP(1,MVNNEBH ) , PGP(1,MFSNNU0 ) ,&
      &PGP(1,MFSNNU0+1), PGP(1,MFSNNU0+2),&
      &PGP(1,MTSLNU0 ) , PGP(1,MTRENU0 ) , PGP(1,MWRENU0+1) ,&
      &PGP(1,MQLINU0 ) , PGP(1,MQLINU0+NCSS), PGP(1,MWRENU0 )  ,&
      &PGP(1,MWRENU0+2),&
      &PGP(1,MVVHV)    , PGP(1,MVPTPC),&
      &PGP(1,MVPWPC  ) , PB2(1,MSLB2VVEL),&
      &PGP(1,MVREMTD ) , PGP(1,MVREMTU ) , PGP(1,MVRTRSW ) ,&
      &PGECLO , PGESLO ,&
      &PGP(1,MVFALBF ) , PGP(1,MVFALBSF) , PGP(1,MVFEMISF) ,&
      &PGP(1,MVFGETRL) , PGP(1,MVFITM  ) , PGP(1,MVFVEG  ) ,&
      &PGP(1,MVFZ0F  ) , PGP(1,MVFZ0RLF ),&
      &PGP(1,MVFVRLAN) , PGP(1,MVFVRLDI) ,&
      &ZMU0   , ZMU0LU , ZMU0M  , PGELAM, PGEMU  , PGM    ,&
      &ZAC    , ZAC_HC , ZCOR   , ZMMU0  , PDHSF  ,&
      &ZRAB3C , ZRAB3N , ZRAB4C , ZRAB4N , ZRAB6C , ZRAB6N ,&
      &ZRAT1C , ZRAT1N , ZRAT2C , ZRAT2N , ZRAT3C , ZRAT3N ,&
      &ZRAT4C , ZRAT4N , ZRAT5C , ZRAT5N ,&
      &PDIFCQ , PDIFCQN, PDIFCQL, PDIFCS , PDIFTQ , PDIFTQN,&
      &PDIFTQL,&
      &PDIFTS , PFCCQL , PFCCQN , PFCSQL , PFCSQN , PFCQNG ,&
      &PFCQNNG,&
      &PFCQLNG, PFPLCL , PFPLCN , PFPLSL , PFPLSN , PFRSO  ,&
      &PFRSOC ,&
      &PFRTH  , PFRTHC , PSTRCU , PSTRCV , PSTRDU , PSTRDV ,&
      &PSTRTU ,&
      &PSTRTV , PSTRMU , PSTRMV , PFRMH  , PFCHOZ , ZCPS   ,&
      &ZLHS   ,&
      &ZRS    , ZLH    , ZLSCPE , PNEB   , PQICE  , PQLI   ,&
      &ZQSAT  ,&
      &ZQW    , PRH    , ZTW    , ZALB   , ZCD    , ZCDN   ,&
      &ZCH    ,&
      &ZC1    , ZC2    , PCT    , ZEMIS  , PFCHSP , PFCLL  ,&
      &PFCLN  ,&
      &PFCS   , ZFEVI  , PFEVL  , PFEVN  , PFEVV  , PFTR   ,&
      &PFLWSP , PFONTE , PFGEL  , PFGELS ,&
      &PFRSODS, PFRSOPS, PFRSOPT, PFRSOLU, PFRTHDS, &
      &ZGZ0   , ZGZ0H  , ZNEIJ  , ZVEG   , PQS    ,&
      &ZQSATS , PRUISL , PRUISP , PRUISS , PUCLS  , PVCLS  ,&
      &PTCLS  ,&
      &PQCLS  , PRHCLS , PCLCT  , PCLCH  , PCLCM  , PCLCL  ,&
      &PCLCC  , PCAPE  , ICLPH  , PCLPH  , PUGST  , PVGST  ,&
      &'APLPAR ' )

  ELSE

    CALL APLPAR ( KST    , KEND   , NPROMA ,&
      &1      , NFLEVG  , KGL1   , KGL2   , NFPASS , NVCLIA ,&
      &NVCLIG , NVCLIS , NVCLIV , IOZONE , NVCLIN , NSTART , NSTEP  ,&
      &NTSSG  , NCSS   , &
      &PHI9  , PRE9  , PHIF9 , PRE9F , PALPH9 , PGP(1,MVVARG)   ,&
      &PGP(1,MVVD2)    ,&
      &PDELP9(1,1),PGP(1,MVVIVEG),PGP(1,MVVLAI)   , PLNPR9 , PRDELP9,&
      &PGP(1,MVVRSMIN) , PGP(1,MVVSAB  ) ,&
      &PGP(1,MVVZ0H )  , PGP(1,MVAESEA ) , PGP(1,MVAELAN ) ,&
      &PGP(1,MVAEURB ) , PGP(1,MVAEDES ) , PRCORI          ,&
      &PGP(1,MVGCHSS ) , PGP(1,MVGEVAP ) , PGP(1,MVGICFR ) ,&
      &PGP(1,MVGIRUP ) , PGP(1,MVGSOUP ) , PGP(1,MVGTAUX ) ,&
      &PGP(1,MVGTAUY ) ,&
      &PUT9   , PVT9   , PTT9   , PQT9   , PIT9   , PLT9   , PSVT9  ,&
      &PCP9   , ZCVGQ  , PR9    , PKOZO  , ZTSSG  ,&
      &PGP(1,MVNNEBH)  , PGP(1,MFSNNU9)  ,&
      &PGP(1,MFSNNU9+1), PGP(1,MFSNNU9+2),&
      &PGP(1,MTSLNU9)  , PGP(1,MTRENU9)  , PGP(1,MWRENU9+1),&
      &PGP(1,MQLINU9)  , PGP(1,MQLINU9+NCSS), PGP(1,MWRENU9)  ,&
      &PGP(1,MWRENU9+2),&
      &PGP(1,MVVHV),PGP(1,MVPTPC) ,&
      &PGP(1,MVPWPC)   , PB2(1,MSLB2VVEL),&
      &PGP(1,MVREMTD)  , PGP(1,MVREMTU)  , PGP(1,MVRTRSW)  ,&
      &PGECLO , PGESLO ,&
      &PGP(1,MVFALBF)  , PGP(1,MVFALBSF) , PGP(1,MVFEMISF) ,&
      &PGP(1,MVFGETRL) , PGP(1,MVFITM )  , PGP(1,MVFVEG )  ,&
      &PGP(1,MVFZ0F)   , PGP(1,MVFZ0RLF ),&
      &PGP(1,MVFVRLAN) , PGP(1,MVFVRLDI) ,&
      &ZMU0   , ZMU0LU , ZMU0M  , PGELAM, PGEMU  , PGM    ,&
      &ZAC    , ZAC_HC , ZCOR   , ZMMU0  , PDHSF  ,&
      &ZRAB3C , ZRAB3N , ZRAB4C , ZRAB4N , ZRAB6C , ZRAB6N ,&
      &ZRAT1C , ZRAT1N , ZRAT2C , ZRAT2N , ZRAT3C , ZRAT3N ,&
      &ZRAT4C , ZRAT4N , ZRAT5C , ZRAT5N,&
      &PDIFCQ , PDIFCQN, PDIFCQL, PDIFCS , PDIFTQ , PDIFTQN, PDIFTQL,&
      &PDIFTS , PFCCQL , PFCCQN , PFCSQL , PFCSQN , PFCQNG , PFCQNNG,&
      &PFCQLNG, PFPLCL , PFPLCN , PFPLSL , PFPLSN , PFRSO  , PFRSOC ,&
      &PFRTH  , PFRTHC , PSTRCU , PSTRCV , PSTRDU , PSTRDV , PSTRTU ,&
      &PSTRTV , PSTRMU , PSTRMV , PFRMH  , PFCHOZ , ZCPS   , ZLHS   ,&
      &ZRS    , ZLH    , ZLSCPE , PNEB   , PQICE  , PQLI   , ZQSAT  ,&
      &ZQW    , PRH    , ZTW    , ZALB   , ZCD    , ZCDN   , ZCH    ,&
      &ZC1    , ZC2    , PCT    , ZEMIS  , PFCHSP , PFCLL  , PFCLN  ,&
      &PFCS   , ZFEVI  , PFEVL  , PFEVN  , PFEVV  , PFTR   , PFLWSP ,&
      &PFONTE ,&
      &PFGEL  , PFGELS , PFRSODS, PFRSOPS, PFRSOPT, PFRSOLU, PFRTHDS,&
      &ZGZ0   , ZGZ0H  , ZNEIJ  , ZVEG   , PQS    ,&
      &ZQSATS , PRUISL , PRUISP , PRUISS , PUCLS  , PVCLS  , PTCLS  ,&
      &PQCLS  , PRHCLS , PCLCT  , PCLCH  , PCLCM  , PCLCL  , PCLCC  ,&
      &PCAPE  , ICLPH  , PCLPH  , PUGST  , PVGST  , &
      &'APLPAR ' )

  ENDIF

ENDIF

!
!        2.3  Computes MOCON in the CLP.
!             --------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI)) THEN

  PMOCON(KST:KEND)=_ZERO_
  IF (LTWOTL) THEN
    DO JLEV=1,NFLEVG
      DO JROF = KST, KEND
        PMOCON(JROF) = PMOCON(JROF)+(ZLCVQ(JROF,JLEV)-PQT0(JROF,JLEV)*&
          &PDIVT0(JROF,JLEV))*PDELP0(JROF,JLEV)&
          &*MAX(0,SIGN(1,JLEV-ICLPH(JROF)))
      ENDDO
    ENDDO
    DO JROF = KST, KEND
      PMOCON(JROF) = PMOCON(JROF)/(PRE0(JROF,NFLEVG)-PRE0(JROF,ICLPH(JROF)-1))
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF = KST, KEND
        PMOCON(JROF) = PMOCON(JROF)+(ZLCVQ(JROF,JLEV)-PQT9(JROF,JLEV)*&
          &PDIVT0(JROF,JLEV))*PDELP9(JROF,JLEV)&
          &*MAX(0,SIGN(1,JLEV-ICLPH(JROF)))
      ENDDO
    ENDDO
    DO JROF = KST, KEND
      PMOCON(JROF) = PMOCON(JROF)/(PRE9(JROF,NFLEVG)-PRE9(JROF,ICLPH(JROF)-1))
    ENDDO
  ENDIF
ENDIF

!
!        2.4  Stores radiation coefficients.
!             ------------------------------

! * transforms grid-point into Fourier transmission coefficients
!   for simplified physics.

IF (LDWRTCFOU0.AND.(.NOT.LDLNHSITER)) THEN
  CALL CPPFTTCDIR(KGL3,KGL4,KOFF &
   &,RBASCOTC(1,KOFF),RBASSITC(1,KOFF) &
   &,ZRAB3C,ZRAB4C,ZRAB6C,ZRAB3N,ZRAB4N,ZRAB6N &
   &,ZRAT1C,ZRAT2C,ZRAT3C,ZRAT4C,ZRAT5C &
   &,ZRAT1N,ZRAT2N,ZRAT3N,ZRAT4N,ZRAT5N &
   &,ZCOR,ZAC &
   &,RFORAB3C(1,0,KGL3),RFORAB4C(1,0,KGL3),RFORAB6C(1,0,KGL3) &
   &,RFORAB3N(1,0,KGL3),RFORAB4N(1,0,KGL3),RFORAB6N(1,0,KGL3) &
   &,RFORAT1C(1,0,KGL3),RFORAT2C(1,0,KGL3),RFORAT3C(1,0,KGL3) &
   &,RFORAT4C(1,0,KGL3),RFORAT5C(1,0,KGL3) &
   &,RFORAT1N(1,0,KGL3),RFORAT2N(1,0,KGL3),RFORAT3N(1,0,KGL3) &
   &,RFORAT4N(1,0,KGL3),RFORAT5N(1,0,KGL3) &
   &,RFOCOR(1,0,KGL3),RFOAC(1,0,KGL3))
ENDIF

! * writes grid-point transmission coefficients
!   for simplified physics.

IF (LRCOEF.AND.(NSTEP == 1).AND.LDLDIAB.AND.(.NOT.LDLADNMI)) THEN
  IFIELDSS=NG3SR*NFLEVG
  IFIELDST=NGMTR*(NFLEVG+1)
  CALL WRRADCOEF(KST,KEND,KSTGLO,KPCT,IFIELDSS,IFIELDST,&
    &ZRAB3C,ZRAB3N,ZRAB4C,ZRAB4N,ZRAB6C,ZRAB6N,&
    &ZRAT1C,ZRAT1N,ZRAT2C,ZRAT2N,ZRAT3C,ZRAT3N,&
    &ZRAT4C,ZRAT4N,ZRAT5C,ZRAT5N,ZCOR,ZAC_HC)
ENDIF

!
!       2.5   Ozon (passive scalar).
!             ----------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.LOZONE) THEN
  IDEBOZ=(IOZONE-1)*NFLEVG
  IDEBOZ1=(IOZONE-1)*(NFLEVG+2)
  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      CALL CPOZO (NPROMA,KST,KEND,NFLEVG,PDTPHY,PFCHOZ,&
        &PB1(1,MSLB1SV9+1+IDEBOZ1),PRDELP0)
    ELSE
      CALL CPOZO (NPROMA,KST,KEND,NFLEVG,PDTPHY,PFCHOZ,&
        &PB1(1,MSLB1SV9+1+IDEBOZ1),PRDELP9)
    ENDIF
  ELSE
    CALL CPOZO (NPROMA,KST,KEND,NFLEVG,PDTPHY,PFCHOZ,&
      &PB2(1,MSLB2SV1+IDEBOZ), PRDELP9 )
  ENDIF
ENDIF

!
!        2.6   surface specific humidity necessary to compute the vertical
!              advection of q in the case "delta m=1" (unlagged physics only).
!              ---------------------------------------------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.(NDPSFI == 1)) THEN
  CALL CPQSOL(NPROMA,KST,KEND,PRE0,PGP(1,MTRENU0),PQS,ZQSATS,PQSOL)
ENDIF

!
!        2.7  Computation of tendencies T,u,v and Q.
!             --------------------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.(.NOT.LSIMPH)) THEN

  TSPHY = MAX(PDTPHY,_ONE_)

  ! * CPTEND+CPUTQY = Old( CPATY + CPDUP + CPDTHP )
  ! Calcul des tendances de T , U et de Q et modifications
  ! eventuelles de W et de OMEGA/P

  IF (LTWOTL) THEN

    CALL CPFHPFS( NPROMA, KST, KEND, NFLEVG,&
      &PFCCQL , PFCCQN , PFCSQL , PFCSQN ,&
      &PFPLCL , PFPLCN , PFPLSL , PFPLSN ,&
      &PCP0   , PTT0   ,&
      &ZCPS   , PGP(1,MTRENU0)  ,&
      &PFHSCL , PFHSCN , PFHSSL , PFHSSN ,&
      &PFHPCL , PFHPCN , PFHPSL , PFHPSN ,&
      &ZFHP   , ZFP    , ZFEPFP )

    CALL CPTEND( NPROMA, KST, KEND, NFLEVG,&
      &PDIFCQ , PDIFCQN, PDIFCQL, PDIFCS ,&
      &PDIFTQ , PDIFTQN, PDIFTQL, PDIFTS ,&
      &PFCCQL , PFCCQN , PFCSQL , PFCSQN ,&
      &PFPLCL , PFPLCN , PFPLSL , PFPLSN ,&
      &PFRMH  , PFRSO  , PFRTH  ,&
      &ZFHP   , ZFP    ,&
      &PSTRCU , PSTRCV , PSTRDU , PSTRDV ,&
      &PSTRTU , PSTRTV , PSTRMU , PSTRMV ,&
      &PRDELP0, PHIF0 , PCP0   ,&
      &PUT0   , PVT0   , PTT0   ,&
      &PQT0   , PIT0   , PLT0   ,&
      &PGP(1,MTRENU0 ) , PQS    , POROG  ,&
      &PTENDU , PTENDV , ZTENDH ,&
      &ZTENDQ , ZTENDQI, ZTENDQL )

  ELSE

    CALL CPFHPFS( NPROMA, KST, KEND, NFLEVG,&
      &PFCCQL , PFCCQN , PFCSQL , PFCSQN ,&
      &PFPLCL , PFPLCN , PFPLSL , PFPLSN ,&
      &PCP9   , PTT9   ,&
      &ZCPS   , PGP(1,MTRENU9 ) ,&
      &PFHSCL , PFHSCN , PFHSSL , PFHSSN ,&
      &PFHPCL , PFHPCN , PFHPSL , PFHPSN ,&
      &ZFHP   , ZFP    , ZFEPFP )

    CALL CPTEND( NPROMA, KST, KEND, NFLEVG,&
      &PDIFCQ , PDIFCQN, PDIFCQL, PDIFCS ,&
      &PDIFTQ , PDIFTQN, PDIFTQL, PDIFTS ,&
      &PFCCQL , PFCCQN , PFCSQL , PFCSQN ,&
      &PFPLCL , PFPLCN , PFPLSL , PFPLSN ,&
      &PFRMH  , PFRSO  , PFRTH  ,&
      &ZFHP   , ZFP    ,&
      &PSTRCU , PSTRCV , PSTRDU , PSTRDV ,&
      &PSTRTU , PSTRTV , PSTRMU , PSTRMV ,&
      &PRDELP9, PHIF9 , PCP9   ,&
      &PUT9   , PVT9   , PTT9   ,&
      &PQT9   , PIT9   , PLT9   ,&
      &PGP(1,MTRENU9)  , PQS    , POROG  ,&
      &PTENDU , PTENDV , ZTENDH ,&
      &ZTENDQ , ZTENDQI, ZTENDQL )

  ENDIF

ENDIF

!
!        2.8  Modification of vertical velocities
!             by some physics output when required.
!             -------------------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.(.NOT.LSIMPH)) THEN

  ! * MODIFICATION DE LA VITESSE VERTICALE ET DE LA TENDANCE DE
  ! PRESSION DE SURFACE SI NDPSFI=1 ( MASSE VARIABLE ).
  ! Ajout de la physique dans l'equation de continuite/Add physics
  ! in continuity equation.

  IF (NDPSFI == 1) THEN
    IF (LSLAG .AND. LTWOTL) THEN
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, KST, KEND, NFLEVG, PDTPHY,&
        &PVCASRS0F, PVCASRS0H, ZFP , PRDELP0, PALPH0, PLNPR0,&
        &PRE0(1,NFLEVG), PFEVL, PFEVN,&
        &PEVEL0, PSDVBC0, PSDFI0, PVVEL0, PB1(1,MSLB1SP9),&
        &'CPMVVPS')
    ELSEIF (LSLAG .AND. (.NOT.LTWOTL)) THEN
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, KST, KEND, NFLEVG, PDTPHY,&
        &PVCASRS0F, PVCASRS0H, ZFP , PRDELP0, PALPH0, PLNPR0,&
        &PRE9(1,NFLEVG), PFEVL, PFEVN,&
        &PEVEL0, PSDVBC0, PSDFI0, PVVEL0, PB1(1,MSLB1SP9),&
        &'CPMVVPS')
    ELSE
      CALL CPMVVPS ( LVERCOR, NPROMA, NPROMVC, KST, KEND, NFLEVG, PDTPHY,&
        &PVCASRS0F, PVCASRS0H, ZFP , PRDELP0, PALPH0, PLNPR0,&
        &PRE9(1,NFLEVG), PFEVL, PFEVN,&
        &PEVEL0, PSDVBC0, PSDFI0, PVVEL0, PB2(1,MSLB2SP1),&
        &'CPMVVPS')
    ENDIF
    ! * recompute "W" with the updated version of "omega/prehyd".
    IF (LVERCOR) THEN
      CALL GPVCW(NPROMVC,KST,KEND,NFLEVG,PVCTS0F,PVVEL0,PVCW0F,'GPVCW')
    ENDIF
  ENDIF

ENDIF

!
!        2.9  Computation of evolution of T, u, v and Q.
!             ------------------------------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.(.NOT.LSIMPH)) THEN

  ! Calcul de T , Q et du Vent a l'instant 1
  IF (LSLAG) THEN
    IF (LTWOTL) THEN
      IF (LDLADVL.AND.LDLADVI) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP0, PDELP0(1,1), PTT0, PUT0, PVT0,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB1(1,MSLB1I9+1),PB1(1,MSLB1L9+1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSEIF ((.NOT.LDLADVL).AND.LDLADVI) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP0, PDELP0(1,1), PTT0, PUT0, PVT0,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB1(1,MSLB1I9+1),PB2(1,MSLB2L1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSEIF (LDLADVL.AND.(.NOT.LDLADVI)) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP0, PDELP0(1,1), PTT0, PUT0, PVT0,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB2(1,MSLB2I1),PB1(1,MSLB1L9+1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSE
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP0, PDELP0(1,1), PTT0, PUT0, PVT0,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB2(1,MSLB2I1),PB2(1,MSLB2L1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ENDIF
    ELSE
      IF (LDLADVL.AND.LDLADVI) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP9, PDELP9(1,1), PTT9, PUT9, PVT9,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB1(1,MSLB1I9+1),PB1(1,MSLB1L9+1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSEIF ((.NOT.LDLADVL).AND.LDLADVI) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP9, PDELP9(1,1), PTT9, PUT9, PVT9,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB1(1,MSLB1I9+1),PB2(1,MSLB2L1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSEIF (LDLADVL.AND.(.NOT.LDLADVI)) THEN
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP9, PDELP9(1,1), PTT9, PUT9, PVT9,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB2(1,MSLB2I1),PB1(1,MSLB1L9+1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ELSE
        CALL CPUTQY( NPROMA, KST,KEND,NFLEVG, PDTPHY,&
          &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
          &PCP9, PDELP9(1,1), PTT9, PUT9, PVT9,&
          &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
          &PB2(1,MSLB2I1),PB2(1,MSLB2L1),&
          &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
      ENDIF
    ENDIF
  ELSE
    CALL CPUTQY( NPROMA, KST,KEND, NFLEVG, PDTPHY,&
      &ZTENDH, ZTENDQ, ZTENDQI, ZTENDQL, PTENDU, PTENDV,&
      &PCP9, PDELP9(1,1), PTT9, PUT9, PVT9,&
      &PFDIS, PB2(1,MSLB2T1), PB2(1,MSLB2Q1),&
      &PB2(1,MSLB2I1), PB2(1,MSLB2L1),&
      &PB2(1,MSLB2U1), PB2(1,MSLB2V1) )
  ENDIF
ENDIF

!
!        2.10  Surface variables.
!              ------------------

IF (LDLDIAB.AND.(.NOT.LDLADNMI).AND.LMPHYS) THEN

  CALL CPTENDS( NPROMA, KST, KEND, NFLEVG, NCSS, PDTPHY,&
    &PFPLCL, PFPLSL, PFPLCN, PFPLSN,&
    &PFRSO, PFRTH,&
    &PGP1(1,MFSNNU1+1),PCT, ZC1, ZC2,&
    &PFCHSP, PFCLL, PFCLN, PFCS,&
    &ZFEVI,PFEVL, PFEVN,&
    &PFEVV, PFGEL, PFGELS, PFLWSP, PFONTE, PFTR,&
    &PGP(1,MVFITM), PGP1(1,MFSNNU1+2),&
    &PRUISL, PRUISP, PRUISS, PGP1(1,MFSNNU1), ZVEG,&
    &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
    &ZTDSNS, ZTDALBNS, ZTDRHONS)

  CALL CPWTS ( NPROMA, KST,KEND, NCSS, PDTPHY,&
    &ZTDTS, ZTDTP, ZTDWS, ZTDWSI, ZTDWP, ZTDWPI, ZTDWL,&
    &ZTDSNS, ZTDALBNS, ZTDRHONS,&
    &PGP(1,MVPTPC),PGP(1,MVPWPC),PGP(1,MVFITM),PGP(1,MVVIVEG),&
    &PGP1(1,MTRENU1),PGP1(1,MTSLNU1),PGP1(1,MWRENU1),&
    &PGP1(1,MWRENU1+2),&
    &PGP1(1,MQLINU1),PGP1(1,MQLINU1+NCSS),PGP1(1,MWRENU1+1),&
    &PGP1(1,MFSNNU1),PGP1(1,MFSNNU1+1),PGP1(1,MFSNNU1+2))

  IF(LNUDG)THEN
    CALL CPNUDG ( NPROMA, KST,KEND, NFNUDG,&
      &XPNUDG,&
      &PGP(1,MVUST),PGP(1,MVUSM),PGP(1,MVURM),PGP(1,MVUSD),&
      &PGP1(1,MTRENU1),PGP1(1,MWRENU1),&
      &PGP1(1,MQLINU1),PGP1(1,MFSNNU1))
  ENDIF

ENDIF

!    -------------------------------------------------------------------

!
!*       3.    Simplified physics.
!              -------------------
!

!
!        3.1  Preliminary calculations necessary for simplified physics.
!             ----------------------------------------------------------

IF ((.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN

  ! * transforms Fourier into grid-point transmission coefficients
  !   for simplified physics.
  !   Can be called even if lsimph=.false. for validation, but output
  !   of CPPFTTCINV is needed only if lsimph=.true.

  IF (LDRETCFOU) THEN
    CALL CPPFTTCINV(KGL3,KGL4,KOFF &
      &,RBASCOTC(1,KOFF),RBASSITC(1,KOFF) &
      &,RFORAB3C(1,0,KGL3),RFORAB4C(1,0,KGL3),RFORAB6C(1,0,KGL3) &
      &,RFORAB3N(1,0,KGL3),RFORAB4N(1,0,KGL3),RFORAB6N(1,0,KGL3) &
      &,RFORAT1C(1,0,KGL3),RFORAT2C(1,0,KGL3),RFORAT3C(1,0,KGL3) &
      &,RFORAT4C(1,0,KGL3),RFORAT5C(1,0,KGL3) &
      &,RFORAT1N(1,0,KGL3),RFORAT2N(1,0,KGL3),RFORAT3N(1,0,KGL3) &
      &,RFORAT4N(1,0,KGL3),RFORAT5N(1,0,KGL3) &
      &,RFOCOR(1,0,KGL3),RFOAC(1,0,KGL3) &
      &,ZRAB3C,ZRAB4C,ZRAB6C,ZRAB3N,ZRAB4N,ZRAB6N &
      &,ZRAT1C,ZRAT2C,ZRAT3C,ZRAT4C,ZRAT5C &
      &,ZRAT1N,ZRAT2N,ZRAT3N,ZRAT4N,ZRAT5N &
      &,ZCOR,ZAC)
    ! * Simplified physics now reads a horizontally-constant field for ZAC:
    !   take RFOAC(..,0,kgl3) to initialize ZAC_HC.
    DO JL2=1,NFLEVG+1
      DO JL1=1,NFLEVG+1
        IJL=JL1+(JL2-1)*(NFLEVG+1)
        ZAC_HC(JL1,JL2)=RFOAC(IJL,0,KGL3)
      ENDDO
    ENDDO
  ENDIF

ENDIF

IF (LSIMPH.AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN

  ! * read grid-point transmission coefficients
  !   for simplified physics.

  IF (LRAYSP.AND.LRCOEF.AND.(NSTEP > 1.OR.LTLADDIA)) THEN
    IFIELDSS=NG3SR*NFLEVG
    IFIELDST=NGMTR*(NFLEVG+1)
    CALL RDRADCOEF(KST,KEND,KSTGLO,KPCT,IFIELDSS,IFIELDST,&
      &ZRAB3C,ZRAB3N,ZRAB4C,ZRAB4N,ZRAB6C,ZRAB6N,&
      &ZRAT1C,ZRAT1N,ZRAT2C,ZRAT2N,ZRAT3C,ZRAT3N,&
      &ZRAT4C,ZRAT4N,ZRAT5C,ZRAT5N,ZCOR,ZAC_HC)
  ENDIF

ENDIF

!
!        3.2  Simplified physics.
!             -------------------

IF (LSIMPH.AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN

  TSPHY = MAX(PDTPHY,_ONE_)

  IF (LTWOTL) THEN

    CALL APLPASSH (KST,KEND,NPROMA,NFLEVG,&
      &PRE0,PQT0,&
      &PGP1(1,MFSNNU1),PGP1(1,MTRENU1),PGP1(1,MWRENU1),&
      &PGP(1,MVFITM),PGP(1,MVFVEG),&
      &ZQS1)

    IF (.NOT.LDLDIAB) THEN
      CALL APLPASSH (KST,KEND,NPROMA,NFLEVG,&
        &PRE0,PQT0,&
        &PGP(1,MFSNNU0),PGP(1,MTRENU0),PGP(1,MWRENU0),&
        &PGP(1,MVFITM),PGP(1,MVFVEG),&
        &PQS)
    ENDIF

    CALL APLPARS (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
      &PHI0,PRE0,PHIF0,PRE0F,PDELP0(1,1),PRDELP0,&
      &PUT0,PVT0,PTT0,PQT0,PCP0,ZCVGQ,&
      &PGP(1,MFSNNU0),PGP(1,MTRENU0),PQS,&
      &PGP1(1,MTRENU1),ZQS1,&
      &PGP(1,MVFGETRL),PGP(1,MVFITM),PGP(1,MVFVEG),&
      &PGP(1,MVFZ0F),PGP(1,MVFVRLAN),PGP(1,MVFVRLDI),&
      &PGP(1,MVFALBF),PGP(1,MVFEMISF),ZMU0,PGM,&
      &ZAC_HC,ZCOR,&
      &ZRAB3C,ZRAB3N,ZRAB4C,ZRAB4N,ZRAB6C,ZRAB6N,&
      &ZRAT1C,ZRAT1N,ZRAT2C,ZRAT2N,ZRAT3C,ZRAT3N,&
      &ZRAT4C,ZRAT4N,ZRAT5C,ZRAT5N,&
      &PDIFCQ,PDIFCS,PDIFTQ,PDIFTS,&
      &PFCCQL,PFCCQN,PFCSQL,PFCSQN,&
      &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
      &PSTRCU,PSTRCV,PSTRDU,PSTRDV,PSTRTU,PSTRTV,&
      &PSTRMU,PSTRMV,PFRMH,'APLPARS')

  ELSE

    CALL APLPASSH (KST,KEND,NPROMA,NFLEVG,&
      &PRE0,PQT0,&
      &PGP1(1,MFSNNU1),PGP1(1,MTRENU1),PGP1(1,MWRENU1),&
      &PGP(1,MVFITM),PGP(1,MVFVEG),&
      &ZQS1)

    IF (.NOT.LDLDIAB) THEN
      CALL APLPASSH (KST,KEND,NPROMA,NFLEVG,&
        &PRE9,PQT9,&
        &PGP(1,MFSNNU9),PGP(1,MTRENU9),PGP(1,MWRENU9),&
        &PGP(1,MVFITM),PGP(1,MVFVEG),&
        &PQS)
    ENDIF

    CALL APLPARS (KST,KEND,NPROMA,1,NFLEVG,NTSSG,NSTEP,&
      &PHI9,PRE9,PHIF9,PRE9F,PDELP9(1,1),PRDELP9,&
      &PUT9,PVT9,PTT9,PQT9,PCP9,ZCVGQ,&
      &PGP(1,MFSNNU9),PGP(1,MTRENU9),PQS,&
      &PGP1(1,MTRENU1),ZQS1,&
      &PGP(1,MVFGETRL),PGP(1,MVFITM),PGP(1,MVFVEG),&
      &PGP(1,MVFZ0F),PGP(1,MVFVRLAN),PGP(1,MVFVRLDI),&
      &PGP(1,MVFALBF),PGP(1,MVFEMISF),ZMU0,PGM,&
      &ZAC_HC,ZCOR,&
      &ZRAB3C,ZRAB3N,ZRAB4C,ZRAB4N,ZRAB6C,ZRAB6N,&
      &ZRAT1C,ZRAT1N,ZRAT2C,ZRAT2N,ZRAT3C,ZRAT3N,&
      &ZRAT4C,ZRAT4N,ZRAT5C,ZRAT5N,&
      &PDIFCQ,PDIFCS,PDIFTQ,PDIFTS,&
      &PFCCQL,PFCCQN,PFCSQL,PFCSQN,&
      &PFPLCL,PFPLCN,PFPLSL,PFPLSN,PFRSO,PFRTH,&
      &PSTRCU,PSTRCV,PSTRDU,PSTRDV,PSTRTU,PSTRTV,&
      &PSTRMU,PSTRMV,PFRMH,'APLPARS')

  ENDIF

ENDIF

!
!        3.3  Store the model trajectory at t-dt (leap-frog) or t (sl2tl).
!             ------------------------------------------------------------

IF (LTRAJPS.AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN
  IFIELDS=NG3D95*NFLEVG+NG2D95
  CALL WRPHTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,IFIELDS,&
    &PUT9,PVT9,PTT9,PQT9,PSPT9)
  IF (LTWOTL) THEN
    CALL WRPHTRSF(NSTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
      &PQS,PGP(1,MTRENU0),PGP(1,MFSNNU0))
  ELSE
    CALL WRPHTRSF(NSTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
      &PQS,PGP(1,MTRENU9),PGP(1,MFSNNU9))
  ENDIF
ENDIF
IF (LNHDYN.AND.LTRAJNH.AND.(.NOT.LDLNHSITER)) THEN
  INHFIELDS=NG3NH95*NFLEVG+1
  CALL WRNHTRAJM(NSTEP,KST,KEND,KSTGLO,KPCT,INHFIELDS,&
    &PSPDT9,PSVDT9,PVORT9,PDIVT9,PUT9L,PVT9L,&
    &PUT9,PVT9,PTT9,PSPT9)
ENDIF

!
!        3.4  Computation of tendencies T,u,v and Q.
!             --------------------------------------

IF (LSIMPH.AND..NOT.LDLADNMI.AND..NOT.LDLNHSITER) THEN

  TSPHY = MAX(PDTPHY,_ONE_)

  IF (LTWOTL) THEN
    CALL CPTENDSM (NPROMA,KST,KEND,NFLEVG,&
      &PDIFCQ,PDIFCS,PDIFTQ,PDIFTS,&
      &PFCCQL,PFCCQN,PFCSQL,PFCSQN,&
      &PFPLCL,PFPLCN,PFPLSL,PFPLSN,&
      &PFRSO,PFRTH,&
      &PSTRCU,PSTRCV,PSTRDU,PSTRDV,&
      &PSTRTU,PSTRTV,&
      &PSTRMU,PSTRMV,PFRMH,&
      &PRDELP0,PHIF0,&
      &PSTRMU,PSTRMV,PFRMH,&
      &PUT0,PVT0,PTT0,PQT0,&
      &PQS,PGP(1,MTRENU0),POROG,&
      &PTENDU,PTENDV,ZTENDH,ZTENDQ,&
      &PFHPCL,PFHPCN,PFHPSL,PFHPSN,&
      &PFHSCL,PFHSCN,PFHSSL,PFHSSN)
  ELSE
    CALL CPTENDSM (NPROMA,KST,KEND,NFLEVG,&
      &PDIFCQ,PDIFCS,PDIFTQ,PDIFTS,&
      &PFCCQL,PFCCQN,PFCSQL,PFCSQN,&
      &PFPLCL,PFPLCN,PFPLSL,PFPLSN,&
      &PFRSO,PFRTH,&
      &PSTRCU,PSTRCV,PSTRDU,PSTRDV,&
      &PSTRTU,PSTRTV,&
      &PSTRMU,PSTRMV,PFRMH,&
      &PSTRMU,PSTRMV,PFRMH,&
      &PRDELP9,PHIF9,&
      &PUT9,PVT9,PTT9,PQT9,&
      &PQS,PGP(1,MTRENU9),POROG,&
      &PTENDU,PTENDV,ZTENDH,ZTENDQ,&
      &PFHPCL,PFHPCN,PFHPSL,PFHPSN,&
      &PFHSCL,PFHSCN,PFHSSL,PFHSSN)
  ENDIF

ENDIF

!
!        3.5  Computation of evolution of T, u, v and Q.
!             ------------------------------------------

IF (LSIMPH.AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN

  IF (LSLAG.AND.(NCONF == 501)) THEN
!   Remark: the approximation currently (and provisionally) made is that the
!   non-lagged physics is evaluated at the final point of the SL-trajectory in
!   the semi-Lagrangian scheme, for the TL and AD of the simplified physics.
!   So one needs for this configuration (test that the TL code is actually the
!   TL code of the direct code) to evaluate the physics at the
!   final point of the SL-trajectory also in the direct code.
!   So tendencies are put in PB2.
    IF (LTWOTL) THEN
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP0,PDELP0(1,1),PTT0,PUT0,PVT0,&
        &PFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
        &PB2(1,MSLB2U1),PB2(1,MSLB2V1))
    ELSE
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP9,PDELP9(1,1),PTT9,PUT9,PVT9,&
        &PFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
        &PB2(1,MSLB2U1),PB2(1,MSLB2V1))
    ENDIF
  ELSE IF (LSLAG.AND.(NCONF /= 501)) THEN
    IF (LTWOTL) THEN
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP0,PDELP0(1,1),PTT0,PUT0,PVT0,&
        &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
        &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
    ELSE
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP9,PDELP9(1,1),PTT9,PUT9,PVT9,&
        &PFDIS,PB1(1,MSLB1T9+1),PB1(1,MSLB1Q9+1),&
        &PB1(1,MSLB1U9+1),PB1(1,MSLB1V9+1))
    ENDIF
  ELSE IF (LSLAG.AND.(NCONF == 501)) THEN
!   Remark: the approximation currently (and provisionally) made is that the
!   non-lagged physics is evaluated at the final point of the SL-trajectory in
!   the semi-Lagrangian scheme, for the TL and AD of the simplified physics.
!   So one needs for this configuration (test that the TL code is actually the
!   TL code of the direct code) to evaluate the physics at the
!   final point of the SL-trajectory also in the direct code.
!   So tendencies are put in PB2.
    IF (LTWOTL) THEN
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP0,PDELP0(1,1),PTT0,PUT0,PVT0,&
        &PFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
        &PB2(1,MSLB2U1),PB2(1,MSLB2V1))
    ELSE
      CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
        &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
        &PCP9,PDELP9(1,1),PTT9,PUT9,PVT9,&
        &PFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
        &PB2(1,MSLB2U1),PB2(1,MSLB2V1))
    ENDIF
  ELSE IF (LSLAG.AND.(NCONF /= 501)) THEN
    CALL CPUTQYS (NPROMA,KST,KEND,NFLEVG,PDTPHY,&
      &ZTENDH,ZTENDQ,PTENDU,PTENDV,&
      &PCP9,PDELP9(1,1),PTT9,PUT9,PVT9,&
      &PFDIS,PB2(1,MSLB2T1),PB2(1,MSLB2Q1),&
      &PB2(1,MSLB2U1),PB2(1,MSLB2V1))
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE MF_PHYS
