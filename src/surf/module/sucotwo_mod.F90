MODULE  SUCOTWO_MOD
CONTAINS
SUBROUTINE SUCOTWO
!***

!**   *SUCOTWO* - DOES THE INITIALISATION OF AGS PARAMETERS

!     A. Boone       * Meteo-France *     27/10/97
!     (following Belair)
!     MODIFIED BY
!     V. Rivalland                        10/04/02
!        Add: PAH and PBH coefficients for herbaceous water stress response
!     P. LeMoigne                            03/04
!        computation of zgmest in SI units
!     M.H. Voogt (KNMI) "C-Tessel"  09/2005
!      S. Lafont (ECMWF) externalised CTESSEL 04/2006
!     Boussetta/Balsamo 11/2010 clean and compact code
!     Boussetta/Balsamo 07/2011 MACC budget respiration optimisation

!    PURPOSE
!    -------

!     Initialize model to calculate net assimilation of
!     CO2 and leaf conductance.
!
!     METHOD
!    ------
!     Calvet at al (1998) [from model of Jacobs(1994)]

!     EXTERNAL
!     --------
!     none

!     REFERENCE
!     ---------

!     Calvet et al. (1998)

!     -------------------------------------------------------------------------
!
USE PARKIND1        ,ONLY : JPIM     ,JPRB
USE YOMHOOK         ,ONLY : LHOOK,   DR_HOOK
USE YOS_VEG         ,ONLY : NVTYPES
USE YOS_CST         ,ONLY : RDAY
USE YOS_CST         ,ONLY : RPI
USE YOS_AGS         ,ONLY : RCO2, RMAIR, RMCO2, RMC, RDMAX_AGS, RPARCF,     &
 &                          RRACCF, RPCCO2, RIAOPT, RDSPOPT, RXGT, RDIFRACF, &
 &                          RXBOMEGA, RRDCF, RAMMIN, RCONDCTMIN, RCONDSTMIN, &
 &                          RANFMINIT, RAIRTOH2O, RCO2TOH2O, RAW, RASW,      &
 &                          RBW, RDMAXN, RDMAXX, RRESPFACTOR_NIT, RCNS_NIT,  &
 &                          RCA_1x_CO2_NIT, RCA_2x_CO2_NIT, RCC_NIT,         &
 &                          RABC, RPOI, RVTOPT,                              &
 &                          RVFZERO, RVFZEROST, RVEPSO, RVGAMM, RVQDGAMM,    &
 &                          RVQDGMES, RVT1GMES, RVT2GMES, RVAMMAX,           &
 &                          RVQDAMMAX, RVT1AMMAX, RVT2AMMAX, RVAH, RVBH,     &
 &                          LVSTRESS, RVBSLAI, RVLAIMIN, RVSEFOLD,           &
 &                          RVGMES, RVGC, RVDMAX, RVF2I,                     &
 &                          RVCE, RVCF, RVCNA, RVBSLAI_NITRO,                &
 &                          RVANMAX,RXBOMEGAM,RVR0VT
USE COTWO_MOD


IMPLICIT NONE

!*         0.     LOCAL VARIABLES.
!                 ----- ----------


INTEGER(KIND=JPIM) :: JVT    ! indexes for loops
INTEGER(KIND=JPIM) :: ICO2TYPE  ! type of CO2 vegetation
INTEGER(KIND=JPIM) :: ZIDIA,ZFDIA,ZLON
INTEGER(KIND=JPIM) :: JI, JJ, JK    ! loop indexes
INTEGER(KIND=JPIM) :: IM, KN
REAL(KIND=JPRB)    :: ZAG(1),ZRD(1),ZGS(1), ZAMMAXT(1), ZGAMMT(1),ZGMEST(1), ZF2, ZFZEROSTAR(1)
REAL(KIND=JPRB)    :: ZRCO2(1),ZRDSPOPT(1),ZRIAOPT(1),ZRVANMAX(1),ZRVGC(1),ZRVDMAX(1),ZRVEPSO(1)
REAL(KIND=JPRB)    :: ZCO2MWG,ZAIRMWG
REAL(KIND=JPRB)    :: ZX1
REAL(KIND=JPRB)    :: ZX2
REAL(KIND=JPRB)    :: ZXM, ZXL, ZZ, ZP1, ZP2, ZP3, ZPP, ZZ1
REAL(KIND=JPRB), PARAMETER   :: ZPEPS = 3.0E-14_JPRB  ! convergence criteria

   !    ----------------------------------------------------------------

!  ZAG       = Agross (diagn)
!  ZRD       = Rd (diagn)
!  ZGS       = leaf conductance to H2O (m s-1)
!  ZAMMAXT   = maximum photosynthetic capacity (kgCO2 kgAir-1 m s-1)
!  ZGAMMT    = CO2 compensation point at T=ZTOPT (kgCO2 kgAir-1)
!  ZGMEST    = mesophyll conductance at T=ZTOPT (m s-1)
!  ZF2       = optimum soil moisture stress factor (-)
!  ZFZEROSTAR= f0 unstressed

! as a function of photosynthesis mechanism, C3=>1, C4=>2
REAL(KIND=JPRB), PARAMETER, DIMENSION(2) :: &
 & ZTOPT    = (/25.0, 35.0/), &
 & ZFZERO   = (/0.85, 0.50/), &
 & ZFZEROST = (/0.95, 0.60/), &
 & ZEPSO    = (/1.417E-8, 1.167E-8/), &
 & ZGAMM    = (/6.851E-5, 4.263E-6/), &
 & ZQDGAMM  = (/1.5, 1.5/), &
 & ZQDGMES  = (/2.0, 2.0/), &
 & ZT1GMES  = (/5.0, 13.0/), &
 & ZT2GMES  = (/36.0, 36.0/), &
 & ZAMMAX   = (/1.833E-6, 1.417E-6/), &
 & ZQDAMMAX = (/2.0, 2.0/), &
 & ZT1AMMAX = (/8.0, 13.0/), &
 & ZT2AMMAX = (/38.0, 38.0/), &
 & ZAH      = (/2.381, 5.323/), &  ! Calvet (2000)
 & ZBH      = (/-0.6103, -0.8929/) ! Calvet (2000)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!    --------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUCOTWO_MOD:SUCOTWO',0,ZHOOK_HANDLE)

!*         1.0 INITIALIZE local variables

ZAG(1)=0.0_JPRB
ZRD(1)=0.0_JPRB
ZGS(1)=0.0_JPRB
ZAMMAXT(1)=0.0_JPRB
ZGAMMT(1)=0.0_JPRB
ZGMEST(1)=0.0_JPRB
ZFZEROSTAR(1)=0.0_JPRB
ZRCO2(1)=0.0_JPRB
ZRDSPOPT(1)=0.0_JPRB
ZRIAOPT(1)=0.0_JPRB
ZRVANMAX(1)=0.0_JPRB
ZRVGC(1)=0.0_JPRB
ZRVDMAX(1)=0.0_JPRB
ZRVEPSO(1)=0.0_JPRB

ZXM=0.0_JPRB
ZXL=0.0_JPRB
ZZ=0.0_JPRB
ZP1=0.0_JPRB
ZP2=0.0_JPRB
ZP3=0.0_JPRB
ZPP=0.0_JPRB
ZZ1=0.0_JPRB

ZIDIA=1_JPIM
ZFDIA=1_JPIM
ZLON=1_JPIM

!*         1.1 INITIALIZE CONSTANTS
!              ---------- ---------

RMAIR = 28.970E-3_JPRB
RMCO2 = 44.011E-3_JPRB
RMC = 12.0E-3_JPRB

! atmospheric CO2 concentration (in kgCO2 kgAir-1) from IFS .
!
ZAIRMWG = 28.970_JPRB
ZCO2MWG = 44.011_JPRB
RCO2 = 0.000353_JPRB*ZCO2MWG/ZAIRMWG

RDMAX_AGS = 0.045_JPRB
RPARCF = 0.48_JPRB
RRACCF = 1.00_JPRB
RPCCO2 = 0.40_JPRB
RIAOPT = 500._JPRB
RDSPOPT = 0.0_JPRB
! spherical distribution of leaves
RXGT = 0.5_JPRB
RDIFRACF = 0.2510_JPRB
! if leaf single scattering albedo 'omega'=0.2, the foliage scattering
!      coefficient is
RXBOMEGA = 0.9442719_JPRB
RRDCF = 0.111111_JPRB
RAMMIN = 1.E-10_JPRB
RCONDCTMIN = 0.0002_JPRB
RCONDSTMIN = 1.0E-5_JPRB
RANFMINIT = 1.0E-8_JPRB
RAIRTOH2O = 1.606_JPRB
RCO2TOH2O = 1.6_JPRB
RAW = 4.7_JPRB               ! Calvet et al. (2004)
RASW = 2.8_JPRB              ! Calvet et al. (2004)
RBW = 7.0_JPRB               ! Calvet et al. (2004)
RDMAXN = 3.0E-2_JPRB
RDMAXX = 3.0E-1_JPRB

RRESPFACTOR_NIT = 1.16E-7_JPRB
RCNS_NIT = 0.8_JPRB
RCA_1x_CO2_NIT = 0.38_JPRB
RCA_2x_CO2_NIT = 0.52_JPRB
RCC_NIT = 0.753846_JPRB

!    -------------------------------------------------------------------------

!*         1.2 INITIALIZE PARAMETERS DEPENDING ON VEGETATION TYPE
!              ---------- ---------- --------- -- ---------- ----

IF (.NOT.ALLOCATED(LVSTRESS)) ALLOCATE (LVSTRESS(0:NVTYPES))
IF (.NOT.ALLOCATED(RVBSLAI)) ALLOCATE (RVBSLAI(0:NVTYPES))
IF (.NOT.ALLOCATED(RVLAIMIN)) ALLOCATE (RVLAIMIN(0:NVTYPES))
IF (.NOT.ALLOCATED(RVSEFOLD)) ALLOCATE (RVSEFOLD(0:NVTYPES))
IF (.NOT.ALLOCATED(RVGMES)) ALLOCATE (RVGMES(0:NVTYPES))
IF (.NOT.ALLOCATED(RVGC)) ALLOCATE (RVGC(0:NVTYPES))
IF (.NOT.ALLOCATED(RVDMAX)) ALLOCATE (RVDMAX  (0:NVTYPES))
IF (.NOT.ALLOCATED(RVF2I)) ALLOCATE (RVF2I(0:NVTYPES))
IF (.NOT.ALLOCATED(RVCE)) ALLOCATE (RVCE(0:NVTYPES))
IF (.NOT.ALLOCATED(RVCF)) ALLOCATE (RVCF(0:NVTYPES))
IF (.NOT.ALLOCATED(RVCNA)) ALLOCATE (RVCNA(0:NVTYPES))
IF (.NOT.ALLOCATED(RVBSLAI_NITRO)) ALLOCATE (RVBSLAI_NITRO (0:NVTYPES))
IF (.NOT.ALLOCATED(RVANMAX)) ALLOCATE (RVANMAX(0:NVTYPES))
IF (.NOT.ALLOCATED(RXBOMEGAM)) ALLOCATE (RXBOMEGAM(0:NVTYPES))
IF (.NOT.ALLOCATED(RVR0VT)) ALLOCATE (RVR0VT(0:NVTYPES))

! BATS table matching with ECOCLIMAP table
! (1)  ! Crops, Mixed Farming                   =>! 6  C3 CROPS
! (2)  ! Short Grass                            =>! 4  C3 GRASS
! (3)  ! Evergreen Needleleaf Trees             =>! 2  CONIFEROUS
! (4)  ! Deciduous Needleleaf Trees             =>! 2  CONIFEROUS
! (5)  ! Deciduous Broadleaf Trees              =>! 1  DECIDUOUS
! (6)  ! Evergreen Broadleaf Trees              =>! 3  EVERGREEN
! (7)  ! Tall Grass                             =>! 5  C4 GRASS7
! (8)  ! Desert                                 =>!
! (9)  ! Tundra                                 =>! 4  C3 GRASS
! (10) ! Irrigated Crops                        =>! 6  C3 CROPS
! (11) ! Semidesert                             =>! 4  C3 GRASS
! (12) ! Ice Caps and Glaciers                  =>!
! (13) ! Bogs and Marshes                       =>! 4  C3 GRASS
! (14) ! Inland Water                           =>!
! (15) ! Ocean                                  =>!
! (16) ! Evergreen Shrubs                       =>! 5  C4 GRASS
! (17) ! Deciduous Shrubs                       =>! 4  C3 GRASS
! (18) ! Mixed Forest/woodland                  =>! 2  CONIFEROUS
! (19) ! Interrupted Forest                     =>! 2  CONIFEROUS
! (20) ! Water and Land Mixtures                =>! 4  C3 GRASS

! LVSTRESS vegetation response type to water stress
! (true:defensive false:offensive) (-)


LVSTRESS(1)=.FALSE.
LVSTRESS(2)=.FALSE.
LVSTRESS(3)=.FALSE.
LVSTRESS(4)=.FALSE.
LVSTRESS(5)=.FALSE.
LVSTRESS(6)=.FALSE.
LVSTRESS(7)=.FALSE.
LVSTRESS(8)=.FALSE.!not defined
LVSTRESS(9)=.FALSE.
LVSTRESS(10)=.FALSE.
LVSTRESS(11)=.FALSE.
LVSTRESS(12)=.FALSE.!not defined
LVSTRESS(13)=.FALSE.
LVSTRESS(14)=.FALSE.!not defined
LVSTRESS(15)=.FALSE.!not defined
LVSTRESS(16)=.FALSE.
LVSTRESS(17)=.FALSE.
LVSTRESS(18)=.FALSE.
LVSTRESS(19)=.FALSE.
LVSTRESS(20)=.FALSE.
LVSTRESS(0)=  LVSTRESS(7)

! RVR0VT Reference respiration [Kg CO2 m-2 s-1]
!Values optimized by vegetation type with FLUXNET Reco observations

! optimized on real biomes with all offensive
!RVR0VT(1)=0.080E-06_JPRB
!RVR0VT(2)=0.360E-06_JPRB
!RVR0VT(3)=0.330E-06_JPRB
!RVR0VT(4)=0.330E-06_JPRB
!RVR0VT(5)=0.150E-06_JPRB
!RVR0VT(6)=0.150E-06_JPRB
!RVR0VT(7)=0.150E-06_JPRB
!RVR0VT(8)=0.145E-06_JPRB!not defined
!RVR0VT(9)=0.145E-06_JPRB
!RVR0VT(10)=0.08E-06_JPRB
!RVR0VT(11)=0.019E-06_JPRB
!RVR0VT(12)=0.145E-06_JPRB!not defined
!RVR0VT(13)=0.270E-06_JPRB
!RVR0VT(14)=0.145E-06_JPRB!not defined
!RVR0VT(15)=0.145E-06_JPRB!not defined
!RVR0VT(16)=0.110E-06_JPRB
!RVR0VT(17)=0.080E-06_JPRB
!RVR0VT(18)=0.420E-06_JPRB
!RVR0VT(19)=0.100E-06_JPRB
!RVR0VT(20)=0.145E-06_JPRB
!RVR0VT(0)=RVR0VT(7)



! optimized for MACC use
RVR0VT(1)=0.103E-06_JPRB
RVR0VT(2)=0.080E-06_JPRB
RVR0VT(3)=0.330E-06_JPRB
RVR0VT(4)=0.360E-06_JPRB
RVR0VT(5)=0.280E-06_JPRB
RVR0VT(6)=0.270E-06_JPRB
RVR0VT(7)=0.150E-06_JPRB
RVR0VT(8)=0.145E-06_JPRB!not defined
RVR0VT(9)=0.3595E-06_JPRB
RVR0VT(10)=0.096E-06_JPRB
RVR0VT(11)=0.019E-06_JPRB
RVR0VT(12)=0.145E-06_JPRB!not defined
RVR0VT(13)=0.270E-06_JPRB
RVR0VT(14)=0.145E-06_JPRB!not defined
RVR0VT(15)=0.145E-06_JPRB!not defined
RVR0VT(16)=0.110E-06_JPRB
RVR0VT(17)=0.080E-06_JPRB
RVR0VT(18)=0.420E-06_JPRB
RVR0VT(19)=0.156E-06_JPRB
RVR0VT(20)=0.27E-06_JPRB
RVR0VT(0)=RVR0VT(7)


! RVLAIMIN minimum lai (leaf area index) (m2/m2)
! wordt in ISBA uit de ecoclimap LUT gehaald (MINVAL....)
RVLAIMIN(1)=0.3_JPRB
RVLAIMIN(2)=0.3_JPRB
RVLAIMIN(3)=1.0_JPRB
RVLAIMIN(4)=1.0_JPRB
RVLAIMIN(5)=1.0_JPRB
RVLAIMIN(6)=1.0_JPRB
RVLAIMIN(7)=0.3_JPRB
RVLAIMIN(8)=0.0001_JPRB !not defined
RVLAIMIN(9)=0.3_JPRB
RVLAIMIN(10)=0.3_JPRB
RVLAIMIN(11)=0.3_JPRB
RVLAIMIN(12)=0.0001_JPRB!not defined
RVLAIMIN(13)=0.3_JPRB
RVLAIMIN(14)=0.0001_JPRB!not defined
RVLAIMIN(15)=0.0001_JPRB!not defined
RVLAIMIN(16)=1.0_JPRB
RVLAIMIN(17)=0.3_JPRB
RVLAIMIN(18)=1.0_JPRB
RVLAIMIN(19)=1.0_JPRB
RVLAIMIN(20)=0.3_JPRB
RVLAIMIN(0)=RVLAIMIN(7)

! RVSEFOLD e-folding time for senescence (s)

RVSEFOLD(1)=150._JPRB*RDAY
RVSEFOLD(2)=150._JPRB*RDAY
RVSEFOLD(3)=365._JPRB*RDAY
RVSEFOLD(4)=230._JPRB*RDAY
RVSEFOLD(5)=230._JPRB*RDAY
RVSEFOLD(6)=365._JPRB*RDAY
RVSEFOLD(7)=150._JPRB*RDAY
RVSEFOLD(8)=0.001_JPRB*RDAY!not defined
RVSEFOLD(9)=150._JPRB*RDAY
RVSEFOLD(10)=150._JPRB*RDAY
RVSEFOLD(11)=150._JPRB*RDAY
RVSEFOLD(12)=0.001_JPRB*RDAY!not defined
RVSEFOLD(13)=150._JPRB*RDAY
RVSEFOLD(14)=0.001_JPRB*RDAY!not defined
RVSEFOLD(15)=0.001_JPRB*RDAY!not defined
RVSEFOLD(16)=365._JPRB*RDAY
RVSEFOLD(17)=150._JPRB*RDAY
RVSEFOLD(18)=365._JPRB*RDAY
RVSEFOLD(19)=365._JPRB*RDAY
RVSEFOLD(20)=150._JPRB*RDAY
RVSEFOLD(0)=RVSEFOLD(7)

! RVGMES mesophyll conductance (m s-1)

! optimized on real biomes with all offensive
RVGMES(1)=.00130_JPRB
RVGMES(2)=.00130_JPRB
RVGMES(3)=.00080_JPRB
RVGMES(4)=.00080_JPRB
RVGMES(5)=.00140_JPRB
RVGMES(6)=.00110_JPRB
RVGMES(7)=.00230_JPRB
RVGMES(8)=.000001_JPRB!not defined
RVGMES(9)=.00200_JPRB
RVGMES(10)=.00040_JPRB
RVGMES(11)=.00100_JPRB
RVGMES(12)=.000001_JPRB!not defined
RVGMES(13)=.00050_JPRB
RVGMES(14)=.000001_JPRB!not defined
RVGMES(15)=.000001_JPRB!not defined
RVGMES(16)=.00090_JPRB
RVGMES(17)=.00190_JPRB
RVGMES(18)=.00100_JPRB
RVGMES(19)=.00080_JPRB
RVGMES(20)=.00100_JPRB
RVGMES(0)=RVGMES(7)




! RVGC cuticular conductance (m s-1)
! optimized on real biomes with all offensive
RVGC(1)=0.00015_JPRB
RVGC(2)=0.00020_JPRB
RVGC(3)=0.00020_JPRB
RVGC(4)=0.00020_JPRB
RVGC(5)=0.0_JPRB
RVGC(6)=0.00025_JPRB
RVGC(7)=0.00020_JPRB
RVGC(8)=0.0000001_JPRB!not defined
RVGC(9)=0.00025_JPRB
RVGC(10)=0.00025_JPRB
RVGC(11)=0.00025_JPRB
RVGC(12)=0.0000001_JPRB!not defined
RVGC(13)=0.00025_JPRB
RVGC(14)=0.000_JPRB!not defined
RVGC(15)=0.00000001_JPRB!not defined
RVGC(16)=0.00015_JPRB
RVGC(17)=0.00020_JPRB
RVGC(18)=0.0_JPRB
RVGC(19)=0.00010_JPRB
RVGC(20)=0.00025_JPRB
RVGC(0)=RVGC(7)


! RVDMAX maximum specific humidity deficit tolerated by vegetation (kg kg-1)

RVDMAX(1)=0.050_JPRB
RVDMAX(2)=0.050_JPRB
RVDMAX(3)=0.124_JPRB
RVDMAX(4)=0.124_JPRB
RVDMAX(5)=0.109_JPRB
RVDMAX(6)=0.124_JPRB
RVDMAX(7)=0.052_JPRB
RVDMAX(8)=0.00001_JPRB!not defined
RVDMAX(9)=0.050_JPRB
RVDMAX(10)=0.050_JPRB
RVDMAX(11)=0.050_JPRB
RVDMAX(12)=0.00001_JPRB!not defined
RVDMAX(13)=0.050_JPRB
RVDMAX(14)=0.00001_JPRB!not defined
RVDMAX(15)=0.00001_JPRB!not defined
RVDMAX(16)=0.052_JPRB
RVDMAX(17)=0.050_JPRB
RVDMAX(18)=0.124_JPRB
RVDMAX(19)=0.124_JPRB
RVDMAX(20)=0.050_JPRB
RVDMAX(0)=RVDMAX(7)

! RVF2I critical normilized soil water content for stress parameterisation (-)

DO JVT=0,NVTYPES
  RVF2I(JVT)=0.3_JPRB
ENDDO

! RVCE  specific leaf area (SLA) sensitivity to nitrogen concentration (m2/kg/%)

RVCE(1)=3.79_JPRB
RVCE(2)=5.56_JPRB
RVCE(3)=4.85_JPRB
RVCE(4)=4.85_JPRB
RVCE(5)=4.83_JPRB
RVCE(6)=4.83_JPRB
RVCE(7)=7.68_JPRB
RVCE(8)=0.0001_JPRB!not defined
RVCE(9)=5.56_JPRB
RVCE(10)=3.79_JPRB
RVCE(11)=5.56_JPRB
RVCE(12)=0.0001_JPRB!not defined
RVCE(13)=5.56_JPRB
RVCE(14)=0.0001_JPRB!not defined
RVCE(15)=0.0001_JPRB!not defined
RVCE(16)=7.68_JPRB
RVCE(17)=5.56_JPRB
RVCE(18)=4.85_JPRB
RVCE(19)=4.85_JPRB
RVCE(20)=5.56_JPRB
RVCE(0)=RVCE(7)

! RVCF  lethal minimum value of SLA (m2/kg)

RVCF(1)=9.84_JPRB
RVCF(2)=6.73_JPRB
RVCF(3)=-0.24_JPRB
RVCF(4)=-0.24_JPRB
RVCF(5)=2.53_JPRB
RVCF(6)=2.53_JPRB
RVCF(7)=-4.33_JPRB
RVCF(8)=0.00001_JPRB!not defined
RVCF(9)=6.73_JPRB
RVCF(10)=9.84_JPRB
RVCF(11)=6.73_JPRB
RVCF(12)=0.00001_JPRB!not defined
RVCF(13)=6.73_JPRB
RVCF(14)=0.00001_JPRB!not defined
RVCF(15)=0.00001_JPRB!not defined
RVCF(16)=-4.33_JPRB
RVCF(17)=6.73_JPRB
RVCF(18)=-0.24_JPRB
RVCF(19)=-0.24_JPRB
RVCF(20)=6.73_JPRB
RVCF(0)=RVCF(7)

! RVCNA nitrogen concentration of active biomass (= leaf biomass) (%)

RVCNA(1)=1.3_JPRB
RVCNA(2)=1.3_JPRB
RVCNA(3)=2.8_JPRB
RVCNA(4)=2.8_JPRB
RVCNA(5)=2.0_JPRB
RVCNA(6)=2.5_JPRB
RVCNA(7)=1.3_JPRB
RVCNA(8)=0.00001_JPRB!not defined
RVCNA(9)=1.3_JPRB
RVCNA(10)=1.3_JPRB
RVCNA(11)=1.3_JPRB
RVCNA(12)=0.00001_JPRB!not defined
RVCNA(13)=1.3_JPRB
RVCNA(14)=0.00001_JPRB!not defined
RVCNA(15)=0.00001_JPRB!not defined
RVCNA(16)=1.3_JPRB
RVCNA(17)=1.3_JPRB
RVCNA(18)=2.8_JPRB
RVCNA(19)=2.8_JPRB
RVCNA(20)=1.3_JPRB
RVCNA(0)=RVCNA(7)

! RVBSLAI ratio d(biomass)/d(lai) (kg/m2)

RVBSLAI(1)=.06_JPRB
RVBSLAI(2)=.08_JPRB
RVBSLAI(3)=.50_JPRB
RVBSLAI(4)=.50_JPRB
RVBSLAI(5)=.125_JPRB
RVBSLAI(6)=.25_JPRB
RVBSLAI(7)=.08_JPRB
RVBSLAI(8)=.00001_JPRB!not defined
RVBSLAI(9)=.08_JPRB
RVBSLAI(10)=.06_JPRB
RVBSLAI(11)=.08_JPRB
RVBSLAI(12)=.00001_JPRB!not defined
RVBSLAI(13)=.08_JPRB
RVBSLAI(14)=.00001_JPRB!not defined
RVBSLAI(15)=.00001_JPRB!not defined
RVBSLAI(16)=.08_JPRB
RVBSLAI(17)=.08_JPRB
RVBSLAI(18)=.5_JPRB
RVBSLAI(19)=.5_JPRB
RVBSLAI(20)=.08_JPRB
RVBSLAI(0)=RVBSLAI(7)

! from nitrogen decline theory
DO JVT=0,NVTYPES
!  RVBSLAI_NITRO(JVT)=1._JPRB/(RVCE(JVT)*RVCNA(JVT)+RVCF(JVT)+1.E-6_JPRB)
   RVBSLAI_NITRO(JVT)=1._JPRB/(RVCE(JVT)*RVCNA(JVT)+RVCF(JVT))
!  WRITE(6,*)  'RVBSLAI_NITRO(JVT)',RVBSLAI_NITRO(JVT), ' ', JVT
ENDDO

DO JVT=0,NVTYPES
  IF (JVT==3 .OR. JVT==4 .OR. JVT==5 .OR. JVT==6 .OR. JVT==18 .OR. JVT==19) THEN  !BATS classification matching
    RXBOMEGAM(JVT)=RXBOMEGA*1.0_JPRB
  ELSE
    RXBOMEGAM(JVT)=RXBOMEGA

  ENDIF
ENDDO
!    -------------------------------------------------------------------------

!          1.3 INITIALIZE PARAMETERS DEPENDING ON PHOTOSYNTHESIS MECHANISM
!              ---------- ---------- --------- -- -------------- ---------
IF (.NOT.ALLOCATED(RVTOPT)   ) ALLOCATE (RVTOPT   (0:NVTYPES))
IF (.NOT.ALLOCATED(RVFZERO)  ) ALLOCATE (RVFZERO  (0:NVTYPES))
IF (.NOT.ALLOCATED(RVFZEROST)) ALLOCATE (RVFZEROST(0:NVTYPES))
IF (.NOT.ALLOCATED(RVEPSO)   ) ALLOCATE (RVEPSO   (0:NVTYPES))
IF (.NOT.ALLOCATED(RVGAMM)   ) ALLOCATE (RVGAMM   (0:NVTYPES))
IF (.NOT.ALLOCATED(RVQDGAMM) ) ALLOCATE (RVQDGAMM (0:NVTYPES))
IF (.NOT.ALLOCATED(RVQDGMES) ) ALLOCATE (RVQDGMES (0:NVTYPES))
IF (.NOT.ALLOCATED(RVT1GMES) ) ALLOCATE (RVT1GMES (0:NVTYPES))
IF (.NOT.ALLOCATED(RVT2GMES) ) ALLOCATE (RVT2GMES (0:NVTYPES))
IF (.NOT.ALLOCATED(RVAMMAX)  ) ALLOCATE (RVAMMAX  (0:NVTYPES))
IF (.NOT.ALLOCATED(RVQDAMMAX)) ALLOCATE (RVQDAMMAX(0:NVTYPES))
IF (.NOT.ALLOCATED(RVT1AMMAX)) ALLOCATE (RVT1AMMAX(0:NVTYPES))
IF (.NOT.ALLOCATED(RVT2AMMAX)) ALLOCATE (RVT2AMMAX(0:NVTYPES))
IF (.NOT.ALLOCATED(RVAH)     ) ALLOCATE (RVAH     (0:NVTYPES))
IF (.NOT.ALLOCATED(RVBH)     ) ALLOCATE (RVBH     (0:NVTYPES))

DO JVT=0,NVTYPES
  IF (JVT==7 .OR. JVT==16 .OR. JVT==0) THEN  !BATS classification matching
    ICO2TYPE = 2   ! C4 type
  ELSE
    ICO2TYPE = 1   ! C3 type
  END IF
  RVTOPT    (JVT) = ZTOPT    (ICO2TYPE)
  RVFZERO   (JVT) = ZFZERO   (ICO2TYPE)
  RVFZEROST (JVT) = ZFZEROST (ICO2TYPE)
  RVEPSO    (JVT) = ZEPSO    (ICO2TYPE)
  RVGAMM    (JVT) = ZGAMM    (ICO2TYPE)
  RVQDGAMM  (JVT) = ZQDGAMM  (ICO2TYPE)
  RVQDGMES  (JVT) = ZQDGMES  (ICO2TYPE)
  RVT1GMES  (JVT) = ZT1GMES  (ICO2TYPE)
  RVT2GMES  (JVT) = ZT2GMES  (ICO2TYPE)
  RVAMMAX   (JVT) = ZAMMAX   (ICO2TYPE)
  RVQDAMMAX (JVT) = ZQDAMMAX (ICO2TYPE)
  RVT1AMMAX (JVT) = ZT1AMMAX (ICO2TYPE)
  RVT2AMMAX (JVT) = ZT2AMMAX (ICO2TYPE)
  RVAH      (JVT) = ZAH      (ICO2TYPE)
  RVBH      (JVT) = ZBH      (ICO2TYPE)
ENDDO

! optimized on real biomes with all offensive
 RVAMMAX(1)=2.2E-6_JPRB
 RVAMMAX(2)=3.0E-6_JPRB
 RVAMMAX(3)=2.2E-6_JPRB
 RVAMMAX(4)=2.2E-6_JPRB
 RVAMMAX(5)=1.833E-6_JPRB
 RVAMMAX(6)=1.833E-6_JPRB
 RVAMMAX(7)=1.833E-6_JPRB
 RVAMMAX(8)=1.833E-6_JPRB
 RVAMMAX(9)=3.0E-6_JPRB
 RVAMMAX(10)=1.833E-6_JPRB
 RVAMMAX(11)=1.833E-6_JPRB
 RVAMMAX(12)=1.833E-6_JPRB
 RVAMMAX(13)=1.833E-6_JPRB
 RVAMMAX(14)=1.833E-6_JPRB
 RVAMMAX(15)=1.833E-6_JPRB
 RVAMMAX(16)=1.833E-6_JPRB
 RVAMMAX(17)=1.833E-6_JPRB
 RVAMMAX(18)=2.2E-6_JPRB
 RVAMMAX(19)=2.2E-6_JPRB
 RVAMMAX(20)=1.833E-6_JPRB
 RVAMMAX(0)= RVAMMAX(7)


! optimized on real biomes with all offensive
 RVFZEROST(1)=0.85_JPRB
 RVFZEROST(2)=0.65_JPRB
 RVFZEROST(3)=0.95_JPRB
 RVFZEROST(4)=0.95_JPRB
 RVFZEROST(5)=0.95_JPRB
 RVFZEROST(6)=0.95_JPRB
 RVFZEROST(7)=0.70_JPRB
 RVFZEROST(8)=0.95_JPRB
 RVFZEROST(9)=0.95_JPRB
 RVFZEROST(10)=0.92_JPRB
 RVFZEROST(11)=0.80_JPRB
 RVFZEROST(12)=0.95_JPRB
 RVFZEROST(13)=0.96_JPRB
 RVFZEROST(14)=0.95_JPRB
 RVFZEROST(15)=0.95_JPRB
 RVFZEROST(16)=0.72_JPRB
 RVFZEROST(17)=0.96_JPRB
 RVFZEROST(18)=0.95_JPRB
 RVFZEROST(19)=0.95_JPRB
 RVFZEROST(20)=0.95_JPRB
 RVFZEROST(0)= RVFZEROST(7)




!    -------------------------------------------------------------------------

!          1.4 COMPUTE OPTIMUM (MAXIMUM) NET CO2 ASSIMILATION (An,max)
!              ------- ------- --------- --- --- ------------ --------

DO JVT=0,NVTYPES
! compute temperature responses:
  ZGAMMT=RVGAMM(JVT)*(RVQDGAMM(JVT)**(0.1_JPRB*(RVTOPT(JVT)-25.0_JPRB)))
  ZAMMAXT=( RVAMMAX(JVT)*RVQDAMMAX(JVT)**(0.1_JPRB*(RVTOPT(JVT)-25.0_JPRB))) &
   &         /((1.0_JPRB+EXP(0.3_JPRB*(RVT1AMMAX(JVT)-RVTOPT(JVT))))*          &
   &           (1.0_JPRB+EXP(0.3_JPRB*(RVTOPT(JVT)-RVT2AMMAX(JVT)))))

  ZGMEST = ( RVGMES(JVT)*RVQDGMES(JVT)**(0.1_JPRB*(RVTOPT(JVT)-25.0_JPRB)))  &
   &         /((1.0_JPRB+EXP(0.3_JPRB*(RVT1GMES(JVT)-RVTOPT(JVT))))*           &
   &           (1.0_JPRB+EXP(0.3_JPRB*(RVTOPT(JVT)-RVT2GMES(JVT)))))

! Add soil moisture stress effect to leaf conductance:
  ZF2=1.0_JPRB
  ZGMEST=ZGMEST*ZF2
  ZFZEROSTAR=RVFZEROST(JVT)
!  IF (JVT==1 .OR. JVT==2 .OR. JVT==3) THEN  !ECOCLIMAP classification
  IF (JVT==3 .OR. JVT==4 .OR. JVT==5 .OR. JVT==6 .OR. JVT==18 .OR. JVT==19) THEN  !BATS classification matching
    ZFZEROSTAR=(RAW-LOG(RVGMES(JVT)*1000._JPRB))/RBW
  ENDIF

! compute maximum/initial/optimum net assimilation of CO2:

  ZRCO2(1)=RCO2
  ZRDSPOPT(1)=RDSPOPT
  ZRIAOPT(1)=RIAOPT
  ZRVGC(1)=RVGC(JVT)
  ZRVDMAX(1)=RVDMAX(JVT)
  ZRVEPSO(1)=RVEPSO(JVT)
  CALL COTWO(ZIDIA,ZFDIA,ZLON,ZRVANMAX,ZAG,ZRD,ZGS,ZRVGC,ZRCO2,       &
   &         ZRDSPOPT,ZRVDMAX,ZRIAOPT,ZGAMMT, &
   &         ZFZEROSTAR,ZGMEST,ZRVEPSO,ZAMMAXT)

  RVANMAX(JVT)=ZRVANMAX(1)
ENDDO

!    Calculates the Gaussian weights for integration of net assimilation
!    and stomatal conductance over the canopy depth
!    using Gaussian Quadrature
!     *KN*        NUMBER OF POINTS AT WHICH GAUSSIAN WEIGHTS       -
!                 ARE EVALUATED/NEEDED
!     *ZX1*       MATHEMATICAL/NUMERICAL VALUES NEEDED FOR         -
!     *ZX2*                             WEIGHT COMPUTATION
!     OUTPUT PARAMETERS (REAL):
!     *ZX*        ABSCISSA                                         -
!     *ZW*        GAUSSIAN WIEGHTS                                 -
!--------------
ZX1=0.0_JPRB
ZX2=1.0_JPRB
KN=SIZE(RABC)
!--------------
IM=(KN+1)/2
ZXM=0.5_JPRB*(ZX2+ZX1)
ZXL=0.5_JPRB*(ZX2-ZX1)

DO JI=1,IM
      ZZ=COS(RPI*(FLOAT(JI)-.25_JPRB)/(FLOAT(KN)+.5_JPRB))
   !  begin iteration:
      DO JK=1,100
         ZP1=1._JPRB
         ZP2=0._JPRB
         DO JJ=1,KN
            ZP3=ZP2
            ZP2=ZP1
            ZP1=((2._JPRB*(JJ)-1._JPRB)*ZZ*ZP2-(FLOAT(JJ)-1._JPRB)*ZP3)/JJ
         END DO
         ZPP=FLOAT(KN)*(ZZ*ZP1-ZP2)/(ZZ*ZZ-1._JPRB)
         ZZ1=ZZ
         ZZ=ZZ1-ZP1/ZPP
         IF(ABS(ZZ-ZZ1).LE.ZPEPS)EXIT
      ENDDO
   !  end iteration.
   !  compute abscissa
       RABC(JI)=ZXM-ZXL*ZZ
       RABC(KN+1-JI)=ZXM+ZXL*ZZ
   !  compute weights
      RPOI(JI)=2._JPRB*ZXL/((1._JPRB-ZZ*ZZ)*ZPP*ZPP)
      RPOI(KN+1-JI)=RPOI(JI)

ENDDO
!--------------

IF (LHOOK) CALL DR_HOOK('SUCOTWO_MOD:SUCOTWO_MOD',1,ZHOOK_HANDLE)

END SUBROUTINE SUCOTWO
END MODULE SUCOTWO_MOD

