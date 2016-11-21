MODULE YOEAERSNK

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    ** *YOEAERSNK* - CONTROL OPTIONS FOR AEROSOLS' SINKS
!     ------------------------------------------------------------------

TYPE :: TEAERSNK
LOGICAL         :: LDRYDEPVEL_DYN
REAL(KIND=JPRB) :: R_R, R_S
REAL(KIND=JPRB) :: RAERTS(18)
REAL(KIND=JPRB) :: RALPHAR(18), RALPHAS(18)
REAL(KIND=JPRB) :: RFRBC(2)
REAL(KIND=JPRB) :: RFRIF 
REAL(KIND=JPRB) :: RFRDD(9), RFRSS(9) 
REAL(KIND=JPRB) :: RFROM(2) 
REAL(KIND=JPRB) :: RFRNI(2) 
REAL(KIND=JPRB) :: RFRAM
REAL(KIND=JPRB) :: RFRSO4(2), RFRVSO4(2)
REAL(KIND=JPRB) :: RFRAER

REAL(KIND=JPRB) :: RRHTAB(12)
REAL(KIND=JPRB) :: RSSGROWTH_RHTAB(12)
REAL(KIND=JPRB) :: RSSDENS_RHTAB(12)
REAL(KIND=JPRB) :: RMMD_DD(9)
REAL(KIND=JPRB) :: RRHO_DD(9)
REAL(KIND=JPRB) :: RMMD_NI(2)
REAL(KIND=JPRB) :: RRHO_NI(2)
REAL(KIND=JPRB) :: RMMD_SS(9)
REAL(KIND=JPRB) :: RRHO_SS(9)
REAL(KIND=JPRB) :: RHO_WAT, RHO_ICE

REAL(KIND=JPRB) :: RVDPOCE(18), RVDPSIC(18), RVDPLND(18), RVDPLIC(18)
REAL(KIND=JPRB) :: RVSEDOCE(18),RVSEDSIC(18),RVSEDLND(18),RVSEDLIC(18)
REAL(KIND=JPRB) :: RVSEDSS(3), RVSEDDU(3), RVSEDOM(2), RVSEDBC(2), RVSEDSU(2)
REAL(KIND=JPRB) :: RVDEPSS(3), RVDEPDU(3), RVDEPOM(2), RVDEPBC(2), RVDEPSU(2)
REAL(KIND=JPRB) :: RWDEPSS(3), RWDEPDU(3), RWDEPOM(2), RWDEPBC(2), RWDEPSU(2)
REAL(KIND=JPRB) :: RVSEDNI(2), RVSEDAM
REAL(KIND=JPRB) :: RVDEPNI(2), RVDEPAM
REAL(KIND=JPRB) :: RWDEPNI(2), RWDEPAM
REAL(KIND=JPRB) :: RSO2CV1, RSO2CV2, RSUCV1 , RSUCV2 , RVSO2CV1, RVSO2CV2
END TYPE TEAERSNK

TYPE(TEAERSNK), POINTER :: YREAERSNK => NULL()

!     ------------------------------------------------------------------
! R_R        : mean radius for rain drops (m)
! R_S        : mean radius for snow crystals (m)
! RAERTS     : inverse time scale (s-1)
! RALPHAR    : impaction coefficients for rain
! RALPHAS    : IMPACTION coefficients for snow
! dissolution constants
! RFRBCn     : for black carbon (BC1: hydrophobic, BC2: hydrophilic)
! RFRDDn     : for dust     (3 bins: 0.03 - 0.55 - 0.9 - 20 um)
!                           (9 bins: 0.03 - 0.05 - 0.10 - 0.20 - 0.50 - 1.00 - 2.00 - 5.00 - 10.00 - 20.00 um)
! RFRIF      : for inorganic fraction (i.e., fly-ash)
! RFROMn     : for organic matter (OM1: hydrophobic, OM2: hydrophilic)
! RFRSSn     : for sea-salt (3 bins: 0.03 - 0.5 - 5 - 20 um)
!                           (9 bins: 0.03 - 0.05 - 0.10 - 0.20 - 0.50 - 1.00 - 2.00 - 5.00 - 10.00 - 20.00 um)
! RFRxSO4    : for sulfates (SO4, SO2, tropospheric and possibly of volcanic origin)
! re-evaporation constants
! RFRAER     : for aerosols
! RRHTAB     : reference relative humidity in growth factor index for aerosol optical properties
! dry deposition velocity
! RVDPOCE    : over ocea
! RVDPSIC    : over sea-ice
! RVDPLND    : over land
! RVDPLIC    : over land ice

! sedimentation (gravitational settling) velocity
! RVSEDOCE   : over ocean
! RVSEDSIC   : over sea-ice
! RVSEDLND   : over land
! RVSEDLIC   : over land ice

! coefficient for parametrisation conversion SO2 to SO4
! RSO2CV1 and RSO2CV2 as used in aer_so2so4
! RSUCV1  and RSUCV2  possibly read in namelist naeaer 
!     -----------------------------------------------------------------
END MODULE YOEAERSNK

