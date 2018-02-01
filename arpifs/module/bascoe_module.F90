MODULE BASCOE_MODULE

USE PARKIND1, ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

  INTEGER(KIND=JPIM), PARAMETER  :: ntrace = 54  ! All tracers for chemistry
  !
  ! components numbers
  !
  INTEGER(KIND=JPIM), PARAMETER :: io3=1
  INTEGER(KIND=JPIM), PARAMETER :: ih2o2=2 
  INTEGER(KIND=JPIM), PARAMETER :: ich4=3
  INTEGER(KIND=JPIM), PARAMETER :: ico=4
  INTEGER(KIND=JPIM), PARAMETER :: ihno3=5
  INTEGER(KIND=JPIM), PARAMETER :: ich3ooh=6 
  INTEGER(KIND=JPIM), PARAMETER :: ich2o=7
  INTEGER(KIND=JPIM), PARAMETER :: ino =8
  INTEGER(KIND=JPIM), PARAMETER :: iho2 =9
  INTEGER(KIND=JPIM), PARAMETER :: ich3 =10
  INTEGER(KIND=JPIM), PARAMETER :: ich3o =11
  INTEGER(KIND=JPIM), PARAMETER :: ihco =12
  INTEGER(KIND=JPIM), PARAMETER :: ich3o2 =13 
  INTEGER(KIND=JPIM), PARAMETER :: ioh =14
  INTEGER(KIND=JPIM), PARAMETER :: ino2 =15
  INTEGER(KIND=JPIM), PARAMETER :: iN2O5 =16
  INTEGER(KIND=JPIM), PARAMETER :: iHO2NO2 =17
  INTEGER(KIND=JPIM), PARAMETER :: iNO3 =18
  INTEGER(KIND=JPIM), PARAMETER :: iN2O =19
  INTEGER(KIND=JPIM), PARAMETER :: iH2O =20
  INTEGER(KIND=JPIM), PARAMETER :: iOCLO =21
  INTEGER(KIND=JPIM), PARAMETER :: iHCL =22
  INTEGER(KIND=JPIM), PARAMETER :: iCLONO2 =23
  INTEGER(KIND=JPIM), PARAMETER :: iHOCL =24
  INTEGER(KIND=JPIM), PARAMETER :: iCL2 =25
  INTEGER(KIND=JPIM), PARAMETER :: iHBR =26
  INTEGER(KIND=JPIM), PARAMETER :: iBRONO2=27 
  INTEGER(KIND=JPIM), PARAMETER :: iCL2O2=28
  INTEGER(KIND=JPIM), PARAMETER :: iHOBR=29
  INTEGER(KIND=JPIM), PARAMETER :: iBRCL =30
  INTEGER(KIND=JPIM), PARAMETER :: iCFC11 = 31
  INTEGER(KIND=JPIM), PARAMETER :: iCFC12 = 32
  INTEGER(KIND=JPIM), PARAMETER :: iCFC113 =33
  INTEGER(KIND=JPIM), PARAMETER :: iCFC114 =34
  INTEGER(KIND=JPIM), PARAMETER :: iCFC115 =35
  INTEGER(KIND=JPIM), PARAMETER :: iCCL4 =36
  INTEGER(KIND=JPIM), PARAMETER :: iCLNO2 = 37
  INTEGER(KIND=JPIM), PARAMETER :: iCH3CCL3 = 38
  INTEGER(KIND=JPIM), PARAMETER :: iCH3CL = 39
  INTEGER(KIND=JPIM), PARAMETER :: iHCFC22 =40
  INTEGER(KIND=JPIM), PARAMETER :: iCH3BR = 41
  INTEGER(KIND=JPIM), PARAMETER :: iHF =42
  INTEGER(KIND=JPIM), PARAMETER :: iHA1301 = 43
  INTEGER(KIND=JPIM), PARAMETER :: iHA1211 =44
  INTEGER(KIND=JPIM), PARAMETER :: iCHBR3 = 45
  INTEGER(KIND=JPIM), PARAMETER :: iCLOO =46
  INTEGER(KIND=JPIM), PARAMETER :: iO =47
  INTEGER(KIND=JPIM), PARAMETER :: iO1D =48
  INTEGER(KIND=JPIM), PARAMETER :: iN =49
  INTEGER(KIND=JPIM), PARAMETER :: iCLO =50
  INTEGER(KIND=JPIM), PARAMETER :: iCL =51
  INTEGER(KIND=JPIM), PARAMETER :: iBR =52
  INTEGER(KIND=JPIM), PARAMETER :: iBRO =53
  INTEGER(KIND=JPIM), PARAMETER :: iH =54
  INTEGER(KIND=JPIM), PARAMETER :: iH2 =55
  INTEGER(KIND=JPIM), PARAMETER :: iCO2 =56
  INTEGER(KIND=JPIM), PARAMETER :: iBR2 =57
  INTEGER(KIND=JPIM), PARAMETER :: ICH2BR2 = 58
  INTEGER(KIND=JPIM), PARAMETER :: iStratAer =59


! Photolysis lookup table
  INTEGER(KIND=JPIM), parameter :: nzen  = 21   &! Nb of zenith anles in the J tables
     &                           , ndiss = 52   &! Nb of J files (<= nb J processes)
     &                           , njo3  =  5   &! Nb of o3 profiles used for the tables
     &                           , njlev =111    ! Nb of alt levels in the J tables

  REAL(KIND=JPRB), DIMENSION(nzen)       :: sza_tables
  REAL(KIND=JPRB), DIMENSION(njlev)      :: zjlev_tables, o2col_ref
  REAL(KIND=JPRB), DIMENSION(njlev,njo3) :: o3col_tables
  REAL(KIND=JPRB), DIMENSION(nzen,njlev,njo3,ndiss) :: alj_tables ! LOG of J tables

  INTEGER(KIND=JPIM), PARAMETER  :: NHET = 9

!-----------------------------------------------------------------------
!  Variables for Aerosols (STS) & PSC's (STS,SAT,NAT,ICE).
! NBINS  = Number of particle size bins - MUST be >=36 (tested at v3s10)
! NTYPES = Number of types of particles modelled in PSCBOX
! NWORK  = Dimension of work array
! NCLASS = Number of size classes in culumated size distributions
! rmin,rmax = min and max radius of particles (in microns)
! Notice HUGE array psss where size distributions are stored.
!-----------------------------------------------------------------------
  INTEGER(KIND=JPIM), PARAMETER :: nbins  = 36, &
     &                             ntypes = 4,  &
     &                             nwork  = 13, &
     &                             nclass = 13
! Photolysis reaction rates (J)
  INTEGER(KIND=JPIM), PARAMETER :: J_O2_O       =  1
  INTEGER(KIND=JPIM), PARAMETER :: J_O3_O       =  2
  INTEGER(KIND=JPIM), PARAMETER :: J_O3_O1D     =  3
  INTEGER(KIND=JPIM), PARAMETER :: J_HO2        =  4
  INTEGER(KIND=JPIM), PARAMETER :: J_H2O2_OH    =  5
  INTEGER(KIND=JPIM), PARAMETER :: J_NO2        =  6
  INTEGER(KIND=JPIM), PARAMETER :: J_NO3_O      =  7
  INTEGER(KIND=JPIM), PARAMETER :: J_NO3_O2     =  8
  INTEGER(KIND=JPIM), PARAMETER :: J_N2O5       =  9
  INTEGER(KIND=JPIM), PARAMETER :: J_HNO3       = 10
  INTEGER(KIND=JPIM), PARAMETER :: J_HO2NO2_HO2 = 11
  INTEGER(KIND=JPIM), PARAMETER :: J_Cl2        = 12
  INTEGER(KIND=JPIM), PARAMETER :: J_Br2        = 13
  INTEGER(KIND=JPIM), PARAMETER :: J_OClO       = 14
  INTEGER(KIND=JPIM), PARAMETER :: J_Cl2O2      = 15
  INTEGER(KIND=JPIM), PARAMETER :: J_HOCl       = 16
  INTEGER(KIND=JPIM), PARAMETER :: J_ClONO2_Cl  = 17
  INTEGER(KIND=JPIM), PARAMETER :: J_BrCl       = 18
  INTEGER(KIND=JPIM), PARAMETER :: J_BrONO2_Br  = 19
  INTEGER(KIND=JPIM), PARAMETER :: J_CH2O_HCO   = 20
  INTEGER(KIND=JPIM), PARAMETER :: J_CH2O_CO    = 21
  INTEGER(KIND=JPIM), PARAMETER :: J_CH3OOH     = 22
  INTEGER(KIND=JPIM), PARAMETER :: J_HO2NO2_OH  = 23
  INTEGER(KIND=JPIM), PARAMETER :: J_ClONO2_ClO = 24
  INTEGER(KIND=JPIM), PARAMETER :: J_BrO        = 25
  INTEGER(KIND=JPIM), PARAMETER :: J_CCl4       = 26
  INTEGER(KIND=JPIM), PARAMETER :: J_CFC11      = 27
  INTEGER(KIND=JPIM), PARAMETER :: J_CFC113     = 28
  INTEGER(KIND=JPIM), PARAMETER :: J_CFC114     = 29
  INTEGER(KIND=JPIM), PARAMETER :: J_CFC115     = 30
  INTEGER(KIND=JPIM), PARAMETER :: J_CFC12      = 31
  INTEGER(KIND=JPIM), PARAMETER :: J_CH3Br      = 32
  INTEGER(KIND=JPIM), PARAMETER :: J_CH3CCl3    = 33
  INTEGER(KIND=JPIM), PARAMETER :: J_CH3Cl      = 34
  INTEGER(KIND=JPIM), PARAMETER :: J_CH4        = 35
  INTEGER(KIND=JPIM), PARAMETER :: J_CHBr3      = 36
  INTEGER(KIND=JPIM), PARAMETER :: J_ClNO2      = 37
  INTEGER(KIND=JPIM), PARAMETER :: J_ClOO       = 38
  INTEGER(KIND=JPIM), PARAMETER :: J_ClO        = 39
  INTEGER(KIND=JPIM), PARAMETER :: J_H2O        = 40
  INTEGER(KIND=JPIM), PARAMETER :: J_HA1211     = 41
  INTEGER(KIND=JPIM), PARAMETER :: J_HA1301     = 42
  INTEGER(KIND=JPIM), PARAMETER :: J_HCFC22     = 43
  INTEGER(KIND=JPIM), PARAMETER :: J_HCl        = 44
  INTEGER(KIND=JPIM), PARAMETER :: J_HOBr       = 45
  INTEGER(KIND=JPIM), PARAMETER :: J_N2O        = 46
  INTEGER(KIND=JPIM), PARAMETER :: J_NO         = 47
  INTEGER(KIND=JPIM), PARAMETER :: J_O2_O1D     = 48
  INTEGER(KIND=JPIM), PARAMETER :: J_BrONO2_BrO = 49
  INTEGER(KIND=JPIM), PARAMETER :: J_CO2        = 50
  INTEGER(KIND=JPIM), PARAMETER :: J_CH2Br2     = 51
  INTEGER(KIND=JPIM), PARAMETER :: J_H2O2_HO2   = 52

! Set a couple of indices to refer to photolysis rates
! Needed for merging with tropopsheric chemistry.
  INTEGER(KIND=JPIM), PARAMETER :: NJ_STRAT_TROP = 12

  ! VH - change capitals to lower case
  CHARACTER (LEN = 12), DIMENSION(ndiss) :: jnames = &
     &      (/"o2-o        " , &
     &        "o3-o        " , &
     &        "o3-o1d      " , &
     &        "ho2         " , &
     &        "h2o2-oh     " , &
     &        "no2         " , &
     &        "no3-o       " , &
     &        "no3-o2      " , &
     &        "n2o5        " , &
     &        "hno3        " , &
     &        "ho2no2-ho2  " , &
     &        "cl2         " , &
     &        "br2         " , &
     &        "oclo        " , &
     &        "cl2o2       " , &
     &        "hocl        " , &
     &        "clono2-cl   " , &
     &        "brcl        " , &
     &        "brono2-br   " , &
     &        "ch2o-hco    " , &
     &        "ch2o-co     " , &
     &        "ch3ooh      " , &
     &        "ho2no2-oh   " , &
     &        "clono2-clo  " , &
     &        "bro         " , &
     &        "ccl4        " , &
     &        "cfc11       " , &
     &        "cfc113      " , &
     &        "cfc114      " , &
     &        "cfc115      " , &
     &        "cfc12       " , &
     &        "ch3br       " , &
     &        "ch3ccl3     " , &
     &        "ch3cl       " , &
     &        "ch4         " , &
     &        "chbr3       " , &
     &        "clno2       " , &
     &        "cloo        " , &
     &        "clo         " , &
     &        "h2o         " , &
     &        "ha1211      " , &
     &        "ha1301      " , &
     &        "hcfc22      " , &
     &        "hcl         " , &
     &        "hobr        " , &
     &        "n2o         " , &
     &        "no          " , &
     &        "o2-o1d      " , &
     &        "brono2-bro  " , &    
     &        "co2         " , &
     &        "ch2br2      " , &
     &        "h2o2-ho2    " /)



  REAL(KIND=JPRB), PARAMETER :: rmin=0.002, rmax=36.0  ! microns

  LOGICAL, PARAMETER :: LSKIP_HETCHEM = .FALSE.

  REAL(KIND=JPRB), DIMENSION(NBINS,8) :: PTSIZE
! related to aerosol size distribution
  REAL(KIND=JPRB)                     :: D1

! -- Variable used in aero setup using values from 2D model of S. Bekki
!VH  INTEGER(KIND=JPIM), PARAMETER   :: NAER = 7
!VH Limit dimension to 2: Only SAD and NTOT are currently in use...
  INTEGER(KIND=JPIM), PARAMETER   :: NAER = 2

!-----------------------------------------------------------------------
!     indexes declaration for aerosols/psc fields
!-----------------------------------------------------------------------
  INTEGER(KIND=JPIM), PARAMETER :: iaer_sad   =1
  INTEGER(KIND=JPIM), PARAMETER :: iaer_ntot  =2
!VH  INTEGER(KIND=JPIM), PARAMETER :: iaer_h2so4 =3
!VH  INTEGER(KIND=JPIM), PARAMETER :: iaer_vsed  =4
!VH  INTEGER(KIND=JPIM), PARAMETER :: iaer_psc   =5
!VH  INTEGER(KIND=JPIM), PARAMETER :: iaer_nat   =6
!VH  INTEGER(KIND=JPIM), PARAMETER :: iaer_ice   =7

!-----------------------------------------------------------------------
!     aerosols/psc fields short names
!-----------------------------------------------------------------------
  CHARACTER(len=5), DIMENSION(NAER) :: aer_name= &
     & (/'  sad' &
     & , ' ntot' /)
!VH     & , 'h2so4' &
!VH     & , ' vsed' &
!VH     & , '  psc' &
!VH     & , '  nat' &
!VH     & , '  ice' /)

!-----------------------------------------------------------------------
!     aerosols/psc fields units
!-----------------------------------------------------------------------
  CHARACTER(len=11), DIMENSION(NAER) :: aer_units= &
     & (/'micron2/cm3' &
     &  ,' partic/cm3' /)
!VH     &  ,'        vmr' &
!VH     &  ,'        m/s' &
!VH     &  ,'       none' &
!VH     &  ,'      hours' &
!VH     &  ,'      hours' /)


!     Data requierd to calculate aerosol number densities consistent
!     with SAGE II averaged extinction measurements, assuming constant
!     lognormal size distribution median radius and geometric standard
!     deviation.
!     Data source: Hitchman et al.,  JGR 99, 20689, 1994.
!

INTEGER(KIND=JPIM), PARAMETER :: ILAT_SAGE=19,IALT_SAGE=14

REAL(KIND=JPRB), DIMENSION (ILAT_SAGE), PARAMETER :: LAT_SAGE = (/ &
     &-90.,-80.,-70.,-60.,-50.,-40.,-30.,-20.,-10., &
     & 0.,10.,20.,30.,40.,50.,60.,70.,80.,90. /)
REAL(KIND=JPRB), DIMENSION(IALT_SAGE), PARAMETER :: ALT_SAGE = (/ &
     & 8.,10.,12.,14.,16.,18.,20.,22.,24.,26.,28.,30.,32.,34./)
REAL(KIND=JPRB), DIMENSION(ILAT_SAGE), PARAMETER :: ZTROP_SAGE = (/ &
     &8.,8.,8.,8.,8.,8.,10.,16.,16., &
     &16.,16.,14.,10.,8.,8.,8.,8.,8.,8. /)
REAL(KIND=JPRB), DIMENSION(ILAT_SAGE,IALT_SAGE), PARAMETER :: E_SAGE= &
     & RESHAPE ((/ &
     &3.9,3.9,5.0,5.1,5.0,6.7,3.4,2.1,2.1, &
     &2.7,2.5,1.7,4.0,6.0,5.8,6.6,5.9,6.1,6.1, &
     &5.3,5.3,5.6,5.7,5.3,5.1,3.4,2.1,2.1, &
     &2.7,2.5,1.7,4.0,7.1,7.7,8.6,7.9,7.8,7.8, &
     &5.6,5.6,5.3,4.6,4.5,3.8,2.6,2.1,2.1, &
     &2.7,2.5,1.7,3.0,5.0,6.0,5.7,7.1,6.6,6.6, &
     &4.8,4.8,4.5,3.9,4.2,3.3,2.5,2.1,2.1, &
     &2.7,2.5,1.7,2.8,4.2,5.3,4.6,5.8,5.4,5.4, &
     &2.1,2.1,2.8,3.1,4.2,3.8,2.8,2.1,2.1, &
     &2.7,2.5,2.3,3.0,4.4,4.8,4.1,4.4,4.1,4.1, &
     &1.0,1.0,1.7,2.0,3.3,3.7,3.9,3.3,3.2, &
     &2.9,2.8,3.2,4.1,4.1,3.6,3.1,2.6,2.4,2.4, &
     &.62,.62,.91,1.1,2.0,2.5,3.1,4.0,5.5, &
     &8.1,6.7,4.4,3.2,2.6,2.1,1.7,1.6,1.2,1.2, &
     &.31,.31,.47,.56,1.0,1.3,1.7,2.6,4.3, &
     &5.5,4.7,3.0,1.8,1.3,1.0,.76,.70,.54,.54, &
     &.15,.15,.25,.28,.48,.66,.87,1.5,2.6, &
     &3.1,2.5,1.5,.88,.60,.47,.33,.34,.28,.28, &
     &.08,.08,.13,.14,.20,.29,.42,.74,1.3, &
     &1.5,1.3,.80,.42,.26,.21,.13,.16,.16,.16, &
     &.05,.05,.08,.07,.08,.12,.18,.34,.56, &
     &.66,.57,.37,.18,.11,.09,.06,.08,.10,.10, &
     &.05,.05,.05,.04,.04,.05,.08,.14,.22, &
     &.24,.20,.14,.08,.05,.05,.03,.05,.06,.06, &
     &.01,.01,.02,.02,.03,.03,.04,.06,.09, &
     &.09,.07,.06,.04,.03,.03,.02,.02,.02,.02, &
     &.01,.01,.01,.02,.02,.02,.02,.03,.04, &
     &.04,.03,.03,.02,.02,.02,.02,.01,.01,.01 /),(/ILAT_SAGE,IALT_SAGE/))

REAL(KIND=JPRB), DIMENSION(ILAT_SAGE,IALT_SAGE) :: AREA_LAT
REAL(KIND=JPRB), DIMENSION(ILAT_SAGE,IALT_SAGE) :: Y2AREA_LAT

LOGICAL    :: LREAD_AEROCLIM = .TRUE. 

! Tropopause climatology from SOCRATES
INTEGER(KIND=JPIM),PARAMETER                    :: NLAT_PTROPO=180
REAL(KIND=JPRB), DIMENSION(NLAT_PTROPO)         :: PTROP_SOC_B, LATS_PTROPO

  ! Boundary conditions at surface for stratospheric species
  ! Which currently don't feature emissions (!) 
  ! Just a simple parameter, taken from BASCOE field for 1 April 2008
  ! Units in [mole/mole]
  ! Note that we also introduce BC for O3, to prevent a blow-up in the troposphere
  ! also include CH4.
  INTEGER(KIND=JPIM), PARAMETER  :: NBC = 17
  INTEGER(KIND=JPIM),DIMENSION(NBC), PARAMETER ::BASCOE_BC=(/ &
  & IN2O  , ICFC11  , ICFC12 , ICFC113, ICFC114, &
  & ICCL4 , ICH3CCL3, IHCFC22, IHA1301, IHA1211, &
  & ICH3Br, ICHBR3  , ICH3CL , ICO2   , IO3    , &
  & ICH4  , IBRO /)
  REAL(KIND=JPRB) , DIMENSION(NBC), PARAMETER ::BASCOE_BCVAL=(/ &
  &  3.22E-7 , 2.59E-10, 5.37E-10, 7.93E-11, 4.25E-12, &
  &  1.02E-10, 4.53E-11, 1.70E-10, 3.30E-12, 4.62E-12, &
  &  9.08E-12, 1.17E-12, 5.44E-10, 380.E-6 , 3.00E-8 , &
  &  1.74E-6 , 0.10E-12 /)


END MODULE BASCOE_MODULE
