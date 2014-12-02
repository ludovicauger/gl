MODULE YOMFA

USE PARKIND1  ,ONLY : JPIM
USE TYPE_FADS, ONLY : FAD

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    GRIB packing options / Options du compactage GRIB

!     NVGRIB  :  Level of GRIB packing (0:no packing, 1:v0 GRIB, 2:v0mod GRIB)
!                Niveau de codage GRIB (0:pas de cod., 1:v0 GRIB, 2:v0mod GRIB)
!     NBITPG  :  Number of bits to code each grid point
!                Nombre de bits pour coder les points de grille
!     NBITCS  :  Number of bits to code each spectral coefficient
!                Nombre de bits pour coder les coefficients spectraux
!     NSTRON  :  Non-packed sub-truncation
!                Niveau de sous-troncature non compactee
!     NPULAP  :  Laplacian power
!                Puissance de Laplacien
!     NVERBOSE:  FA software verbosiry (0,1 or 2)
!     LSUPPDATE: Read input file date each time suppdate is called
!     JPXTRO   : Maximum truncation
!     JPXLAT   : Maximim number of latitudes
!     JPXNIV   : Maximum number of levels
!     JPNXCA   : Maximum number of "cadres"
!     NUMOD    : Model id for PROGRID
!     LPROGRID : Enable Progrid compression settings
!     COPER    : Progrid compression tuning parameter (K->normal, L->agressive, X->very agressive)
!     LEXTERN  : Write GRIB1 fields in an external file
!     NHCTPI   : ?

INTEGER(KIND=JPIM) :: NVGRIB
INTEGER(KIND=JPIM) :: NBITPG
INTEGER(KIND=JPIM) :: NBITCS
INTEGER(KIND=JPIM) :: NSTRON
INTEGER(KIND=JPIM) :: NPULAP
INTEGER(KIND=JPIM) :: NVERBOSE
INTEGER(KIND=JPIM) :: NUMOD  = 0
INTEGER(KIND=JPIM) :: NHCTPI = 0
CHARACTER          :: COPER  = 'L'
LOGICAL            :: LSUPPDATE
LOGICAL            :: LPROGRID = .TRUE.
LOGICAL            :: LEXTERN  = .TRUE.


!     Fields descriptors

TYPE(FAD) :: YFAOROG ! Surface geopotential
TYPE(FAD) :: YFASP   ! Surface pressure
TYPE(FAD) :: YFAPSI  ! Velocity potential
TYPE(FAD) :: YFAKHI  ! Stream function
TYPE(FAD) :: YFAUGEO ! U-Geographical wind
TYPE(FAD) :: YFAVGEO ! V-Geographical wind
TYPE(FAD) :: YFAT    ! Temperature
TYPE(FAD) :: YFAPD   ! Pressure departure (NH)
TYPE(FAD) :: YFAVD   ! Vertical divergence (NH)
TYPE(FAD) :: YFAQ    ! Specific humidity
TYPE(FAD) :: YFAL    ! Liquid water
TYPE(FAD) :: YFALCONV! Liquid water (CONV.PART)
TYPE(FAD) :: YFAICONV! Ice    water (CONV.PART)
TYPE(FAD) :: YFARCONV! Rain         (CONV.PART)
TYPE(FAD) :: YFASCONV! Snow         (CONV.PART)
TYPE(FAD) :: YFAI    ! Ice
TYPE(FAD) :: YFALRAD ! Radiative Liquid water
TYPE(FAD) :: YFAIRAD ! Radiative Ice
TYPE(FAD) :: YFAS    ! Snow
TYPE(FAD) :: YFAR    ! Rain
TYPE(FAD) :: YFAG    ! Graupels
TYPE(FAD) :: YFAH    ! Hail
TYPE(FAD) :: YFATKE  ! Turbulent Kinetic Energy
TYPE(FAD) :: YFAO3   ! Ozone mixing ratio
TYPE(FAD) :: YFACLF  ! Cloud fraction
TYPE(FAD) :: YFACPF  ! Convective precipitation flux
TYPE(FAD) :: YFASPF  ! Stratiform precipitation flux
TYPE(FAD) :: YFACVGQ ! CVGQ for French physics
TYPE(FAD) :: YFASDSAT ! Standard deviation of the Saturation Depression
TYPE(FAD) :: YFACVV  ! Convective Vertical Velocity
TYPE(FAD) :: YFARKTH ! Rasch-Kristjansson - tendency of enthalpy
TYPE(FAD) :: YFARKTQV ! Rasch-Kristjansson - tendency of water vapour
TYPE(FAD) :: YFARKTQC ! Rasch-Kristjansson - tendency of condensed water&ice

! Pronostic convection variables
TYPE(FAD) :: YFAUOM  ! Updraught vertic velocity
TYPE(FAD) :: YFAUAL  ! Updraught mesh fraction
TYPE(FAD) :: YFADOM  ! Downdraught vertic velocity
TYPE(FAD) :: YFADAL  ! Downdraught mesh fraction
TYPE(FAD) :: YFAUEN  ! Updraught entrainment
TYPE(FAD) :: YFAUNEBH! Pseudo Hist Conv cloud fraction

! EFB variables
TYPE(FAD) :: YFAEFB1 ! First variable for EFB turbulent paramterization
TYPE(FAD) :: YFAEFB2 ! Second variable for EFB turbulent paramterization
TYPE(FAD) :: YFAEFB3 ! Third variable for EFB turbulent paramterization

! TOUCANS variables
TYPE(FAD) :: YFATTE   ! Total turbulent energy   
TYPE(FAD) :: YFAMXL   ! Prognostic mixing length 
TYPE(FAD) :: YFASHTUR ! Shear source term for turbulence
TYPE(FAD) :: YFAFQTUR ! Flux form source term for turbulence -moisture
TYPE(FAD) :: YFAFSTUR ! Flux form source term for turbulence -enthalpy

! Filtered surface ln Ps for monitoring coupling updates:
TYPE(FAD) :: YFAFSP1  ,YFAFSP2  ,YFAFSP3  ,YFAFSP4  ,YFAFSP5
TYPE(FAD) :: YFASRC  ! Second order flux for Arome Turb. Scheme
TYPE(FAD) :: YFAQVA  ! Total humidity amplitude variation of Q+L+I
!     ------------------------------------------------------------------

INTEGER (KIND=JPIM) :: JPXTRO, JPXLAT, JPXNIV, JPNXFA, JPNXCA

END MODULE YOMFA
