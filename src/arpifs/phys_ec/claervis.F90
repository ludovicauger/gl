SUBROUTINE CLAERVIS &
  &( KIDIA  , KFDIA , KLON , KLEV, &
  &  PCLAERS, PA, PL, PI, PR, PS , PRSF1  , PT  , &
  &  PVISICL  &
  & )

!**** *CLAERVIS* - ROUTINE COMPUTING VISIBILITY FOR THE OPERATIONAL MODEL

!      J.-J. MORCRETTE , ECMWF

!**    INTERFACE
!      ---------
!         *CLAERVIS* IS CALLED FROM *CALLPAR*

! INPUTS:
! -------

! OUTPUTS:
! --------

!      AUTHOR.
!      -------
!      Original: JJMorcrette, 20120801

!      Modifications:
!      --------------
!      R. Forbes  01-Mar-2014  Corrected input variables
!      K. Yessad (July 2014): Move some variables.
!      R. Forbes  01-Jun-2015  Changed assumed particle sizes and use grid means
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM , JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE YOMCST   , ONLY : RD
!USE YOERAD   , ONLY : RNS  , RSIGAIR
USE YOESRTCOP, ONLY : RSASWA, RSASWB, RSFUA0, RSFUA1
!USE YOMRIP   , ONLY : YRRIP
!USE YOMCT3   , ONLY : NSTEP
!USE YOMLUN   , ONLY : NULOUT

!-------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV) ! pressure on full levels
REAL(KIND=JPRB),INTENT(IN)    :: PT(KLON,KLEV)    ! temperature
REAL(KIND=JPRB),INTENT(IN)    :: PA(KLON,KLEV)    ! cloud fraction
REAL(KIND=JPRB),INTENT(IN)    :: PL(KLON,KLEV)    ! cloud liquid
REAL(KIND=JPRB),INTENT(IN)    :: PI(KLON,KLEV)    ! cloud ice 
REAL(KIND=JPRB),INTENT(IN)    :: PR(KLON,KLEV)    ! rain 
REAL(KIND=JPRB),INTENT(IN)    :: PS(KLON,KLEV)    ! snow
REAL(KIND=JPRB),INTENT(IN)    :: PCLAERS(KLON)    ! aerosol
                
REAL(KIND=JPRB),INTENT(OUT)   :: PVISICL(KLON)

!-------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JL, JSW
REAL(KIND=JPRB)    :: ZDENSVIS, ZRANGE
REAL(KIND=JPRB)    :: ZRE_LIQ ,ZDE_ICE ,ZRE_RAIN ,ZDE_SNOW
REAL(KIND=JPRB)    :: ZCFLIQ  ,ZCFICE  ,ZCFRAIN  ,ZCFSNOW
REAL(KIND=JPRB)    :: ZQLWC   ,ZQIWC   ,ZQRWC    ,ZQSWC 
REAL(KIND=JPRB)    :: Z1CLD
REAL(KIND=JPRB)    :: ZCONDEN(KLON), ZRAYL(KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CLAERVIS',0,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------

!-- take the scattering cross-section from RADACA (climatological aerosols)

!-- VISIBILITY CALCULATIONS
!-- formulation from Hinkley (1976) Vm = (3.91/Sigma) * (0.55/Lambda)^1.3
!   is here used to get visibility at 0.55 um, where Sigma is the total extinction coefficient in km-1
!   0.012 km-1 is the approximate contribution from Rayleigh (could be improved)
!   ZSIGAER is the extinction coefficient in km-1 from the aerosols (computed in aer_bdgtmss.F90)
!   ZCONDEN is the extinction coefficient, sum of the effect of rain and snow 

ZRANGE = 3.912023_JPRB

! For this implementation, particle sizes (in microns) for liquid, ice, 
! rain and snow are fixed
ZRE_LIQ  = 10._JPRB
ZDE_ICE  = 60._JPRB
ZRE_RAIN = 1000._JPRB
ZDE_SNOW = 2000._JPRB

! Choose index for 0.55 um (in fact 0.6250 - 0.4415 um)
JSW=10                

DO JL=KIDIA,KFDIA

  ZDENSVIS = PRSF1(JL,KLEV)/(RD*PT(JL,KLEV))
  ! Use grid-box mean values to avoid very low visibilities (all in kg kg-1)
  ZQIWC   = MAX(0._JPRB, PI(JL,KLEV))
  ZQLWC   = MAX(0._JPRB, PL(JL,KLEV))
  ZQRWC   = MAX(0._JPRB, PR(JL,KLEV))
  ZQSWC   = MAX(0._JPRB, PS(JL,KLEV))
  
  ! ice
  ZCFICE  = RSFUA0(JSW) + RSFUA1(JSW) / ZDE_ICE
  ! liquid
  ZCFLIQ  = RSASWA(JSW) + RSASWB(JSW) / ZRE_LIQ
  ! snow
  ZCFSNOW = RSFUA0(JSW) + RSFUA1(JSW) / ZDE_SNOW
  ! rain
  ZCFRAIN = RSASWA(JSW) + RSASWB(JSW) / ZRE_RAIN
  
  ! Calculate extinction coefficient for cloud+precipitation
  ! Note 1.E+6 factor is 1.E+3 to go from kg to g, and 1.E+3 from m-1 to km-1)
  ZCONDEN(JL) = (ZQIWC*ZCFICE + ZQLWC*ZCFLIQ + ZQSWC*ZCFSNOW + ZQRWC*ZCFRAIN) * ZDENSVIS * 1.E+06_JPRB

  !---------------------------------------------
  ! Visibility in clear air (Rayleigh scattering
  !---------------------------------------------
  ! This could be calculated explicitly with code below, but in practice 
  ! the extinction coefficient of clean air generally has no practical 
  ! impact, and has been taken to be equivalent to a visibility of 100 km 
  ! to ensure that unrealistically high visibilities are never diagnosed  
  ! following Clark et al. (2008,QJ) and Claxton (2008,QJ).
  !---------------------------------------------
  ! Molecular density in first layer
  !  ZNS = RNS*273.15_JPRB/PT(JL,KLEV)
  ! Rayleigh scattering cross section (cm2 molec-1)
  !  ZSIGAIR = RSIGAIR/(ZNS*ZNS)
  ! Rayleigh scattering coefficient (km-1)
  !  ZRAYL(JL) = 1.E+05_JPRB * ZSIGAIR * ZNS * PSRF1(JL,KLEV) / 101325._JPRB
  ! To follow Clark et al. (2008,QJ) and Claxton (2008,QJ) choose ZRANGE/100.
  ZRAYL(JL) = ZRANGE/100._JPRB

! "total" visibility, visi.Rayl+aerosols, visi.Rayl+cloud/precip
  PVISICL(JL)  = ZRANGE / (ZRAYL(JL) + PCLAERS(JL) + ZCONDEN(JL))
  PVISICL(JL)  = PVISICL(JL)*1000._JPRB ! to convert back from km to m

ENDDO

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CLAERVIS',1,ZHOOK_HANDLE)
END SUBROUTINE CLAERVIS
