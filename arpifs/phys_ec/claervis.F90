SUBROUTINE CLAERVIS &
  &( KIDIA  , KFDIA , KLON , KLEV, &
  &  PCLAERS, PI, PL, PR, PS , PAP  , PT  , &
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

!      MODIFICATIONS.
!      -------------
!           Original: JJMorcrette, 20120801

!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM , JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE YOMCST   , ONLY : RD
USE YOERAD   , ONLY : RNS  , RSIGAIR
USE YOESRTCOP, ONLY : RSASWA, RSASWB, RSFUA0, RSFUA1
!USE YOMCT0   , ONLY : NSTART
!USE YOMCT3   , ONLY : NSTEP
!USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)    :: PAP(KLON,KLEV), PT(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PI(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PL(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PR(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PS(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PCLAERS(KLON)
                
REAL(KIND=JPRB),INTENT(OUT)   :: PVISICL(KLON)

!-- Local variables

INTEGER(KIND=JPIM) :: JL, JSW
REAL(KIND=JPRB)    :: ZDENSVIS, ZRANGE, ZRELRA, ZDESIC , ZQIWP  , ZQLWP
REAL(KIND=JPRB)    :: Z1CLD   , ZQRWP , ZQSWP , ZSNOICE, ZCFSNIC, ZLIQRAI, ZCFLIRA
REAL(KIND=JPRB)    :: ZNS     , ZSIGAIR
REAL(KIND=JPRB)    :: ZCONDEN(KLON), ZRAYL(KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CLAERVIS',0,ZHOOK_HANDLE)

!-- take the scattering cross-section from RADACA (climatological aerosols)

!-- VISIBILITY CALCULATIONS
!-- formulation from Hinkley (1976) Vm = (3.91/Sigma) * (0.55/Lambda)^1.3
!   is here used to get visibility at 0.55 um, where Sigma is the total extinction coefficient in km-1
!   0.012 km-1 is the approximate contribution from Rayleigh (could be improved)
!   ZSIGAER is the extinction coefficient in km-1 from the aerosols (computed in aer_bdgtmss.F90)
!   ZCONDEN is the extinction coefficient, sum of the effect of rain and snow 

ZRANGE = 3.912023_JPRB
ZRELRA=1000._JPRB
ZDESIC=1000._JPRB
! values for 0.55 um (in fact 0.6250 - 0.4415 um)
JSW=10                
DO JL=KIDIA,KFDIA
  ZDENSVIS = PAP(JL,KLEV)/(RD*PT(JL,KLEV))
! All ..WP in kg kg-1
  ZQIWP = 0._JPRB
  ZQLWP = 0._JPRB
  IF (PAP(JL,KLEV) > 0.001_JPRB) THEN
    Z1CLD   = 1._JPRB/PAP(JL,KLEV)
    ZQIWP   = MAX(0._JPRB, PI(JL,KLEV) * Z1CLD)
    ZQLWP   = MAX(0._JPRB, PL(JL,KLEV) * Z1CLD)
  ENDIF
  ZQRWP   = MAX(0._JPRB, PR(JL,KLEV))
  ZQSWP   = MAX(0._JPRB, PS(JL,KLEV))
! ice and snow together
  ZSNOICE = ZQIWP+ZQSWP
  ZCFSNIC = RSFUA0(JSW) + RSFUA1(JSW) / ZDESIC
! liquid and rain together
  ZLIQRAI = ZQLWP+ZQRWP
  ZCFLIRA = RSASWA(JSW) + RSASWB(JSW) / ZRELRA
! cloud+precipitation (1.E+6 is 1.E+3 to go from kg to g, and 1.E+3 from m-1 to km-1)
  ZCONDEN(JL) = (ZSNOICE * ZCFSNIC + ZLIQRAI * ZCFLIRA) * ZDENSVIS * 1.E+06_JPRB
! Molecular density in first layer
  ZNS = RNS*273.15_JPRB/PT(JL,KLEV)
! Rayleigh scattering cross section (cm2 molec-1)
  ZSIGAIR = RSIGAIR/(ZNS*ZNS)
! Rayleigh scattering coefficient (km-1)
  ZRAYL(JL) = 1.E+05_JPRB * ZSIGAIR * ZNS * PAP(JL,KLEV) / 101325._JPRB
!-- to follow the Met Office (Clark et al., 2008, QJ, 134, 1801; Claxton, 2008, QJ, 134, 1527) 
  ZRAYL(JL) = 0.03912023_JPRB
! "total" visibility, visi.Rayl+aerosols, visi.Rayl+cloud/precip
  PVISICL(JL)  = ZRANGE / (ZRAYL(JL) + PCLAERS(JL) + ZCONDEN(JL))
ENDDO
!IF (NSTEP <= NSTART+2) THEN
!  WRITE(NULOUT,FMT='(" claervis ",15F8.3)') (PVISICL(JL),ZRANGE,ZRAYL(JL),PCLAERS(JL),ZCONDEN(JL),JL=KIDIA,KFDIA,5)
!ENDIF

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CLAERVIS',1,ZHOOK_HANDLE)
END SUBROUTINE CLAERVIS
