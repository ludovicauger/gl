MODULE const_ther
! --------------------------------------------------------------
! **** const_ther physiques.
! --------------------------------------------------------------
! Sujet:
! Arguments explicites:
! Arguments implicites:
! Methode:
! Auteur/author:   2001-01, J.M. Piriou d'après ARPEGE.
! Modifications:
!      F. Vana  05-Mar-2015  Support for single precision
! --------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
save
!
!-------------------------------------------------
! Nombre d'itérations de la boucle de Newton.
!-------------------------------------------------
!
INTEGER(KIND=JPIM), parameter :: nbiter=2
!      -----------------------------------------------------------------
!
!*       1.    DEFINE FUNDAMENTAL CONSTANTS.
!              -----------------------------
!
REAL(KIND=JPRB), parameter :: rpi=3.14159265358979 ! pi.
REAL(KIND=JPRB), parameter :: rclum=299792458. ! célérité de la lumière.
REAL(KIND=JPRB), parameter :: rhpla=6.6260755e-34 ! cte de Planck.
REAL(KIND=JPRB), parameter :: rkbol=1.380658e-23 ! cte de Bolzman.
REAL(KIND=JPRB), parameter :: rnavo=6.0221367e+23 ! nombre d'Avogadro.
!
!     ------------------------------------------------------------------
!
!*       2.    DEFINE ASTRONOMICAL CONSTANTS.
!              ------------------------------
!
REAL(KIND=JPRB), parameter :: rday=86400. ! jour solaire.
REAL(KIND=JPRB), parameter :: rea=149597870000. ! demi-grand axe de rév. terrestre.
REAL(KIND=JPRB), parameter :: rsiyea=365.25*rday*2.*rpi/6.283076 ! année sidérale.
REAL(KIND=JPRB), parameter :: rsiday=rday/(1._JPRB+rday/rsiyea) ! jour sidéral.
REAL(KIND=JPRB), parameter :: romega=2.*rpi/rsiday ! vitesse angulaire terrestre.
!
! ------------------------------------------------------------------
!
! *       3.    DEFINE GEOIDE.
! --------------
!
REAL(KIND=JPRB), parameter :: rg=9.80665 ! accélération de la pesanteur.
REAL(KIND=JPRB), parameter :: ra=6371229. ! rayon terrestre.
!
! ------------------------------------------------------------------
!
! *       4.    DEFINE RADIATION CONSTANTS.
! ---------------------------
!
! Stefan-Bolzman const : 2. * rpi**5 * rkbol**4 /(15.* rclum**2 * rhpla**3) 
REAL(KIND=JPRB), parameter :: rsigma=2. * rpi**5 * (rkbol/rhpla)**3 * rkbol/(15.* rclum**2)
!real, parameter :: rsigma=5.670509E-08
REAL(KIND=JPRB), parameter :: ri0=1370. ! cte solaire.
!
! ------------------------------------------------------------------
!
! *       5.    DEFINE THERMODYNAMIC CONSTANTS, GAS PHASE.
! ------------------------------------------
!
REAL(KIND=JPRB), parameter :: r=rnavo*rkbol ! cte des gaz parfaits.
REAL(KIND=JPRB), parameter :: rmd=28.9644
REAL(KIND=JPRB), parameter :: rmv=18.0153
REAL(KIND=JPRB), parameter :: rmo3=47.9942
REAL(KIND=JPRB), parameter :: rd=1000.*r/rmd ! cte spécifique de l'air sec.
REAL(KIND=JPRB), parameter :: rv=1000.*r/rmv ! cte spécifique de la vapeur d'eau.
REAL(KIND=JPRB), parameter :: rcpd=3.5*rd ! chaleur massique de l'air sec.
REAL(KIND=JPRB), parameter :: rcvd=rcpd-rd
REAL(KIND=JPRB), parameter :: rcpv=4. *rv ! chaleur massique de la vapeur d'eau.
REAL(KIND=JPRB), parameter :: rcvv=rcpv-rv
REAL(KIND=JPRB), parameter :: rkappa=rd/rcpd
REAL(KIND=JPRB), parameter :: retv=rv/rd-1._JPRB
!
REAL(KIND=JPRB), parameter :: ralpw =  .6022274788e+02
REAL(KIND=JPRB), parameter :: rbetw =  .6822400210e+04
REAL(KIND=JPRB), parameter :: rgamw =  .5139266694e+01
!
REAL(KIND=JPRB), parameter :: ralps =  .3262117981e+02
REAL(KIND=JPRB), parameter :: rbets =  .6295421339e+04
REAL(KIND=JPRB), parameter :: rgams =  .5631331575e+00
!
REAL(KIND=JPRB), parameter :: ralpd = -.2760156808e+02
REAL(KIND=JPRB), parameter :: rbetd = -.5269788712e+03
REAL(KIND=JPRB), parameter :: rgamd = -.4576133537e+01
! ------------------------------------------------------------------
!
! *       6.    DEFINE THERMODYNAMIC CONSTANTS, LIQUID PHASE.
! ---------------------------------------------
!
REAL(KIND=JPRB), parameter :: rcw=4218. ! chaleur massique de l'eau liquide.
!
! ------------------------------------------------------------------
!
! *       7.    DEFINE THERMODYNAMIC CONSTANTS, SOLID PHASE.
! --------------------------------------------
!
REAL(KIND=JPRB), parameter :: rcs=2106. ! chaleur massique de la glace.
!
! ------------------------------------------------------------------
!
! *       8.    DEFINE THERMODYNAMIC CONSTANTS, TRANSITION OF PHASE.
! ----------------------------------------------------
!
REAL(KIND=JPRB), parameter :: rtt=273.16 ! point triple de l'eau.
REAL(KIND=JPRB), parameter :: rdt=11.82
REAL(KIND=JPRB), parameter :: rlvtt=2.5008e+6 ! chaleur latente eau vapeur > eau liquide.
REAL(KIND=JPRB), parameter :: rlstt=2.8345e+6 ! chaleur latente eau vapeur > eau glace.
REAL(KIND=JPRB), parameter :: rlvzer=rlvtt+rtt*(rcw-rcpv) ! chaleur latente de fusion à 0°K!
REAL(KIND=JPRB), parameter :: rlszer=rlstt+rtt*(rcs-rcpv) ! chaleur latente de sublimation à 0°K!
REAL(KIND=JPRB), parameter :: rlmlt=rlstt-rlvtt ! chaleur latente eau liquide > eau glace.
REAL(KIND=JPRB), parameter :: ratm=100000. ! pression standard.
!
! ------------------------------------------------------------------
!
! *       9.    SATURATED VAPOUR PRESSURE.
! --------------------------
!
REAL(KIND=JPRB), parameter :: restt=611.14
!
!-------------------------------------------------
! Constante de Joule.
!-------------------------------------------------
!
REAL(KIND=JPRB), parameter :: rjoule=4.184

end
