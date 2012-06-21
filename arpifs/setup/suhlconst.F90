!options xopt(noeval)
subroutine suhlconst(kulout)

!**** *suhlconst*   - Initialize yhlconst
!                

!     Purpose.
!     --------
!        Initialize yhlconst which contains a group of basic 
!        constants for the HIRLAM physical parameterizations.

!**   Interface.
!     ----------
!        *call* *suhlconst(kulout)

!        Explicit arguments :
!        --------------------
!        kulout : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        yhlconst

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation HIRLAM

!     Author.
!     -------
!        B.H. Sass, (Danish Meteorological Institute).

!     Modifications.
!     --------------
!        Original : 2004-08-24
!     ----------------------------------------------------------------

use parkind1  ,only : jpim    ,jprb
use yomhook   ,only : lhook,   dr_hook

!  USE YOMLUN   , ONLY : NULNAM
! cbhs0508-b
use yoethf      , only : rhoh2o
! cbhs0508-e 
use yomcst      , only : rpi,    rlvtt,    rd,       rcpd,   &
     &                   rcpv,   rmv,      rmd,      rg,     &
     &                   rtt,    rlstt,    ri0,              &
     &                   rsigma, ra,       romega 
use yomphy0     , only : vkarmn
use yhlconst    , only : pi,     latvap,   rair,     cpair,  &
     &                   ccpq,   epsilo,   gravit,   tmelt,  &
     &                   latice, rhos,     rhowater, solar,  &
     &                   stebol, carman,   rearth,   omega,  &
     &                   cpv
!
implicit none

integer(kind=jpim),intent(in)    :: kulout
real(kind=jprb) :: zhook_handle
!  -----------------------------------------------------------------
!*       1.    Set default values.
!              -------------------

!        1.1 Set implicit default values

if (lhook) call dr_hook('suhlconst',0,zhook_handle)
!
pi=rpi
latvap=rlvtt
rair=rd
cpv=rcpv
cpair=rcpd
ccpq=(rcpv / rcpd ) -1._jprb
epsilo=( rmv / rmd )
gravit=rg
tmelt=rtt
latice=rlstt - rlvtt
rhos=1300._jprb
! cbhs0508-b
! RHOWATER introduced because RHOH2O exists already   
! RHOH2O=1000._JPRB
rhowater=rhoh2o
! cbhs0508-e 
solar=ri0
stebol=rsigma
carman=vkarmn
rearth=ra
omega=romega
!
!     ------------------------------------------------------------------
!
!*       2.    Modify default values.
!              ----------------------
!        (name list reading not yet active) 
!      CALL POSNAM(NULNAM,'namHLconst')
!      READ(NULNAM,namHLconst)
!     ------------------------------------------------------------------
!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' MODULE yhlconst initialized '')')
WRITE(UNIT=KULOUT,FMT='('' PI= '',E10.4,'' LATVAP = '',E10.4 &
 & ,'' RAIR = '',E10.4,'' CPAIR = '',E10.4,'' CCPQ = '',E10.4 &
 & ,'' EPSILO = '',E10.4,'' GRAVIT = '',E10.4,'' TMELT = '',E10.4 &
 & ,'' LATICE = '',E10.4,'' RHOS = '',E10.4 &
 & ,'' RHOWATER = '',E10.4,'' SOLAR = '',E10.4,'' STEBOL = '',E10.4 &
 & ,'' CARMAN = '',E10.4,'' REARTH = '',E10.4 &
 & ,'' OMEGA = '',E10.4 &
 & )') &
 & PI,LATVAP,RAIR,CPAIR,CCPQ,EPSILO,GRAVIT,TMELT, &
 & LATICE,RHOS,RHOH2O,SOLAR,STEBOL,CARMAN,REARTH,OMEGA
!
!
!     ------------------------------------------------------------------
!
if (lhook) call dr_hook('suhlconst',1,zhook_handle)
end subroutine suhlconst
