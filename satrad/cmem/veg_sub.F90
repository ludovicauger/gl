! vegetation opacity models (iveg)
!               0 = no vegetation
!               1 = Kirdyashev et al., 1979
!               2 = Wegmueller et al., 1995
!               3 = Wigneron
!---------------------------------------------------------------------------
!  About vegetation structure coefficient a_geo:
!
!    a_geo(pol) = u(pol) / 3
!
!    u takes vegetation geometry into account
!
!    Theoretical examples:
!       horizontal leaves:  a_geo(h) = 1     a_geo(v) = (cos(theta))**2
!       isotropic leaves:   a_geo(h) = 2/3   a_geo(v) = 2/3
!       vertical stalks:    a_geo(h) = 0     a_geo(v) = (sin(theta))**2
!       isotropic stalks:   a_geo(h) = 1/3   a_geo(v) = 1/3
!---------------------------------------------------------------------------

SUBROUTINE VEGKIRD (cmem_var) 

! Purpose :
!  Calculate vegetation opacity using 'Effective Medium theory'
!  For low frequencies (<7.5GHz)

!  Reference :
!  Kirdyashev et al., 1979: Microwave radiation of the earth's surface in the
!    presence of vegetation cover, Radio Eng. Electr. Phys., Vol. 24, 37-44.
!  Kerr and Njoku, 1990
!---------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM
USE YOMLUN   , ONLY : NULOUT
USE YOMCMEMPAR, ONLY : k, rhowat, LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMVEG, ONLY : wc_veg, tau_veg, eps_vw, a_geo

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: i
! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: wc_veg
   REAL(KIND = JPRB) :: tau_veg (2)
   COMPLEX(KIND = JPRB) :: eps_vw
   REAL(KIND = JPRB) :: a_geo (2)
   REAL(KIND = JPRB), POINTER :: fcostheta

! Define local variables:
!----------------------------
       wc_veg = cmem_var % veget % wc_veg
  tau_veg (:) = cmem_var % veget % tau_veg (:)
       eps_vw = cmem_var % veget % eps_vw
    a_geo (:) = cmem_var % veget % a_geo (:)
   fcostheta => cmem_var % fcostheta (cmem_var % JJ)

!---------------------------------------------------------------------------

DO i = 1, 2
  tau_veg(i) = a_geo(i) * k * (wc_veg / rhowat) * aimag(eps_vw) / fcostheta
ENDDO
!WRITE(6,*) eps_vw, (wc_veg / rhowat)
 ! Store value in structure type
 cmem_var % veget % tau_veg (:) = tau_veg (:)

END SUBROUTINE VEGKIRD

!===========================================================================

SUBROUTINE VEGWEGM (cmem_var)

! Purpose :
!  Calculate vegetation opacity using 'Geometrical Optics theory'
!  For low to high  frequencies (<100GHz)

!  Reference:
!  Wegmueller et al., 1995: Canopy opacity models, Passive Microwave remote 
!    sensing of land-atmosphere interactions, VSP, 375 ff.
! 1. Matzler, ??

! Internal Variables:
!  rho_veg : vegetation density (kg/m3)
!  m_d     : dry mass fraction of vegetation
!  d_leaf  : leaf thickness (m)
!  eps_veg : Dielectric constant of leaves
!  BB      : wet biomass
!---------------------------------------------------------------------------

USE YOMLUN   , ONLY : NULOUT
USE PARKIND1  ,ONLY : JPIM,JPRB
USE YOMCMEMPAR, ONLY : pi, k, LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMVEG, ONLY : wc_veg, tau_veg, eps_vw, a_geo

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND = JPRB), PARAMETER :: rho_veg = 950._JPRB
REAL(KIND = JPRB), PARAMETER :: m_d = 0.3_JPRB
REAL(KIND = JPRB), PARAMETER :: d_leaf = 0.2e-3_JPRB
REAL(KIND = JPRB) :: kz0
REAL(KIND = JPRB) :: th, tv
REAL(KIND = JPRB) :: BB

COMPLEX(KIND = JPRB) :: eps_veg
COMPLEX(KIND = JPRB) :: kz1
COMPLEX(KIND = JPRB) :: Rh, Rv, j, hfrac, vfrac, exp1, exp2

! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: wc_veg
   REAL(KIND = JPRB) :: tau_veg (2)
   COMPLEX(KIND = JPRB) :: eps_vw
   REAL(KIND = JPRB) :: a_geo (2)
   REAL(KIND = JPRB), POINTER :: fcostheta
   REAL(KIND = JPRB), POINTER :: fsintheta

! 0.0 Define local variables:
!----------------------------
       wc_veg = cmem_var % veget % wc_veg
  tau_veg (:) = cmem_var % veget % tau_veg (:)
       eps_vw = cmem_var % veget % eps_vw
    a_geo (:) = cmem_var % veget % a_geo (:)
   fcostheta => cmem_var % fcostheta (cmem_var % JJ)
   fsintheta => cmem_var % fsintheta (cmem_var % JJ)

!---------------------------------------------------------------------------

eps_veg = (0.51_JPRB - 0.64_JPRB * m_d) * eps_vw  +  3.2_JPRB * m_d  +  0.49_JPRB

! 1. Calculate transmissivity of a single leaf
!    -----------------------------------------
kz0 = k * fcostheta
kz1 = k * sqrt(eps_veg - fsintheta * fsintheta)

Rh = (kz0 - kz1) / (kz0 + kz1)
Rv = (eps_veg * kz0 - kz1) / (eps_veg * kz0 + kz1)

j = (0._JPRB,-1._JPRB)
exp1 = exp(j * (kz0 - kz1) * d_leaf)
exp2 = exp(-j * 2._JPRB * kz1 * d_leaf)

hfrac = (4._JPRB * kz0 * kz1 * exp1) / ((kz0 + kz1)**2._JPRB * (1. - Rh**2._JPRB * exp2))
vfrac = (4._JPRB * eps_veg * kz0 * kz1 * exp1) /   &
        ((eps_veg * kz0 + kz1)**2._JPRB * (1._JPRB - Rv**2._JPRB * exp2))

th = abs(hfrac) ** 2._JPRB
tv = abs(vfrac) ** 2._JPRB

! 2. Calculate vegetation opacity
!    ----------------------------
BB = wc_veg / (1._JPRB - m_d)   
tau_veg(1) = a_geo(1) * k * ( BB / rho_veg ) * aimag(eps_veg) * th / fcostheta
tau_veg(2) = a_geo(2) * k * ( BB / rho_veg )  * aimag(eps_veg) * tv / fcostheta
!WRITE(6,*) wc_veg, m_d, eps_vw, eps_veg , ( B / rho_veg )

 ! Store value in structure type
 cmem_var % veget % tau_veg (:) = tau_veg (:)

END SUBROUTINE VEGWEGM

!===========================================================================

SUBROUTINE VEGWIGN (cmem_var)

! Purpose :
!  CALCULATE VEGETATION OPACITY for frequencies < 10GHz
! tauN related to wc_veg 
! tauV and tauH both related to tauN (Wigneron et al., 2007)
!    generalized case; ttH=ttV=1 --> tauH=tauV=tauN
!      tau assumed to be independent of both polarization and incedence angle

! Reference :
!  Wigneron et al., 2007, "L-band Microwave Emission of the Biosphere (L-MEB) Model:
!   Description and calibration against experimental
!   data sets over crop fields" 
!   Remote Sensing of Environment. Vol. 107, pp. 637-651
!  Wigneron, et al., "A simple algorithm to retrieve soil moisture 
!   and vegetation biomass using passive 
!   microwave measurements over crop fields," Remote sens. environ., 
!   vol. 51, pp. 331-341, 1995.

! Internal Variables:
!  tauN : nadir value of vegetation optical depth (index 1.h-pol, 2.v-pol)
!  ttH, ttV : polarization correction parameters
!---------------------------------------------------------------------------

USE YOMLUN   , ONLY : NULOUT
USE PARKIND1  ,ONLY : JPIM,JPRB
USE YOMCMEMPAR, ONLY : LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMVEG, ONLY : wc_veg, tauN, tau_veg, bj,tth,ttv

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: wc_veg
   REAL(KIND = JPRB) :: tauN
   REAL(KIND = JPRB) :: tau_veg (2)
   REAL(KIND = JPRB) :: bj
   REAL(KIND = JPRB) :: tth
   REAL(KIND = JPRB) :: ttv
   REAL(KIND = JPRB), POINTER :: fcostheta
   REAL(KIND = JPRB), POINTER :: fsintheta


! Define local variables:
!----------------------------
       wc_veg = cmem_var % veget % wc_veg
         tauN = cmem_var % veget % tauN
   tau_veg (:) = cmem_var % veget % tau_veg (:)
            bj = cmem_var % veget % bj
          tth = cmem_var % veget % tth
          ttv = cmem_var % veget % ttv
   fcostheta => cmem_var % fcostheta (cmem_var % JJ)
   fsintheta => cmem_var % fsintheta (cmem_var % JJ)
 
! 1. Polarized vegetation optical depth
!    ----------------------------------
tau_veg(1) = tauN * (fcostheta**2 + ttH * fsintheta**2)
tau_veg(2) = tauN * (fcostheta**2 + ttV * fsintheta**2)


IF (LGPRINT) WRITE(NULOUT,*) '--- Tauh, tauv:',tau_veg
IF (LGPRINT) WRITE(NULOUT,*) '--- Tau nadir:',tauN

! 2. Calculate vegetation opacity
!    ----------------------------
tau_veg(1) = tau_veg(1) / fcostheta
tau_veg(2) = tau_veg(2) / fcostheta

 ! Store value in structure type
 cmem_var % veget % tau_veg (:) = tau_veg (:)

END SUBROUTINE VEGWIGN
!===========================================================================

SUBROUTINE VEGJACK (cmem_var)

! Purpose :
!  CALCULATE VEGETATION OPACITY for frequencies < 10GHz
! tauN related to wc_veg (Jackson and Schmugge, 1991)
! tauV and tauH both related to tauN (Wigneron, )

! Reference :
!  JACKSON, T J; SCHMUGGE, T J 1991, Vegetation effects on the microwave 
!   emission of soils, Remote Sensing of Environment. Vol. 36, pp. 203-212. 
!   June 1991 
!  J.-P. Wigneron, A. Chanzy, J.-C. Calvet, and N. Bruguier, "A simple 
!   algorithm to retrieve soil moisture and vegetation biomass using passive 
!   microwave measurements over crop fields," Remote sens. environ., 
!   vol. 51, pp. 331-341, 1995.

! Internal Variables:
!  tauN : nadir value of vegetation optical depth (index 1.h-pol, 2.v-pol)
!  ttH, ttV : polarization correction parameters
!---------------------------------------------------------------------------

USE YOMLUN   , ONLY : NULOUT
USE PARKIND1  ,ONLY : JPIM,JPRB
USE YOMCMEMPAR, ONLY : LGPRINT
USE YOMCMEMTYPES
!USE YOMCMEMVEG, ONLY : wc_veg, tauN, tau_veg, bj,tth,ttv

IMPLICIT NONE

!REAL(KIND = JPRB) :: tauN
!REAL(KIND = JPRB),parameter :: ttH=1.
!REAL(KIND = JPRB),parameter :: ttV=1.

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

! Local variables (structure type) : ****************************************
   REAL(KIND = JPRB) :: wc_veg
   REAL(KIND = JPRB) :: tauN
   REAL(KIND = JPRB) :: tau_veg (2)
   REAL(KIND = JPRB) :: bj
   REAL(KIND = JPRB) :: tth
   REAL(KIND = JPRB) :: ttv
   REAL(KIND = JPRB), POINTER :: fcostheta
   REAL(KIND = JPRB), POINTER :: fsintheta


! Define local variables:
!----------------------------
       wc_veg = cmem_var % veget % wc_veg
         tauN = cmem_var % veget % tauN
  tau_veg (:) = cmem_var % veget % tau_veg (:)
           bj = cmem_var % veget % bj
          tth = cmem_var % veget % tth
          ttv = cmem_var % veget % ttv
   fcostheta => cmem_var % fcostheta (cmem_var % JJ)
   fsintheta => cmem_var % fsintheta (cmem_var % JJ)

!---------------------------------------------------------------------------

tauN = bj * wc_veg   


! 1. Polarized vegetation optical depth
!    ----------------------------------
tau_veg(1) = tauN 
tau_veg(2) = tauN 

IF (LGPRINT) WRITE(NULOUT,*) '--- Tauh, tauv:',tau_veg
IF (LGPRINT) WRITE(NULOUT,*) '--- Tau nadir:',tauN

! 2. Calculate vegetation opacity
!    ----------------------------
tau_veg(1) = tau_veg(1) / fcostheta
tau_veg(2) = tau_veg(2) / fcostheta

 ! Store value in structure type
 cmem_var % veget % tau_veg (:) = tau_veg (:)

END SUBROUTINE VEGJACK
