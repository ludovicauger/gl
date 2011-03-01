!---------------------------------------------------------------------------
! Models to calculate the dielectric constant of a soil medium
!   1. Wang and Schmugge, 1980
!   2. Dobson et al., 1985:
!---------------------------------------------------------------------------

SUBROUTINE DIELWANG (cmem_var,ew)

! Purpose :
!   Calculate the dielectric constant of a wet soil 
!   Developed and validated for 1.4 and 5 GHz.

! Reference:
!  Wang and Schmugge, 1980: An empirical model for the 
!    complex dielectric permittivity of soils as a function of water
!    content. IEEE Trans. Geosci. Rem. Sens., GE-18, No. 4, 288-295.

! External :
!   dielsal_sub.F90

! Input/Output Variables:
!   wt : transition moisture point (cm3/cm3)
!   gamma : fitting parameter
!   ecl : conductivity loss
!   ei : dielectric constant of ice, for initially absorbed water
!   ex : dielectric constant of the initially absorbed water
!
!   Feb. 2010  Joaquin Munoz Sabater --> Adapted for IFS
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMCMEMTYPES

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND = JPRB) :: wt
REAL(KIND = JPRB) :: gamma
REAL(KIND = JPRB) :: ecl
COMPLEX(KIND = JPRB) :: ew, ex, ei
!---------------------------------------------------------------------------

! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: wc
  COMPLEX(KIND=JPRB) :: eps
  REAL(KIND = JPRB) :: p
  REAL(KIND = JPRB) :: wp
  REAL(KIND = JPRB) :: alpha
  COMPLEX(KIND=JPRB) :: ea
  COMPLEX(KIND=JPRB) :: er

! temporal!!!!!!!!!!!!!!!!!!
  REAL(KIND = JPRB),POINTER :: fwc2(:)

! 0. Define local variables (structure type):
!----------------------------
      wc = cmem_var % soils % wc
     eps = cmem_var % soils % eps
       p = cmem_var % soils % p
      wp = cmem_var % soils % wp
   alpha = cmem_var % soils % alpha
      ea = cmem_var % soils % ea
      er = cmem_var % soils % er
! temporal!!!!!!!!!!!!!!!!!!!!!!!!!
fwc2 => cmem_var % fwc2


ei = (3.2, 0.1)

! 1. Calculate dielectric constant of soil-water mixture

gamma = -0.57_JPRB * wp + 0.481_JPRB

wt = 0.49_JPRB * wp + 0.165_JPRB
IF (wc <= wt) THEN
  ex = ei + (ew-ei) * (wc/wt) * gamma
  eps = wc*ex + (p-wc) * ea + (1.-p) * er
ELSE
  ex = ei + (ew-ei) * gamma
  eps = wt*ex + (wc-wt) * ew + (p-wc) * ea + (1.-p) * er
ENDIF

! 2. add conductivity loss

ecl = alpha * wc**2._JPRB
eps = eps + (0.,1.) * ecl

! 3. Return local value to structure-type:
  cmem_var % soils % eps = eps 
END SUBROUTINE DIELWANG

!===========================================================================

SUBROUTINE DIELDOBSON (cmem_var,ew)

! Purpose :
!   Calculate the dielectric constant of a wet soil 
!   Developed and validated for 1.4 and 18 GHz.

! Reference:
!  Dobson et al., 1985: Microwave Dielectric behavior of 
!    wet soil - part II: Dielectric mixing models,
!    IEEE Trans. Geosc. Rem. Sens., GE-23, No. 1, 35-46.

! alphas : constant shape factor
!
!   Feb. 2010  Joaquin Munoz Sabater --> Adapted for IFS
!---------------------------------------------------------------------------

USE YOMLUN   , ONLY : NULOUT
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY :  LGPRINT

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND=JPRB) :: eps_s, beta, epsr, epsi, eaa
COMPLEX(KIND=JPRB) :: ew
REAL(KIND=JPRB), PARAMETER :: alphas = 0.65_JPRB
!---------------------------------------------------------------------------
! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: wc
  COMPLEX(KIND=JPRB) :: eps
  REAL(KIND = JPRB) :: sand
  REAL(KIND = JPRB) :: clay
  REAL(KIND = JPRB) :: rho_s
  REAL(KIND = JPRB) :: rho_b

! Define local variables:
!----------------------------
           wc = cmem_var % soils % wc
          eps = cmem_var % soils % eps
         sand = cmem_var % soils % sand
         clay = cmem_var % soils % clay
        rho_s = cmem_var % soils % rho_s
        rho_b = cmem_var % soils % rho_b
 
! IF (wc < 0.001_JPRB) wc = 0.001_JPRB     ! to avoid dividing by zero
wc = MAX(wc,0.001_JPRB) ! to avoid dividing by zero

eps_s = (1.01_JPRB + 0.44_JPRB * rho_s)**2._JPRB - 0.062_JPRB  ! compare to ATBD: 4.7

beta = (127.48_JPRB - 0.519_JPRB * sand - 0.152_JPRB * clay) / 100._JPRB
eaa = 1.0_JPRB + (rho_b / rho_s) * (eps_s ** alphas - 1.0_JPRB)   &
  & + (wc ** beta) * (real(ew) ** alphas) - wc
epsr = eaa ** (1._JPRB/alphas)

beta = (133.797_JPRB - 0.603_JPRB * sand - 0.166_JPRB * clay) / 100._JPRB
eaa= (wc ** beta) * (abs(aimag(ew)) ** alphas)
epsi = eaa ** (1._JPRB/alphas)

eps = cmplx(epsr,epsi)

IF (LGPRINT) WRITE(NULOUT,*) '--- DOBSON:',eps,ew

! Return local value to structure-type:
  cmem_var % soils % eps = eps 

END SUBROUTINE DIELDOBSON


!=====================================================================================

SUBROUTINE DIELMIRONOV (cmem_var)

! Purpose :
!   Calculate the dielectric constant of a wet soil
!   Developed and validated from 1 to 10 GHz.
!   adapted for a large range of soil moisture

! Reference:
!   Mironov et al: Generalized Refractive Mixing Dielectric Model for moist soil
!    IEEE Trans. Geosc. Rem. Sens., vol 42 (4), 773-785. 2004.
!
! Adapted from the Matlab version of JP Wigneron
! 
! Patricia de Rosnay, October 9 2007
!
! Feb. 2010  Joaquin Munoz Sabater --> Adapted for IFS


USE PARKIND1,ONLY : JPIM,JPRB
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : f,pi

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

REAL(KIND = JPRB) :: znd,zkd,zxmvt,zep0b,ztaub,zsigmab,zep0u,ztauu,zsigmau,zcxb,zepwux,zepwuy &
                    &, zcxu,zepwbx,zepwby,znb,zkb,znu,zku,znm,zkm,zflag,zxmvt2,zepmx,zepmy 
!INTEGER(KIND=JPIM) :: 

! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: wc
  COMPLEX(KIND=JPRB) :: eps
  REAL(KIND = JPRB) :: sand
  REAL(KIND = JPRB) :: clay
  REAL(KIND = JPRB) :: rho_s
  REAL(KIND = JPRB) :: rho_b
  REAL(KIND = JPRB) :: eps_0
  REAL(KIND = JPRB) :: eps_winf

! 0.0 Define local variables:
!----------------------------
           wc = cmem_var % soils % wc
          eps = cmem_var % soils % eps
         sand = cmem_var % soils % sand
         clay = cmem_var % soils % clay
        rho_s = cmem_var % soils % rho_s
        rho_b = cmem_var % soils % rho_b
        eps_0 = cmem_var % soils % eps_0
     eps_winf = cmem_var % soils % eps_winf


! Initializing the GRMDM spectroscopic parameters with clay (fraction)
!-----------------------------------------------------------------------

!  RI & NAC of dry soils
!-----------------------
znd = 1.634_JPRB - 0.539_JPRB * (clay/100._JPRB) + 0.2748_JPRB * (clay/100._JPRB)**2._JPRB
zkd = 0.03952_JPRB - 0.04038_JPRB * (clay / 100._JPRB)

! Maximum bound water fraction
!-----------------------------
zxmvt = 0.02863_JPRB + 0.30673_JPRB * clay / 100._JPRB

! Bound water parameters
!-----------------------
zep0b = 79.8_JPRB - 85.4_JPRB  * (clay / 100._JPRB) + 32.7_JPRB  * (clay / 100._JPRB)*(clay / 100._JPRB)
ztaub = 1.062e-11_JPRB + 3.450e-12_JPRB * (clay / 100._JPRB)
zsigmab = 0.3112_JPRB + 0.467_JPRB * (clay / 100._JPRB)

! Unbound (free) water parameters
!-------------------------------
zep0u = 100._JPRB
ztauu = 8.5e-12_JPRB
zsigmau = 0.3631_JPRB + 1.217_JPRB * (clay / 100._JPRB)


! Computation of epsilon water (bound & unbound)
!----------------------------------------------

zcxb = (zep0b - eps_winf) / (1._JPRB + (2._JPRB*pi*f*ztaub)**2._JPRB)
zepwbx = eps_winf + zcxb
zepwby =  zcxb * (2._JPRB*pi*f*ztaub) + zsigmab / (2._JPRB*pi*eps_0*f)

zcxu = (zep0u - eps_winf) / (1._JPRB + (2._JPRB*pi*f*ztauu)**2._JPRB)
zepwux = eps_winf + zcxu
zepwuy =  zcxu * (2._JPRB*pi*f*ztauu) + zsigmau/(2._JPRB*pi*eps_0*f)

! Computation of refractive index of water (bound & unbound)
! -----------------------------------------------------------

znb= sqrt( sqrt( zepwbx**2._JPRB + zepwby**2._JPRB) + zepwbx ) / sqrt(2._JPRB)
zkb= sqrt( sqrt( zepwbx**2._JPRB + zepwby**2._JPRB) - zepwbx ) / sqrt(2._JPRB)

znu= sqrt( sqrt( zepwux**2._JPRB + zepwuy**2._JPRB) + zepwux ) / sqrt(2._JPRB)
zku= sqrt( sqrt( zepwux**2._JPRB + zepwuy**2._JPRB) - zepwux ) / sqrt(2._JPRB)

! Computation of soil refractive index (nm & km):
! xmv can be a vector
! -----------------------------------------------------------

zxmvt2= min (wc, zxmvt)
zflag = 0._JPRB
IF ( wc >= zxmvt ) zflag = 1._JPRB

znm = znd + (znb - 1._JPRB) * zxmvt2 + (znu - 1._JPRB) * (wc-zxmvt) * zflag
zkm = zkd + zkb * zxmvt2 + zku * (wc-zxmvt) * zflag

! computation of soil dielectric constant:
! -----------------------------------------------------------

zepmx= znm ** 2._JPRB - zkm ** 2._JPRB     
zepmy= znm * zkm * 2._JPRB      

eps = cmplx(zepmx,zepmy)

! Return local value to structure-type:
  cmem_var % soils % eps = eps 


END SUBROUTINE DIELMIRONOV


