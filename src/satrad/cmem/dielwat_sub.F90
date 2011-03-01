SUBROUTINE DIEL_WAT (cmem_var,medium,isal,T,sal,ew)

! Purpose : 
!   Calculate dielectric constant of water in three different media : 
!   pure water, sea water, soil water

! Reference:
!  Dielectric constant of pure water
!   Ulaby p 2020
!  Dielectric constant of saline water
!   1) Stogryn, A. (1971): Equations for calculating the dielectric constant of
!    saline water, IEEE Transactions on Microwave Theory and Techniques,
!    Vol. MTT-19, 733-736.
!   2) Klein, L. A. and C. T. Swift (1977): An improved model
!    for the dielectric constant of sea water at microwave
!    frequencies, IEEE Transactions on  Antennas and Propagation,
!    Vol. AP-25, No. 1, 104-111.
!  Dielectric constant of soil water
!   1) Dobson '85. Modified Debye expression
!         Stern_Gouy double layer theory
!   2) Ulaby p 2024

! Interface :
!  medium = pure water(0) sea water(1) soil water(2)
!  isal = Stogryn (1) Klein and Swift (2)

! local variables :
!  N : normality from salinity (Stogryn, modified by Klein and Swift 1977)
!  T : temperature of water (C)
!   ew  : dielectric constant of water
!  sal : water salinity (psu = ppt(weight) )
!  eps_w0 : static dielectric constant of pure water (Klein and Swift 1977) 
!  eps_sw0 : Static dielectric constant of soil water
!  tau_w : relaxation time of pure water (stogryn, 1970)
!  tau_sw : relaxation time of saline water
!  sigma : ionic conductivity
!  sigma_eff : effective conductivity of water (S/m)
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMCMEMTYPES
USE YOMCMEMPAR, ONLY : omega, LGPRINT
!USE YOMCMEMSOIL, ONLY : eps_winf, eps_0, rho_b , rho_s, sand, clay, wc

IMPLICIT NONE

TYPE(CMEM_FIELDS) , INTENT(INOUT)  :: cmem_var

INTEGER(KIND=JPIM) :: medium, isal
REAL(KIND=JPRB) :: T
REAL(KIND=JPRB) :: sal
REAL(KIND=JPRB) :: N
REAL(KIND=JPRB) :: sigma, sigma_eff
REAL(KIND=JPRB) :: tau_w, tau_sw
REAL(KIND=JPRB) :: eps_w0, eps_sw0, a, bb
COMPLEX(KIND=JPRB) :: ew, j

! Local variables (structure type) : ****************************************
  REAL(KIND = JPRB) :: eps_winf
  REAL(KIND = JPRB) :: eps_0
  REAL(KIND = JPRB) :: rho_b
  REAL(KIND = JPRB) :: rho_s
  REAL(KIND = JPRB) :: sand
  REAL(KIND = JPRB) :: clay
  REAL(KIND = JPRB) :: wc

!---------------------------------------------------------------------------
! Define local variables:
!----------------------------
     eps_winf = cmem_var % soils % eps_winf
        eps_0 = cmem_var % soils % eps_0
        rho_b = cmem_var % soils % rho_b
        rho_s = cmem_var % soils % rho_s
         sand = cmem_var % soils % sand
         clay = cmem_var % soils % clay
           wc = cmem_var % soils % wc

j = (0.,1.)

tau_w = 1.768e-11_JPRB  - 6.068e-13_JPRB * T  + 1.104e-14_JPRB * T**2_JPRB  - 8.111e-17_JPRB * T**3_JPRB
! same as:
!tau_w = 1./(2.*pi) * (1.1109e-10_JPRB - 3.824e-12_JPRB * T + 6.938e-14_JPRB * T**2_JPRB  &
!     - 5.096e-16_JPRB * T**3_JPRB)

SELECT CASE (isal)
  
  CASE ( 1 )
    N = 0.9141_JPRB * sal * (1.707e-2_JPRB + 1.205e-5_JPRB * sal + 4.058e-9_JPRB * sal**2_JPRB)
    
    eps_sw0 = 87.74_JPRB  - 0.4008_JPRB * T  + 9.398e-4_JPRB * T**2_JPRB  + 1.410e-6_JPRB * T**3_JPRB
    a = 1.0_JPRB  - 0.2551_JPRB * N  + 5.151e-2_JPRB * N**2_JPRB  - 6.889e-3_JPRB * N**3_JPRB
    eps_sw0 = eps_sw0 * a

    bb = 1.0_JPRB - 0.04896_JPRB * N - 0.02967_JPRB * N**2_JPRB + 5.644e-3_JPRB &
       & * N**3_JPRB + 0.1463e-2_JPRB * N * T
    tau_sw  = tau_w * bb
   
  CASE ( 2 )
  
    eps_sw0 = 87.134_JPRB  - 1.949e-1_JPRB * T  - 1.276e-2_JPRB * T**2_JPRB  + 2.491e-4_JPRB * T**3_JPRB
    a = 1.000_JPRB  + 1.613e-5_JPRB * sal * T  - 3.656e-3_JPRB * sal  + 3.210e-5_JPRB * sal**2_JPRB  &
             -  4.232e-7_JPRB * sal**3_JPRB
    eps_sw0 = eps_sw0 * a
    
    bb = 1.000_JPRB  + 2.282e-5_JPRB * sal * T  - 7.638e-4_JPRB * sal  - 7.760e-6_JPRB * sal**2_JPRB  &
               + 1.105e-8_JPRB * sal**3_JPRB
    tau_sw  = tau_w * bb
   
END SELECT

SELECT CASE (medium)

  CASE ( 0 ) ! pure water
    eps_w0 = 88.045_JPRB - 0.4147_JPRB * T + 6.295e-4_JPRB * T**2_JPRB + 1.075e-5_JPRB * T**3_JPRB 
    ew = eps_winf + (eps_w0 - eps_winf) / (1. - j * omega * tau_w)
    
  CASE ( 1 )
    CALL ION_CONDUCT (T,sal,sigma)
    ! Debye expression '41
    ew = eps_winf + (eps_sw0 - eps_winf) / (1._JPRB - j * omega * tau_sw)  &
         + j * sigma / (omega * eps_0)
  
  CASE ( 2 )
    sigma_eff = -1.645_JPRB  + 1.939_JPRB * rho_b  - 0.02256_JPRB * sand  + 0.01594_JPRB * clay
    !  sigma_eff gets negative for very sandy soils
    !   with low bulk densities. If this happens set sigma_eff to zero.
    IF (sigma_eff < 0.) sigma_eff = 0._JPRB
    
    ! Modified Debye expression, Dobson '85
    !IF (wc < 0.001_JPRB) wc = 0.001_JPRB     ! to avoid dividing by zero
     wc = MAX(0.001_JPRB, wc)  ! to avoid dividing by zero
    ew = eps_winf + (eps_sw0 - eps_winf) / (1._JPRB - j * omega * tau_sw)  &
         + j * sigma_eff / (omega * eps_0) * (rho_s - rho_b) / (rho_s * wc)

END SELECT

END SUBROUTINE DIEL_WAT

!===========================================================================
! Internal subroutines
!===========================================================================

SUBROUTINE ION_CONDUCT (T,sal,sigma)

! Purpose :
!  Calculate ionic conductivity for saline water
! Reference:
!  Stogryn, 1971

! local variables :
!  T : temperature of water (C)
!  sigma25 : ionic conductivity for sea water at 25 degree C (S/m)
!  sigma : ionic conductivity for saline water (S/m)
!---------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
IMPLICIT NONE

REAL(KIND = JPRB) :: T
REAL(KIND = JPRB) :: sal
REAL(KIND = JPRB) :: alphac
REAL(KIND = JPRB) :: delta
REAL(KIND = JPRB) :: sigma25
REAL(KIND = JPRB) :: sigma
!---------------------------------------------------------------------------

delta  =  25._JPRB - T

alphac  =  2.033e-2_JPRB  +  1.266e-4_JPRB * delta  +  2.464e-6_JPRB * delta ** 2.0_JPRB   &
          - sal * (1.849e-5_JPRB  -  2.551e-7_JPRB * delta  +  2.551e-8_JPRB * delta ** 2.0_JPRB)

sigma25  =  sal * (0.182521_JPRB  -  1.46192e-3_JPRB * sal        &
                             +  2.09324e-5_JPRB * sal ** 2.0_JPRB   &
                             -  1.28205e-7_JPRB * sal ** 3.0_JPRB)

sigma   = sigma25 * exp(-1._JPRB * delta * alphac)

END SUBROUTINE ION_CONDUCT
