! Library:phys $Id: yhlconst.F90 6317 2008-10-30 09:59:24Z towil $

MODULE YHLCONST

USE PARKIND1,  ONLY : JPRB

IMPLICIT NONE
SAVE

!*
!     ------------------------------------------------------------------
!     CONSTANTS USED IN HIRLAM PHYSICS 
!     (initialized in subroutine "suhlconst" by means of ARPEGE general
!     constants from modules "yomcst" and "yomphy0" for consistency.
!     ------------------------------------------------------------------

!       pi      : Half the curvature distance around a circle of unit   
!               : radius.
!       latvap  : Specific latent heat of fusion 
!               : 
!       rair    : Specific gas constant of dry air
!               : 
!       cpair   : Specific heat capacity at constant pressure (dry air)
!               : 
!       ccpq    : Ratio of specific heat capacity of dry water vapor and 
!                 of dry air minus 1 (used to define heat capacity of
!                 moist air). 
!               : 
!       epsilo  : ratio of molecular weight of water to that of dry air. 
!               :  
!       gravit  : acceleraktion of gravity.
!               : 
!       tmelt   : melting temperature of water.
!               : 
!       latice  : Specific heat of melting of ice.
!               : 
!       rhowater: Density of water.   
!               :
!       solar   : solar flux constant 
!               : 
!       stebol  : Stefan Boltzmann's constant 
!               : 
!       carman  : Von Karman's constant 
!               : 
!       rearth  : Radius of planet earth. 
!               : 
!       omega   : angular velocity for the earth rotation. 
!               :
!       cpv     :

REAL(KIND=JPRB) :: PI
REAL(KIND=JPRB) :: LATVAP
REAL(KIND=JPRB) :: RAIR
REAL(KIND=JPRB) :: CPAIR
REAL(KIND=JPRB) :: CCPQ
REAL(KIND=JPRB) :: EPSILO
REAL(KIND=JPRB) :: GRAVIT
REAL(KIND=JPRB) :: TMELT
REAL(KIND=JPRB) :: LATICE
REAL(KIND=JPRB) :: RHOWATER
REAL(KIND=JPRB) :: SOLAR
REAL(KIND=JPRB) :: STEBOL
REAL(KIND=JPRB) :: CARMAN
REAL(KIND=JPRB) :: REARTH
REAL(KIND=JPRB) :: OMEGA
REAL(KIND=JPRB) :: CPV


END MODULE YHLCONST
