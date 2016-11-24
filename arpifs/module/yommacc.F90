!****  YOMCOMPO
!
!     PURPOSE.
!     --------
!       MODULE CONTAINING VARIABLES FOR COMPOSITION VALID for GHG, AER and CHEMISTRY 
!
!     PARAMETER        DESCRIPTION                                  
!     ---------         -----------                                  !      
!
!     REFERENCE.
!     ----------
!                   
!     AUTHOR.
!     -------
!     2016-09-20   J. Flemming

MODULE YOMCOMPO

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE
SAVE

TYPE :: TCOMPO
!  mass diagnostics switch for global budget   
     LOGICAL    :: LCHEM_DIA
!  output of photolysis rates in extra ) 
     LOGICAL    :: LCHEM_DDFLX
!  if depostion as part of diffusion flux, do not add before , direct input to tracer diffusion    
     LOGICAL    :: LCHEM_DDFLX_DIR
! variable tropopause (humidity)
    LOGICAL :: LCHEM_TROPO
! CO2 aircraft emissions 
    LOGICAL :: LGHG_ACCO2 
! CO2 surface fluxes  
    LOGICAL :: LCO2SFC
! CH4 surface fluxes  
    LOGICAL :: LCH4SFC
! aerosol surface fluxes  
    LOGICAL :: LAEROSFC
! fire emissions 
    LOGICAL :: LFIRE
! Use of injection height for bb emissions of aerosols
    LOGICAL :: LINJ           
! Use of injection height for bb emissions of Chemistry    
    LOGICAL :: LINJ_CHEM       
! Use of injection height for bb emissions of GHG
    LOGICAL :: LINJ_GHG       
! DIURNAL Cycle in aerosol emission    
    LOGICAL :: LAERODIU
!   mass change in SL pressure fixer
    ! 1: after MF 2: before MF 3: troposphere after 4: troposphere before MF        
    REAL(KIND=JPRB)        :: SMASSCOR (300,4)

END TYPE TCOMPO 

TYPE(TCOMPO), POINTER :: YRCOMPO => NULL()

END MODULE YOMCOMPO
