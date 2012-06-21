MODULE YOMARPHY

IMPLICIT NONE

SAVE

!*
!    -----------------------------------------------------------------

!    VARIABLES DE CONTROLE DE LA PHYSIQUE AROME :
!    CONTROL VARIABLES FOR THE AROME PHYSICS:

!    LMPA    : CLE GENERALE POUR LA PHYSIQUE AROME
!            : GLOBAL SWITCH FOR AROME PHYSICS
!    LMICRO  : CLE D'APPEL DU SCHEMA MICROPHYSIQUE ICE3
!              SWITCH FOR THE "ICE3" MICROPHYSICS SCHEME
!    LTURB   : CLE D'APPEL DU SCHEMA DE TURBULENCE
!              SWITCH FOR THE TURBULENCE SCHEME
!    LMSE    : CLE D'APPEL DU SHEMA DE SURFACE EXTERNALISE
!              SWITCH FOR THE EXTERNALIZED SURFACE SCHEME
!    LKFBCONV: Control key to KFB convection scheme (deep and/or shallow)
!    LKFBD   : Control key to KFB deep convection 
!    LKFBS   : Control key to KFB shallow convection 
!    LMFSHAL : Control key for Shallow Convection Mass Flux scheme (Pergaud et al, 2008?)
!    LUSECHEM: Contol key for calling the Gas Chemistry scheme
!    LORILAM : Contol key for calling the Aerosol Chemistry scheme
!    LRDUST   : Contol key for calling the desertic aerosols
!    LRCO2    : Contol key for calling the CO2 gas concentration
!    LBUFLUX  : If TRUE fluxes are calculated in AROEND_BUDGET,
!               if FALSE, tendencies remain 
!   CCOUPLING : Type of SURFEX coupling. E - explicit, I - implicit 

LOGICAL :: LMPA
LOGICAL :: LMICRO
LOGICAL :: LTURB
LOGICAL :: LMSE
LOGICAL :: LKFBCONV
LOGICAL :: LKFBD,LKFBS
LOGICAL :: LMFSHAL
LOGICAL :: LUSECHEM
LOGICAL :: LORILAM
LOGICAL :: LRDUST
LOGICAL :: LRCO2
LOGICAL :: LBUFLUX
CHARACTER(LEN=1) :: CCOUPLING
!    -------------------------------------------------------------------
END MODULE YOMARPHY

