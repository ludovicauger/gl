MODULE YOEAEROP

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    ** *YOEAEROP* - OPTICAL PROPERTIES FOR PROGNOSTIC AEROSOLS
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ALF_BC(17)     , ASY_BC(17)     , OMG_BC(17)
REAL(KIND=JPRB) :: ALF_DD(9,17)   , ASY_DD(9,17)   , OMG_DD(9,17)
REAL(KIND=JPRB) :: ALF_FA(17)     , ASY_FA(17)     , OMG_FA(17)
REAL(KIND=JPRB) :: ALF_OM(12,17)  , ASY_OM(12,17)  , OMG_OM(12,17)
REAL(KIND=JPRB) :: ALF_SS(12,17,9), ASY_SS(12,17,9), OMG_SS(12,17,9)
REAL(KIND=JPRB) :: ALF_SU(12,17)  , ASY_SU(12,17)  , OMG_SU(12,17)

!     ------------------------------------------------------------------
! 9 refers to up to 9 bins (3 operationally for SS and DD) 
! 17 to 17 SW channel radiances
! 12 to 12 reference RH

! BC is for black carbon
! DD is for desert dust
! FA is fort flying ash
! OM is for organic matter
! SS is for sea-salt
! SU is for sulfate

! ALF is alpha , the mass extinction coefficient   in m2/g
! ASY is g     , the assymetry factor             ND
! OMG is pizero, the single scattering albedo     ND
!     ------------------------------------------------------------------
END MODULE YOEAEROP

