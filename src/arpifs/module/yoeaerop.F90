MODULE YOEAEROP

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    ** *YOEAEROP* - OPTICAL PROPERTIES FOR PROGNOSTIC AEROSOLS
!     ------------------------------------------------------------------

!*---  OPTICAL PROPERTIES FOR OPTICAL DEPTH/RADIANCE SIMULATIONS

REAL(KIND=JPRB) :: ALF_BC(19)     , ASY_BC(19)     , OMG_BC(19)     , RALI_BC(19)
REAL(KIND=JPRB) :: ALF_DD(9,19)   , ASY_DD(9,19)   , OMG_DD(9,19)   , RALI_DD(9,19)
REAL(KIND=JPRB) :: ALF_OM(12,19)  , ASY_OM(12,19)  , OMG_OM(12,19)  , RALI_OM(12,19)
REAL(KIND=JPRB) :: ALF_SS(12,19,9), ASY_SS(12,19,9), OMG_SS(12,19,9), RALI_SS(12,19,9)
REAL(KIND=JPRB) :: ALF_SU(12,19)  , ASY_SU(12,19)  , OMG_SU(12,19)  , RALI_SU(12,19) 

!*---  OPTICAL PROPERTIES IN THE 14 SPECTRAL INTERVALS OF THE RRTM_SW 
!        AND 16 SPECTRAL INTERVALS OF THE RRTM_LW RADIATION SCHEMES

REAL(KIND=JPRB) :: ALFS_BC(14)     , ASYS_BC(14)     , OMGS_BC(14)
REAL(KIND=JPRB) :: ALFS_DD(3,14)   , ASYS_DD(3,14)   , OMGS_DD(3,14)
REAL(KIND=JPRB) :: ALFS_FA(14)     , ASYS_FA(14)     , OMGS_FA(14)   
REAL(KIND=JPRB) :: ALFS_OM(12,14)  , ASYS_OM(12,14)  , OMGS_OM(12,14)
REAL(KIND=JPRB) :: ALFS_SS(12,14,3), ASYS_SS(12,14,3), OMGS_SS(12,14,3)
REAL(KIND=JPRB) :: ALFS_SU(12,14)  , ASYS_SU(12,14)  , OMGS_SU(12,14)

REAL(KIND=JPRB) :: ALFL_BC(16)     , ASYL_BC(16)     , OMGL_BC(16)
REAL(KIND=JPRB) :: ALFL_DD(3,16)   , ASYL_DD(3,16)   , OMGL_DD(3,16)
REAL(KIND=JPRB) :: ALFL_FA(16)     , ASYL_FA(16)     , OMGL_FA(16)   
REAL(KIND=JPRB) :: ALFL_OM(12,16)  , ASYL_OM(12,16)  , OMGL_OM(12,16)
REAL(KIND=JPRB) :: ALFL_SS(12,16,3), ASYL_SS(12,16,3), OMGL_SS(12,16,3)
REAL(KIND=JPRB) :: ALFL_SU(12,16)  , ASYL_SU(12,16)  , OMGL_SU(12,16)


!     ------------------------------------------------------------------
! 9 refers to up to 9 bins (3 operationally for SS and DD) 
! 19 to 19 SW channel radiances
! 12 to 12 reference RH

! BC is for black carbon
! DD is for desert dust
! FA is for flying ash
! OM is for organic matter
! SS is for sea-salt
! SU is for sulfate

! ALF is alpha , the mass extinction coefficient   in m2/g
! ASY is g     , the assymetry factor             ND
! OMG is pizero, the single scattering albedo     ND
! RALI is the lidar ratio  ND
!     ------------------------------------------------------------------
END MODULE YOEAEROP

