!     ##################
MODULE MODN_PREP_FLAKE
!     ##################
!
!!****  *MODN_PREP_FLAKE* - declaration of namelist NAM_PREP_FLAKE
!!
!!    PURPOSE
!!    -------
!       The purpose of this module is to specify  the namelist NAM_PREP_FLAKE
!     which concern the surface configuration.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!       
!!    AUTHOR
!!    ------
!!	S.Malardel    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2003                    
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_PREP_FLAKE, ONLY : CFILE_FLAKE, CTYPE, XTS_WATER_UNIF, &
                             XUNIF_T_SNOW, &
                             XUNIF_T_ICE, &
                             XUNIF_T_MNW, &
                             XUNIF_T_WML, &
                             XUNIF_T_BOT, &
                             XUNIF_T_B1, &
                             XUNIF_CT, &
                             XUNIF_H_SNOW, &
                             XUNIF_H_ICE, &
                             XUNIF_H_ML, &
                             XUNIF_H_B1                             
!
IMPLICIT NONE
!
INTEGER           :: NYEAR        ! YEAR for surface
INTEGER           :: NMONTH       ! MONTH for surface
INTEGER           :: NDAY         ! DAY for surface
REAL              :: XTIME        ! TIME for surface
LOGICAL           :: LWAT_SBL     ! flag to use air layers inside the Surface Boundary Layer
!
NAMELIST/NAM_PREP_FLAKE/CFILE_FLAKE, CTYPE, XTS_WATER_UNIF,   &
                        XUNIF_T_SNOW, XUNIF_T_ICE, XUNIF_T_MNW, &
                        XUNIF_T_BOT, XUNIF_T_B1,   &
                        XUNIF_H_SNOW, XUNIF_H_ICE,    &
                        XUNIF_H_ML, XUNIF_H_B1, &
                        NYEAR, NMONTH, NDAY, XTIME, LWAT_SBL 
! Only one file is alowed, which name will be stored in CFILE_FLAKE.
! Initial conditions for all FLake variables may be present in the file.
! NO prescribed uniform value for XCT is allowed. XCT is computed in prep_flake
!
! 1st step, as in NAM_PREP_WATFLUX:
!NAMELIST/NAM_PREP_FLAKE/CFILE_FLAKE, CTYPE, XTS_WATER_UNIF,   &
!                       NYEAR, NMONTH, NDAY, XTIME

!
END MODULE MODN_PREP_FLAKE
