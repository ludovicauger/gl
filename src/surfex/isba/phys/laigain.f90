!##################
MODULE MODI_LAIGAIN
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##################
!
INTERFACE
!
    SUBROUTINE LAIGAIN(OMASK,PBIOMASS,PLAI,PBSLAI,PLAIMIN,PANDAY,PVEG)
!
!
LOGICAL,DIMENSION(:),INTENT(IN):: OMASK    ! where solar time since midnight (s)
!
REAL,DIMENSION(:),INTENT(IN)   :: PBSLAI   ! ratio of biomass to LAI
REAL,DIMENSION(:),INTENT(IN)   :: PLAIMIN  ! minimum LAI
REAL,DIMENSION(:),INTENT(INOUT):: PANDAY   ! daily net CO2 assimilation
REAL,DIMENSION(:),INTENT(IN)   :: PVEG     ! vegetation fraction
!
REAL,DIMENSION(:),INTENT(INOUT):: PLAI     ! LAI as a function of time:
!                                            ! as a function of growth,
!                                            ! decay, assimilation.
REAL,DIMENSION(:),INTENT(INOUT):: PBIOMASS ! total dry canopy biomass 
!
END SUBROUTINE LAIGAIN
!
END INTERFACE
!
END MODULE MODI_LAIGAIN
!
!
!   ######################################################################
    SUBROUTINE LAIGAIN(OMASK,PBIOMASS,PLAI,PBSLAI,PLAIMIN,PANDAY,PVEG)
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ######################################################################
!!****  *LAIGAIN*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the time change in LAI due to assimilation
!     of CO2. This in turn changes the dry biomass of the canopy.
!              
!!**  METHOD
!!    ------
!     Calvet at al (1998)
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    MODD_CO2V_PAR
!!
!!    REFERENCE
!!    ---------
!!
!!    Calvet et al. (1998)
!!      
!!    AUTHOR
!!    ------
!!
!!	A. Boone           * Meteo-France *
!!      (following Belair)
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    27/10/97 
!!      V. Masson   01/03/03 daily assimilation.
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CO2V_PAR, ONLY : XMC, XMCO2, XPCCO2
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL,DIMENSION(:),INTENT(IN):: OMASK    ! where solar time since midnight (s)
!
REAL,DIMENSION(:),INTENT(IN)   :: PBSLAI   ! ratio of biomass to LAI
REAL,DIMENSION(:),INTENT(IN)   :: PLAIMIN  ! minimum LAI
REAL,DIMENSION(:),INTENT(INOUT):: PANDAY   ! daily net CO2 assimilation (kgCO2 m-2)
REAL,DIMENSION(:),INTENT(IN)   :: PVEG     ! vegetation fraction
!
REAL,DIMENSION(:),INTENT(INOUT):: PLAI     ! LAI as a function of time:
!                                            ! as a function of growth,
!                                            ! decay, assimilation.
REAL,DIMENSION(:),INTENT(INOUT):: PBIOMASS ! total dry canopy biomass 
!
!*      0.2    declarations of local variables
!
!
REAL :: ZBMCOEF
! used to compute biomass change (working scalar)
!
!-----------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('LAIGAIN',0,ZHOOK_HANDLE)
ZBMCOEF     = XMC/(XMCO2*XPCCO2)
!
!
! Once a day (at midnight), adjust biomass:
! ----------------------------------------
!
! compute time for signaling end of day:
!
WHERE( OMASK(:) .AND.(PVEG(:)>0) )
!
! change biomass in time due to assimilation of CO2:
!
!
  PBIOMASS(:) = PBIOMASS(:) + PANDAY(:)*ZBMCOEF
!
! make sure biomass doesn't fall below minimum threshold:
!
  PBIOMASS(:) = MAX(PLAIMIN(:)*PBSLAI(:),PBIOMASS(:))
!
! change in LAI in time due to biomass changes:
!
  PLAI(:)     = PBIOMASS(:)/PBSLAI(:)
!
! reset to zero the daily net assimilation for next day:
!
  PANDAY(:)   = 0.
!
END WHERE
!
!
IF (LHOOK) CALL DR_HOOK('LAIGAIN',1,ZHOOK_HANDLE)
END SUBROUTINE LAIGAIN


