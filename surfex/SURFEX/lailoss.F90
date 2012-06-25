!     ######spl
MODULE MODI_LAILOSS
!##################
!
INTERFACE
!
    SUBROUTINE LAILOSS(PRHOA, PLAI,PSEFOLD,PANMAX,PANFM,   &
                        OMASK,PBSLAI,PBIOMASS, PVEG         ) 
!
REAL,   DIMENSION(:), INTENT(IN) :: PRHOA   ! air density
REAL,   DIMENSION(:), INTENT(IN) :: PSEFOLD ! e-folding time for 
!                                             ! senescence (s)
REAL,   DIMENSION(:), INTENT(IN) :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI  ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN) :: PVEG    ! vegetation fraction
LOGICAL,DIMENSION(:), INTENT(IN) :: OMASK   ! where solar time since midnight (s)
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI  ! leaf area index (LAI) 
!
REAL,   DIMENSION(:), INTENT(OUT)   :: PBIOMASS ! total dry canopy biomass 
!
!
END SUBROUTINE LAILOSS
!
END INTERFACE
!
END MODULE MODI_LAILOSS
!     ######spl
    SUBROUTINE LAILOSS(PRHOA, PLAI,PSEFOLD,PANMAX,PANFM,   &
                        OMASK,PBSLAI,PBIOMASS, PVEG         ) 
!   ###############################################################
!!****  *LAILOSS*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the time change in LAI due to senesence 
!     and cutting: ie losses/decreases to LAI. This in turn
!     reduces the dry biomass of the canopy.
!              
!!**  METHOD
!!    ------
!     Calvet at al (1997) [from model of Jacobs(1994)]
!!
!!    EXTERNAL
!!    --------
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!      
!!    none
!!
!!    REFERENCE
!!    ---------
!!
!!    Calvet et al. (1997)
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
!!      Modified    12/03/04  by P LeMoigne: ZXSEFOLD in days
!!      L. Jarlan   27/10/04  add RHOA as input to express PANMAX in
!!                            kgCO2 m-2s-1 instead of kgCO2 kgAir-1 m s-1
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!!
!-------------------------------------------------------------------------------
!
USE MODD_CSTS,  ONLY : XDAY
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL,   DIMENSION(:), INTENT(IN) :: PRHOA   ! air density
REAL,   DIMENSION(:), INTENT(IN) :: PSEFOLD ! e-folding time for 
!                                             ! senescence (s)
REAL,   DIMENSION(:), INTENT(IN) :: PANMAX  ! maximum photosynthesis rate
REAL,   DIMENSION(:), INTENT(IN) :: PBSLAI  ! ratio of biomass to LAI
REAL,   DIMENSION(:), INTENT(IN) :: PVEG    ! vegetation fraction
LOGICAL,DIMENSION(:), INTENT(IN) :: OMASK   ! where solar time since midnight (s)
REAL,   DIMENSION(:), INTENT(INOUT) :: PANFM ! maximum leaf assimilation
REAL,   DIMENSION(:), INTENT(INOUT) :: PLAI  ! leaf area index (LAI) 
!
REAL,   DIMENSION(:), INTENT(OUT)   :: PBIOMASS ! total dry canopy biomass 
!
!*      0.2    declarations of local variables
!
REAL,    DIMENSION(SIZE(PLAI))  :: ZXSEFOLD, ZXM
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-----------------------------------------------------------------
!
! current biomass value:
!
IF (LHOOK) CALL DR_HOOK('MODI_LAILOSS:LAILOSS',0,ZHOOK_HANDLE)
PBIOMASS(:) = PLAI(:)*PBSLAI(:)
!
! Once a day (at midnight), adjust biomass:
! ----------------------------------------
!
! compute time for signaling end of day:
!
WHERE( OMASK(:) .AND. (PVEG(:)>0) )
!
! leaf life expectancy
!
   ZXSEFOLD(:) = PSEFOLD(:)*MIN(1.0, PANFM(:)/PANMAX(:))/XDAY
!
! avoid possible but unlikely division by zero
!
   ZXSEFOLD(:) = MAX(1.0E-8,ZXSEFOLD(:))
!
! limitation of leaf life expectancy
!
   ZXSEFOLD(:) = MAX(5.,ZXSEFOLD(:))
!
! senesence of active biomass
!
   ZXM(:)      = PBIOMASS(:)*(1.0-EXP(-1.0/ZXSEFOLD(:)))
!
! decrease biomass:
!
   PBIOMASS(:) = PBIOMASS(:) - ZXM(:)
!
! maximum leaf assimilation (kgCO2 kgAir-1 m s-1):
!
   PANFM(:)    = 0.0
!
END WHERE
IF (LHOOK) CALL DR_HOOK('MODI_LAILOSS:LAILOSS',1,ZHOOK_HANDLE)
!
END SUBROUTINE LAILOSS

