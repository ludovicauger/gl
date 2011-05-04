MODULE MODI_INI_DATA_SOIL
!
INTERFACE
!
      SUBROUTINE INI_DATA_SOIL(HISBA,KLAYER)
!
CHARACTER(LEN=*), INTENT(IN) :: HISBA   ! type of soil (Force-Restore OR Diffusion)
INTEGER,          INTENT(IN) :: KLAYER  ! number of soil layers
!
END SUBROUTINE INI_DATA_SOIL
!
END INTERFACE
!
END MODULE MODI_INI_DATA_SOIL
!
!     #########################
      SUBROUTINE INI_DATA_SOIL(HISBA,KLAYER)
!     #########################
!
!!**** *INI_DATA_SOIL* initializes soil depth and root fraction for a given
!!                     number of soil layers
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!
!!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    01/04/2003
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE, JPCOVER
USE MODD_DATA_COVER,     ONLY : XDATA_NATURE, XDATA_GARDEN,           &
                                 XDATA_ROOT_DEPTH, XDATA_GROUND_DEPTH, &
                                 XDATA_ROOT_EXTINCTION, XDATA_ROOT_LIN,&
                                 XDATA_CUM_ROOT_FRAC, XDATA_DG 
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODI_SOILGRID
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
CHARACTER(LEN=*), INTENT(IN) :: HISBA   ! type of soil (Force-Restore OR Diffusion)
INTEGER,          INTENT(IN) :: KLAYER  ! number of soil layers
!
!*    0.2    Declaration of local variables
!      ------------------------------
!
!
INTEGER            :: JCOVER   ! class loop counter
INTEGER            :: JLAYER   ! soil layer loop counter
INTEGER            :: JVEG     ! vegetation types loop counter
!
REAL               :: ZJACKSON ! Jackson (1996) formulation for cumulative root fraction
REAL               :: ZUNIF    ! linear formulation for cumulative root fraction
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!                              ! (i.e. uniform root fraction)
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
!*    1.     Allocations
!            -----------
!
IF (LHOOK) CALL DR_HOOK('MODI_INI_DATA_SOIL:INI_DATA_SOIL',0,ZHOOK_HANDLE)
IF (.NOT. ALLOCATED(XDATA_DG)) THEN
  ALLOCATE(XDATA_CUM_ROOT_FRAC(JPCOVER,KLAYER,NVEGTYPE))
  ALLOCATE(XDATA_DG           (JPCOVER,KLAYER,NVEGTYPE))
END IF
!
XDATA_CUM_ROOT_FRAC = XUNDEF
XDATA_DG            = XUNDEF
!
!-------------------------------------------------------------------------------
!
!*    2.     loop on cover types
!            -------------------
!
DO JCOVER=1,JPCOVER
! 
!-------------------------------------------------------------------------------
!
!* nature exists for this cover type
!
  IF ( XDATA_NATURE(JCOVER)==0. .AND. XDATA_GARDEN(JCOVER)==0.) CYCLE
!
!-------------------------------------------------------------------------------
!
!*    3.     soil depth
!            ----------
!
!*    3.1    force-restore case (2 layers)
!            ------------------
    IF (HISBA=='2-L') THEN
      WHERE(XDATA_ROOT_DEPTH(JCOVER,:) /= XUNDEF)
        XDATA_DG(JCOVER,1,:) = 0.01
        XDATA_DG(JCOVER,2,:) = XDATA_ROOT_DEPTH(JCOVER,:)
      END WHERE
!
!
!*    3.2    force-restore case (3 layers)
!            ------------------
!
    ELSEIF (HISBA=='3-L') THEN
      WHERE(XDATA_GROUND_DEPTH(JCOVER,:) /= XUNDEF)
        XDATA_DG(JCOVER,1,:) = 0.01
        XDATA_DG(JCOVER,2,:) = XDATA_ROOT_DEPTH  (JCOVER,:)
        XDATA_DG(JCOVER,3,:) = XDATA_GROUND_DEPTH(JCOVER,:)
      END WHERE
!
!
!*    3.3    Diffusion case (at least 4 soil layers)
!            --------------
!
    ELSE
      DO JVEG=1,NVEGTYPE
        IF (XDATA_GROUND_DEPTH(JCOVER,JVEG) ==XUNDEF) CYCLE
        CALL SOILGRID(XDATA_GROUND_DEPTH(JCOVER:JCOVER,JVEG),XDATA_DG(JCOVER:JCOVER,:,JVEG))
      END DO
    END IF

!
!-------------------------------------------------------------------------------
!
!*    4.     Cumulative root fraction (diffusion case only)
!            ------------------------
!
    IF (HISBA=='DIF') THEN
      DO JVEG=1,NVEGTYPE
        IF (XDATA_GROUND_DEPTH(JCOVER,JVEG) ==XUNDEF) CYCLE
        !
        DO JLAYER=1,KLAYER
          !
          ZJACKSON = (1.-XDATA_ROOT_EXTINCTION(JCOVER,JVEG)**(XDATA_DG (JCOVER,JLAYER,JVEG)*100.)) &
                    / (1.-XDATA_ROOT_EXTINCTION(JCOVER,JVEG)**(XDATA_ROOT_DEPTH(JCOVER,JVEG)*100.)) 
          ZJACKSON = MIN(ZJACKSON, 1.)
          !
          ZUNIF    = XDATA_DG(JCOVER,JLAYER,JVEG)/XDATA_ROOT_DEPTH(JCOVER,JVEG)
          ZUNIF    = MIN(ZUNIF, 1.)
          !
          XDATA_CUM_ROOT_FRAC(JCOVER,JLAYER,JVEG) = &
                                    XDATA_ROOT_LIN(JCOVER,JVEG)  * ZUNIF    &
                               +(1.-XDATA_ROOT_LIN(JCOVER,JVEG)) * ZJACKSON 
                
      END DO
    END DO
  END IF
!
!-------------------------------------------------------------------------------
!
END DO
IF (LHOOK) CALL DR_HOOK('MODI_INI_DATA_SOIL:INI_DATA_SOIL',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE INI_DATA_SOIL





