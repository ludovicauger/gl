!######
MODULE MODI_HYDRO_GLACIER
!################
!
!
INTERFACE
!
!
      SUBROUTINE HYDRO_GLACIER (PTSTEP,PSR,PSNOWRHO,PSNOWSWE,PGLASTO,PICEFLUX)
!
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                     :: PTSTEP
!                                       KTSTEP = timestep [s]
!
REAL, DIMENSION(:), INTENT(IN)       :: PSR
!                                       PSR      = Snowfall    [kg/m²s]
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PSNOWRHO
!                                       PSNOWRHO = Snow density [kg/m3]
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PSNOWSWE
!                                       PSNOWSWE = Snow water equivalent [kg/m²]
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PGLASTO
!                                       PGLASTO  = Glacier storage      [kg/m²]
!
REAL, DIMENSION(:), INTENT(OUT)      :: PICEFLUX
!                                       PICEFLUX = Ice flux from the Snowfall reservoir [kg/m²s]
!
END SUBROUTINE HYDRO_GLACIER
!
!
END INTERFACE
!
!
END MODULE MODI_HYDRO_GLACIER
!     ######spl
      SUBROUTINE HYDRO_GLACIER (PTSTEP,PSR,PSNOWRHO,PSNOWSWE,PGLASTO,PICEFLUX)
!     ########################################################################
!
!!****  *HYDRO_GLACIER*  
!!
!!    PURPOSE
!!    -------
!
!     Calculate the ice runoff fluxes over permanent snow area with LGLACIER
!     option
!     
!!**  METHOD
!!    ------
!
!     Direct calculation
!
!!    EXTERNAL
!!    --------
!
!     None
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	B. Decharme     
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/09 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,     ONLY : XDAY
USE MODD_ISBA_n,   ONLY : TSNOW
USE MODD_SNOW_PAR, ONLY : XRHOSMAX, XHGLA, XSNOWDMIN
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                     :: PTSTEP
!                                       KTSTEP = timestep [s]
!
REAL, DIMENSION(:), INTENT(IN)       :: PSR
!                                       PSR      = Snowfall    [kg/m²s]
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PSNOWRHO
!                                       PSNOWRHO = Snow density [kg/m3]
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PSNOWSWE
!                                       PSNOWSWE = Snow water equivalent [kg/m²]
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PGLASTO
!                                       PGLASTO  = Glacier storage      [kg/m²]
!
REAL, DIMENSION(:), INTENT(OUT)      :: PICEFLUX
!                                       PICEFLUX = Ice flux from the Snowfall reservoir [kg/m²s]
!
!
!*      0.2    declarations of local variables
!
REAL, PARAMETER :: ZTAU=365.25 !days
!
REAL, DIMENSION(:), ALLOCATABLE :: ZGLASTO,ZSTOMAX,ZFLUX,ZSR
!
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWD, ZSWE
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZFLUX_ES
!
INTEGER :: JWRK
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_GLACIER:HYDRO_GLACIER',0,ZHOOK_HANDLE)
ALLOCATE(ZGLASTO(SIZE(PSR)))
ALLOCATE(ZSTOMAX(SIZE(PSR)))
ALLOCATE(ZFLUX  (SIZE(PSR)))
ALLOCATE(ZSR    (SIZE(PSR)))
ALLOCATE(ZSWE   (SIZE(PSR)))

!
ZGLASTO (:) = PGLASTO(:)
ZSTOMAX (:) = 0.0
ZFLUX   (:) = 0.0
ZSR     (:) = 0.0
ZSWE    (:) = 0.0
!
PICEFLUX(:) = 0.0
!
!-------------------------------------------------------------------------------
!Ice accumulation only if snow amount is > to 33.3 meters of aged snow
!
IF(TSNOW%SCHEME/='3-L' .AND. TSNOW%SCHEME/='CRO')THEN
  ZSWE(:)=PSNOWSWE(:,1)
ELSE
  DO JWRK=1,SIZE(PSNOWSWE,2)
     ZSWE  (:) = ZSWE  (:) + PSNOWSWE(:,JWRK)
  END DO
ENDIF
!
WHERE(ZSWE(:)>XHGLA*XRHOSMAX)
     ZSR(:) = PSR(:)
ELSEWHERE
     ZSR(:) = 0.0
ENDWHERE
!
!Snow storage calculation
!
PGLASTO(:)=(ZGLASTO(:)+PTSTEP*ZSR(:))/(1.0+PTSTEP/(ZTAU*XDAY))
!
!supress numerical artifacs
!
ZSTOMAX(:)=ZSR(:)*PTSTEP+ZGLASTO(:)
!
PGLASTO(:)=MIN(ZSTOMAX(:),PGLASTO(:))
!
!Ice flux calculation                
!
ZFLUX(:)=(ZGLASTO(:)-PGLASTO(:))/PTSTEP+ZSR(:)
!      
!supress numerical artifacs
!
PICEFLUX(:) = MAX(0.0,ZFLUX(:))
PGLASTO (:) = PGLASTO(:) + PICEFLUX(:)-ZFLUX(:)             
!
WHERE(PGLASTO(:)<=1.E-10)PGLASTO(:)=0.0
!
!-------------------------------------------------------------------------------
!Snow pack update
!
IF(TSNOW%SCHEME/='3-L' .AND. TSNOW%SCHEME/='CRO')THEN
!
  WHERE(PSNOWSWE(:,1)<=XHGLA*XRHOSMAX)PICEFLUX(:)=0.0
  PSNOWSWE(:,1)=PSNOWSWE(:,1)-PICEFLUX(:)*PTSTEP
!
ELSE
!
  ALLOCATE(ZFLUX_ES(SIZE(PSR),SIZE(PSNOWSWE,2)))
  ALLOCATE(ZSNOWD  (SIZE(PSR)                 ))
!
! Snow total depth
  ZSNOWD(:) = 0.
  DO JWRK=1,SIZE(PSNOWSWE,2)
     ZSNOWD(:) = ZSNOWD(:) + PSNOWSWE(:,JWRK)/PSNOWRHO(:,JWRK)
  END DO
!
  WHERE(ZSWE(:)<=XHGLA*XRHOSMAX)PICEFLUX(:)=0.0
!
! Flux
  DO JWRK=1,SIZE(PSNOWSWE,2)
     ZFLUX_ES(:,JWRK) = PICEFLUX(:)*(PSNOWSWE(:,JWRK)/PSNOWRHO(:,JWRK))/ZSNOWD(:)
  END DO
!
  PSNOWSWE(:,:)=PSNOWSWE(:,:)-ZFLUX_ES(:,:)*PTSTEP
!
  DEALLOCATE(ZSNOWD  )
  DEALLOCATE(ZFLUX_ES)
!
ENDIF
!-------------------------------------------------------------------------------
!
DEALLOCATE(ZGLASTO)
DEALLOCATE(ZSTOMAX)
DEALLOCATE(ZFLUX  )
DEALLOCATE(ZSR    )
DEALLOCATE(ZSWE   )
IF (LHOOK) CALL DR_HOOK('MODI_HYDRO_GLACIER:HYDRO_GLACIER',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE HYDRO_GLACIER
