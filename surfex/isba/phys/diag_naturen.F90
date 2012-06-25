!     ######spl
    MODULE MODI_DIAG_NATURE_n
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE DIAG_NATURE_n(HPROGRAM,                                              &
                         PRN, PH, PLE, PGFLUX, PRI, PCD, PCH, PCE,              &
                         PZ0, PZ0H, PT2M, PQ2M, PHU2M, PZON10M, PMER10M,        &
                         PSWD, PSWU, PSWBD, PSWBU, PLWD, PLWU, PFMU, PFMV       )
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! program calling surf. schemes
!
REAL, DIMENSION(:), INTENT(OUT) :: PRN      ! Net radiation       (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PH       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLE      ! Latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUX   ! Storage flux        (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PRI      ! Richardson number   (-)
REAL, DIMENSION(:), INTENT(OUT) :: PCD      ! drag coefficient    (W/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PCH      ! transf. coef heat   (W/s)
REAL, DIMENSION(:), INTENT(OUT) :: PCE      ! transf. coef vapor  (W/s/K)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0      ! rough. length wind  (m)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0H     ! rough. length heat  (m)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M     ! temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PQ2M     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M    ! relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PZON10M  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PMER10M  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PSWD     ! incoming short-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWU     ! upward short-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWD     ! incoming long-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWU     ! upward long-wave radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBD  ! incoming short-wave radiation by spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBU  ! upward short-wave radiation by spectral band (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMU     ! zonal momentum flux (m2/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMV     ! meridian momentum flux (m2/s2)
!
END SUBROUTINE DIAG_NATURE_n
!
!
END INTERFACE
!
!
END MODULE MODI_DIAG_NATURE_n
!     ###############################################################################
SUBROUTINE DIAG_NATURE_n(HPROGRAM,                                              &
                         PRN, PH, PLE, PGFLUX, PRI, PCD, PCH, PCE,              &
                         PZ0, PZ0H, PT2M, PQ2M, PHU2M, PZON10M, PMER10M,        &
                         PSWD, PSWU, PSWBD, PSWBU, PLWD, PLWU, PFMU, PFMV       )
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################################
!
!!****  *DIAG_NATURE_n * - Chooses the surface schemes for diagnostics over
!!    natural continental parts
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified    01/2006 : sea flux parameterization.
!!------------------------------------------------------------------
!

!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SURF_ATM_n, ONLY : CNATURE
!
USE MODI_DIAG_ISBA_n
USE MODI_DIAG_IDEAL_n
! 
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! program calling surf. schemes
!
REAL, DIMENSION(:), INTENT(OUT) :: PRN      ! Net radiation       (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PH       ! Sensible heat flux  (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLE      ! Latent heat flux    (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PGFLUX   ! Storage flux        (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PRI      ! Richardson number   (-)
REAL, DIMENSION(:), INTENT(OUT) :: PCD      ! drag coefficient    (W/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PCH      ! transf. coef heat   (W/s)
REAL, DIMENSION(:), INTENT(OUT) :: PCE      ! transf. coef vapor  (W/s/K)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0      ! rough. length wind  (m)
REAL, DIMENSION(:), INTENT(OUT) :: PZ0H     ! rough. length heat  (m)
REAL, DIMENSION(:), INTENT(OUT) :: PT2M     ! temperature at 2m   (K)
REAL, DIMENSION(:), INTENT(OUT) :: PQ2M     ! humidity at 2m      (kg/kg)
REAL, DIMENSION(:), INTENT(OUT) :: PHU2M    ! relative humidity at 2m (-)
REAL, DIMENSION(:), INTENT(OUT) :: PZON10M  ! zonal wind at 10m   (m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PMER10M  ! meridian wind at 10m(m/s)
REAL, DIMENSION(:), INTENT(OUT) :: PSWD     ! incoming short-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PSWU     ! upward short-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWD     ! incoming long-wave radiation (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PLWU     ! upward long-wave radiation (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBD  ! incoming short-wave radiation by spectral band (W/m2)
REAL, DIMENSION(:,:), INTENT(OUT) :: PSWBU  ! upward short-wave radiation by spectral band (W/m2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMU     ! zonal momentum flux (m2/s2)
REAL, DIMENSION(:), INTENT(OUT) :: PFMV     ! meridian momentum flux (m2/s2)
!
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DIAG_NATURE_N',0,ZHOOK_HANDLE)
IF (CNATURE=='ISBA  ' .OR. CNATURE=='TSZ0  ' ) THEN
  CALL DIAG_ISBA_n(HPROGRAM,                                              &
                   PRN, PH, PLE, PGFLUX, PRI, PCD, PCH, PCE,              &
                   PZ0, PZ0H, PT2M, PQ2M, PHU2M, PZON10M, PMER10M,        &
                   PSWD, PSWU, PLWD, PLWU, PSWBD, PSWBU, PFMU, PFMV       )
ELSE IF (CNATURE=='FLUX  ') THEN
  CALL DIAG_IDEAL_n(HPROGRAM, PH, PLE, PRN, PGFLUX)
  PRI      = XUNDEF
  PCD      = XUNDEF
  PCH      = XUNDEF
  PCE      = XUNDEF
  PZ0      = XUNDEF
  PZ0H     = XUNDEF
  PT2M     = XUNDEF
  PQ2M     = XUNDEF
  PHU2M    = XUNDEF
  PZON10M  = XUNDEF
  PMER10M  = XUNDEF
  PSWD     = XUNDEF
  PSWU     = XUNDEF
  PSWBD    = XUNDEF
  PSWBU    = XUNDEF
  PLWD     = XUNDEF
  PLWU     = XUNDEF
  PFMU     = XUNDEF
  PFMV     = XUNDEF
ELSE IF (CNATURE=='NONE  ') THEN
  PRN      = XUNDEF
  PH       = XUNDEF
  PLE      = XUNDEF
  PGFLUX   = XUNDEF
  PRI      = XUNDEF
  PCD      = XUNDEF
  PCH      = XUNDEF
  PCE      = XUNDEF
  PZ0      = XUNDEF
  PZ0H     = XUNDEF
  PT2M     = XUNDEF
  PQ2M     = XUNDEF
  PHU2M    = XUNDEF
  PZON10M  = XUNDEF
  PMER10M  = XUNDEF
  PSWD     = XUNDEF
  PSWU     = XUNDEF
  PSWBD    = XUNDEF
  PSWBU    = XUNDEF
  PLWD     = XUNDEF
  PLWU     = XUNDEF
  PFMU     = XUNDEF
  PFMV     = XUNDEF
END IF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_NATURE_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_NATURE_n
