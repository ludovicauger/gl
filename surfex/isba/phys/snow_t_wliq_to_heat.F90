!      ########################
MODULE MODI_SNOW_T_WLIQ_TO_HEAT
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!      ########################
!
INTERFACE SNOW_T_WLIQ_TO_HEAT
!
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_1D(PHEAT,PRHO,PT,PWLIQ)
REAL, DIMENSION(:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_1D
!
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_2D(PHEAT,PRHO,PT,PWLIQ)
REAL, DIMENSION(:,:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:,:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:,:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:,:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_2D
!
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_3D(PHEAT,PRHO,PT,PWLIQ)
REAL, DIMENSION(:,:,:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:,:,:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:,:,:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:,:,:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_3D
!
END INTERFACE SNOW_T_WLIQ_TO_HEAT
!
END MODULE MODI_SNOW_T_WLIQ_TO_HEAT
!
!          ###########################################
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_1D(PHEAT,PRHO,PT,PWLIQ)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!          ###########################################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XTT, XLMTT
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
!
!
!*      0.2    declarations of local variables
!
!---------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_1D',0,ZHOOK_HANDLE)
PHEAT = XUNDEF
!
!* effect of temperature on heat
!
WHERE(PRHO/=XUNDEF) PHEAT = (PT-XTT)*SNOW3LSCAP(PRHO) - XLMTT * PRHO
!
!* effect of liquid water
!
IF (PRESENT(PWLIQ)) THEN
  WHERE(PRHO/=XUNDEF) PHEAT = PHEAT + XLMTT * PWLIQ
END IF
!
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_1D',1,ZHOOK_HANDLE)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_1D
!
!          ###########################################
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_2D(PHEAT,PRHO,PT,PWLIQ)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!          ###########################################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XTT, XLMTT
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:,:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:,:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:,:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:,:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
!
!
!*      0.2    declarations of local variables
!
!---------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_2D',0,ZHOOK_HANDLE)
PHEAT = XUNDEF
!
!* effect of temperature on heat
!
WHERE(PRHO/=XUNDEF) PHEAT = (PT-XTT)*SNOW3LSCAP(PRHO) - XLMTT * PRHO
!
!* effect of liquid water
!
IF (PRESENT(PWLIQ)) THEN
  WHERE(PRHO/=XUNDEF) PHEAT = PHEAT + XLMTT * PWLIQ
END IF
!
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_2D',1,ZHOOK_HANDLE)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_2D
!
!          ###########################################
SUBROUTINE SNOW_T_WLIQ_TO_HEAT_3D(PHEAT,PRHO,PT,PWLIQ)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!          ###########################################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XTT, XLMTT
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:,:,:), INTENT(OUT)          :: PHEAT  ! snow heat density        (J/m3)
REAL, DIMENSION(:,:,:), INTENT(IN)           :: PRHO   ! snow density             (kg/m3)
REAL, DIMENSION(:,:,:), INTENT(IN)           :: PT     ! snow temperature profile (K)
REAL, DIMENSION(:,:,:), INTENT(IN), OPTIONAL :: PWLIQ  ! liquid water profile     (kg/m3)
!
!
!*      0.2    declarations of local variables
!
!---------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_3D',0,ZHOOK_HANDLE)
PHEAT = XUNDEF
!
!* effect of temperature on heat
!
WHERE(PRHO/=XUNDEF) PHEAT = (PT-XTT)*SNOW3LSCAP(PRHO) - XLMTT * PRHO
!
!* effect of liquid water
!
IF (PRESENT(PWLIQ)) THEN
  WHERE(PRHO/=XUNDEF) PHEAT = PHEAT + XLMTT * PWLIQ
END IF
!
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SNOW_T_WLIQ_TO_HEAT_3D',1,ZHOOK_HANDLE)
END SUBROUTINE SNOW_T_WLIQ_TO_HEAT_3D
