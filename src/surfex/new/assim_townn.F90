!depfile:assim_townn.F90
MODULE MODI_ASSIM_TOWN_n
INTERFACE
SUBROUTINE ASSIM_TOWN_n(HPROGRAM,KI,PT2M_O,HTEST)
CHARACTER(LEN=6),   INTENT(IN) :: HPROGRAM  ! program calling surf. schemes
INTEGER,            INTENT(IN) :: KI
REAL,DIMENSION(kI), INTENT(IN) :: PT2M_O
CHARACTER(LEN=2),   INTENT(IN) :: HTEST ! must be equal to 'OK'
END SUBROUTINE ASSIM_TOWN_n
END INTERFACE
END MODULE MODI_ASSIM_TOWN_n
!     ###############################################################################
SUBROUTINE ASSIM_TOWN_n(HPROGRAM,KI,PT2M_O,HTEST)

!     ###############################################################################
!
!!****  *ASSIM_TOWN_n * - Chooses the surface schemes for TOWN parts  
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     T. Aspelien
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2012
!!--------------------------------------------------------------------
!
USE MODD_CSTS,          ONLY : XPI
USE MODN_IO_OFFLINE,    ONLY : CSURF_FILETYPE
!
USE MODD_SURF_ATM_n,    ONLY : CTOWN
!
USE YOMHOOK,            ONLY : LHOOK,   DR_HOOK
USE PARKIND1,           ONLY : JPRB
!
!USE MODI_ABOR1_SFX
USE MODI_ASSIM_TEB_n
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN) :: HPROGRAM  ! program calling surf. schemes
INTEGER,            INTENT(IN) :: KI
REAL,DIMENSION(kI), INTENT(IN) :: PT2M_O
CHARACTER(LEN=2),   INTENT(IN) :: HTEST ! must be equal to 'OK'
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
CHARACTER(LEN=6)                   :: YPROGRAM  = 'LFI   '
REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
CHARACTER(LEN=10)                  :: YVAR    ! Name of the prognostic variable (in LFI file)
CHARACTER(LEN=100)                 :: YPREFIX ! Prefix of the prognostic variable  (in LFI file)
INTEGER                            :: IRESP

IF (LHOOK) CALL DR_HOOK('ASSIM_TOWN_N',0,ZHOOK_HANDLE)

IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('ASSIM_TOWN_n: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF

IF (CTOWN=='TEB   ') THEN
  CALL ASSIM_TEB_n(HPROGRAM,KI,PT2M_O,HTEST)
ELSE
  WRITE(*,*) 'No assimilation done for scheme: ',TRIM(CTOWN)
END IF

IF (LHOOK) CALL DR_HOOK('ASSIM_TOWN_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE ASSIM_TOWN_n
