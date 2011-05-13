!     #############################
      MODULE MODI_WRITESURF_ISBA_CONF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE WRITESURF_ISBA_CONF_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! program calling ISBA
!
END SUBROUTINE WRITESURF_ISBA_CONF_n
!
END INTERFACE
END MODULE MODI_WRITESURF_ISBA_CONF_n
!
!     ######################################################
      SUBROUTINE WRITESURF_ISBA_CONF_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################################################
!
!!****  *WRITESURF_ISBA_CONF* - routine to read the configuration for ISBA
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODN_ISBA_n
USE MODI_GET_DEFAULT_NAM_n
USE MODN_DST
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN) :: HPROGRAM ! program calling ISBA

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUDES
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITESURF_ISBA_CONF_N',0,ZHOOK_HANDLE)
CALL GET_DEFAULT_NAM_n(HPROGRAM,'WRITE',ILUDES)
!
IF (ILUDES==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITESURF_ISBA_CONF_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!-------------------------------------------------------------------------------
!
CALL INIT_NAM_ISBAn
CALL INIT_NAM_SGH_ISBAn
CALL INIT_NAM_DIAG_ISBAn
CALL INIT_NAM_CH_ISBAn
!
WRITE(UNIT=ILUDES,NML=NAM_ISBAn)
WRITE(UNIT=ILUDES,NML=NAM_SGH_ISBAn)
WRITE(UNIT=ILUDES,NML=NAM_DIAG_ISBAn)
WRITE(UNIT=ILUDES,NML=NAM_CH_ISBAn)
WRITE(UNIT=ILUDES,NML=NAM_SURF_DST)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITESURF_ISBA_CONF_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITESURF_ISBA_CONF_n




