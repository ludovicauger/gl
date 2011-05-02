!     #############################
      MODULE MODI_WRITE_DST_CONF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE WRITE_DST_CONF(KLUDES,HEMISPARAM)
!
INTEGER,          INTENT(IN) :: KLUDES     ! logical unit
CHARACTER(LEN=5), INTENT(IN) :: HEMISPARAM ! Reference to paper where emission parameterization is proposed
!
END SUBROUTINE WRITE_DST_CONF
!
END INTERFACE
END MODULE MODI_WRITE_DST_CONF
!
!     #######################################################
      SUBROUTINE WRITE_DST_CONF(KLUDES,HEMISPARAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *WRITE_DST_CONF* - routine to write the configuration for DST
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
!!	A. Grini   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
!
USE MODN_DST
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,          INTENT(IN) :: KLUDES     ! logical unit
CHARACTER(LEN=5), INTENT(IN) :: HEMISPARAM ! Reference to paper where emission parameterization is proposed

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
!-------------------------------------------------------------------------------
!
!* writing of namelist
!  -------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_DST_CONF',0,ZHOOK_HANDLE)
CEMISPARAM=HEMISPARAM
WRITE(UNIT=KLUDES,NML=NAM_SURF_DST)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('WRITE_DST_CONF',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_DST_CONF
