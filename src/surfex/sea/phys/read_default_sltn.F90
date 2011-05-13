!     #############################
      MODULE MODI_READ_DEFAULT_SLT_n
!     #############################
INTERFACE
      SUBROUTINE READ_DEFAULT_SLT_n(HPROGRAM)
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling SLT

!
END SUBROUTINE READ_DEFAULT_SLT_n
!
END INTERFACE
END MODULE MODI_READ_DEFAULT_SLT_n
!
!     #######################################################
      SUBROUTINE READ_DEFAULT_SLT_n(HPROGRAM)
!     #######################################################
!
!!****  *READ_SLT_CONF* - routine to read the configuration for SLT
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
!!	A. Grini / P. Tulet  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2003 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_POS_SURF
!
USE MODI_GET_LUOUT
USE MODI_GET_DEFAULT_NAM_n
!
USE MODN_SLT
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling SLT


!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output listing logical unit
INTEGER           :: ILUDES         ! .des file logical unit
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_DEFAULT_SLT_N:READ_DEFAULT_SLT_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL GET_DEFAULT_NAM_n(HPROGRAM,'READ ',ILUDES)
!
IF (ILUDES==0 .AND. LHOOK) CALL DR_HOOK('MODI_READ_DEFAULT_SLT_N:READ_DEFAULT_SLT_N',1,ZHOOK_HANDLE)
IF (ILUDES==0) RETURN
!
!* reading of new defaults in file
!  -------------------------------
!
CALL POSNAM(ILUDES,'NAM_SURF_SLT',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_SURF_SLT)
IF (LHOOK) CALL DR_HOOK('MODI_READ_DEFAULT_SLT_N:READ_DEFAULT_SLT_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_DEFAULT_SLT_n
