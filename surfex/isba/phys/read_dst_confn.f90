!     #############################
      MODULE MODI_READ_DST_CONF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_DST_CONF_n(HPROGRAM)
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling DST
!
END SUBROUTINE READ_DST_CONF_n
!
END INTERFACE
END MODULE MODI_READ_DST_CONF_n
!
!     #######################################################
      SUBROUTINE READ_DST_CONF_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_DST_CONF* - routine to read the configuration for DST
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
USE MODE_POS_SURF
!
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_DST
USE MODD_DST_SURF,     ONLY : CEMISPARAM, CVERMOD, XFLX_MSS_FDG_FCT
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6), INTENT(IN)  :: HPROGRAM ! program calling DST

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! logical unit of output file
INTEGER           :: INAM           ! logical unit of namelist file
!-------------------------------------------------------------------------------
!
!* get output listing file logical unit
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_DST_CONF_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!* open namelist file
!
CALL OPEN_NAMELIST(HPROGRAM,'DST   ',INAM)
!
!* reading of namelist
!  -------------------
!
CALL POSNAM(INAM,'NAM_SURF_DST',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_SURF_DST)
!
!* close namelist file
!
CALL CLOSE_NAMELIST(HPROGRAM,INAM)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_DST_CONF_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_DST_CONF_n
