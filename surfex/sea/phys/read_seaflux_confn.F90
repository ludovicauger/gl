!     #############################
      MODULE MODI_READ_SEAFLUX_CONF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_SEAFLUX_CONF_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
!
END SUBROUTINE READ_SEAFLUX_CONF_n
!
END INTERFACE
END MODULE MODI_READ_SEAFLUX_CONF_n
!
!     #############################################################
      SUBROUTINE READ_SEAFLUX_CONF_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READ_SEAFLUX_CONF* - routine to read the configuration for SEAFLUX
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
!!      Modified    01/2006 : sea flux parameterization.
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
USE MODE_POS_SURF
!
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_SEAFLUX_n
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SEAFLUX_n,  ONLY : XTSTEP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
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
IF (LHOOK) CALL DR_HOOK('READ_SEAFLUX_CONF_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!* open namelist file
!
CALL OPEN_NAMELIST(HPROGRAM,'SEAFLX',INAM)
!
!* reading of namelist
!  -------------------
!
CALL INIT_NAM_SEAFLUXn
CALL INIT_NAM_DIAG_SURFn
CALL INIT_NAM_CH_SEAFLUXn
CALL INIT_NAM_DIAG_OCEANn
!
CALL POSNAM(INAM,'NAM_SEAFLUXN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_SEAFLUXn)
CALL POSNAM(INAM,'NAM_DIAG_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_DIAG_SURFn)
CALL POSNAM(INAM,'NAM_CH_SEAFLUXN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_CH_SEAFLUXn)
CALL POSNAM(INAM,'NAM_DIAG_OCEANN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_DIAG_OCEANn)
!
CALL TEST_NAM_VAR_SURF(ILUOUT,'CSEA_FLUX',CSEA_FLUX,'DIRECT','ITERAT','ECUME ','COARE3')
CALL TEST_NAM_VAR_SURF(ILUOUT,'CSEA_ALB',CSEA_ALB,'UNIF','TA96')
CALL TEST_NAM_VAR_SURF(ILUOUT,'CCH_DRY_DEP',CCH_DRY_DEP,'      ','WES89 ','NONE  ')
!
CALL UPDATE_NAM_SEAFLUXn
CALL UPDATE_NAM_DIAG_SURFn
CALL UPDATE_NAM_CH_SEAFLUXn
CALL UPDATE_NAM_DIAG_OCEANn
!
!* close namelist file
!
CALL CLOSE_NAMELIST(HPROGRAM,INAM)
!
!-------------------------------------------------------------------------------
!
!* surface time-step forced by the atmosphere
!
XTSTEP = XUNDEF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SEAFLUX_CONF_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SEAFLUX_CONF_n
