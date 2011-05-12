!     #############################
      MODULE MODI_READ_SURF_ATM_CONF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_SURF_ATM_CONF_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
!
END SUBROUTINE READ_SURF_ATM_CONF_n
!
END INTERFACE
END MODULE MODI_READ_SURF_ATM_CONF_n
!
!     #######################################################
      SUBROUTINE READ_SURF_ATM_CONF_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_SURF_ATM_CONF* - reads the general configuration for surface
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
USE MODI_GET_LUOUT
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_READ_DST_CONF_n
USE MODI_READ_SLT_CONF_n
USE MODE_POS_SURF
!
USE MODN_SSO_n
USE MODN_SURF_ATM_n
USE MODN_CHS_ORILAM
USE MODN_SURF_ATM
USE MODN_WRITE_SURF_ATM
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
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
IF (LHOOK) CALL DR_HOOK('READ_SURF_ATM_CONF_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!* open namelist file
!
CALL OPEN_NAMELIST(HPROGRAM,'SURF  ',INAM)
!
!* reading of namelist
!  -------------------
!
CALL INIT_NAM_SSOn
CALL INIT_NAM_CH_CONTROLn
CALL INIT_NAM_CH_SURFn
CALL INIT_NAM_DIAG_SURF_ATMn
CALL INIT_NAM_DIAG_SURFn
!
CALL POSNAM(INAM,'NAM_SSON',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_SSOn)
CALL POSNAM(INAM,'NAM_DIAG_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_DIAG_SURFn)
!
CALL POSNAM(INAM,'NAM_DIAG_SURF_ATMN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_DIAG_SURF_ATMn)
!
CALL POSNAM(INAM,'NAM_CH_CONTROLN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_CH_CONTROLn)
!
CALL POSNAM(INAM,'NAM_CH_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_CH_SURFn)
!
CALL POSNAM(INAM,'NAM_CHS_ORILAM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_CHS_ORILAM)
!
CALL POSNAM(INAM,'NAM_SURF_ATM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_SURF_ATM)
!
CALL POSNAM(INAM,'NAM_WRITE_SURF_ATM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_WRITE_SURF_ATM)
!
CALL UPDATE_NAM_SSOn
CALL UPDATE_NAM_CH_CONTROLn
CALL UPDATE_NAM_CH_SURFn
CALL UPDATE_NAM_DIAG_SURF_ATMn
CALL UPDATE_NAM_DIAG_SURFn
!
!* close namelist file
!
CALL CLOSE_NAMELIST(HPROGRAM,INAM)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURF_ATM_CONF_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURF_ATM_CONF_n
