!     #############################
      MODULE MODI_READ_DEFAULT_SURF_ATM_n

      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_DEFAULT_SURF_ATM_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling GROUND
!
END SUBROUTINE READ_DEFAULT_SURF_ATM_n
!
END INTERFACE
END MODULE MODI_READ_DEFAULT_SURF_ATM_n
!
!     #######################################################
      SUBROUTINE READ_DEFAULT_SURF_ATM_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_DEFAULT_SURF_ATM* - routine to read the default general configuration for surface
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
USE MODE_POS_SURF
!
USE MODI_GET_LUOUT
USE MODI_GET_DEFAULT_NAM_n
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
INTEGER           :: ILUOUT         ! output listing logical unit
INTEGER           :: ILUDES         ! .des file logical unit
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_SURF_ATM_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL GET_DEFAULT_NAM_n(HPROGRAM,'READ ',ILUDES)
!
IF (ILUDES==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_SURF_ATM_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!* reading of file with default value
!  ----------------------------------
!
!
CALL INIT_NAM_SSOn
CALL INIT_NAM_CH_CONTROLn
CALL INIT_NAM_CH_SURFn
CALL INIT_NAM_DIAG_SURF_ATMn
CALL INIT_NAM_DIAG_SURFn
!
CALL POSNAM(ILUDES,'NAM_SSON',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_SSOn)
CALL POSNAM(ILUDES,'NAM_DIAG_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_SURFn)
CALL POSNAM(ILUDES,'NAM_DIAG_SURF_ATMN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_SURF_ATMn)
CALL POSNAM(ILUDES,'NAM_CH_CONTROLN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_CH_CONTROLn)
CALL POSNAM(ILUDES,'NAM_CH_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_CH_SURFn)
CALL POSNAM(ILUDES,'NAM_CHS_ORILAM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_CHS_ORILAM)
CALL POSNAM(ILUDES,'NAM_SURF_ATM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_SURF_ATM)
CALL POSNAM(ILUDES,'NAM_WRITE_SURF_ATM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_WRITE_SURF_ATM)
!
CALL UPDATE_NAM_SSOn
CALL UPDATE_NAM_CH_CONTROLn
CALL UPDATE_NAM_CH_SURFn
CALL UPDATE_NAM_DIAG_SURF_ATMn
CALL UPDATE_NAM_DIAG_SURFn
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_SURF_ATM_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_DEFAULT_SURF_ATM_n
