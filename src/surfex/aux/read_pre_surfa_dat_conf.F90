!     #############################
      MODULE MODI_READ_PRE_SURFA_DAT_CONF
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_PRE_SURFA_DAT_CONF(HPROGRAM,KLUOUT,TPTIME)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling ISBA
INTEGER,           INTENT(IN ) :: KLUOUT      ! logical unit of output listing
TYPE (DATE_TIME),  INTENT(OUT) :: TPTIME      ! current date and time
!
END SUBROUTINE READ_PRE_SURFA_DAT_CONF
!
END INTERFACE
END MODULE MODI_READ_PRE_SURFA_DAT_CONF
!
!     #######################################################
      SUBROUTINE READ_PRE_SURFA_DAT_CONF(HPROGRAM,KLUOUT,TPTIME)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *READ_PRE_SURFA_DAT_CONF* - routine to read the date in namelist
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
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_TYPE_DATE_SURF
!
USE MODD_SURF_PAR,       ONLY : XUNDEF, NUNDEF
USE MODE_POS_SURF
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODN_PREP_SURF_ATM
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling ISBA
INTEGER,           INTENT(IN)  :: KLUOUT      ! logical unit of output listing
TYPE (DATE_TIME),  INTENT(OUT) :: TPTIME      ! current date and time


!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: ILUNAM         ! Logical unit of namelist file
!
CHARACTER(LEN=28) :: YNAMELIST      ! namelist file
!
LOGICAL           :: GFOUND         ! Return code when searching namelist
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_PRE_SURFA_DAT_CONF',0,ZHOOK_HANDLE)
NYEAR=NUNDEF
NMONTH=NUNDEF
NDAY=NUNDEF
XTIME=XUNDEF
!
!-------------------------------------------------------------------------------
!
!* reading of namelist
!  -------------------
!
CALL OPEN_NAMELIST(HPROGRAM,'SURF  ',ILUNAM)
!
CALL POSNAM(ILUNAM,'NAM_PREP_SURF_ATM',GFOUND,KLUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_SURF_ATM)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
TPTIME%TDATE%YEAR  = NYEAR
TPTIME%TDATE%MONTH = NMONTH
TPTIME%TDATE%DAY   = NDAY
TPTIME%TIME       = XTIME
!
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_PRE_SURFA_DAT_CONF',1,ZHOOK_HANDLE)
END SUBROUTINE READ_PRE_SURFA_DAT_CONF
