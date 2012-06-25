!     #############################
      MODULE MODI_READ_PRE_FLAKE_DAT_CONF
!     #############################
INTERFACE
      SUBROUTINE READ_PRE_FLAKE_DAT_CONF(HPROGRAM,KLUOUT,TPTIME)
!
USE MODD_TYPE_DATE_SURF
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling FLAKE
INTEGER,           INTENT(IN ) :: KLUOUT      ! logical unit of output listing
TYPE (DATE_TIME),  INTENT(OUT) :: TPTIME      ! current date and time
!
END SUBROUTINE READ_PRE_FLAKE_DAT_CONF
!
END INTERFACE
END MODULE MODI_READ_PRE_FLAKE_DAT_CONF
!
!     #######################################################
      SUBROUTINE READ_PRE_FLAKE_DAT_CONF(HPROGRAM,KLUOUT,TPTIME)
!     #######################################################
!
!!****  *READ_PRE_FLAKE_DAT_CONF* - routine to read the date in namelist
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
USE MODN_PREP_FLAKE
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM    ! program calling FLAKE
INTEGER,           INTENT(IN)  :: KLUOUT      ! logical unit of output listing
TYPE (DATE_TIME),  INTENT(OUT) :: TPTIME      ! current date and time


!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_PRE_FLAKE_DAT_CONF:READ_PRE_FLAKE_DAT_CONF',0,ZHOOK_HANDLE)
!
TPTIME%TDATE%YEAR  = NYEAR
TPTIME%TDATE%MONTH = NMONTH
TPTIME%TDATE%DAY   = NDAY
TPTIME%TIME       = XTIME
IF (LHOOK) CALL DR_HOOK('MODI_READ_PRE_FLAKE_DAT_CONF:READ_PRE_FLAKE_DAT_CONF',1,ZHOOK_HANDLE)
!
!
!------------------------------------------------------------------------------
!
END SUBROUTINE READ_PRE_FLAKE_DAT_CONF
