!     #############################
      MODULE MODI_READ_TEB_GARDEN_CONF
!     #############################
INTERFACE
      SUBROUTINE READ_TEB_GARDEN_CONF(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
!
END SUBROUTINE READ_TEB_GARDEN_CONF
!
END INTERFACE
END MODULE MODI_READ_TEB_GARDEN_CONF
!
!     #######################################################
      SUBROUTINE READ_TEB_GARDEN_CONF(HPROGRAM)
!     #######################################################
!
!!****  *READ_TEB_GARDEN_CONF* - routine to read the configuration for ISBA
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
!!      P Le Moigne 09/2005 AGS modifs of L. Jarlan
!!      P Le Moigne 09/2005 CSNOWRES option
!!      Modified by P. Le Moigne (06/2006): seeding and irrigation
!!      Modified by P. Le Moigne (05/2008): deep soil characteristics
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
USE MODN_ASSIM_GARDEN
USE MODN_AGRI_GARDEN
USE MODN_DEEPSOIL_GARDEN
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!* get output listing file logical unit
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_TEB_GARDEN_CONF_N:READ_TEB_GARDEN_CONF_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!* open namelist file
!
CALL OPEN_NAMELIST(HPROGRAM,INAM)
!
!* reading of namelist
!  -------------------
!
CALL POSNAM(INAM,'NAM_ASSIM',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_ASSIM)
CALL POSNAM(INAM,'NAM_AGRI',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_AGRI)
CALL POSNAM(INAM,'NAM_DEEPSOIL',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=INAM,NML=NAM_DEEPSOIL)
!
CALL TEST_NAM_VAR_SURF(ILUOUT,'CASSIM',CASSIM,'PLUS ','2DVAR','AVERA')
!
!* close namelist file
!
CALL CLOSE_NAMELIST(HPROGRAM,INAM)
!
IF (LHOOK) CALL DR_HOOK('MODI_READ_TEB_GARDEN_CONF_N:READ_TEB_GARDEN_CONF_N',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
!* surface time-step forced by the atmosphere
!
!XTSTEP = XUNDEF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_TEB_GARDEN_CONF
