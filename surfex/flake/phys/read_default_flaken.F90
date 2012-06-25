!     #############################
      MODULE MODI_READ_DEFAULT_FLAKE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE READ_DEFAULT_FLAKE_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling ISBA
!
END SUBROUTINE READ_DEFAULT_FLAKE_n
!
END INTERFACE
END MODULE MODI_READ_DEFAULT_FLAKE_n
!
!     #############################################################
      SUBROUTINE READ_DEFAULT_FLAKE_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READ_FLAKE_CONF* - routine to read the configuration for FLAKE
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
USE MODI_GET_LUOUT
USE MODI_GET_DEFAULT_NAM_n
!
USE MODN_FLAKE_n
USE MODD_DIAG_MISC_FLAKE_n,    ONLY : XZW_PROFILE, XTW_PROFILE
USE MODD_SURF_PAR,           ONLY : XUNDEF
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
LOGICAL           :: GFOUND         ! Return code when searching namelist
INTEGER           :: ILUOUT         ! output listing logical unit
INTEGER           :: ILUDES         ! .des file logical unit
INTEGER           :: ILU         ! 
!
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_FLAKE_N',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
CALL GET_DEFAULT_NAM_n(HPROGRAM,'READ ',ILUDES)
!
IF (ILUDES==0)  THEN 
  IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_FLAKE_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!* reading of namelist
!  -------------------
!
CALL INIT_NAM_FLAKEn
CALL INIT_NAM_DIAG_SURFn
CALL INIT_NAM_DIAG_FLAKEn
CALL INIT_NAM_CH_WATFLUXn
!
CALL POSNAM(ILUDES,'NAM_FLAKEN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_FLAKEn)
CALL POSNAM(ILUDES,'NAM_DIAG_SURFN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_SURFn)
CALL POSNAM(ILUDES,'NAM_DIAG_FLAKEN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_DIAG_FLAKEn)
IF (LWATER_PROFILE) THEN
   CALL GET_TYPE_DIM_n('WATER ',ILU)
   ALLOCATE (XZW_PROFILE(count (XZWAT_PROFILE /= XUNDEF))) 
   ALLOCATE (XTW_PROFILE(count (XZWAT_PROFILE /= XUNDEF),ILU)) 
   XZW_PROFILE=XZWAT_PROFILE(:count (XZWAT_PROFILE /= XUNDEF))
ELSE
   ALLOCATE (XZW_PROFILE(1)) 
   ALLOCATE (XTW_PROFILE(1,1)) 
END IF
CALL POSNAM(ILUDES,'NAM_CH_WATFLUXN',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUDES,NML=NAM_CH_WATFLUXn)
!
CALL UPDATE_NAM_FLAKEn
CALL UPDATE_NAM_DIAG_SURFn
CALL UPDATE_NAM_DIAG_FLAKEn
CALL UPDATE_NAM_CH_WATFLUXn
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_DEFAULT_FLAKE_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_DEFAULT_FLAKE_n
