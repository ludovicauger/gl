!     #############################
      MODULE MODI_SET_ROUGH
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE SET_ROUGH(OCANOPY,HROUGH)
!
!
LOGICAL,           INTENT(IN)     :: OCANOPY    ! True  = SBL scheme
                                                ! False = no SBL scheme
CHARACTER(LEN=4),  INTENT(INOUT)  :: HROUGH     ! type of roughness length
!
END SUBROUTINE SET_ROUGH
!
END INTERFACE
END MODULE MODI_SET_ROUGH
!
!     ########################################################################
      SUBROUTINE SET_ROUGH(OCANOPY,HROUGH)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *SET_ROUGH* - routine to set default values for roughness ISBA configuration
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
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
LOGICAL,           INTENT(IN)     :: OCANOPY    ! True  = SBL scheme
                                                ! False = no SBL scheme
CHARACTER(LEN=4),  INTENT(INOUT)  :: HROUGH     ! type of roughness length
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!* default value if needed
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SET_ROUGH',0,ZHOOK_HANDLE)
IF (HROUGH  == "UNDE") THEN
  IF (OCANOPY) THEN
    HROUGH = "BE04"
  ELSE
    HROUGH = "Z04D"
  END IF
END IF
!
!* coherence check
!
IF (OCANOPY .AND. (HROUGH=="Z01D" .OR. HROUGH=="Z04D")) THEN
  CALL ABOR1_SFX('If LISBA_CANOPY=T, orographic roughness cannot be computed by CROUGH="Z01D" or "Z04D"')
END IF
!
IF (.NOT. OCANOPY .AND. HROUGH=="BE04") THEN
  CALL ABOR1_SFX('If LISBA_CANOPY=F, orographic roughness cannot be computed by CROUGH="BE04"')
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('SET_ROUGH',1,ZHOOK_HANDLE)
END SUBROUTINE SET_ROUGH
