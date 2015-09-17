  !     ########################################################################
      SUBROUTINE DEFAULT_SSO(HROUGH,PFRACZ0,PCOEFBE,OORORAD,KSECTORS,ODSV,ODSH,ODSL)
!     ########################################################################
!
!!****  *DEFAULT_ISBA* - routine to set default values for 
!                        main logical switch for orographic roughness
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
!!	V. Masson  *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2010
!!      A. Mary     04/2015    Ororad rewriting
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
 CHARACTER(LEN=4), INTENT(OUT) :: HROUGH
REAL, INTENT(OUT) :: PFRACZ0
REAL, INTENT(OUT) :: PCOEFBE
LOGICAL, INTENT(OUT) :: OORORAD
INTEGER, INTENT(OUT) :: KSECTORS
LOGICAL, INTENT(OUT) :: ODSV, ODSH, ODSL
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!*       0.1   Declarations of arguments
!-------------------------------------------------------------------------------
!
! General switch
!
IF (LHOOK) CALL DR_HOOK('DEFAULT_SSO',0,ZHOOK_HANDLE)
HROUGH = "BE04"
PFRACZ0 = 2.
PCOEFBE = 2.
OORORAD = .FALSE.
KSECTORS = 8
ODSV = .FALSE.
ODSH = .FALSE.
ODSL = .FALSE.
IF (LHOOK) CALL DR_HOOK('DEFAULT_SSO',1,ZHOOK_HANDLE)
!
END SUBROUTINE DEFAULT_SSO