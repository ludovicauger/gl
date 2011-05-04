!      ######################
MODULE MODI_DEFAULT_SCHEMES
!      ######################
!
INTERFACE

      SUBROUTINE DEFAULT_SCHEMES(HPROGRAM,HNATURE,HSEA,HTOWN,HWATER)

CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling READ_PGD
CHARACTER(LEN=6),  INTENT(OUT) :: HNATURE  ! scheme for natural surfaces
CHARACTER(LEN=6),  INTENT(OUT) :: HSEA     ! scheme for sea
CHARACTER(LEN=6),  INTENT(OUT) :: HTOWN    ! scheme for towns
CHARACTER(LEN=6),  INTENT(OUT) :: HWATER   ! scheme for inland water

END SUBROUTINE DEFAULT_SCHEMES

END INTERFACE

END MODULE MODI_DEFAULT_SCHEMES
!
!     ######################################
      SUBROUTINE DEFAULT_SCHEMES(HPROGRAM,HNATURE,HSEA,HTOWN,HWATER)
!     ######################################
!!
!!    PURPOSE
!!    -------
!!   initializes the surface SCHEMES.
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson                   Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     13/10/03
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of dummy arguments
!            ------------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling READ_PGD
CHARACTER(LEN=6),  INTENT(OUT) :: HNATURE  ! scheme for natural surfaces
CHARACTER(LEN=6),  INTENT(OUT) :: HSEA     ! scheme for sea
CHARACTER(LEN=6),  INTENT(OUT) :: HTOWN    ! scheme for towns
CHARACTER(LEN=6),  INTENT(OUT) :: HWATER   ! scheme for inland water
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_SCHEMES:DEFAULT_SCHEMES',0,ZHOOK_HANDLE)
IF (HPROGRAM=='MESONH') THEN
  CALL DEFAULT_SCHEMES_MNH(HNATURE,HSEA,HTOWN,HWATER)
ELSE
  HNATURE = 'ISBA  '
  HSEA    = 'SEAFLX'
  HTOWN   = 'TEB   '
  HWATER  = 'WATFLX'
END IF
IF (LHOOK) CALL DR_HOOK('MODI_DEFAULT_SCHEMES:DEFAULT_SCHEMES',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_SCHEMES
