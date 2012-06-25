!     ###########################
      MODULE MODI_GET_SURF_SIZE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################
INTERFACE
      SUBROUTINE GET_SURF_SIZE_n(HTYPE,KL)
!
!
CHARACTER(LEN=*),  INTENT(IN)    :: HTYPE    ! Type of surface
INTEGER,           INTENT(OUT)   :: KL       ! number of points of this surface type
END SUBROUTINE GET_SURF_SIZE_n
!
END INTERFACE
END MODULE MODI_GET_SURF_SIZE_n
!
!     #####################################################
      SUBROUTINE GET_SURF_SIZE_n(HTYPE,KL)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################
!
!!****  *GET_SURF_SIZE_n* - routine to define the masks between all surface 
!!    points and each of the four surface types
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    -------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n, ONLY : XCOVER
!
USE MODI_CONVERT_COVER_FRAC
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=*),  INTENT(IN)    :: HTYPE    ! Type of surface
INTEGER,           INTENT(OUT)   :: KL       ! number of points of this surface type
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZSEA   ! sea cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZNATURE! nature cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZTOWN  ! town cover
REAL, DIMENSION(:),   ALLOCATABLE :: ZWATER ! water cover
!
INTEGER           :: ILU    ! total horizontal size
!-------------------------------------------------------------------------------
!
!*        1.    Fractions
!              ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_SURF_SIZE_N',0,ZHOOK_HANDLE)
ILU = SIZE(XCOVER,1)
!
ALLOCATE(ZSEA   (ILU))
ALLOCATE(ZNATURE(ILU))
ALLOCATE(ZTOWN  (ILU))
ALLOCATE(ZWATER (ILU))
CALL CONVERT_COVER_FRAC(XCOVER,ZSEA,ZNATURE,ZTOWN,ZWATER)
!
SELECT CASE (HTYPE)
  CASE ('FULL')
   KL = ILU
   !
  CASE ('NATURE')
   KL = COUNT(ZNATURE(:) > 0.)
   !
  CASE ('SEA')
   KL = COUNT(ZSEA(:) > 0.)
   !
  CASE ('TOWN')
   KL = COUNT(ZTOWN(:) > 0.)
   !
  CASE ('WATER')
   !       
   KL = COUNT(ZWATER(:) > 0.)
   !
  CASE ('LAND')
   !
   KL = COUNT(ZNATURE(:) + ZTOWN(:) > 0.)
   !
END SELECT
!-------------------------------------------------------------------------------
DEALLOCATE(ZSEA   )
DEALLOCATE(ZNATURE)
DEALLOCATE(ZTOWN  )
DEALLOCATE(ZWATER )
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_SURF_SIZE_N',1,ZHOOK_HANDLE)
END SUBROUTINE GET_SURF_SIZE_n
