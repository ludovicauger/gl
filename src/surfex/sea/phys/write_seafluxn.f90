!     #######################
      MODULE MODI_WRITE_SEAFLUX_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
INTERFACE
      SUBROUTINE WRITE_SEAFLUX_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
!                                             ! 'ALL' : all fields are written

END SUBROUTINE WRITE_SEAFLUX_n
!
END INTERFACE
END MODULE MODI_WRITE_SEAFLUX_n
!
!     ####################################
      SUBROUTINE WRITE_SEAFLUX_n(HPROGRAM,HWRITE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################################
!
!!****  *WRITE_SEAFLUX_n* - routine to write surface variables in their respective files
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
!!      Modified    06/2007, P.LeMoigne: do not write pgd fields in
!!                                       historical files
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_WRITE_SURF_ATM, ONLY : LNOWRITE_CANOPY, LNOWRITE_COVERS
USE MODI_INIT_IO_SURF_n
USE MODI_WRITESURF_SEAFLUX_CONF_n
USE MODI_WRITESURF_SEAFLUX_n
USE MODI_WRITESURF_PGD_SEAFLUX_n
USE MODI_WRITESURF_SEAFLUX_SBL_n
USE MODI_END_IO_SURF_n
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
!                                             ! 'ALL' : all fields are written
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
!         Initialisation for IO
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SEAFLUX_N',0,ZHOOK_HANDLE)
CALL INIT_IO_SURF_n(HPROGRAM,'SEA   ','SEAFLX','WRITE')
!
!*       1.     Selection of surface scheme
!               ---------------------------
!
IF (HWRITE/='PGD') THEN
   !
   CALL WRITESURF_SEAFLUX_CONF_n(HPROGRAM)
   CALL WRITESURF_SEAFLUX_n(HPROGRAM)
   !
   IF (.NOT.LNOWRITE_CANOPY) CALL WRITESURF_SEAFLUX_SBL_n(HPROGRAM)
   !
ENDIF
!
IF (.NOT.LNOWRITE_COVERS) CALL WRITESURF_PGD_SEAFLUX_n(HPROGRAM,HWRITE)
!
!-------------------------------------------------------------------------------
!
!         End of IO
!
CALL END_IO_SURF_n(HPROGRAM)
!
IF (LHOOK) CALL DR_HOOK('WRITE_SEAFLUX_N',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SEAFLUX_n
