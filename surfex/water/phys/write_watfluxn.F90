!     #######################
      MODULE MODI_WRITE_WATFLUX_n
!     #######################
INTERFACE
      SUBROUTINE WRITE_WATFLUX_n(HPROGRAM,HWRITE)
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
!                                             ! 'ALL' : all fields are written

END SUBROUTINE WRITE_WATFLUX_n
!
END INTERFACE
END MODULE MODI_WRITE_WATFLUX_n
!
!     ####################################
      SUBROUTINE WRITE_WATFLUX_n(HPROGRAM,HWRITE)
!     ####################################
!
!!****  *WRITE_WATFLUX_n* - routine to write surface variables in their respective files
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
USE MODD_DIAG_SURF_ATM_n, ONLY:   LSELECT
USE MODI_INIT_IO_SURF_n
USE MODI_WRITESURF_WATFLUX_n
USE MODI_WRITESURF_PGD_WATFLUX_n
USE MODI_WRITESURF_WATFLUX_CONF_n
USE MODI_WRITESURF_WATFLUX_SBL_n
USE MODI_END_IO_SURF_n
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=3),    INTENT(IN)  :: HWRITE    ! 'PGD' : only physiographic fields are written
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!                                             ! 'ALL' : all fields are written
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_WATFLUX_N:WRITE_WATFLUX_N',0,ZHOOK_HANDLE)
CALL INIT_IO_SURF_n(HPROGRAM,'WATER ','WATFLX','WRITE')
!
!*       1.     Selection of surface scheme
!               ---------------------------
!
IF (HWRITE/='PGD') THEN
   !
   CALL WRITESURF_WATFLUX_CONF_n(HPROGRAM)
   CALL WRITESURF_WATFLUX_n(HPROGRAM)
   !
   IF ((.NOT.LNOWRITE_CANOPY).OR.LSELECT) CALL WRITESURF_WATFLUX_SBL_n(HPROGRAM)
   !
ENDIF
!
IF ((.NOT.LNOWRITE_COVERS).OR.LSELECT) CALL WRITESURF_PGD_WATFLUX_n(HPROGRAM,HWRITE)
!
!-------------------------------------------------------------------------------
!
!         End of IO
!
CALL END_IO_SURF_n(HPROGRAM)
IF (LHOOK) CALL DR_HOOK('MODI_WRITE_WATFLUX_N:WRITE_WATFLUX_N',1,ZHOOK_HANDLE)
!
END SUBROUTINE WRITE_WATFLUX_n
