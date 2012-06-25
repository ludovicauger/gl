!     ##########################
      MODULE MODI_WRITESURF_TEB_CANOPY_n
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_TEB_CANOPY_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling

END SUBROUTINE WRITESURF_TEB_CANOPY_n
!
END INTERFACE
END MODULE MODI_WRITESURF_TEB_CANOPY_n
!
!     ####################################
      SUBROUTINE WRITESURF_TEB_CANOPY_n(HPROGRAM)
!     ####################################
!
!!****  *WRITE_TEB_n* - writes TEB fields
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
!
!
USE MODD_TEB_n,          ONLY : LCANOPY
USE MODD_TEB_CANOPY_n,   ONLY : NLVL, XZ, XU, XT, XQ, XTKE, XLMO, XP
USE MODD_SURF_PAR       ,ONLY : XUNDEF
USE MODD_DIAG_SURF_ATM_n,ONLY : XRHOA
!
USE MODI_WRITE_SURF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling

!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
CHARACTER(LEN=100):: YCOMMENT       ! Comment string
!
INTEGER :: JLAYER  ! loop counter on layers
INTEGER :: JI      ! loop counter on grid point
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!*       1.     Prognostic fields:
!               -----------------
!
!* flag to define if canopy is computed
!
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_TEB_CANOPY_N:WRITESURF_TEB_CANOPY_N',0,ZHOOK_HANDLE)
YRECFM='TEB_CANOPY'
YCOMMENT='flag to use canopy levels'
CALL WRITE_SURF(HPROGRAM,YRECFM,LCANOPY,IRESP,HCOMMENT=YCOMMENT)
!
IF (.NOT. LCANOPY .AND. LHOOK) CALL DR_HOOK('MODI_WRITESURF_TEB_CANOPY_N:WRITESURF_TEB_CANOPY_N',1,ZHOOK_HANDLE)
IF (.NOT. LCANOPY) RETURN
!
!
!* number of levels
!
YRECFM='TEB_CAN_LVL'
YCOMMENT='number of canopy levels'
CALL WRITE_SURF(HPROGRAM,YRECFM,NLVL,IRESP,HCOMMENT=YCOMMENT)
!
!* altitudes
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_Z',JLAYER,'     '
  YCOMMENT='altitudes of canopy levels (m)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XZ(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* wind in canopy
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_U',JLAYER,'     '
  YCOMMENT='wind at canopy levels (m/s)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XU(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* temperature in canopy
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_T',JLAYER,'     '
  YCOMMENT='temperature at canopy levels (K)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XT(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* humidity in canopy
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_Q',JLAYER,'     '
  YCOMMENT='humidity at canopy levels (kg/m3)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XQ(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* Tke in canopy
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_E',JLAYER,'     '
  YCOMMENT='Tke at canopy levels (m2/s2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XTKE(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* Monin-Obhukov length
!
YRECFM='TEB_CAN_LMO     '
CALL WRITE_SURF(HPROGRAM,YRECFM,XLMO(:),IRESP,HCOMMENT=YCOMMENT)
!
!* Air pressure in canopy
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A5)') 'TEB_CAN_P',JLAYER,'     '
  YCOMMENT='Pressure at canopy levels (Pa)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XP(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_TEB_CANOPY_N:WRITESURF_TEB_CANOPY_N',1,ZHOOK_HANDLE)
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITESURF_TEB_CANOPY_n
