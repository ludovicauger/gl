!     ##########################
      MODULE MODI_WRITESURF_WATFLUX_SBL_n
!     ##########################
INTERFACE
      SUBROUTINE WRITESURF_WATFLUX_SBL_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! program calling

END SUBROUTINE WRITESURF_WATFLUX_SBL_n
!
END INTERFACE
END MODULE MODI_WRITESURF_WATFLUX_SBL_n
!
!     ####################################
      SUBROUTINE WRITESURF_WATFLUX_SBL_n(HPROGRAM)
!     ####################################
!
!!****  *WRITE_WATFLUX_n* - writes WATFLUX fields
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
USE MODD_WATFLUX_n,          ONLY : LSBL
USE MODD_WATFLUX_SBL_n,   ONLY : NLVL, XZ, XU, XT, XQ, XTKE, XLMO, XP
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!*       1.     Prognostic fields:
!               -----------------
!
!* flag to define if SBL is computed
!
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_WATFLUX_SBL_N:WRITESURF_WATFLUX_SBL_N',0,ZHOOK_HANDLE)
YRECFM='WAT_SBL'
YCOMMENT='flag to use SBL levels'
CALL WRITE_SURF(HPROGRAM,YRECFM,LSBL,IRESP,HCOMMENT=YCOMMENT)
!
IF (.NOT. LSBL .AND. LHOOK) CALL DR_HOOK('MODI_WRITESURF_WATFLUX_SBL_N:WRITESURF_WATFLUX_SBL_N',1,ZHOOK_HANDLE)
IF (.NOT. LSBL) RETURN
!
!* number of levels
!
YRECFM='WAT_SBL_LVL'
YCOMMENT='number of SBL levels'
CALL WRITE_SURF(HPROGRAM,YRECFM,NLVL,IRESP,HCOMMENT=YCOMMENT)
!
!* altitudes
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_Z',JLAYER,'    '
  YCOMMENT='altitudes of SBL levels (m)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XZ(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* wind in SBL
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_U',JLAYER,'    '
  YCOMMENT='wind at SBL levels (m/s)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XU(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* temperature in SBL
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_T',JLAYER,'    '
  YCOMMENT='temperature at SBL levels (K)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XT(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* humidity in SBL
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_Q',JLAYER,'    '
  YCOMMENT='humidity at SBL levels (kg/m3)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XQ(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* Tke in SBL
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_E',JLAYER,'    '
  YCOMMENT='Tke at SBL levels (m2/s2)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XTKE(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
!
!* Monin-Obhukov length
!
YRECFM='WAT_SBL_LMO     '
CALL WRITE_SURF(HPROGRAM,YRECFM,XLMO(:),IRESP,HCOMMENT=YCOMMENT)
!
!* Air pressure in SBL
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'WAT_SBL_P',JLAYER,'    '
  YCOMMENT='Pressure at SBL levels (Pa)'
  CALL WRITE_SURF(HPROGRAM,YRECFM,XP(:,JLAYER),IRESP,HCOMMENT=YCOMMENT)
END DO
IF (LHOOK) CALL DR_HOOK('MODI_WRITESURF_WATFLUX_SBL_N:WRITESURF_WATFLUX_SBL_N',1,ZHOOK_HANDLE)
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE WRITESURF_WATFLUX_SBL_n
