!     ##########################
      MODULE MODI_READ_SEAFLUX_SBL_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
      SUBROUTINE READ_SEAFLUX_SBL_n(HPROGRAM)
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
END SUBROUTINE READ_SEAFLUX_SBL_n
!
END INTERFACE
END MODULE MODI_READ_SEAFLUX_SBL_n
!
!     #########################################
      SUBROUTINE READ_SEAFLUX_SBL_n(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################################
!
!!****  *READ_SEAFLUX_SBL_n* - reads SEAFLUX fields
!!                        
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
USE MODD_SEAFLUX_n,       ONLY : LSBL
USE MODD_SEAFLUX_SBL_n,   ONLY : NLVL, XZ, XU, XT, XQ, XTKE, XLMO, XDZ, XZF, XDZF, XP
!
USE MODI_READ_SURF
!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),  INTENT(IN)  :: HPROGRAM ! calling program
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: ILU          ! 1D physical dimension
!
INTEGER           :: IRESP          ! Error code after redding
!
CHARACTER(LEN=16) :: YRECFM         ! Name of the article to be read
!
INTEGER :: JLAYER  ! loop counter on layers
!
!-------------------------------------------------------------------------------
!
!* 1D physical dimension
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SEAFLUX_SBL_N',0,ZHOOK_HANDLE)
CALL GET_TYPE_DIM_n('SEA   ',ILU)
!
!
!* flag to use or not SBL levels
!
YRECFM='SEA_SBL'
CALL READ_SURF(HPROGRAM,YRECFM,LSBL,IRESP)
!
IF (.NOT. LSBL)  THEN 
  IF (LHOOK) CALL DR_HOOK('READ_SEAFLUX_SBL_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!* number of vertical levels
!
YRECFM='SEA_SBL_LVL'
CALL READ_SURF(HPROGRAM,YRECFM,NLVL,IRESP)
!
!*       2.     Prognostic fields:
!               -----------------
!
!* altitudes
!
ALLOCATE(XZ(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_Z',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XZ(:,JLAYER),IRESP)
END DO
!
!* wind in SBL
!
ALLOCATE(XU(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_U',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XU(:,JLAYER),IRESP)
END DO
!
!* theta in SBL
!
ALLOCATE(XT(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_T',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XT(:,JLAYER),IRESP)
END DO
!
!* humidity in SBL
!
ALLOCATE(XQ(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_Q',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XQ(:,JLAYER),IRESP)
END DO
!
!* Tke in SBL
!
ALLOCATE(XTKE(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_E',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XTKE(:,JLAYER),IRESP)
END DO
!
!* Monin-Obhukov length
!
ALLOCATE(XLMO(ILU))
!
YRECFM='SEA_SBL_LMO     '
CALL READ_SURF(HPROGRAM,YRECFM,XLMO(:),IRESP)
!
!
!* Grid characteristics
!
!
!  --------------------------------- XZ(k+1)                     XDZ(k+1)
!                                                                           ^
!                                                                           |
!                                                                           |
!  - - - - - - - - - - - - - - - - - XZf(k+1)                               | XDZf(k+1)
!                                                              ^            |
!                                                              |            |
!  --------------------------------- XZ(k), XU, XT, XQ, XTKE   | XDZ(k)     V
!                                                              |            ^
!  - - - - - - - - - - - - - - - - - XZf(k)                    V            | XDZf(k)
!  --------------------------------- XZ(k-1)                     XDZ(k-1)   V
!  - - - - - - - - - - - - - - - - - XZf(k-1)
!
ALLOCATE(XDZ (ILU,NLVL))
ALLOCATE(XZF (ILU,NLVL))
ALLOCATE(XDZF(ILU,NLVL))
CALL CANOPY_GRID(ILU,NLVL,XZ,XZF,XDZ,XDZF)
!
!
!* Pressure
!
ALLOCATE(XP(ILU,NLVL))
!
DO JLAYER=1,NLVL
  WRITE(YRECFM,'(A9,I2.2,A4)') 'SEA_SBL_P',JLAYER,'    '
  CALL READ_SURF(HPROGRAM,YRECFM,XP(:,JLAYER),IRESP)
END DO
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SEAFLUX_SBL_N',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SEAFLUX_SBL_n
