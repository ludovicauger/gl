!#######################################################
SUBROUTINE READ_TOPO_SGH(HPROGRAM,KI,PTI_MIN,PTI_MAX,PTI_MOY,PTI_STD,PTI_SKEW)
!#######################################################
!
!!****  *READ_TOPO_SGH* - routine to read the topo_index in PARAMS.nc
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
!!	B. Decharme   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    05/2008 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODI_GET_LUOUT
USE MODI_READ_SURF
USE MODI_PACK_SAME_RANK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM ! program calling TRIP
!
INTEGER,            INTENT(IN)  :: KI
!
REAL, DIMENSION(KI), INTENT(OUT) :: PTI_MIN
REAL, DIMENSION(KI), INTENT(OUT) :: PTI_MAX
REAL, DIMENSION(KI), INTENT(OUT) :: PTI_MOY
REAL, DIMENSION(KI), INTENT(OUT) :: PTI_STD
REAL, DIMENSION(KI), INTENT(OUT) :: PTI_SKEW
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:), ALLOCATABLE :: ZTI_MIN, ZTI_MAX, ZTI_MOY, ZTI_STD, ZTI_SKEW
!
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASK
!
INTEGER           :: ILUOUT, IFULL, IRET         ! logical unit of output file
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!* get output listing file logical unit
!
IF (LHOOK) CALL DR_HOOK('READ_TOPO_SGH',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
!* read data
!
ALLOCATE(IMASK(KI))
IFULL=0
CALL GET_SURF_MASK_n('NATURE',KI,IMASK,IFULL,ILUOUT)
!
ALLOCATE(ZTI_MIN (IFULL))
ALLOCATE(ZTI_MAX (IFULL))
ALLOCATE(ZTI_MOY (IFULL))
ALLOCATE(ZTI_STD (IFULL))
ALLOCATE(ZTI_SKEW(IFULL))
!
ZTI_MIN  = XUNDEF
ZTI_MAX  = XUNDEF
ZTI_MOY  = XUNDEF
ZTI_STD  = XUNDEF
ZTI_SKEW = XUNDEF
!
CALL READ_SURF('OFFLIN','TI_MIN' ,ZTI_MIN ,IRET) 
CALL READ_SURF('OFFLIN','TI_MAX' ,ZTI_MAX ,IRET) 
CALL READ_SURF('OFFLIN','TI_MEAN',ZTI_MOY ,IRET) 
CALL READ_SURF('OFFLIN','TI_STD' ,ZTI_STD ,IRET) 
CALL READ_SURF('OFFLIN','TI_SKEW',ZTI_SKEW,IRET) 
!
CALL PACK_SAME_RANK(IMASK,ZTI_MIN,PTI_MIN)
CALL PACK_SAME_RANK(IMASK,ZTI_MAX,PTI_MAX)
CALL PACK_SAME_RANK(IMASK,ZTI_MOY,PTI_MOY)
CALL PACK_SAME_RANK(IMASK,ZTI_STD,PTI_STD)
CALL PACK_SAME_RANK(IMASK,ZTI_SKEW,PTI_SKEW)
!
DEALLOCATE(IMASK)
DEALLOCATE(ZTI_MIN )
DEALLOCATE(ZTI_MAX )
DEALLOCATE(ZTI_MOY )
DEALLOCATE(ZTI_STD )
DEALLOCATE(ZTI_SKEW)
IF (LHOOK) CALL DR_HOOK('READ_TOPO_SGH',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_TOPO_SGH
