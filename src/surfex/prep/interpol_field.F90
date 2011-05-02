!     ##########################
      MODULE MODI_INTERPOL_FIELD
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE INTERPOL_FIELD
!
      SUBROUTINE INTERPOL_FIELD1D(KLUOUT,KCODE,PFIELD,HFIELD,PDEF)
      
!
INTEGER,                 INTENT(IN)   :: KLUOUT   ! output listing logical unit
INTEGER,DIMENSION(:),    INTENT(INOUT):: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:),    INTENT(INOUT):: PFIELD   ! pgd field on grid mesh
CHARACTER(LEN=*),        INTENT(IN)   :: HFIELD   ! name of the field for prints
REAL, OPTIONAL,          INTENT(IN)   :: PDEF     ! default value if not enough data
!
END SUBROUTINE INTERPOL_FIELD1D

      SUBROUTINE INTERPOL_FIELD2D(KLUOUT,KCODE,PFIELD,HFIELD,PDEF)
      
!
INTEGER,                 INTENT(IN)   :: KLUOUT   ! output listing logical unit
INTEGER,DIMENSION(:),    INTENT(INOUT):: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:,:),  INTENT(INOUT):: PFIELD   ! pgd field on grid mesh
CHARACTER(LEN=*),        INTENT(IN)   :: HFIELD   ! name of the field for prints
REAL, OPTIONAL,          INTENT(IN)   :: PDEF     ! default value if not enough data
!
END SUBROUTINE INTERPOL_FIELD2D
END INTERFACE
END MODULE MODI_INTERPOL_FIELD
!
!     ##########################
      MODULE MODI_INTERPOL_FIELD2D
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
!
      SUBROUTINE INTERPOL_FIELD2D(KLUOUT,KCODE,PFIELD,HFIELD,PDEF)
      
!
INTEGER,                 INTENT(IN)   :: KLUOUT   ! output listing logical unit
INTEGER,DIMENSION(:),    INTENT(INOUT):: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:,:),  INTENT(INOUT):: PFIELD   ! pgd field on grid mesh
CHARACTER(LEN=*),        INTENT(IN)   :: HFIELD   ! name of the field for prints
REAL, OPTIONAL,          INTENT(IN)   :: PDEF     ! default value if not enough data
!
END SUBROUTINE INTERPOL_FIELD2D
END INTERFACE
END MODULE MODI_INTERPOL_FIELD2D
!
!     ################################################
      SUBROUTINE INTERPOL_FIELD1D(KLUOUT,KCODE,PFIELD,HFIELD,PDEF)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################################################
!
USE MODI_INTERPOL_FIELD2D
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,                 INTENT(IN)   :: KLUOUT   ! output listing logical unit
INTEGER,DIMENSION(:),    INTENT(INOUT):: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:),    INTENT(INOUT):: PFIELD   ! pgd field on grid mesh
CHARACTER(LEN=*),        INTENT(IN)   :: HFIELD   ! name of the field for prints
REAL, OPTIONAL,          INTENT(IN)   :: PDEF     ! default value if not enough data
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
REAL, DIMENSION(SIZE(PFIELD),1) :: ZFIELD
!
!----------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD1D',0,ZHOOK_HANDLE)
ZFIELD(:,1) = PFIELD(:)
IF (PRESENT(PDEF)) THEN
  CALL INTERPOL_FIELD2D(KLUOUT,KCODE,ZFIELD,HFIELD,PDEF)
ELSE
  CALL INTERPOL_FIELD2D(KLUOUT,KCODE,ZFIELD,HFIELD)
END IF
PFIELD(:)   = ZFIELD(:,1)
!----------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD1D',1,ZHOOK_HANDLE)
END SUBROUTINE INTERPOL_FIELD1D
!
!
!     ################################################
      SUBROUTINE INTERPOL_FIELD2D(KLUOUT,KCODE,PFIELD,HFIELD,PDEF)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################################################
!
!!**** *INTERPOL_FIELD* initializes coordinate system for spline interpolation
!!
!!    PURPOSE
!!    -------
!!
!!    The points are all on only one grid (defined with the coordinates
!!    of all the points). The code to apply for each point is:
!!
!!    KCODE>0 : data point (with field valid for interpolation)
!!    KCODE=-1: point to ignore
!!    KCODE=0 : point to interpolate
!!
!!
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson          Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    01/2004
!!    Modification
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_SURF_PAR, ONLY : XUNDEF
USE MODI_GET_GRID_COORD
USE MODI_INTERPOL_SPLINES
USE MODI_INTERPOL_3PTS
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,               INTENT(IN)     :: KLUOUT   ! output listing
INTEGER,DIMENSION(:),  INTENT(INOUT)  :: KCODE    ! code for each point
                                                  ! >0 point used for interpolation
                                                  !  0 point to interpolate
                                                  ! -1 point not used
                                                  ! -2 point not used
!                                                 ! -3 if spline is no computed
!                                                 ! for this point
REAL,   DIMENSION(:,:),INTENT(INOUT)  :: PFIELD   ! pgd field on grid mesh.
CHARACTER(LEN=*),        INTENT(IN)   :: HFIELD   ! name of the field for prints
REAL, OPTIONAL,          INTENT(IN)   :: PDEF     ! default value if not enough data
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
REAL, DIMENSION(SIZE(PFIELD,2)):: ZFIELD         ! uniform value for field
REAL, DIMENSION(SIZE(KCODE))   :: ZX             ! coordinate used for
REAL, DIMENSION(SIZE(KCODE))   :: ZY             ! splines interpolation
REAL                           :: ZDEF           ! default value for field
!
LOGICAL                        :: GSPLINES       ! flag to use splines
INTEGER                        :: IREP           ! error flag from splines
INTEGER                        :: JL             ! loop counter
!
INTEGER                        :: IS             ! parameter to choose condition
!                                                ! for splines computations
LOGICAL                        :: G3PTS          ! flag to use 3points interpolation
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD2D',0,ZHOOK_HANDLE)
ZDEF = XUNDEF
IF (PRESENT(PDEF)) ZDEF = PDEF
!
!*    1.     Data check
!            ----------
!
IF ( COUNT(KCODE(:)==0) == 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD2D',1,ZHOOK_HANDLE)
  RETURN
ELSEIF ( COUNT(KCODE(:)>0)==2 ) THEN
  ZFIELD(:) = 0.
  DO JL=1,SIZE(KCODE)
    IF (KCODE(JL)>0) ZFIELD(:) = ZFIELD(:) + 0.5 * PFIELD(JL,:)
  END DO 
ELSEIF ( COUNT(KCODE(:)>0)==1 ) THEN
  DO JL=1,SIZE(KCODE)
    IF (KCODE(JL)>0) ZFIELD(:) = PFIELD(JL,:)
  END DO 
ELSEIF ( COUNT(KCODE(:)>0)==0 ) THEN
  IF (ZDEF/=XUNDEF) THEN
    ZFIELD(:) = ZDEF
  ELSE
    WRITE(KLUOUT,*) ' '
    WRITE(KLUOUT,'(A51)') '***************************************************'
    WRITE(KLUOUT,'(A51)') '* PGD does not find enough data for field: ',HFIELD
    WRITE(KLUOUT,'(A2,I1,A48)') '* ',COUNT(KCODE(:)>0),' point(s) is (are) defined                     *'
    WRITE(KLUOUT,'(A51)') '* 1. Check the domain of your input data file     *'
    WRITE(KLUOUT,'(A51)') '* 2. Check the resolution of your input data file *'
    IF (TRIM(ADJUSTL(HFIELD))=='SAND' .OR. TRIM(ADJUSTL(HFIELD))=='CLAY') THEN
       WRITE(KLUOUT,'(A51)') '* Error when trying to interpolate SAND or CLAY   *'
       WRITE(KLUOUT,'(A51)') '* Try with a uniform value in namelist NAM_ISBA   *'
    ENDIF
    WRITE(KLUOUT,'(A51)') '***************************************************'
    WRITE(KLUOUT,*) ' '
    CALL ABOR1_SFX('INTERPOL_FIELD: PGD DOES NOT FIND ENOUGH DATA FOR '//HFIELD)
  END IF
END IF
!
IF ( COUNT(KCODE(:)>0)<3 ) THEN
  DO JL=1,SIZE(KCODE)
    PFIELD(JL,:) = ZFIELD(:)
  END DO
  IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD2D',1,ZHOOK_HANDLE)
  RETURN
END IF
!
!-------------------------------------------------------------------------------
!
!*    2.     Miscellaneous Initializations
!            -----------------------------
!
CALL GET_GRID_COORD(KLUOUT,PX=ZX,PY=ZY)
!
!-------------------------------------------------------------------------------
!
!*    3.     Decision to use spline
!            ----------------------
!
! splines are used if input data points are sparse (less than 1/(IS+1) of all points)
!
IS = 3
!
GSPLINES= ( IS*COUNT(KCODE(:)>0) < COUNT(KCODE(:)==0) )
!-------------------------------------------------------------------------------
!
!*    4.     Interpolation with splines
!            --------------------------
!
IF (GSPLINES) CALL INTERPOL_SPLINES(KLUOUT,KCODE,ZX,ZY,PFIELD,IREP)
!
!-------------------------------------------------------------------------------
!
!*    5.     Interpolation with 3 nearest points
!            -----------------------------------
!
G3PTS = .FALSE.
!
IF (.NOT. GSPLINES) THEN
  G3PTS = .TRUE.
ELSE
  IF ( IREP /= 0 ) G3PTS = .TRUE.
END IF
!
IF (G3PTS) CALL INTERPOL_3PTS(KLUOUT,KCODE,ZX,ZY,PFIELD)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INTERPOL_FIELD2D',1,ZHOOK_HANDLE)
END SUBROUTINE INTERPOL_FIELD2D
