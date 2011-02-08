!######spl
MODULE MODI_READ_NAM_GRID_TRIP
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!################
!
!
INTERFACE
!
!
      SUBROUTINE READ_NAM_GRID_TRIP (HPROGRAM,PGRID_TRIP)
!
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)    :: HPROGRAM   ! calling program
REAL, DIMENSION(:), INTENT(OUT)   :: PGRID_TRIP ! parameters defining the grid
!
END SUBROUTINE READ_NAM_GRID_TRIP
!
!
END INTERFACE
!
!
END MODULE MODI_READ_NAM_GRID_TRIP

!#################################################
SUBROUTINE READ_NAM_GRID_TRIP(HPROGRAM,PGRID_TRIP)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#################################################
!
!!****  *READ_NAM_GRID_TRIP* - routine to read in namelist the TRIP horizontal grid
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
USE MODE_POS_SURF
!
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_GET_LUOUT
!
USE MODE_GRID_TRIP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
CHARACTER(LEN=6),   INTENT(IN)    :: HPROGRAM   ! calling program
REAL, DIMENSION(:), INTENT(OUT)   :: PGRID_TRIP ! parameters defining the grid
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: ILUOUT ! output listing logical unit
INTEGER :: ILUNAM ! namelist file  logical unit
LOGICAL :: GFOUND
!
!
!*       0.3   Declarations of namelist
!              ------------------------
!
REAL    :: TLONMIN  ! minimum longitude (degrees)
REAL    :: TLONMAX  ! maximum longitude (degrees)
REAL    :: TLATMIN  ! minimum latitude  (degrees)
REAL    :: TLATMAX  ! maximum latitude  (degrees)
REAL    :: TRES     ! 1° or 0.5° resolution
!
INTEGER :: ILON,ILAT
!
NAMELIST/NAM_GRID_TRIP/TLONMIN, TLONMAX, TLATMIN, TLATMAX, TRES
!
!------------------------------------------------------------------------------
!
!*       1.    opening of namelist
! 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_NAM_GRID_TRIP',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL OPEN_NAMELIST(HPROGRAM,'TRIP  ',ILUNAM)
!
!---------------------------------------------------------------------------
!
!*       2.    Reading of projection parameters
!              --------------------------------
!
CALL POSNAM(ILUNAM,'NAM_GRID_TRIP',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_GRID_TRIP)
!
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
IF(TRES/=0.5.AND.TRES/=1.0)THEN
  WRITE(ILUOUT,*)'Error : The resolution of the TRIP grid must be 1° or 0.5°'
  WRITE(ILUOUT,*)'        In NAM_GRID_TRIP, TRES should be 0.5 or 1.'
  STOP
ENDIF
!
!---------------------------------------------------------------------------
!
!*       3.    Number of lattitude and longitude
!
ILON = INT((TLONMAX-TLONMIN)/TRES)
ILAT = INT((TLATMAX-TLATMIN)/TRES)
!
!---------------------------------------------------------------------------
!
!*       4.    All this information stored into PGRID_TRIP
!              -------------------------------------------
!
CALL PUT_GRID_TRIP(PGRID_TRIP,TLONMIN,TLONMAX,TLATMIN,TLATMAX,TRES,ILON,ILAT)
!
!---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_NAM_GRID_TRIP',1,ZHOOK_HANDLE)
END SUBROUTINE READ_NAM_GRID_TRIP
