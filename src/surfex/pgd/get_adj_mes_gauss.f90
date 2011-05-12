!     ##########################
      MODULE MODI_GET_ADJ_MES_GAUSS
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################
INTERFACE
!
      SUBROUTINE GET_ADJ_MES_GAUSS(KGRID_PAR,KL,PGRID_PAR,KLEFT,KRIGHT,KTOP,KBOTTOM)
      
!
INTEGER,                         INTENT(IN)    :: KGRID_PAR ! size of PGRID_PAR
INTEGER,                         INTENT(IN)    :: KL        ! number of points
REAL,    DIMENSION(KGRID_PAR),   INTENT(IN)    :: PGRID_PAR ! grid parameters
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KLEFT     ! left   mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KRIGHT    ! right  mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KTOP      ! top    mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KBOTTOM   ! bottom mesh index
!
END SUBROUTINE GET_ADJ_MES_GAUSS
END INTERFACE
END MODULE MODI_GET_ADJ_MES_GAUSS
!
!
!     ##############################################################
      SUBROUTINE GET_ADJ_MES_GAUSS(KGRID_PAR,KL,PGRID_PAR,KLEFT,KRIGHT,KTOP,KBOTTOM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################################
!
!!**** *GET_ADJACENT_MESHES_GAUSS* get the near grid mesh indices
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson         Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    03/2004
!!
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODE_GRIDTYPE_GAUSS
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
INTEGER,                         INTENT(IN)    :: KGRID_PAR ! size of PGRID_PAR
INTEGER,                         INTENT(IN)    :: KL        ! number of points
REAL,    DIMENSION(KGRID_PAR),   INTENT(IN)    :: PGRID_PAR ! grid parameters
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KLEFT     ! left   mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KRIGHT    ! right  mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KTOP      ! top    mesh index
INTEGER, DIMENSION(KL),          INTENT(OUT)   :: KBOTTOM   ! bottom mesh index
!
!*    0.2    Declaration of other local variables
!            ------------------------------------
!
INTEGER :: INLATI   ! number of pseudo-latitudes
REAL    :: ZLAPO    ! latitude of the rotated pole (deg)
REAL    :: ZLOPO    ! logitude of the rotated pole (deg)
REAL    :: ZCODIL   ! stretching factor
INTEGER, DIMENSION(:),ALLOCATABLE :: INLOPA ! number of pseudo-longitudes
!                                           ! on each pseudo-latitude circle
!                                           ! on pseudo-northern hemisphere
!                                           ! (starting from the rotated pole)
!
INTEGER :: JLAT, JLON, IL, JL
!
!----------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GET_ADJ_MES_GAUSS',0,ZHOOK_HANDLE)
CALL GET_GRIDTYPE_GAUSS(PGRID_PAR,INLATI,ZLAPO,ZLOPO,ZCODIL)
!
ALLOCATE(INLOPA(INLATI))
!
CALL GET_GRIDTYPE_GAUSS(PGRID_PAR,INLATI,ZLAPO,ZLOPO,ZCODIL,INLOPA)
!
KLEFT  (:) = 0
KRIGHT (:) = 0
KTOP   (:) = 0
KBOTTOM(:) = 0
!
IL=0
DO JLAT=1,INLATI
   DO JLON=1,INLOPA(JLAT)
      IL=IL+1
   ENDDO
ENDDO
!
JL = 0.0
IF (IL==KL) THEN
  DO JLAT=1,INLATI
    DO JLON=1,INLOPA(JLAT)
      JL = JL + 1
      IF (JLON>1            ) KLEFT  (JL) = JL-1
      IF (JLON<INLOPA(JLAT) ) KRIGHT (JL) = JL+1
      IF (JLAT>1            ) KBOTTOM(JL) = JL-INLOPA(JLAT-1)
      IF (JLAT<INLATI       ) KTOP   (JL) = JL+INLOPA(JLAT)
      IF (JLON==1           ) KLEFT  (JL) = JL+INLOPA(JLAT)-1
      IF (JLON==INLOPA(JLAT)) KRIGHT (JL) = JL-INLOPA(JLAT)+1
    END DO
  END DO
END IF
!
DEALLOCATE(INLOPA)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('GET_ADJ_MES_GAUSS',1,ZHOOK_HANDLE)
END SUBROUTINE GET_ADJ_MES_GAUSS
