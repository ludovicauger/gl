!     #########################################
      SUBROUTINE CANOPY_GRID_UPDATE(KI,KLVL,PH,PZFORC,PZ,PZF,PDZ,PDZF)
!     #########################################
!
!!****  *CANOPY_GRID_UPDATE* - set the upper levels at and just below forcing level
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
!!      Original    07/2006 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,                  INTENT(IN)    :: KI        ! number of horizontal points
INTEGER,                  INTENT(IN)    :: KLVL      ! number of levels in canopy
REAL, DIMENSION(KI),      INTENT(IN)    :: PH        ! maximum canopy height                 (m)
REAL, DIMENSION(KI),      INTENT(IN)    :: PZFORC    ! height of wind forcing                (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PZ        ! heights of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PZF       ! heights of bottom of canopy levels    (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PDZ       ! depth   of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PDZF      ! depth between canopy levels           (m)
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: IL                     ! latest level below forcing height
INTEGER :: ICOUNT                 ! number of layers above forcing height, these must be changed
INTEGER :: JLAYER                 ! loop counter on layers
INTEGER :: JI                     ! loop counter on points
REAL    :: ZZTOP                  ! altitude of top of the grid of the initial level
!                                 ! just below forcing height
REAL    :: ZDZ                    ! difference of height between new levels
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('CANOPY_GRID_UPDATE',0,ZHOOK_HANDLE)
IF(ALL(PZ(:,KLVL)==PZFORC(:)) .AND. LHOOK) CALL DR_HOOK('CANOPY_GRID_UPDATE',1,ZHOOK_HANDLE)
IF(ALL(PZ(:,KLVL)==PZFORC(:))) RETURN
!
!-------------------------------------------------------------------------------
!
!*    1.  set upper level to forcing height
!         ---------------------------------
!
PZ(:,KLVL) = PZFORC(:)
!
!*    2.  all canopy levels remaining above forcing height are relocated below
!         --------------------------------------------------------------------
!
DO JI=1,KI
  ! determination of latest level below forcing height
  IL = COUNT( PZ(JI,:KLVL-1) < PZFORC(JI))
  !
  DO
    IF (IL==0) THEN
      ZZTOP=0.
      EXIT
    END IF
    !
    !* determination grid top of this level
    ZZTOP = PZF(JI,IL+1)
    !* if level is high enough, OK
    IF (PZFORC(JI)>ZZTOP+0.25*PDZ(JI,IL)) EXIT
    !* otherwise, goes one level below
    IL = IL-1
  END DO
  ICOUNT = KLVL-IL-1
  ZDZ = 2. * (PZ(JI,KLVL)-ZZTOP) / (2*ICOUNT+1)
  DO JLAYER=1,ICOUNT
    PZ(JI,JLAYER+IL) = ZZTOP + (JLAYER-0.5)*ZDZ
  END DO
END DO
!
!*    3.  New grid characteristics
!         ------------------------
!
CALL CANOPY_GRID(KI,KLVL,PZ,PZF,PDZ,PDZF)
!
!
!*    5.  at least one canopy level in addition to forcing level must be above canopy top
!         -------------------------------------------------------------------------------
!
DO JI=1,KI
  !
  !* tests if the level below forcing height is high enough above canopy
  IF(PZF(JI,KLVL-1) < PH(JI) ) THEN
    !
    !* sets bottom of grid box that is below the forcing level one at canopy height
    !
    PZF(JI,KLVL-1) = PH(JI)
    !
    !* rebuilds vertical grid from the bottom of each grid
    !
    PZ(JI,KLVL-2) = 0.5*(PZF(JI,KLVL-2) + PZF(JI,KLVL-1))
    PZ(JI,KLVL-1) = (2.*PZF(JI,KLVL-1) + PZ (JI,KLVL)) /3.
  END IF
END DO
!
!*    6.  Final grid characteristics
!         --------------------------
!
CALL CANOPY_GRID(KI,KLVL,PZ,PZF,PDZ,PDZF)
IF (LHOOK) CALL DR_HOOK('CANOPY_GRID_UPDATE',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
END SUBROUTINE CANOPY_GRID_UPDATE
