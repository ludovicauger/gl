SUBROUTINE ATLAS_BCAST(CDNAME,KIOMASTER,GRID_ATLAS)
! Purpose :
! -------
!   *ATLAS_BCAST* : Broadcast an emissivity atlas to all the tasks

! Interface :
! ---------
!   *CALL* ATLAS_BCAST(CDNAME,KIOMASTER,GRID_ATLAS)

! Input :
! -----
!   CDNAME    : Atlas name (used for in outputs)
!   KIOMASTER : Task that have read the atlas
!   GRID_ATLAS: Grid description

! Output :
! ------
!   GRID_ATLAS: Grid description

! Externals :
! ---------
!   MPL_BROADCAST

! Method :
! ------

! Reference :
! ---------
!   None.

! Author :
! ------
!   31-Jul-2002 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMEMIS  , ONLY : ATLAS_GRIDDEF
!INTF_OFF
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE MPL_MODULE
USE YOMCT0   , ONLY : NPROC
USE YOMMP0   , ONLY : MYPROC

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN)   :: CDNAME
INTEGER(KIND=JPIM), INTENT(IN) :: KIOMASTER

TYPE(ATLAS_GRIDDEF), INTENT(INOUT),OPTIONAL :: GRID_ATLAS
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)     :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)  :: IIOTASK
INTEGER(KIND=JPIM)  :: ITAG
LOGICAL             :: LLGRID = .FALSE.

! ----------------------------------------------------------------------------

#include "atlas_print_info.intfb.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_BCAST',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!*  1. Check the task number

IF ( KIOMASTER > NPROC ) THEN
  IIOTASK = MOD(KIOMASTER,NPROC) + 1 
  WRITE (NULOUT,'("ATLAS_BCAST: KIOMASTER > NPROC: automaticaly changed to ",I4)') &
    & IIOTASK
ELSE
  IIOTASK = KIOMASTER
ENDIF

!*  2. Broadcast the arrays

ITAG = 5555_jpim
CALL MPL_BROADCAST(GRID_ATLAS%n_rows,KROOT=IIOTASK,KTAG=ITAG,&
  & CDSTRING='ATLAS_BCAST_NROWS')
ITAG = 5556_jpim
CALL MPL_BROADCAST(GRID_ATLAS%n_cols,KROOT=IIOTASK,KTAG=ITAG,&
  & CDSTRING='ATLAS_BCAST_NCOLS')

IF (GRID_ATLAS%n_rows > 0_JPIM) THEN

  ITAG = 5557_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%f_lat,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_FLAT')
  ITAG = 5558_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%f_lon,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_FLON')

  ITAG = 5559_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%d_lat,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_DLAT')
  ITAG = 5560_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%d_lon,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_DLON')

  ITAG = 5561_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%n_lat,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_NLAT')
  ITAG = 5562_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%n_lon,KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_NLON')

  IF ( IIOTASK /= MYPROC ) THEN
    ALLOCATE(GRID_ATLAS%atlas(GRID_ATLAS%n_cols,GRID_ATLAS%n_rows))
  ENDIF

  ITAG = 5563_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%atlas(:,:),KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_DATA')

  LLGRID = (GRID_ATLAS%d_lat > 0._JPRB)

  IF (LLGRID) THEN

    IF ( IIOTASK /= MYPROC ) THEN
      ALLOCATE(GRID_ATLAS%index(GRID_ATLAS%n_lat,GRID_ATLAS%n_lon))
    ENDIF

    ITAG = 5564_jpim
    CALL MPL_BROADCAST(GRID_ATLAS%index(:,:),KROOT=IIOTASK,KTAG=ITAG,&
      & CDSTRING='ATLAS_BCAST_INDEX')

  ENDIF

ENDIF

CALL ATLAS_PRINT_INFO(CDNAME,IIOTASK,GRID_ATLAS)

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_BCAST',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_BCAST
