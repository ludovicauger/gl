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
USE YOMMP    , ONLY : MYPROC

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

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_BCAST',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!*  1. Check the task number

IF ( KIOMASTER > NPROC ) THEN
  IIOTASK = MOD(KIOMASTER,NPROC) + 1 
  WRITE (NULOUT,*) 'ATLAS_BCAST: KIOMASTER > NPROC: automaticaly changed to ', IIOTASK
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

  WRITE(NULOUT,*) 'MPL_BROADCAST, ATLAS: ', CDNAME, ' MASTER IS: ', IIOTASK
  ITAG = 5563_jpim
  CALL MPL_BROADCAST(GRID_ATLAS%atlas(:,:),KROOT=IIOTASK,KTAG=ITAG,&
    & CDSTRING='ATLAS_BCAST_DATA')

  LLGRID = (GRID_ATLAS%d_lat > 0._JPRB .AND. GRID_ATLAS%d_lon > 0._JPRB)

  IF (LLGRID) THEN

    IF ( IIOTASK /= MYPROC ) THEN
      ALLOCATE(GRID_ATLAS%index(GRID_ATLAS%n_lat,GRID_ATLAS%n_lon))
    ENDIF

    WRITE(NULOUT,*) 'MPL_BROADCAST,  GRID: ', CDNAME, ' MASTER IS: ', IIOTASK
    ITAG = 5564_jpim
    CALL MPL_BROADCAST(GRID_ATLAS%index(:,:),KROOT=IIOTASK,KTAG=ITAG,&
      & CDSTRING='ATLAS_BCAST_INDEX')

  ENDIF

ENDIF

! PRINT *,"ATLAS CHARACTERISTICS"
! PRINT *,"n_cols,nrows", GRID_ATLAS%n_cols, GRID_ATLAS%n_rows
! PRINT *,"f_lat,f_lon",  GRID_ATLAS%f_lat,  GRID_ATLAS%f_lon
! PRINT *,"d_lat,d_lon",  GRID_ATLAS%d_lat,  GRID_ATLAS%d_lon
! PRINT *,"n_lat,n_lon",  GRID_ATLAS%n_lat,  GRID_ATLAS%n_lon
! PRINT *,"atlas",        ASSOCIATED(GRID_ATLAS%atlas), SIZE(GRID_ATLAS%atlas)
! PRINT *,"index",        ASSOCIATED(GRID_ATLAS%index), SIZE(GRID_ATLAS%index)

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_BCAST',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_BCAST
