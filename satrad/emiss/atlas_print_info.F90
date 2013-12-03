SUBROUTINE ATLAS_PRINT_INFO(CDFILE,KIOMASTER,GRID_ATLAS)
! Purpose :
! -------
!   *ATLAS_PRINT_INFO* : Print atlas characteristics

! Interface :
! ---------
!   *CALL* ATLAS_READ(CDFILE,KIOMASTER,GRID_ATLAS)

! Input :
! -----
!   CDFILE    : Name of the atlas file
!   KIOMASTER : Number of the MPI task that have read the file
!   GRID_ATLAS: Grid description

! Output :
! ------
!   None.

! Externals :
! ---------
!   None.

! Method :
! ------
!   N/A

! Reference :
! ---------
!   None.

! Author :
! ------
!   05-Mar-2013 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMEMIS  , ONLY : ATLAS_GRIDDEF
!INTF_OFF
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE

CHARACTER(LEN=*), INTENT(IN)    :: CDFILE
INTEGER(KIND=JPIM), INTENT(IN)  :: KIOMASTER
TYPE(ATLAS_GRIDDEF), INTENT(IN) :: GRID_ATLAS
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_PRINT_INFO',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

WRITE(NULOUT,'("ATLAS: ",A," Read in by task num. ",I4)') TRIM(CDFILE), KIOMASTER
WRITE(NULOUT,'("  Atlas: Nrows=",I8," Ncols=",I8," Associated: ",L1)') &
  &  GRID_ATLAS%n_rows, GRID_ATLAS%n_cols, ASSOCIATED(GRID_ATLAS%atlas)
WRITE(NULOUT,'("  Grid : Dlon =",F8.3," Dlat =",F8.3," Associated: ",L1)') &
  &  GRID_ATLAS%d_lon, GRID_ATLAS%d_lat, ASSOCIATED(GRID_ATLAS%index)
! Grid index properties
IF (GRID_ATLAS%d_lat > 0) THEN
  IF (GRID_ATLAS%d_lon > 0) THEN
    WRITE(NULOUT,'("  Grid : ",A)') &
      & 'Full lat/lon index generated.'
  ELSE
    WRITE(NULOUT,'("  Grid : ",A)') &
      & 'Partial lattitude index generated.'
  ENDIF
  IF (GRID_ATLAS%f_lon_0 < -900 .AND. GRID_ATLAS%f_lat_0 < -900) THEN
    WRITE(NULOUT,'("  GSize: ",A)') &
      & 'Grid Properties auto-generated.'
  END IF
  WRITE(NULOUT,'("  GSize: Flon =",F8.3," Flat =",F8.3," Nlon =",I8," Nlat =",I8)') &
    &  GRID_ATLAS%f_lon, GRID_ATLAS%f_lat, GRID_ATLAS%n_lon,  GRID_ATLAS%n_lat
ELSE
  WRITE(NULOUT,'("  GSize: ",A)') &
    & 'No index generated.'
ENDIF

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_PRINT_INFO',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_PRINT_INFO
