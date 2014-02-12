SUBROUTINE ATLAS_WRITE(KUNIT,CDFILE,KIOMASTER,GRID_ATLAS)
! Purpose :
! -------
!   *ATLAS_WRITE* : Write a given emissivity atlas into a binary file

! Interface :
! ---------
!   *CALL* ATLAS_WRITE(KUNIT,CDFILE,KIOMASTER,PATLAS)

! Input :
! -----
!   KUNIT     : Unit used to read the atlas file in
!   CDFILE    : Name of the atlas file to read in
!   KIOMASTER : Number of the MPI task that will read the file
!   GRID_ATLAS: Type containing the atlas data

! Output :
! ------

! Externals :
! ---------
!   None.

! Method :
! ------
!
!   For a description of the file format, see atlas_read.F90


! Reference :
! ---------
!   None.

! Author :
! ------
!   31-Jul-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMEMIS  , ONLY : ATLAS_GRIDDEF
!INTF_OFF
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMMP0   , ONLY : MYPROC

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KUNIT
CHARACTER(LEN=*), INTENT(IN)    :: CDFILE
INTEGER(KIND=JPIM), INTENT(IN)  :: KIOMASTER
TYPE(ATLAS_GRIDDEF), INTENT(IN) :: GRID_ATLAS
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
CHARACTER(LEN=LEN(CDFILE)+4)    :: CLFILE
INTEGER(KIND=JPIM)              :: IIOTASK

! ----------------------------------------------------------------------------

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_WRITE',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!* 1.  Write the atlas to file

!*  1.1 Check the task number

IF ( KIOMASTER > NPROC ) THEN
  IIOTASK = MOD(KIOMASTER,NPROC) + 1
  WRITE (NULOUT,*) 'ATLAS_WRITE: KIOMASTER > NPROC : automaticaly changed to ', IIOTASK
ELSE
  IIOTASK = KIOMASTER
ENDIF

IF ( MYPROC == IIOTASK ) THEN

!*  1.2 Write the binary atlas

  WRITE(CLFILE, FMT='(A,".BIN")') TRIM(CDFILE)
  WRITE(NULOUT, FMT='(A,A)') 'Writing emissivity atlas into binary file ', TRIM(CLFILE)
  OPEN(KUNIT,FILE=TRIM(CLFILE),ACTION='WRITE',STATUS='REPLACE',FORM='UNFORMATTED')
  WRITE(KUNIT) GRID_ATLAS%n_cols,GRID_ATLAS%n_rows
  WRITE(KUNIT) GRID_ATLAS%f_lat_0,GRID_ATLAS%f_lon_0
  WRITE(KUNIT) GRID_ATLAS%d_lat,GRID_ATLAS%d_lon
  WRITE(KUNIT) GRID_ATLAS%atlas
  CLOSE(KUNIT)
  WRITE(NULOUT, FMT='(A,A,A)') 'Write emissivity atlas ',TRIM(CDFILE),': OK'

ENDIF ! MYPROC == IIOTASK

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_WRITE',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_WRITE
