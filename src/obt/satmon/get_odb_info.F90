! Program to extract experiment ID, analysis date and analysis time from ODB
!-------------------------------------------------------------------------------
PROGRAM get_odb_info
!-------------------------------------------------------------------------------
!
! Author : Sami Saarinen, Niels Bormann, mps@ecmwf.int, str@ecmwf.int
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20011109   Niels Bormann
!            20020201   Niels Bormann: Altered for static linking
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:    
!-------------------------------------------------------------------------------
USE odb_module
!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

IMPLICIT none

REAL(KIND=8), ALLOCATABLE :: y(:,:)       ! Array to hold retrieved data
INTEGER :: npools_in, hin, rc             ! Some ODB variables
INTEGER :: nrows, ncols                   ! Number of rows & columns to retrieve
INTEGER :: andate, antime                 ! Analysis date and time
INTEGER :: iargc                          ! Number of command arguments
CHARACTER(LEN=10) :: dbname_in            ! Name of the input database [ECMA]
CHARACTER(LEN=30) view                    ! Name of view used
REAL(KIND=8) :: expver                    ! Character-like experiment ID

! Begin program get_odb_info
!-------------------------------------------------------------------------------

! Get command arguments if required
IF (iargc() >= 1) then
  CALL getarg(1,dbname_in)
ELSE
  dbname_in = 'ECMA'
ENDIF

npools_in = 0
view = 'odb_info'
hin = ODB_open(dbname_in, 'READONLY', npools_in)
rc = odb_addview(hin, view)
!rc = odb_addview(hin, view,               &
!      select='expver,andate,antime',             &
!      select='expver',             &
!      from='desc')
rc = ODB_select(hin, view, nrows, ncols, poolno=1)
ALLOCATE(y(nrows,0:ncols))
rc = ODB_get(hin,view, y, nrows, poolno=1)
rc = ODB_cancel(hin,view, poolno=1)
expver=y(1,1)
andate = NINT(y(1,2))
antime = NINT(y(1,3))
DEALLOCATE(y)
rc = ODB_close(hin, save=.FALSE.)

! Write out info (note that expver is a real, but when written
! out as string it turns into what we want)
WRITE(*,'(a,1x,i8.8,2x,i6.6,2x,A8)') 'INFO:', andate, antime, expver

END PROGRAM get_odb_info

