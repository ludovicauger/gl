program getandt
USE PARKIND1  ,ONLY : JPIM     ,JPRB
use odb_module
implicit none
INTEGER(KIND=JPIM) :: npools_in, hin, rc
INTEGER(KIND=JPIM) :: nrows, ncols
INTEGER(KIND=JPIM), allocatable :: x(:,:)
INTEGER(KIND=JPIM) :: andate, antime
character(len=10) :: dbname_in
INTEGER(KIND=JPIM) :: iargc
if (iargc() >= 1) then
  call getarg(1,dbname_in)
else
  dbname_in = 'ECMA'
endif
npools_in = 0
hin = ODB_open(dbname_in, 'READONLY', npools_in)
rc = ODB_addview(hin, 'in_desc')
rc = ODB_select(hin, 'in_desc', nrows, ncols, poolno=1)
allocate(x(nrows,0:ncols))
rc = ODB_get(hin, 'in_desc', x, nrows, poolno=1)
andate = x(1,1)
antime = x(1,2)
deallocate(x)
rc = ODB_cancel(hin, 'in_desc', poolno=1)
rc = ODB_close(hin, save=.FALSE.)
write(*,'(a,1x,i8.8,2x,i6.6,2x,i4)') 'INFO:', andate, antime, npools_in
end program getandt
