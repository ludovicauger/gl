subroutine iniodb(khandle)

!     Setup the access to ODB
!     Performed by ECMWF and CNRM during 2002

!  Underscores are necessary because of the way ODB has been compiled.

use odb_module
use obsdata
use globvar
integer, intent(out) :: khandle
integer rc,nrows
real zinfo

integer handle

!  Load the ODB data into a big array

khandle = ODB_open(trim(odbfiletype), 'READONLY', ntotchunk)
print*,'iniodb: number of pools=',ntotchunk

return
end

 
