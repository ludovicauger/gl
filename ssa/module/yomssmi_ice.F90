module yomssmi_ice

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, allocatable :: ssmiobs(:,:)
INTEGER_M,parameter :: jpsvars=6,jpmaxssmi=600000
INTEGER_M,parameter :: jpslat=1,jpslon=2,jpsobs=3,jpsdep=4
INTEGER_M,parameter :: jpsfg=5,jpsort=6
INTEGER_M :: nssmiobs

end module yomssmi_ice
