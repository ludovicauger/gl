SUBROUTINE prtarraydb(kio)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_myproc
USE yomdb
USE yomoba  , only : MOBPNT, MAPOMM
USE yomobset, only : MABNOB, MLNSET, MTYPOB, MMXBDY
implicit none
INTEGER_M,        intent(in) :: kio
#include "openmp_obs.h"
1000 format(i4,a,8i12)
!ss: removed!$OMP SINGLE
if (associated(ROBSU)) then
  write(kio,1000) ODBMP_myproc,': ROBSU         : ',size(ROBSU), shape(ROBSU)
endif
if (associated(MOBSU)) then
  write(kio,1000) ODBMP_myproc,': MOBSU         : ',size(MOBSU), shape(MOBSU)
endif
if (associated(ROBHDR)) then
  write(kio,1000) ODBMP_myproc,': ROBHDR        : ',size(ROBHDR), shape(ROBHDR)
endif
if (associated(MOBHDR)) then
  write(kio,1000) ODBMP_myproc,': MOBHDR        : ',size(MOBHDR), shape(MOBHDR)
endif
if (associated(ROBODY)) then
  write(kio,1000) ODBMP_myproc,': ROBODY        : ',size(ROBODY), shape(ROBODY)
endif
if (associated(MOBODY)) then
  write(kio,1000) ODBMP_myproc,': MOBODY        : ',size(MOBODY), shape(MOBODY)
endif
if (associated(SATHDR)) then
  write(kio,1000) ODBMP_myproc,': SATHDR        : ',size(SATHDR), shape(SATHDR)
endif
if (associated(SATSLEV)) then
  write(kio,1000) ODBMP_myproc,': SATSLEV       : ',size(SATSLEV), shape(SATSLEV)
endif
if (associated(SATPRED)) then
  write(kio,1000) ODBMP_myproc,': SATPRED       : ',size(SATPRED), shape(SATPRED)
endif
if (associated(SATMLEV)) then
  write(kio,1000) ODBMP_myproc,': SATMLEV       : ',size(SATMLEV), shape(SATMLEV)
endif
if (associated(SATBODY)) then
  write(kio,1000) ODBMP_myproc,': SATBODY       : ',size(SATBODY), shape(SATBODY)
endif
if (associated(MLNKH2B)) then
  write(kio,1000) ODBMP_myproc,': MLNKH2B       : ',size(MLNKH2B), shape(MLNKH2B)
endif
if (associated(MLNKH2SAT)) then
  write(kio,1000) ODBMP_myproc,': MLNKH2SAT     : ',size(MLNKH2SAT), shape(MLNKH2SAT)
endif
if (allocated(MOBPNT)) then
  write(kio,1000) ODBMP_myproc,': MOBPNT        : ',size(MOBPNT), shape(MOBPNT)
endif
if (allocated(MLNSET)) then
  write(kio,1000) ODBMP_myproc,': MLNSET        : ',size(MLNSET), shape(MLNSET)
endif
if (allocated(MMXBDY)) then
  write(kio,1000) ODBMP_myproc,': MMXBDY        : ',size(MMXBDY), shape(MMXBDY)
endif
if (allocated(MTYPOB)) then
  write(kio,1000) ODBMP_myproc,': MTYPOB        : ',size(MTYPOB), shape(MTYPOB)
endif
if (allocated(MABNOB)) then
  write(kio,1000) ODBMP_myproc,': MABNOB        : ',size(MABNOB), shape(MABNOB)
endif
if (allocated(MAPOMM)) then
  write(kio,1000) ODBMP_myproc,': MAPOMM        : ',size(MAPOMM), shape(MAPOMM)
endif
!ss: removed!$OMP END SINGLE NOWAIT
END SUBROUTINE prtarraydb
