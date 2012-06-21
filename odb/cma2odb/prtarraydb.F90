SUBROUTINE prtarraydb(kio)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_myproc
USE yomdb
USE yomoba  , only : MOBPNT, MAPOMM
USE yomobset, only : MABNOB, MLNSET, MTYPOB, MMXBDY
implicit none
INTEGER_M,        intent(in) :: kio
1000 format(i4,a,8i12)
if (allocated(ROBSU)) then
  write(kio,1000) ODBMP_myproc,': ROBSU         : ',size(ROBSU), shape(ROBSU)
endif
if (allocated(MOBSU)) then
  write(kio,1000) ODBMP_myproc,': MOBSU         : ',size(MOBSU), shape(MOBSU)
endif
if (allocated(ROBHDR)) then
  write(kio,1000) ODBMP_myproc,': ROBHDR        : ',size(ROBHDR), shape(ROBHDR)
endif
if (allocated(MOBHDR)) then
  write(kio,1000) ODBMP_myproc,': MOBHDR        : ',size(MOBHDR), shape(MOBHDR)
endif
if (allocated(ROBODY)) then
  write(kio,1000) ODBMP_myproc,': ROBODY        : ',size(ROBODY), shape(ROBODY)
endif
if (allocated(MOBODY)) then
  write(kio,1000) ODBMP_myproc,': MOBODY        : ',size(MOBODY), shape(MOBODY)
endif
if (allocated(SATHDR)) then
  write(kio,1000) ODBMP_myproc,': SATHDR        : ',size(SATHDR), shape(SATHDR)
endif
if (associated(SATSLEV)) then
  write(kio,1000) ODBMP_myproc,': SATSLEV       : ',size(SATSLEV), shape(SATSLEV)
endif
if (associated(SATPRED)) then
  write(kio,1000) ODBMP_myproc,': SATPRED       : ',size(SATPRED), shape(SATPRED)
endif
if (allocated(SATMLEV)) then
  write(kio,1000) ODBMP_myproc,': SATMLEV       : ',size(SATMLEV), shape(SATMLEV)
endif
if (allocated(SATBODY)) then
  write(kio,1000) ODBMP_myproc,': SATBODY       : ',size(SATBODY), shape(SATBODY)
endif
if (allocated(MLNKH2B)) then
  write(kio,1000) ODBMP_myproc,': MLNKH2B       : ',size(MLNKH2B), shape(MLNKH2B)
endif
if (allocated(MLNKH2SAT)) then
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
END SUBROUTINE prtarraydb
