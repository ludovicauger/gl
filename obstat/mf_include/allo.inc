!-------------------------------------------------------------------------------
! Allocate intermediate arrays
!-------------------------------------------------------------------------------

ALLOCATE(obsdat(size(obs)))
ALLOCATE(fgdep(size(obs)))
ALLOCATE(andep(size(obs)))
ALLOCATE(biascor(size(obs)))
ALLOCATE(amvp(size(obs_amv)))
ALLOCATE(amvu(size(obs_amv)))
ALLOCATE(amvv(size(obs_amv)))
ALLOCATE(amvff(size(obs_amv)))
ALLOCATE(amvdd(size(obs_amv)))
ALLOCATE(amvqi(size(obs_amv)))
ALLOCATE(amvmodu(size(obs_amv)))
ALLOCATE(amvmodv(size(obs_amv)))
ALLOCATE(amvmodff(size(obs_amv)))
ALLOCATE(amvmoddd(size(obs_amv)))
ALLOCATE(amvtb(size(obs_amv)))
