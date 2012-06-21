subroutine inihard

!    Preset observation counters and hard statistics arrays

use globvar
use obsdata
use stathard

implicit none

real zzz

! security


if (iverb>0) print*,'inihard: preinitializing hard-coded statistics counters'

if (allocated(ictitem)) deallocate(ictitem)
if (allocated(iorall)) deallocate(iorall)
allocate(ictitem(nbfbk_real+nbfbk_int))
allocate(iorall(nbfbk_real+nbfbk_int))

! Initialize hard counters

ictchunk=0     ! i/o chunks
ictrep=0       ! reports
ictdata=0      ! data
ictact=0       ! data active
ictpas=0       ! data passive
ictrej=0       ! data rejected
ictblk=0       ! data blacklisted
ictuse=0       ! data used (active, not rejected)
ictvqc=0       ! data varQC-rejected (active and rejected)
ictfai=0       ! data failed (rejected and not blacklisted)
ictstat(:)=0   ! counter of status bit combinations
icthr=0        ! has hr feedback
ictlr=0        ! has lr feedback
ictnobox=0     ! failed report box parsing
ictitem(:)=0   ! non-indef items in all mfbk/rfbk columns
iorall(:)=0    ! preset all bits to zero

! hard stats stratified per t.p.i triplet (type,parameter,instrument)

inbtpi=0                              ! number of known tpi's
itpi(:,:)=0                           ! known tpi's
icttpi(:,:)=0                         ! counters per tpi
ztpista(:,:,idxmin)=zhuge             ! stats of hr omb/oma min
ztpista(:,:,idxmax)=-zhuge            ! stats of hr omb/oma max
ztpista(:,:,idxavg)=0.                ! stats of hr omb/oma mean
ztpista(:,:,idxrms)=0.                ! stats of hr omb/oma rms 
ztpistuse(:,:,idxmin)=zhuge           ! stats of hr omb/oma min
ztpistuse(:,:,idxmax)=-zhuge          ! stats of hr omb/oma max
ztpistuse(:,:,idxavg)=0.              ! stats of hr omb/oma mean
ztpistuse(:,:,idxrms)=0.              ! stats of hr omb/oma rms 

end
 
    
