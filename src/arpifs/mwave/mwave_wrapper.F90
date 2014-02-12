subroutine mwave_wrapper (kdlen, klen, klev, &
 & presf5, presh5, ptf5, pgeopf5, &
 & pqf5, prfl5, psfl5, pcrfl5, pcsfl5, pfrc5, pclwf5, pciwf5, pccf5, &
 & pu10m5, pv10m5, pt2m5, pq2m5, pts5, pls5, pci5, porog5, &
 & presf, presh, ptf, pgeopf, &
 & pqf, prfl, psfl, pcrfl, pcsfl, pfrc, pclwf, pciwf, pccf, &
 & pu10m, pv10m, pt2m, pq2m, pts, &
 & ldtl, ldad, kset )    
              
! Interface between hop/tl/ad and the mwave/ad/tl routines, necessary now that
! mwave is called in the observation operator and not directly in the
! physics. This function serves direct, TL and AD purposes, with the presence or
! absence of optional arguments determining the behaviour.
!
! Physics variables are passed in using pointers to the original arrays
! (e.g. the arguments of this routine). In particular, this means that adjoint 
! perturbations are "passed out" of the routine by updating the original variable
! directly. All other I/O for this operator (e.g. TBs, screening flags, observation 
! error, bias correction) goes via the ODB, using the functions mwave_put, 
! mwave_get etc.
   
! MWAVE_WRAPPER is called from HOP/TL/AD

! A. Geer   Jan 2011  First version
       
use parkind1, only: jpim, jprb
use yomhook,  only: lhook, dr_hook

use yomct0,   only: lscreen
use yommwave, only: mwave_rad_type, mwave_phys_type, ldmwave_test
use parmwave, only: nmax_chan

implicit none

integer (kind=jpim), intent(in) :: kdlen, klen, klev

real (kind=jprb), intent(in), dimension(kdlen,klev), target :: &
  & presf5, pgeopf5

real (kind=jprb), intent(in), dimension(kdlen,0:klev), target :: &
  & presh5, ptf5, pqf5, prfl5, psfl5, pcrfl5, pcsfl5, pfrc5, pclwf5, pciwf5, pccf5

real (kind=jprb), intent(in), dimension(kdlen), target :: &
  & pu10m5, pv10m5, pt2m5, pq2m5, pts5, pls5, pci5, porog5

real (kind=jprb), intent(inout), dimension(kdlen,klev), target, optional :: &
  & presf, pgeopf, ptf, pqf, prfl, psfl, pcrfl, pcsfl, pfrc, pclwf, pciwf, pccf

real (kind=jprb), intent(inout), dimension(kdlen,0:klev), target, optional :: &
  & presh

real (kind=jprb), intent(inout), dimension(kdlen), target, optional :: &
  & pu10m, pv10m, pt2m, pq2m, pts

logical, intent(in), optional :: ldtl, ldad
integer (kind=jpim), intent(in), optional :: kset

logical :: lltl, llad
real(kind=jprb) :: zhook_handle

integer (kind=jpim)       :: jobs

type (mwave_rad_type)  :: yl_mwave_rad (klen)   
type (mwave_phys_type) :: yl_mwave_phys_fw (klen)
type (mwave_phys_type), allocatable :: yl_mwave_phys (:) 
real (kind=jprb), dimension(klen), target :: zls, zci, zorog
  
#include "mwave_get.intfb.h"
#include "mwave_put.intfb.h"
#include "mwave_put_tl.intfb.h"
#include "mwave_get_tl.intfb.h"
#include "mwave_get_ad.intfb.h"
#include "mwave_screen.intfb.h"
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"
#include "mwave_obsop_test.intfb.h"

if (lhook) call dr_hook ('MWAVE_WRAPPER',0,zhook_handle)

zls   = 0.0_JPRB
zci   = 0.0_JPRB
zorog = 0.0_JPRB

! Decide if TL or AD behaviour 
lltl = present(ldtl) 
llad = present(ldad) .and. present(kset) 

! Get observational data from ODB
if(lscreen) then
  call mwave_get(klen, yl_mwave_rad)
elseif(llad) then
  call mwave_get_ad(klen, yl_mwave_rad)
else 
  ! For both tl and non-screen forward
  call mwave_get_tl(klen, yl_mwave_rad) 
endif

if( lltl .or. llad) allocate(yl_mwave_phys(klen))

! Prepare input arrays
do jobs = 1, klen

  ! See yommmwave.F90 for units:
  yl_mwave_phys_fw (jobs) % p   => presf5  (jobs,1:klev) 
  yl_mwave_phys_fw (jobs) % ph  => presh5  (jobs,0:klev)
  yl_mwave_phys_fw (jobs) % t   => ptf5    (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % z   => pgeopf5 (jobs,1:klev)  
  yl_mwave_phys_fw (jobs) % q   => pqf5    (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % rfl => prfl5   (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % sfl => psfl5   (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % crfl=> pcrfl5  (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % csfl=> pcsfl5  (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % pfrc=> pfrc5   (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % cwc => pclwf5  (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % cic => pciwf5  (jobs,1:klev)
  yl_mwave_phys_fw (jobs) % cc  => pccf5   (jobs,1:klev)

  yl_mwave_phys_fw (jobs) % u10  => pu10m5 (jobs) 
  yl_mwave_phys_fw (jobs) % v10  => pv10m5 (jobs)
  yl_mwave_phys_fw (jobs) % t2m  => pt2m5  (jobs)
  yl_mwave_phys_fw (jobs) % q2m  => pq2m5  (jobs)
  yl_mwave_phys_fw (jobs) % tsk  => pts5   (jobs)
  yl_mwave_phys_fw (jobs) % lsm  => pls5   (jobs)
  yl_mwave_phys_fw (jobs) % sim  => pci5   (jobs)
  yl_mwave_phys_fw (jobs) % orog => porog5 (jobs) 

  if (lltl .or. llad) then

    yl_mwave_phys (jobs) % p   => presf  (jobs,1:klev) 
    yl_mwave_phys (jobs) % ph  => presh  (jobs,0:klev)
    yl_mwave_phys (jobs) % t   => ptf    (jobs,1:klev)
    yl_mwave_phys (jobs) % z   => pgeopf (jobs,1:klev)  
    yl_mwave_phys (jobs) % q   => pqf    (jobs,1:klev)
    yl_mwave_phys (jobs) % rfl => prfl   (jobs,1:klev)
    yl_mwave_phys (jobs) % sfl => psfl   (jobs,1:klev)
    yl_mwave_phys (jobs) % crfl=> pcrfl  (jobs,1:klev)
    yl_mwave_phys (jobs) % csfl=> pcsfl  (jobs,1:klev)
    yl_mwave_phys (jobs) % pfrc=> pfrc   (jobs,1:klev)
    yl_mwave_phys (jobs) % cwc => pclwf  (jobs,1:klev)
    yl_mwave_phys (jobs) % cic => pciwf  (jobs,1:klev)
    yl_mwave_phys (jobs) % cc  => pccf   (jobs,1:klev)

    yl_mwave_phys (jobs) % u10  => pu10m (jobs) 
    yl_mwave_phys (jobs) % v10  => pv10m (jobs)
    yl_mwave_phys (jobs) % t2m  => pt2m  (jobs)
    yl_mwave_phys (jobs) % q2m  => pq2m  (jobs)
    yl_mwave_phys (jobs) % tsk  => pts   (jobs)
    yl_mwave_phys (jobs) % lsm  => zls   (jobs)
    yl_mwave_phys (jobs) % sim  => zci   (jobs)
    yl_mwave_phys (jobs) % orog => zorog (jobs)

  endif  

enddo

! Call observation operators
if (lscreen) then

  ! Screening incl. forward operator
  call mwave_screen (klen, klev, nmax_chan, yl_mwave_phys_fw, yl_mwave_rad)

elseif ( (.not. lltl) .and. (.not. llad) ) then

  ! Basic forward operator for updates
  call mwave_obsop  (klen, klev, nmax_chan, yl_mwave_phys_fw, yl_mwave_rad)

elseif (lltl) then

  ! Tangent linear
  call mwave_obsop_tl (klen, klev, nmax_chan, yl_mwave_phys_fw, yl_mwave_phys, yl_mwave_rad)     
  if (ldmwave_test) then
    call mwave_obsop_test (klen, klev, nmax_chan, yl_mwave_phys_fw, yl_mwave_phys, yl_mwave_rad)   
  endif

elseif (llad) then

  ! Adjoint  
  call mwave_obsop_ad (klen, klev, nmax_chan, kset, yl_mwave_phys_fw, yl_mwave_phys, yl_mwave_rad)

endif

if( lltl .or. llad) deallocate(yl_mwave_phys)

! Store observation-related information to odb
if ( (.not. lltl) .and. (.not. llad) ) then
  call mwave_put(klen, yl_mwave_rad)
elseif (lltl) then
  call mwave_put_tl(klen, yl_mwave_rad)
elseif (llad) then
  ! adjoint - do nothing 
endif

if (lhook) call dr_hook ('MWAVE_WRAPPER',1,zhook_handle)

end subroutine mwave_wrapper
