subroutine mwave_assign_emis_mhs ( ksat, kchan, ldsnowice, pemis_min, pdemis, kmap)

!**** Emissivity assignments for MHS over land and sea-ice 

!* Note slight differences in "i91h" etc. to actual MHS spec (e.g. 89v) 

!     A. Geer   ECMWF    Jan 2014

!     Modifications:
!     06-Oct-2014    Alan Geer    Extend to possible snow situations

!**** MODULES      

!* KIND     
use parkind1,   only: jpim, jprb
use yomhook ,   only: lhook, dr_hook

use yommwave, only: mwave_id

implicit none

integer (kind=jpim),    intent (in)    :: ksat, kchan ! Satellite number in mwave_id; number of channels
logical,                intent (in)    :: ldsnowice    ! Possible snow or sea ice (true) or land (false)
real (kind=jprb),       intent (out)   :: pemis_min(kchan) ! Minimum acceptable emissivity retrieval   
real (kind=jprb),       intent (out)   :: pdemis(kchan) ! Maximum acceptable emissivity difference in atlas/retrieval mode
integer(kind=jpim),     intent (out)   :: kmap(kchan) ! Channel to supply emissivity retrieval 

integer (kind=jpim) :: i91h, i150h
real (kind=jprb) :: zhook_handle

if (lhook) call dr_hook('MWAVE_ASSIGN_EMIS_MHS',0,zhook_handle)

i91h  = mwave_id(ksat)%i91h
i150h = mwave_id(ksat)%i150h

kmap(:)    = -1
pdemis(:) = 0.07_JPRB
pemis_min(:) = 0.55_JPRB

if (.not. ldsnowice) then

  ! Land surfaces
  kmap(mwave_id(ksat)%i150h)   = i91h
  kmap(mwave_id(ksat)%i183pm7) = i91h
  kmap(mwave_id(ksat)%i183pm3) = i91h
  kmap(mwave_id(ksat)%i183pm1) = i91h

else

  ! Possible snow or sea-ice
  pemis_min(i150h) = 0.65_JPRB
  kmap(mwave_id(ksat)%i150h)   = i91h
  kmap(mwave_id(ksat)%i183pm7) = i150h
  kmap(mwave_id(ksat)%i183pm3) = i150h
  kmap(mwave_id(ksat)%i183pm1) = i150h

endif

if (lhook) call dr_hook('MWAVE_ASSIGN_EMIS_MHS',1,zhook_handle)

end subroutine mwave_assign_emis_mhs
