subroutine mwave_assign_emis_ssmis (ksat, kchan, ldsnowice, pemis_min, pdemis, kmap)

!**** Assign emissivity over land for SSMI/S channels

!                    F.Baordo  

!     Modifications:
!     09-Aug-2013    Alan Geer    Allow multiple sensors, e.g. MHS
!     18-Feb-2014    Alan Geer    Emissivity assignment made more generic
!     07-Oct-2014    Alan Geer    Expand to all SSMIS, including F16 which at 50GHz is a pain
!     06-Oct-2014    Alan Geer    Extend to possible snow situations

!**** MODULES      

!* KIND     
use parkind1,   only: jpim, jprb
use yomhook ,   only: lhook, dr_hook

!* IFS
use yommwave,   only: mwave_id

implicit none
          
!* Common variables
integer (kind=jpim),    intent (in)    :: ksat, kchan ! Satellite number in mwave_id; number of channels
logical,                intent (in)    :: ldsnowice   ! Possible Sea ice / snow (true) or land (false)
real (kind=jprb),       intent (out)   :: pemis_min(kchan) ! Minimum acceptable emissivity retrieval   
real (kind=jprb),       intent (out)   :: pdemis(kchan) ! Maximum acceptable emissivity difference in atlas/retrieval mode
integer(kind=jpim),     intent (out)   :: kmap(kchan) ! Channel to supply emissivity retrieval 

integer (kind=jpim) :: i50h, i50v, i150h, i183pm7, i183pm3, i183pm1,             &
                    & i19h, i19v, i22v, i37h, i37v, i91v, i91h

! adjustment variables
real (kind=jprb) :: zhook_handle

if (lhook) call dr_hook ('MWAVE_ASSIGN_EMIS_SSMIS',0,zhook_handle)

! For readability, put these indices into local variables
i50v    = mwave_id(ksat)%i50v
i50h    = mwave_id(ksat)%i50h
i150h   = mwave_id(ksat)%i150h
i183pm7 = mwave_id(ksat)%i183pm7
i183pm3 = mwave_id(ksat)%i183pm3
i183pm1 = mwave_id(ksat)%i183pm1
i19h    = mwave_id(ksat)%i19h
i19v    = mwave_id(ksat)%i19v
i22v    = mwave_id(ksat)%i22v
i37h    = mwave_id(ksat)%i37h
i37v    = mwave_id(ksat)%i37v
i91v    = mwave_id(ksat)%i91v
i91h    = mwave_id(ksat)%i91h

! EMIS RET LIMIT TO AVOID CLOUD CONTAMINATION
! EMIS RET threshold in case emis ret is the only source available

! Defaults
pdemis(:) = 0.09_JPRB
pemis_min(:) = 0.55_JPRB 
kmap(:) = -1

! Refined
pdemis(i19h) = 0.04_JPRB ! CHOOSE BETWEEN EMIS RET AND EMIS ATLAS according to ABS(EMISRET - EMISATLAS)
pdemis(i19v) = 0.03_JPRB  
pdemis(i37h) = 0.04_JPRB  
pdemis(i37v) = 0.03_JPRB  
if (i50h /= -1) then 
  pdemis(i50h) = 0.06_JPRB  
else
  ! F-16
  pdemis(i50v) = 0.06_JPRB  
endif
pdemis(i91h) = 0.09_JPRB 
pdemis(i91v) = 0.07_JPRB 

if (ldsnowice) then

  ! possible sea-ice or snow
  pemis_min(i150h) = 0.65_JPRB
  kmap(i183pm7) = i150h
  kmap(i183pm3) = i150h
  kmap(i183pm1) = i150h

else

  ! land
  kmap(i183pm7) = i91h
  kmap(i183pm3) = i91h
  kmap(i183pm1) = i91h

endif

kmap(i150h)    = i91h
if (i50h /= -1) then
  ! F-17 onwards have the intended polarisation 
  kmap(2:7)      = i50h    ! temperature soundings (2-7)
  kmap(19:kchan) = i50h ! upper atmospheric channels (19-24)
else
  ! F16 is unique in having v-pol, not h-pol at 50 GHz
  kmap(2:7)      = i50v
  kmap(19:kchan) = i50v 
endif
kmap(i91h)     = i37h
kmap(i91v)     = i37v
kmap(i37h)     = i19h
kmap(i37v)     = i19v
kmap(i22v)     = i19v

if (lhook) call dr_hook ('MWAVE_ASSIGN_EMIS_SSMIS',1,zhook_handle) 

end subroutine mwave_assign_emis_ssmis
