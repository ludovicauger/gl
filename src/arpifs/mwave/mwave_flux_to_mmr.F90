subroutine mwave_flux_to_mmr ( &
 & klev,      & ! in:  dimensions   
 & ksat,      & ! in:  satellite ID (for mwave) 
 & ldrain,    & ! in:  true: this is rain; false: this is snow
 & pflux_fw,  & ! in:  hydrometeor flux profile [kg/m2/s]
 & pcont_fw,  & ! out: density [kg/m3] or mmr [kg/kg]
 & ppres_fw,  & ! in:  pressure (mmr only)
 & ptemp_fw,  & ! in:  temperature (mmr only)
 & pflux_tl,  & ! in:  hydrometeor flux profile [kg/m2/s]
 & pcont_tl,  & ! out: density [kg/m3] or mmr [kg/kg]
 & ppres_tl,  & ! in:  pressure (mmr only)
 & ptemp_tl,  & ! in:  temperature (mmr only)
 & pflux_ad,  & ! out: hydrometeor flux profile [kg/m2/s]
 & pcont_ad,  & ! inout: density [kg/m3] or mmr [kg/kg]
 & ppres_ad,  & ! out: pressure (mmr only)
 & ptemp_ad,  & ! out: temperature (mmr only)
 & ldensity)    ! in:  true: density output; false or not present: mmr output

!**** 4D-Var in clouds/precipitation for microwave radiances 

!     Convert hydrometeor flux to density or mass mixing ratio

!     Modifications:
!     12-Dec-2012    Alan Geer  First version

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomcst  , only: rd

implicit none
          
!* Common variables
integer (kind=jpim),        intent (in)  :: klev, ksat
logical,                    intent (in)  :: ldrain
real (kind=jprb),           intent (in)  :: pflux_fw(klev)
real (kind=jprb),           intent (out) :: pcont_fw(klev)
real (kind=jprb), optional, intent (in)  :: ppres_fw(klev)
real (kind=jprb), optional, intent (in)  :: ptemp_fw(klev)
real (kind=jprb), optional, intent (in)  :: pflux_tl(klev)
real (kind=jprb), optional, intent (out) :: pcont_tl(klev)
real (kind=jprb), optional, intent (in)  :: ppres_tl(klev)
real (kind=jprb), optional, intent (in)  :: ptemp_tl(klev)
real (kind=jprb), optional, intent (inout) :: pflux_ad(klev)
real (kind=jprb), optional, intent (inout) :: pcont_ad(klev)
real (kind=jprb), optional, intent (inout) :: ppres_ad(klev)
real (kind=jprb), optional, intent (inout) :: ptemp_ad(klev)
logical, optional, intent(in) :: ldensity

real (kind=jprb) :: zconv_rain (2), zconv_snow (2), zconv (2)
real (kind=jprb) :: zde2mr_fw(klev), zde2mr_tl(klev), zde2mr_ad(klev), zdens_fw(klev)
real (kind=jprb), parameter :: zem3 = 0.001_jprb
logical :: lltl, llad, llmmr

! adjustment variables
real (kind=jprb) :: zhook_handle

if (lhook) call dr_hook ('MWAVE_FLUX_TO_MMR',0,zhook_handle)

! Decide if TL or AD behaviour
lltl = present(pflux_tl) .and. present(pcont_tl)
llad = present(pflux_ad) .and. present(pcont_ad)

! Decide if mmr (default) or density output
llmmr = .true.
if (present(ldensity)) llmmr = .not.ldensity

call mwave_share_rtcoeff (zconv_rain, zconv_snow, ksat) 
if (ldrain) then
  zconv = zconv_rain
else
  zconv = zconv_snow
endif

! Convert from flux [kg/m2/s] to density [kg/m3] using old RTTOV-SCATT 
! fall speed and size distribution assumptions 
pcont_fw           = 0.0_JPRB
if (lltl) pcont_tl = 0.0_JPRB

where (pflux_fw > 0.0_JPRB) &
  & pcont_fw = zem3 * ((pflux_fw * zconv (1)) ** zconv (2))
if (lltl) where (pflux_fw > 0.0_JPRB) &
  & pcont_tl = zem3 * ((pflux_fw * zconv (1)) ** (zconv (2) - 1.0_JPRB)) &
  &          * zconv (1) * zconv (2) * pflux_tl  

if (llmmr) then
 
  ! Save for adjoint and tl
  if(lltl .or. llad) zdens_fw = pcont_fw

  ! Convert density to mixing ratio [kg/kg] 
  zde2mr_fw  = rd * ptemp_fw / ppres_fw
  pcont_fw   = pcont_fw * zde2mr_fw
  if (lltl) then
    zde2mr_tl = rd / ppres_fw * ptemp_tl - rd * ptemp_fw / (ppres_fw**2) * ppres_tl
    pcont_tl  = zdens_fw * zde2mr_tl + pcont_tl * zde2mr_fw
  endif

endif

! Adjoint part
if (llad) then

  if (llmmr) then
    ! Convert density to mixing ratio [kg/kg] 
    zde2mr_ad = zdens_fw * pcont_ad 
    pcont_ad  = pcont_ad * zde2mr_fw
    ptemp_ad  = ptemp_ad + rd / ppres_fw * zde2mr_ad
    ppres_ad  = ppres_ad - rd * ptemp_fw / (ppres_fw**2) * zde2mr_ad
    zde2mr_ad = 0.0_JPRB
  endif

  ! Convert from flux [kg/m2/s] to density [kg/m3]
  where (pflux_fw > 0.0_JPRB) 
    pflux_ad  = pflux_ad + &
      & pcont_ad * zem3 * zconv (1) * zconv (2) * &
      & ((pflux_fw * zconv (1)) ** (zconv (2) - 1.0_JPRB)) 
  endwhere
  pcont_ad = 0.0_JPRB

endif
            
if (lhook) call dr_hook ('MWAVE_FLUX_TO_MMR',1,zhook_handle) 

end subroutine mwave_flux_to_mmr
