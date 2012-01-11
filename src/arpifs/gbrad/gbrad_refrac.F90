subroutine gbrad_refrac ( kstart, kend, kproma, klev, &
                        & yd_gbrad_phys, prefrac, pdndz_min )   
     
!**** Computes refractivity profile from T, q and Ps information
!     and minimum refractivity gradient in the lower troposphere.
!

!     P. Lopez   ECMWF    Feb 2008

!     GBRAD_REFRAC is called by GBRAD_SCREEN

!     Modifications:
!
 
!**** MODULES

!* KIND     
use parkind1     , only: jpim, jprb
use yomhook      , only: lhook, dr_hook

!* IFS
use yomcst       , only: rd, rg, retv
use yomgbrad, only: gbrad_phys_type
             
implicit none                         

!**** VARIABLES

!* IN/OUTPUT
integer (kind=jpim)   , intent (in)  :: kstart, kend, kproma, klev
type (gbrad_phys_type), intent (in)  :: yd_gbrad_phys (kproma)
real (kind=jprb)      , intent (out) :: prefrac (kproma,klev)
real (kind=jprb)      , intent (out) :: pdndz_min (kproma)

!* LOCAL
real (kind=jprb), dimension (kproma,klev) :: zt, zq, zp, zlnp
real (kind=jprb) :: zz, ztv, ze, zn, zn_old, ztv_old
real (kind=jprb) :: zz_old, zcons1, zlnp_sfc, zdndz_min

integer (kind=jpim) :: i, jk

real (kind=jprb) :: zhook_handle

!------------------------------------------------------------------------

if (lhook) call dr_hook ('GBRAD_REFRAC',0,zhook_handle)

! Constants
zcons1=rd/rg

do i = kstart, kend

! Transfer arrays
  zlnp_sfc  = log(yd_gbrad_phys (i) % ph (klev+1))
  do jk = 1, klev
    zt(i,jk) = yd_gbrad_phys (i) % t (jk)
    zq(i,jk) = yd_gbrad_phys (i) % q (jk)
  enddo

! Compute ln(P) on model's full levels
  do jk = 1, klev
    zp(i,jk) = yd_gbrad_phys (i) % p (jk)
    zlnp(i,jk) = log(zp(i,jk))
  enddo

! Compute minimum value of refractivity gradient on model full levels
  zdndz_min = 1.e+12_jprb

  do jk = klev, 1, -1
    ztv = zt(i,jk) * (1.0_jprb + retv * zq(i,jk))
    if (jk == klev) then
      zz = zcons1 * ztv * (zlnp_sfc - zlnp(i,jk))
    else
      zz = zz_old + zcons1 * 0.5_jprb * (ztv + ztv_old) * (zlnp (i,jk+1) - zlnp(i,jk))
    endif
    ze = zq(i,jk) * zp(i,jk) *(retv + 1.0_jprb) / (1.0_jprb + retv * zq(i,jk))
! Refractivity (see e.g. Steiner and Smith, 2002)
    zn = 0.776_jprb * zp(i,jk) / zt(i,jk) + 3730._jprb * ze / zt(i,jk)**2
! Store refractivity profile
    prefrac (i,jk) = zn
! Minimum refractivity gradient (within 2500 m above ground level)
    if (jk < klev .and. zz <= 2500._jprb) &
        &  zdndz_min = min(zdndz_min,(zn - zn_old)/(zz - zz_old))
! Store current values for use at level above
    zn_old = zn
    ztv_old = ztv
    zz_old = zz
  enddo

! Store minimum gradient below 2500 m
  pdndz_min(i) = zdndz_min

enddo 

if (lhook) call dr_hook ('GBRAD_REFRAC',1,zhook_handle)
end subroutine gbrad_refrac
