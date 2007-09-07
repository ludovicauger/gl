subroutine mwave_screen (kstart, kend, kproma, klev, kchannels, &  ! in    : dimensions       
                     &   kscreen_fw                           , &  ! out   : screening index
                     &   pfplcl, pfplcn, pfplsl, pfplsn       , &  ! in    : strat./conv. snow and precip fluxes
                     &   pmwave_3dx_fw                        , &  ! in/out: 3d fields
                     &   pmwave_2dx_fw                        , &  ! in    : 2d fields
                     &   pmwave_3dy_fw                        )    ! in/out: 3d fields


!**** Observation screening for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Pre-screening        

!     MWAVE_SCREEN is called from CALLPAR (ifs/phys_ec)

!     Modifications:
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

!* IFS
use yomdim  , only: nflevg                      
use yommwave, only: nmwave_3dx, nmwave_2dx, nmwave_3dy, &        
                  & rlimit_dtb, rlimit_lat, rlimit_sf, robs_err

implicit none
         
!* Common variables
integer (kind=jpim), intent ( in)                     :: kstart, kend, kproma, klev, kchannels
integer (kind=jpim), intent (out), dimension (kproma) :: kscreen_fw

real    (kind=jprb),intent  (   in), dimension (kproma,0:klev) :: pfplcl, pfplcn, pfplsl, pfplsn

real    (kind=jprb), intent (   in), dimension (nmwave_3dx,kproma,klev+1)    :: pmwave_3dx_fw
real    (kind=jprb), intent (   in), dimension (nmwave_2dx,kproma)           :: pmwave_2dx_fw
real    (kind=jprb), intent (inout), dimension (nmwave_3dy,kproma,kchannels) :: pmwave_3dy_fw

!* Local variables                      
real    (kind=jprb), dimension (kchannels) :: ztb
real    (kind=jprb), dimension (klev)      :: zq
real    (kind=jprb), dimension (klev+1)    :: zph

integer (kind=jpim) :: iproma, ichan, ilev
real    (kind=jprb) :: zlsm, zsem, zsst, zlat, zlwp, zrwp, zswp
             
! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES

if (lhook) call dr_hook ('MWAVE_SCREEN',0,zhook_handle)

!* Initialize to unset
kscreen_fw (:) = 0

!* Loop over active profiles
do iproma = kstart, kend
   zsst =      pmwave_2dx_fw ( 9,iproma)
   zlsm =      pmwave_2dx_fw (10,iproma)
   zsem =      pmwave_2dx_fw (11,iproma)
   zlat = abs (pmwave_2dx_fw (12,iproma))
   
   ztb (1:kchannels) = pmwave_3dy_fw (1,iproma,1:kchannels)
   zph (1:klev+1)    = pmwave_3dx_fw (2,iproma,1:klev+1)
   zq  (1:klev)      = pmwave_3dx_fw (4,iproma,1:klev)

!* TB limits
   do ichan = 1, kchannels
      if (ztb (ichan) < 50.0_JPRB .or. ztb (ichan) > 350.0_JPRB) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 1)
   enddo  
   
!* Check for negative q
   if (any (zq (:) < 0.0_JPRB)) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 2)

!* Land/sea-ice contamination latitude limits
   if (zsst < 274.0_JPRB) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 3)
   if (zlsm /=  0.0_JPRB) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 4)
   if (zsem /=  0.0_JPRB) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 5)
   if (zlat > rlimit_lat) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 6)
   
!* Excessive snow
   zrwp = 0.0_jprb
   zswp = 0.0_jprb

   do ilev = 1, nflevg
      zrwp = zrwp + (pfplcl (iproma,ilev) + pfplsl (iproma,ilev)) * (zph (ilev+1) - zph (ilev))
      zswp = zswp + (pfplcn (iproma,ilev) + pfplsn (iproma,ilev)) * (zph (ilev+1) - zph (ilev))
   enddo
      
   if (zswp >= rlimit_sf * zrwp) kscreen_fw (iproma) = ibset (kscreen_fw (iproma), 7)
      
!* Cloud/precip presence in observation
   zlwp = 0.0_JPRB
   if (ztb (3) < 280.0_jprb .and. ztb (4) < 280.0_jprb) &
   &   zlwp = 4.2993 + 0.399635 * log(280.0 - ztb (3)) - 1.406920 * log(280.0 - ztb (4))

!* Set active flag and calculate biases   
   if (kscreen_fw (iproma) == 0 .and. &
   &  (zlwp > 0.01 .or. ztb (kchannels-3) - ztb (kchannels-2) < rlimit_dtb)) then
       kscreen_fw (iproma) = 1
              
!      pmwave_3dy_fw (2,iproma,1:kchannels) = 0.0_JPRB
       pmwave_3dy_fw (3,iproma,1:kchannels) = robs_err (1:kchannels)
   endif
enddo

if (lhook) call dr_hook ('MWAVE_SCREEN',1,zhook_handle)

end subroutine mwave_screen 
