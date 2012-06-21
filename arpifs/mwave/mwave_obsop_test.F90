subroutine mwave_obsop_test (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions        
                         &   kscreen_fw                           , &  ! in: screening index
                         &   pmwave_3dx_fw                        , &  ! in:     3d fields
                         &   pmwave_2dx_fw                        , &  ! in:     2d fields
                         &   pmwave_3dy_fw                        , &  ! in/out: 3d fields
                         &   pmwave_3dx_tl                        , &  ! in:     3d fields TL
                         &   pmwave_2dx_tl                        , &  ! in:     2d fields TL
                         &   pmwave_3dy_tl)                            ! in/out: 3d fields TL

!**** Linearity and adjoint tests of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call MWAVE_OBSOP
!     2. Call MWAVE_OBSOP_TL
!     3. Call MWAVE_OBSOP with different scaling factor for finite differences
!     4. Call MWAVE_OBSOP_TL with fixed (small) perturbation
!     5. Call MWAVE_OBSOP_AD with TL perturbation

!     MWAVE_OBSOP_TEST is called from CALLPARTL (ifs/phys_ec)

!     Modifications:
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

!* IFS
use yommwave, only: nmwave_3dx, nmwave_2dx, nmwave_3dy          

implicit none
         
!* Common variables
integer (kind=jpim), intent    (in)                     :: kstart, kend, kproma, klev, kchannels
integer (kind=jpim), intent    (in), dimension (kproma) :: kscreen_fw

real    (kind=jprb), intent    (in), dimension (nmwave_3dx,kproma,klev+1)    :: pmwave_3dx_fw, pmwave_3dx_tl
real    (kind=jprb), intent    (in), dimension (nmwave_2dx,kproma)           :: pmwave_2dx_fw, pmwave_2dx_tl
real    (kind=jprb), intent (inout), dimension (nmwave_3dy,kproma,kchannels) :: pmwave_3dy_fw, pmwave_3dy_tl

!* Local variables                  
integer (kind=jpim), dimension (kproma)                      :: iscreen_fw   , iscreen_fd   , iscreen_tl   , iscreen_ad
real    (kind=jprb), dimension (nmwave_3dx,kproma,klev+1)    :: zmwave_3dx_fw, zmwave_3dx_fd, zmwave_3dx_tl, zmwave_3dx_ad
real    (kind=jprb), dimension (nmwave_2dx,kproma)           :: zmwave_2dx_fw, zmwave_2dx_fd, zmwave_2dx_tl, zmwave_2dx_ad
real    (kind=jprb), dimension (nmwave_3dy,kproma,kchannels) :: zmwave_3dy_fw, zmwave_3dy_fd, zmwave_3dy_tl, zmwave_3dy_ad

real    (kind=jprb), dimension (nmwave_2dx,kproma)           :: zzmwave_2dx_tl
real    (kind=jprb), dimension (nmwave_3dx,kproma,klev+1)    :: zzmwave_3dx_tl

real    (kind=jprb) :: zeps, zlambda, zip_tl, zip_ad, zz
integer (kind=jpim) :: ilambda, iproma, ipar, ilev, ichannels

integer (kind=jpim), parameter :: jpks = kind (zz)

logical :: ll_tl, ll_ad

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',0,zhook_handle)

ll_tl = .false.
ll_ad = .true.

zeps = 0.001_jprb

iscreen_fw (:) = kscreen_fw (:)
iscreen_fd (:) = kscreen_fw (:)
iscreen_tl (:) = kscreen_fw (:)
iscreen_ad (:) = kscreen_fw (:)

!*** Linearity test
!* 1st call of TL
if (ll_tl) then
   zmwave_3dx_fw (:,:,:) = pmwave_3dx_fw (:,:,:)
   zmwave_2dx_fw (:,:)   = pmwave_2dx_fw (:,:)
   zmwave_3dx_tl (:,:,:) = 0.0_jprb
   zmwave_2dx_tl (:,:)   = 0.0_jprb

   do iproma = kstart, kend 
      zmwave_2dx_tl (1:9,iproma)   = pmwave_2dx_tl (1:9,iproma)   
      zmwave_3dx_tl (1:6,iproma,:) = pmwave_3dx_tl (1:6,iproma,:)
   enddo

   call mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                    &   iscreen_tl                           , &  ! in: screening index
                    &   zmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_2dx_fw                        , &  ! in:     2d fields, FW
                    &   zmwave_3dy_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_3dx_tl                        , &  ! in/out: 3d fields, TL
                    &   zmwave_2dx_tl                        , &  ! in:     2d fields, TL
                    &   zmwave_3dy_tl                        )    ! in/out: 3d fields, TL

!* Reference call of FW
   zmwave_3dx_fw (:,:,:) = pmwave_3dx_fw (:,:,:)
   zmwave_2dx_fw (:,:)   = pmwave_2dx_fw (:,:)

   call mwave_obsop    (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                    &   iscreen_fw                           , &  ! in: screening index
                    &   zmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_2dx_fw                        , &  ! in:     2d fields, FW
                    &   zmwave_3dy_fw                        )    ! in/out: 3d fields, FW

!* Scaled calls of FW for FD
   do ilambda = -10, 0, 2
      zlambda = 10.0_jprb ** (1.0_jprb * ilambda)

      zmwave_3dx_fd (:,:,:) = pmwave_3dx_fw (:,:,:) 
      zmwave_2dx_fd (:,:)   = pmwave_2dx_fw (:,:) 
     
      do iproma = kstart, kend 
         zmwave_2dx_fd (1:9,iproma)   = pmwave_2dx_fw (1:9,iproma)   + pmwave_2dx_tl (1:9,iproma)   * zlambda
         zmwave_3dx_fd (1:6,iproma,:) = pmwave_3dx_fw (1:6,iproma,:) + pmwave_3dx_tl (1:6,iproma,:) * zlambda
      enddo
  
      call mwave_obsop (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                    &   iscreen_fd                           , &  ! in: screening index
                    &   zmwave_3dx_fd                        , &  ! in/out: 3d fields, FW
                    &   zmwave_2dx_fd                        , &  ! in:     2d fields, FW
                    &   zmwave_3dy_fd                        )    ! in/out: 3d fields, FW
                    
      do iproma = kstart, kend                     
         if (iscreen_fw (iproma) == 1 .and. iscreen_tl (iproma) == 1 .and. iscreen_fd (iproma) == 1) then
             pmwave_3dy_fw (5,iproma,1:kchannels) = zlambda
             pmwave_3dy_fw (6,iproma,1:kchannels) = zmwave_3dy_tl (4,iproma,1:kchannels)
             pmwave_3dy_fw (7,iproma,1:kchannels) = zmwave_3dy_fw (4,iproma,1:kchannels)
             pmwave_3dy_fw (8,iproma,1:kchannels) = zmwave_3dy_fd (4,iproma,1:kchannels)     
         endif
      enddo
   enddo
endif

!*** Adjoint test
!* 2nd call of TL
if (ll_ad) then
   zmwave_3dx_fw (:,:,:) = pmwave_3dx_fw (:,:,:)
   zmwave_2dx_fw (:,:)   = pmwave_2dx_fw (:,:)

   zmwave_3dx_tl (:,:,:) = 0.0_jprb
   zmwave_2dx_tl (:,:)   = 0.0_jprb
   zmwave_3dy_tl (:,:,:) = 0.0_jprb

   do iproma = kstart, kend 
      zmwave_2dx_tl (1:9,iproma)   = pmwave_2dx_tl (1:9,iproma)   
      zmwave_3dx_tl (1:6,iproma,:) = pmwave_3dx_tl (1:6,iproma,:) 
   enddo

!* Save for use in 2nd scalar product
   zzmwave_2dx_tl (:,:)   = zmwave_2dx_tl (:,:) 
   zzmwave_3dx_tl (:,:,:) = zmwave_3dx_tl (:,:,:) 

   call mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                    &   iscreen_tl                           , &  ! in: screening index
                    &   zmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_2dx_fw                        , &  ! in:     2d fields, FW
                    &   zmwave_3dy_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_3dx_tl                        , &  ! in/out: 3d fields, TL
                    &   zmwave_2dx_tl                        , &  ! in:     2d fields, TL
                    &   zmwave_3dy_tl                        )    ! in/out: 3d fields, TL
   zmwave_3dx_fw (:,:,:) = pmwave_3dx_fw (:,:,:)
   zmwave_2dx_fw (:,:)   = pmwave_2dx_fw (:,:)

!* Initialise perturbations
   zmwave_3dx_ad (:,:,:) = 0.0_jprb
   zmwave_2dx_ad (:,:)   = 0.0_jprb
   zmwave_3dy_ad (:,:,:) = 0.0_jprb

!* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
   do iproma = kstart, kend 
      zmwave_3dy_ad (4,iproma,1:kchannels) = zmwave_3dy_tl (4,iproma,1:kchannels)
   
      zmwave_2dx_ad (13:14,iproma)        = zmwave_2dx_tl (13:14,iproma)   
      zmwave_3dx_ad ( 5: 6,iproma,1:klev) = zmwave_3dx_tl ( 5: 6,iproma,1:klev)   
   enddo

   call mwave_obsop_ad (kstart, kend, kproma, klev, kchannels, &  ! in: dimensions
                    &   iscreen_ad                           , &  ! in: screening index
                    &   zmwave_3dx_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_2dx_fw                        , &  ! in:     2d fields, FW
                    &   zmwave_3dy_fw                        , &  ! in/out: 3d fields, FW
                    &   zmwave_3dx_ad                        , &  ! in/out: 3d fields, AD
                    &   zmwave_2dx_ad                        , &  ! in:     2d fields, AD
                    &   zmwave_3dy_ad                        )    ! in/out: 3d fields, AD
 
   do iproma = kstart, kend                     
      zip_tl = 0.0_jprb
      zip_ad = 0.0_jprb
   
      if (iscreen_ad (iproma) == 1 .and. iscreen_tl (iproma) == 1) then
   
!* 1st scalar product: operator output   
          do ichannels = 1, kchannels
             zip_tl = zip_tl + zmwave_3dy_tl (4,iproma,ichannels) * zmwave_3dy_tl (4,iproma,ichannels)
          enddo
          do ipar = 13, 14
             zip_tl = zip_tl + zmwave_2dx_tl (ipar,iproma) * zmwave_2dx_tl (ipar,iproma)
          enddo
          do ipar = 5, 6
             do ilev = 1, klev 
                zip_tl = zip_tl + zmwave_3dx_tl (ipar,iproma,ilev) * zmwave_3dx_tl (ipar,iproma,ilev)
             enddo
          enddo
       
!* 2nd scalar product: operator input   
          do ipar = 1, 9
             zip_ad = zip_ad + zmwave_2dx_ad (ipar,iproma) * zzmwave_2dx_tl (ipar,iproma)
          enddo
          do ipar = 1, 6
             do ilev = 1, klev 
                zip_ad = zip_ad + zmwave_3dx_ad (ipar,iproma,ilev) * zzmwave_3dx_tl (ipar,iproma,ilev)
             enddo
             if (ipar == 2) zip_ad = zip_ad + zmwave_3dx_ad (ipar,iproma,klev+1) * zzmwave_3dx_tl (ipar,iproma,klev+1)
          enddo
       
!* Store for ODB   
          pmwave_3dy_fw ( 9,iproma,1:kchannels) = zip_tl
          pmwave_3dy_fw (10,iproma,1:kchannels) = zip_ad
       
!* Evaluate vs. machine precision   
          if (zip_tl == 0.0) then
              zz = 1.0_jprb
          else
              zz = zip_tl
          endif
       
          write (0,*) 'MWAVE_OBSOP_ADTEST: ', zip_tl, zip_ad, abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)
       endif
   enddo
endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',1,zhook_handle) 

end subroutine mwave_obsop_test
