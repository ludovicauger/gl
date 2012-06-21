subroutine mwave_obsop_test (kstart, kend, kproma, klev, kchannels, &            ! in: dimensions        
                          &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad)   ! in/out: 2d/3d fields, FW/TL

!**** Linearity and adjoint tests of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call MWAVE_OBSOP
!     2. Call MWAVE_OBSOP_TL
!     3. Call MWAVE_OBSOP with different scaling factor for finite differences
!     4. Call MWAVE_OBSOP_TL with fixed (small) perturbation
!     5. Call MWAVE_OBSOP_AD with TL perturbation
!     6. Screen for excessive non-linearity and iffy adjoint cases

!     MWAVE_OBSOP_TEST is called from CALLPARTL (ifs/phys_ec)

!     Modifications:
!     September 2006, P. Bauer, Use new F90   types
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type         

implicit none
         
!* Common variables
integer (kind=jpim), intent    (in) :: kstart, kend, kproma, klev, kchannels

type (mwave_phys_type), intent (inout) :: yd_mwave_phys_fw (kproma), yd_mwave_phys_tl (kproma)
type (mwave_rad_type) , intent (inout) :: yd_mwave_rad     (kproma)

!* Local variables
real (kind=jprb), target :: zphys_p_fw    (kproma,klev)
real (kind=jprb), target :: zphys_ph_fw   (kproma,klev+1)
real (kind=jprb), target :: zphys_t_fw    (kproma,klev)
real (kind=jprb), target :: zphys_q_fw    (kproma,klev)
real (kind=jprb), target :: zphys_cc_fw   (kproma,klev)
real (kind=jprb), target :: zphys_cwc_fw  (kproma,klev)
real (kind=jprb), target :: zphys_cic_fw  (kproma,klev)
real (kind=jprb), target :: zphys_rfl_fw  (kproma,klev)
real (kind=jprb), target :: zphys_sfl_fw  (kproma,klev)
    
real (kind=jprb), target :: zphys_p_tl    (kproma,klev)
real (kind=jprb), target :: zphys_ph_tl   (kproma,klev+1)
real (kind=jprb), target :: zphys_t_tl    (kproma,klev)
real (kind=jprb), target :: zphys_q_tl    (kproma,klev)
real (kind=jprb), target :: zphys_cc_tl   (kproma,klev)
real (kind=jprb), target :: zphys_cwc_tl  (kproma,klev)
real (kind=jprb), target :: zphys_cic_tl  (kproma,klev)
real (kind=jprb), target :: zphys_rfl_tl  (kproma,klev)
real (kind=jprb), target :: zphys_sfl_tl  (kproma,klev)
    
real (kind=jprb), target :: zphys_p_ad    (kproma,klev)
real (kind=jprb), target :: zphys_ph_ad   (kproma,klev+1)
real (kind=jprb), target :: zphys_t_ad    (kproma,klev)
real (kind=jprb), target :: zphys_q_ad    (kproma,klev)
real (kind=jprb), target :: zphys_cc_ad   (kproma,klev)
real (kind=jprb), target :: zphys_cwc_ad  (kproma,klev)
real (kind=jprb), target :: zphys_cic_ad  (kproma,klev)
real (kind=jprb), target :: zphys_rfl_ad  (kproma,klev)
real (kind=jprb), target :: zphys_sfl_ad  (kproma,klev)

real (kind=jprb), target :: zrad_obs  (kproma,kchannels)
real (kind=jprb), target :: zrad_fw   (kproma,kchannels)
real (kind=jprb), target :: zrad_tl   (kproma,kchannels)
real (kind=jprb), target :: zrad_ad   (kproma,kchannels)
real (kind=jprb), target :: zrad_oerr (kproma,kchannels)
real (kind=jprb), target :: zrad_bias (kproma,kchannels)
              
type (mwave_phys_type) :: zphys_fw (kproma), zphys_tl (kproma), zphys_ad (kproma)
type (mwave_rad_type)  :: zrad     (kproma)

real    (kind=jprb), dimension (kproma,kchannels) :: ztb_fw, ztb_fd, ztb_tl, ztb_ad, ztb_lin

real    (kind=jprb) :: zip_tl, zip_ad, zz, zmp
integer (kind=jpim) :: iproma, ilev, ichannels

integer (kind=jpim), parameter :: jpks = kind (zz)

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',0,zhook_handle)

!* Local allocation
if (any (yd_mwave_rad (kstart:kend) % screen == 1)) then 

    do iproma = kstart, kend
       zphys_fw (iproma) % nlevels   = klev
       zphys_fw (iproma) % nprofiles = kproma       
       
       zphys_fw (iproma) % p   => zphys_p_fw   (iproma,:)
       zphys_fw (iproma) % ph  => zphys_ph_fw  (iproma,:)
       zphys_fw (iproma) % t   => zphys_t_fw   (iproma,:)
       zphys_fw (iproma) % q   => zphys_q_fw   (iproma,:)
       zphys_fw (iproma) % rfl => zphys_rfl_fw (iproma,:)
       zphys_fw (iproma) % sfl => zphys_sfl_fw (iproma,:)
       zphys_fw (iproma) % cwc => zphys_cwc_fw (iproma,:)
       zphys_fw (iproma) % cic => zphys_cic_fw (iproma,:)
       zphys_fw (iproma) % cc  => zphys_cc_fw  (iproma,:)

       zphys_tl (iproma) % nlevels   = klev
       zphys_tl (iproma) % nprofiles = kproma       
       
       zphys_tl (iproma) % p   => zphys_p_tl   (iproma,:)
       zphys_tl (iproma) % ph  => zphys_ph_tl  (iproma,:)
       zphys_tl (iproma) % t   => zphys_t_tl   (iproma,:)
       zphys_tl (iproma) % q   => zphys_q_tl   (iproma,:)
       zphys_tl (iproma) % rfl => zphys_rfl_tl (iproma,:)
       zphys_tl (iproma) % sfl => zphys_sfl_tl (iproma,:)
       zphys_tl (iproma) % cwc => zphys_cwc_tl (iproma,:)
       zphys_tl (iproma) % cic => zphys_cic_tl (iproma,:)
       zphys_tl (iproma) % cc  => zphys_cc_tl  (iproma,:)

       zphys_ad (iproma) % nlevels   = klev
       zphys_ad (iproma) % nprofiles = kproma       
       
       zphys_ad (iproma) % p   => zphys_p_ad   (iproma,:)
       zphys_ad (iproma) % ph  => zphys_ph_ad  (iproma,:)
       zphys_ad (iproma) % t   => zphys_t_ad   (iproma,:)
       zphys_ad (iproma) % q   => zphys_q_ad   (iproma,:)
       zphys_ad (iproma) % rfl => zphys_rfl_ad (iproma,:)
       zphys_ad (iproma) % sfl => zphys_sfl_ad (iproma,:)
       zphys_ad (iproma) % cwc => zphys_cwc_ad (iproma,:)
       zphys_ad (iproma) % cic => zphys_cic_ad (iproma,:)
       zphys_ad (iproma) % cc  => zphys_cc_ad  (iproma,:)

       zrad (iproma) % obs  => zrad_obs  (iproma,:)       
       zrad (iproma) % fw   => zrad_fw   (iproma,:)       
       zrad (iproma) % tl   => zrad_tl   (iproma,:)       
       zrad (iproma) % ad   => zrad_ad   (iproma,:)       
       zrad (iproma) % oerr => zrad_oerr (iproma,:)       
       zrad (iproma) % bias => zrad_bias (iproma,:)
       
       zrad (iproma) % screen = yd_mwave_rad (iproma) % screen
    enddo

!*** Linearity test
    do iproma = kstart, kend
       zphys_fw (iproma) % p   (1:klev)   = yd_mwave_phys_fw (iproma) % p   (1:klev)  
       zphys_fw (iproma) % ph  (1:klev+1) = yd_mwave_phys_fw (iproma) % ph  (1:klev+1)
       zphys_fw (iproma) % t   (1:klev)   = yd_mwave_phys_fw (iproma) % t   (1:klev)  
       zphys_fw (iproma) % q   (1:klev)   = yd_mwave_phys_fw (iproma) % q   (1:klev)  
      
       zphys_fw (iproma) % rfl (1:klev)   = yd_mwave_phys_fw (iproma) % rfl (1:klev)  
       zphys_fw (iproma) % sfl (1:klev)   = yd_mwave_phys_fw (iproma) % sfl (1:klev)  
       zphys_fw (iproma) % cwc (1:klev)   = yd_mwave_phys_fw (iproma) % cwc (1:klev)  
       zphys_fw (iproma) % cic (1:klev)   = yd_mwave_phys_fw (iproma) % cic (1:klev)  
       zphys_fw (iproma) % cc  (1:klev)   = yd_mwave_phys_fw (iproma) % cc  (1:klev)  
      
       zphys_fw (iproma) % t2m            = yd_mwave_phys_fw (iproma) % t2m           
       zphys_fw (iproma) % q2m            = yd_mwave_phys_fw (iproma) % q2m           
       zphys_fw (iproma) % u10            = yd_mwave_phys_fw (iproma) % u10           
       zphys_fw (iproma) % v10            = yd_mwave_phys_fw (iproma) % v10           
       zphys_fw (iproma) % lsm            = yd_mwave_phys_fw (iproma) % lsm           
       zphys_fw (iproma) % tsk            = yd_mwave_phys_fw (iproma) % tsk           

       zphys_tl (iproma) % p   (1:klev)   = yd_mwave_phys_tl (iproma) % p   (1:klev)  
       zphys_tl (iproma) % ph  (1:klev+1) = yd_mwave_phys_tl (iproma) % ph  (1:klev+1)
       zphys_tl (iproma) % t   (1:klev)   = yd_mwave_phys_tl (iproma) % t   (1:klev)  
       zphys_tl (iproma) % q   (1:klev)   = yd_mwave_phys_tl (iproma) % q   (1:klev)  
      
       zphys_tl (iproma) % rfl (1:klev)   = yd_mwave_phys_tl (iproma) % rfl (1:klev)  
       zphys_tl (iproma) % sfl (1:klev)   = yd_mwave_phys_tl (iproma) % sfl (1:klev)  
       zphys_tl (iproma) % cwc (1:klev)   = yd_mwave_phys_tl (iproma) % cwc (1:klev)  
       zphys_tl (iproma) % cic (1:klev)   = yd_mwave_phys_tl (iproma) % cic (1:klev)  
       zphys_tl (iproma) % cc  (1:klev)   = yd_mwave_phys_tl (iproma) % cc  (1:klev)  
      
       zphys_tl (iproma) % t2m            = yd_mwave_phys_tl (iproma) % t2m           
       zphys_tl (iproma) % q2m            = yd_mwave_phys_tl (iproma) % q2m           
       zphys_tl (iproma) % u10            = yd_mwave_phys_tl (iproma) % u10           
       zphys_tl (iproma) % v10            = yd_mwave_phys_tl (iproma) % v10           
       zphys_tl (iproma) % lsm            = yd_mwave_phys_tl (iproma) % lsm           
       zphys_tl (iproma) % tsk            = yd_mwave_phys_tl (iproma) % tsk           
    enddo

    call mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, zphys_fw, zphys_tl, zrad)
                      
    do iproma = kstart, kend
       ztb_fw (iproma,1:kchannels) = zrad (iproma) % fw (1:kchannels)
       ztb_tl (iproma,1:kchannels) = zrad (iproma) % tl (1:kchannels)

       zphys_fw (iproma) % p   (1:klev)   = yd_mwave_phys_fw (iproma) % p   (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % p   (1:klev)   
       zphys_fw (iproma) % ph  (1:klev+1) = yd_mwave_phys_fw (iproma) % ph  (1:klev+1) &
                                        & + yd_mwave_phys_tl (iproma) % ph  (1:klev+1) 
       zphys_fw (iproma) % t   (1:klev)   = yd_mwave_phys_fw (iproma) % t   (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % t   (1:klev)   
       zphys_fw (iproma) % q   (1:klev)   = yd_mwave_phys_fw (iproma) % q   (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % q   (1:klev)   
      
       zphys_fw (iproma) % rfl (1:klev)   = yd_mwave_phys_fw (iproma) % rfl (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % rfl (1:klev)   
       zphys_fw (iproma) % sfl (1:klev)   = yd_mwave_phys_fw (iproma) % sfl (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % sfl (1:klev)   
       zphys_fw (iproma) % cwc (1:klev)   = yd_mwave_phys_fw (iproma) % cwc (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % cwc (1:klev)   
       zphys_fw (iproma) % cic (1:klev)   = yd_mwave_phys_fw (iproma) % cic (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % cic (1:klev)   
       zphys_fw (iproma) % cc  (1:klev)   = yd_mwave_phys_fw (iproma) % cc  (1:klev)   &
                                        & + yd_mwave_phys_tl (iproma) % cc  (1:klev)   
      
       zphys_fw (iproma) % t2m = yd_mwave_phys_fw (iproma) % t2m + yd_mwave_phys_tl (iproma) % t2m            
       zphys_fw (iproma) % q2m = yd_mwave_phys_fw (iproma) % q2m + yd_mwave_phys_tl (iproma) % q2m            
       zphys_fw (iproma) % u10 = yd_mwave_phys_fw (iproma) % u10 + yd_mwave_phys_tl (iproma) % u10            
       zphys_fw (iproma) % v10 = yd_mwave_phys_fw (iproma) % v10 + yd_mwave_phys_tl (iproma) % v10            
       zphys_fw (iproma) % lsm = yd_mwave_phys_fw (iproma) % lsm + yd_mwave_phys_tl (iproma) % lsm            
       zphys_fw (iproma) % tsk = yd_mwave_phys_fw (iproma) % tsk + yd_mwave_phys_tl (iproma) % tsk            
    enddo
  
    call mwave_obsop (kstart, kend, kproma, klev, kchannels, zphys_fw, zrad)
                    
    do iproma = kstart, kend 
       if (yd_mwave_rad (iproma) % screen == 1) then   
           ztb_fd  (iproma,1:kchannels) = zrad (iproma) % fw (1:kchannels)
           ztb_lin (iproma,1:kchannels) = 999.9_jprb
          
           where (ztb_tl (iproma,1:kchannels) /= 0.0_jprb) ztb_lin (iproma,1:kchannels) = (ztb_fd (iproma,1:kchannels) &
                                                       & - ztb_fw  (iproma,1:kchannels)) / ztb_tl (iproma,1:kchannels)
        endif
    enddo

!*** Adjoint test
!* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
    do iproma = kstart, kend 
       zphys_fw (iproma) % p   (1:klev)   = yd_mwave_phys_fw (iproma) % p   (1:klev)  
       zphys_fw (iproma) % ph  (1:klev+1) = yd_mwave_phys_fw (iproma) % ph  (1:klev+1)
       zphys_fw (iproma) % t   (1:klev)   = yd_mwave_phys_fw (iproma) % t   (1:klev)  
       zphys_fw (iproma) % q   (1:klev)   = yd_mwave_phys_fw (iproma) % q   (1:klev)  
      
       zphys_fw (iproma) % rfl (1:klev)   = yd_mwave_phys_fw (iproma) % rfl (1:klev)  
       zphys_fw (iproma) % sfl (1:klev)   = yd_mwave_phys_fw (iproma) % sfl (1:klev)  
       zphys_fw (iproma) % cwc (1:klev)   = yd_mwave_phys_fw (iproma) % cwc (1:klev)  
       zphys_fw (iproma) % cic (1:klev)   = yd_mwave_phys_fw (iproma) % cic (1:klev)  
       zphys_fw (iproma) % cc  (1:klev)   = yd_mwave_phys_fw (iproma) % cc  (1:klev)  
      
       zphys_fw (iproma) % t2m            = yd_mwave_phys_fw (iproma) % t2m           
       zphys_fw (iproma) % q2m            = yd_mwave_phys_fw (iproma) % q2m           
       zphys_fw (iproma) % u10            = yd_mwave_phys_fw (iproma) % u10           
       zphys_fw (iproma) % v10            = yd_mwave_phys_fw (iproma) % v10           
       zphys_fw (iproma) % lsm            = yd_mwave_phys_fw (iproma) % lsm           
       zphys_fw (iproma) % tsk            = yd_mwave_phys_fw (iproma) % tsk           

!* Initialize
       zphys_ad (iproma) % p   (1:klev)   = 0.0_jprb
       zphys_ad (iproma) % ph  (1:klev+1) = 0.0_jprb 
       zphys_ad (iproma) % t   (1:klev)   = 0.0_jprb 
       zphys_ad (iproma) % q   (1:klev)   = 0.0_jprb 
      
       zphys_ad (iproma) % rfl (1:klev)   = 0.0_jprb 
       zphys_ad (iproma) % sfl (1:klev)   = 0.0_jprb 
       zphys_ad (iproma) % cwc (1:klev)   = 0.0_jprb 
       zphys_ad (iproma) % cic (1:klev)   = 0.0_jprb 
       zphys_ad (iproma) % cc  (1:klev)   = 0.0_jprb 
      
       zphys_ad (iproma) % t2m            = 0.0_jprb 
       zphys_ad (iproma) % q2m            = 0.0_jprb 
       zphys_ad (iproma) % u10            = 0.0_jprb 
       zphys_ad (iproma) % v10            = 0.0_jprb 
       zphys_ad (iproma) % lsm            = 0.0_jprb 
       zphys_ad (iproma) % tsk            = 0.0_jprb
      
       zrad (iproma) % ad (1:kchannels) = ztb_tl (iproma,1:kchannels)
    enddo
      
    call mwave_obsop_ad (kstart, kend, kproma, klev, kchannels, zphys_fw, zphys_ad, zrad)
 
    do iproma = kstart, kend                     
       zip_tl = 0.0_jprb
       zip_ad = 0.0_jprb
   
       if (yd_mwave_rad (iproma) % screen == 1) then   
!* 1st scalar product: operator output   
          do ichannels = 1, kchannels
             zip_tl = zip_tl + ztb_tl (iproma,ichannels) * ztb_tl (iproma,ichannels)
          enddo
             
!* 2nd scalar product: operator input   
          do ilev = 1, klev
             zip_ad = zip_ad + zphys_ad (iproma) % p   (ilev) * zphys_tl (iproma) % p   (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % ph  (ilev) * zphys_tl (iproma) % ph  (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % t   (ilev) * zphys_tl (iproma) % t   (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % q   (ilev) * zphys_tl (iproma) % q   (ilev) 
         
             zip_ad = zip_ad + zphys_ad (iproma) % rfl (ilev) * zphys_tl (iproma) % rfl (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % sfl (ilev) * zphys_tl (iproma) % sfl (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % cwc (ilev) * zphys_tl (iproma) % cwc (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % cic (ilev) * zphys_tl (iproma) % cic (ilev) 
             zip_ad = zip_ad + zphys_ad (iproma) % cc  (ilev) * zphys_tl (iproma) % cc  (ilev) 
          enddo
      
          zip_ad = zip_ad + zphys_ad (iproma) % ph (klev+1) * zphys_tl (iproma) % ph (klev+1) 
          
          zip_ad = zip_ad + zphys_ad (iproma) % t2m * zphys_tl (iproma) % t2m 
          zip_ad = zip_ad + zphys_ad (iproma) % q2m * zphys_tl (iproma) % q2m 
          zip_ad = zip_ad + zphys_ad (iproma) % u10 * zphys_tl (iproma) % u10 
          zip_ad = zip_ad + zphys_ad (iproma) % v10 * zphys_tl (iproma) % v10 
          zip_ad = zip_ad + zphys_ad (iproma) % lsm * zphys_tl (iproma) % lsm 
          zip_ad = zip_ad + zphys_ad (iproma) % tsk * zphys_tl (iproma) % tsk 

!* Evaluate vs. machine precision   
          if (zip_tl == 0.0) then
              zz = 1.0_jprb
          else
              zz = zip_tl
          endif
          zmp = abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)
                    
!* Reject non-linear cases
!          if (any (abs (ztb_lin (iproma,1:kchannels) - 1.0_jprb) > 0.1_jprb) .or. zmp > 100.0_jprb) then
!              yd_mwave_rad (iproma) % screen = ibset (yd_mwave_rad (iproma) % screen, 9)              
!          endif
          
          write (0,"(a23,30(1x,f15.9))") 'MWAVE_OBSOP_ADTEST TL: ', &
          & yd_mwave_phys_fw (iproma) % slat, yd_mwave_phys_fw (iproma) % slon, yd_mwave_phys_fw (iproma) % clon, &
          & ztb_lin (iproma,1:kchannels)
          write (0,"(a23,30(1x,f15.9))") 'MWAVE_OBSOP_ADTEST AD: ', zip_tl, zip_ad, zmp
       endif
    enddo

endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',1,zhook_handle) 

end subroutine mwave_obsop_test
