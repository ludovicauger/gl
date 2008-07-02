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


!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_active         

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
              
type (mwave_phys_type) :: yl_phys_fw (kproma), yl_phys_tl (kproma), yl_phys_ad (kproma)
type (mwave_rad_type)  :: yl_zrad     (kproma)

real    (kind=jprb), dimension (kproma,kchannels) :: ztb_fw, ztb_fd, ztb_tl, ztb_lin

real    (kind=jprb) :: zip_tl, zip_ad, zz, zmp
integer (kind=jpim) :: i, ilev, ichannels

integer (kind=jpim), parameter :: jpks = kind (zz)

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',0,zhook_handle)

!* Local allocation
if (any (yd_mwave_rad (kstart:kend) % screen == mwave_active)) then 

  do i = kstart, kend
    yl_phys_fw (i) % nlevels   = klev
    yl_phys_fw (i) % nprofiles = kproma       

    yl_phys_fw (i) % p   => zphys_p_fw   (i,:)
    yl_phys_fw (i) % ph  => zphys_ph_fw  (i,:)
    yl_phys_fw (i) % t   => zphys_t_fw   (i,:)
    yl_phys_fw (i) % q   => zphys_q_fw   (i,:)
    yl_phys_fw (i) % rfl => zphys_rfl_fw (i,:)
    yl_phys_fw (i) % sfl => zphys_sfl_fw (i,:)
    yl_phys_fw (i) % cwc => zphys_cwc_fw (i,:)
    yl_phys_fw (i) % cic => zphys_cic_fw (i,:)
    yl_phys_fw (i) % cc  => zphys_cc_fw  (i,:)

    yl_phys_tl (i) % nlevels   = klev
    yl_phys_tl (i) % nprofiles = kproma       

    yl_phys_tl (i) % p   => zphys_p_tl   (i,:)
    yl_phys_tl (i) % ph  => zphys_ph_tl  (i,:)
    yl_phys_tl (i) % t   => zphys_t_tl   (i,:)
    yl_phys_tl (i) % q   => zphys_q_tl   (i,:)
    yl_phys_tl (i) % rfl => zphys_rfl_tl (i,:)
    yl_phys_tl (i) % sfl => zphys_sfl_tl (i,:)
    yl_phys_tl (i) % cwc => zphys_cwc_tl (i,:)
    yl_phys_tl (i) % cic => zphys_cic_tl (i,:)
    yl_phys_tl (i) % cc  => zphys_cc_tl  (i,:)

    yl_phys_ad (i) % nlevels   = klev
    yl_phys_ad (i) % nprofiles = kproma       

    yl_phys_ad (i) % p   => zphys_p_ad   (i,:)
    yl_phys_ad (i) % ph  => zphys_ph_ad  (i,:)
    yl_phys_ad (i) % t   => zphys_t_ad   (i,:)
    yl_phys_ad (i) % q   => zphys_q_ad   (i,:)
    yl_phys_ad (i) % rfl => zphys_rfl_ad (i,:)
    yl_phys_ad (i) % sfl => zphys_sfl_ad (i,:)
    yl_phys_ad (i) % cwc => zphys_cwc_ad (i,:)
    yl_phys_ad (i) % cic => zphys_cic_ad (i,:)
    yl_phys_ad (i) % cc  => zphys_cc_ad  (i,:)

    yl_zrad (i) % obs  => zrad_obs  (i,:)       
    yl_zrad (i) % fw   => zrad_fw   (i,:)       
    yl_zrad (i) % tl   => zrad_tl   (i,:)       
    yl_zrad (i) % ad   => zrad_ad   (i,:)       
    yl_zrad (i) % oerr => zrad_oerr (i,:)       
    yl_zrad (i) % bias => zrad_bias (i,:)

    yl_zrad (i) % screen = yd_mwave_rad (i) % screen
  enddo

  !*** Linearity test
  do i = kstart, kend
    yl_phys_fw (i) % p   (1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)  
    yl_phys_fw (i) % ph  (1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
    yl_phys_fw (i) % t   (1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev)  
    yl_phys_fw (i) % q   (1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev)  

    yl_phys_fw (i) % rfl (1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev)  
    yl_phys_fw (i) % sfl (1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev)  
    yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)  
    yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)  
    yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)  

    yl_phys_fw (i) % t2m            = yd_mwave_phys_fw (i) % t2m           
    yl_phys_fw (i) % q2m            = yd_mwave_phys_fw (i) % q2m           
    yl_phys_fw (i) % u10            = yd_mwave_phys_fw (i) % u10           
    yl_phys_fw (i) % v10            = yd_mwave_phys_fw (i) % v10           
    yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
    yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

    yl_phys_tl (i) % p   (1:klev)   = yd_mwave_phys_tl (i) % p   (1:klev)  
    yl_phys_tl (i) % ph  (1:klev+1) = yd_mwave_phys_tl (i) % ph  (1:klev+1)
    yl_phys_tl (i) % t   (1:klev)   = yd_mwave_phys_tl (i) % t   (1:klev)  
    yl_phys_tl (i) % q   (1:klev)   = yd_mwave_phys_tl (i) % q   (1:klev)  

    yl_phys_tl (i) % rfl (1:klev)   = yd_mwave_phys_tl (i) % rfl (1:klev)  
    yl_phys_tl (i) % sfl (1:klev)   = yd_mwave_phys_tl (i) % sfl (1:klev)  
    yl_phys_tl (i) % cwc (1:klev)   = yd_mwave_phys_tl (i) % cwc (1:klev)  
    yl_phys_tl (i) % cic (1:klev)   = yd_mwave_phys_tl (i) % cic (1:klev)  
    yl_phys_tl (i) % cc  (1:klev)   = yd_mwave_phys_tl (i) % cc  (1:klev)  

    yl_phys_tl (i) % t2m            = yd_mwave_phys_tl (i) % t2m           
    yl_phys_tl (i) % q2m            = yd_mwave_phys_tl (i) % q2m           
    yl_phys_tl (i) % u10            = yd_mwave_phys_tl (i) % u10           
    yl_phys_tl (i) % v10            = yd_mwave_phys_tl (i) % v10           
    yl_phys_tl (i) % lsm            = yd_mwave_phys_tl (i) % lsm           
    yl_phys_tl (i) % tsk            = yd_mwave_phys_tl (i) % tsk           
  enddo

  call mwave_obsop_tl (kstart, kend, kproma, klev, kchannels, yl_phys_fw, yl_phys_tl, yl_zrad)
                      
  do i = kstart, kend
    ztb_fw (i,1:kchannels) = yl_zrad (i) % fw (1:kchannels)
    ztb_tl (i,1:kchannels) = yl_zrad (i) % tl (1:kchannels)

    yl_phys_fw (i) % p   (1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % p   (1:klev)   
    yl_phys_fw (i) % ph  (1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1) &
                                    & + yd_mwave_phys_tl (i) % ph  (1:klev+1) 
    yl_phys_fw (i) % t   (1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % t   (1:klev)   
    yl_phys_fw (i) % q   (1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % q   (1:klev)   

    yl_phys_fw (i) % rfl (1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % rfl (1:klev)   
    yl_phys_fw (i) % sfl (1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % sfl (1:klev)   
    yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % cwc (1:klev)   
    yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % cic (1:klev)   
    yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)   &
                                    & + yd_mwave_phys_tl (i) % cc  (1:klev)   

    yl_phys_fw (i) % t2m = yd_mwave_phys_fw (i) % t2m + yd_mwave_phys_tl (i) % t2m            
    yl_phys_fw (i) % q2m = yd_mwave_phys_fw (i) % q2m + yd_mwave_phys_tl (i) % q2m            
    yl_phys_fw (i) % u10 = yd_mwave_phys_fw (i) % u10 + yd_mwave_phys_tl (i) % u10            
    yl_phys_fw (i) % v10 = yd_mwave_phys_fw (i) % v10 + yd_mwave_phys_tl (i) % v10            
    yl_phys_fw (i) % lsm = yd_mwave_phys_fw (i) % lsm + yd_mwave_phys_tl (i) % lsm            
    yl_phys_fw (i) % tsk = yd_mwave_phys_fw (i) % tsk + yd_mwave_phys_tl (i) % tsk            
  enddo
  
  call mwave_obsop (kstart, kend, kproma, klev, kchannels, yl_phys_fw, yl_zrad)
                    
  do i = kstart, kend 
    if (yd_mwave_rad (i) % screen == mwave_active) then   
      ztb_fd  (i,1:kchannels) = yl_zrad (i) % fw (1:kchannels)
      ztb_lin (i,1:kchannels) = 999.9_jprb
          
      where (ztb_tl (i,1:kchannels) /= 0.0_jprb) ztb_lin (i,1:kchannels) = (ztb_fd (i,1:kchannels) &
                                                       & - ztb_fw  (i,1:kchannels)) / ztb_tl (i,1:kchannels)
    endif
  enddo

  !*** Adjoint test
  !* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
  do i = kstart, kend 
    yl_phys_fw (i) % p   (1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)  
    yl_phys_fw (i) % ph  (1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
    yl_phys_fw (i) % t   (1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev)  
    yl_phys_fw (i) % q   (1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev)  

    yl_phys_fw (i) % rfl (1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev)  
    yl_phys_fw (i) % sfl (1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev)  
    yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)  
    yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)  
    yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)  

    yl_phys_fw (i) % t2m            = yd_mwave_phys_fw (i) % t2m           
    yl_phys_fw (i) % q2m            = yd_mwave_phys_fw (i) % q2m           
    yl_phys_fw (i) % u10            = yd_mwave_phys_fw (i) % u10           
    yl_phys_fw (i) % v10            = yd_mwave_phys_fw (i) % v10           
    yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
    yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

    !* Initialize
    yl_phys_ad (i) % p   (1:klev)   = 0.0_jprb
    yl_phys_ad (i) % ph  (1:klev+1) = 0.0_jprb 
    yl_phys_ad (i) % t   (1:klev)   = 0.0_jprb 
    yl_phys_ad (i) % q   (1:klev)   = 0.0_jprb 

    yl_phys_ad (i) % rfl (1:klev)   = 0.0_jprb 
    yl_phys_ad (i) % sfl (1:klev)   = 0.0_jprb 
    yl_phys_ad (i) % cwc (1:klev)   = 0.0_jprb 
    yl_phys_ad (i) % cic (1:klev)   = 0.0_jprb 
    yl_phys_ad (i) % cc  (1:klev)   = 0.0_jprb 

    yl_phys_ad (i) % t2m            = 0.0_jprb 
    yl_phys_ad (i) % q2m            = 0.0_jprb 
    yl_phys_ad (i) % u10            = 0.0_jprb 
    yl_phys_ad (i) % v10            = 0.0_jprb 
    yl_phys_ad (i) % lsm            = 0.0_jprb 
    yl_phys_ad (i) % tsk            = 0.0_jprb
      
    yl_zrad (i) % ad (1:kchannels) = ztb_tl (i,1:kchannels)
  enddo
      
  call mwave_obsop_ad (kstart, kend, kproma, klev, kchannels, yl_phys_fw, yl_phys_ad, yl_zrad)
 
  do i = kstart, kend                     
    zip_tl = 0.0_jprb
    zip_ad = 0.0_jprb
   
    if (yd_mwave_rad (i) % screen == mwave_active) then   
      !* 1st scalar product: operator output   
      do ichannels = 1, kchannels
        zip_tl = zip_tl + ztb_tl (i,ichannels) * ztb_tl (i,ichannels)
      enddo
             
      !* 2nd scalar product: operator input   
      do ilev = 1, klev
        zip_ad = zip_ad + yl_phys_ad (i) % p   (ilev) * yl_phys_tl (i) % p   (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % ph  (ilev) * yl_phys_tl (i) % ph  (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % t   (ilev) * yl_phys_tl (i) % t   (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % q   (ilev) * yl_phys_tl (i) % q   (ilev) 

        zip_ad = zip_ad + yl_phys_ad (i) % rfl (ilev) * yl_phys_tl (i) % rfl (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % sfl (ilev) * yl_phys_tl (i) % sfl (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % cwc (ilev) * yl_phys_tl (i) % cwc (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % cic (ilev) * yl_phys_tl (i) % cic (ilev) 
        zip_ad = zip_ad + yl_phys_ad (i) % cc  (ilev) * yl_phys_tl (i) % cc  (ilev) 
      enddo
      
      zip_ad = zip_ad + yl_phys_ad (i) % ph (klev+1) * yl_phys_tl (i) % ph (klev+1) 
          
      zip_ad = zip_ad + yl_phys_ad (i) % t2m * yl_phys_tl (i) % t2m 
      zip_ad = zip_ad + yl_phys_ad (i) % q2m * yl_phys_tl (i) % q2m 
      zip_ad = zip_ad + yl_phys_ad (i) % u10 * yl_phys_tl (i) % u10 
      zip_ad = zip_ad + yl_phys_ad (i) % v10 * yl_phys_tl (i) % v10 
      zip_ad = zip_ad + yl_phys_ad (i) % lsm * yl_phys_tl (i) % lsm 
      zip_ad = zip_ad + yl_phys_ad (i) % tsk * yl_phys_tl (i) % tsk 

      !* Evaluate vs. machine precision   
      if (zip_tl == 0.0) then
          zz = 1.0_jprb
      else
          zz = zip_tl
      endif
      zmp = abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)
                    
      !* Reject non-linear cases
      !          if (any (abs (ztb_lin (i,1:kchannels) - 1.0_jprb) > 0.1_jprb) .or. zmp > 100.0_jprb) then
      !              yd_mwave_rad (i) % screen = ibset (yd_mwave_rad (i) % screen, mwave_nonlinear)              
      !          endif
          
      write (0,"(a23,30(1x,f15.9))") 'MWAVE_OBSOP_ADTEST TL: ', &
      & yd_mwave_phys_fw (i) % slat, yd_mwave_phys_fw (i) % slon, yd_mwave_phys_fw (i) % clon, &
      & ztb_lin (i,1:kchannels)
      write (0,"(a23,30(1x,f15.9))") 'MWAVE_OBSOP_ADTEST AD: ', zip_tl, zip_ad, zmp
    endif
  enddo

endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',1,zhook_handle) 

end subroutine mwave_obsop_test
