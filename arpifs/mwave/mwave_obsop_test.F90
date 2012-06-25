subroutine mwave_obsop_test (kstart, kend, kproma, klev, kmaxchannels, &       ! in: dimensions        
                          &  yd_mwave_phys_fw, yd_mwave_phys_tl, yd_mwave_rad) ! in: 2d/3d fields, FW/TL

!**** Linearity and adjoint tests of observation operator for 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    December 2005

!     1. Call MWAVE_OBSOP
!     2. Call MWAVE_OBSOP_TL
!     3. Call MWAVE_OBSOP with different scaling factor for finite differences
!     4. Call MWAVE_OBSOP_TL with fixed (small) perturbation
!     5. Call MWAVE_OBSOP_AD with TL perturbation
!     6. Print results to log file

!     MWAVE_OBSOP_TEST is called from MWAVE_OBSOP_SCREEN 

!     Modifications:
!     September 2006, P. Bauer, Use new F90   types
!     07 May 2008     A. Geer   Multiple sensor version


!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

use yomlun  , only: nulout, nulerr
USE YOMMP    , ONLY : MYPROC ! AJGDB
!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, mwave_active, n_satsens, mwave_id         
use yomcst,   only: rpi
implicit none
         
!* Common variables
integer (kind=jpim), intent    (in) :: kstart, kend, kproma, klev, kmaxchannels

type (mwave_phys_type), intent (in) :: yd_mwave_phys_fw (kproma), yd_mwave_phys_tl (kproma)
type (mwave_rad_type) , intent (in) :: yd_mwave_rad     (kproma, n_satsens)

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
              
type (mwave_phys_type) :: yl_phys_fw (kproma), yl_phys_tl (kproma), yl_phys_ad (kproma)
type (mwave_rad_type)  :: yl_zrad    (kproma, n_satsens)

real (kind=jprb), dimension (kproma,kmaxchannels,n_satsens) :: ztb_fw, ztb_fd, ztb_tl, ztb_lin

real    (kind=jprb) :: zip_tl, zip_ad, zz, zmp, zdtor
integer (kind=jpim) :: i, ilev, ichannels, jsat, inchan

integer (kind=jpim), parameter :: jpks = kind (zz)

integer (kind=jpim) :: nsat, usat ! AJGDB
Character (len=20)  :: ufname, mpname ! AJGDB

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',0,zhook_handle)

zdtor = rpi / 180.0_JPRB 

!* Local allocation
do i = kstart, kend
  yl_phys_fw (i) % nlevels   = klev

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

  yl_phys_ad (i) % p   => zphys_p_ad   (i,:)
  yl_phys_ad (i) % ph  => zphys_ph_ad  (i,:)
  yl_phys_ad (i) % t   => zphys_t_ad   (i,:)
  yl_phys_ad (i) % q   => zphys_q_ad   (i,:)
  yl_phys_ad (i) % rfl => zphys_rfl_ad (i,:)
  yl_phys_ad (i) % sfl => zphys_sfl_ad (i,:)
  yl_phys_ad (i) % cwc => zphys_cwc_ad (i,:)
  yl_phys_ad (i) % cic => zphys_cic_ad (i,:)
  yl_phys_ad (i) % cc  => zphys_cc_ad  (i,:)

enddo

yl_zrad (kstart:kend,:) % screen = yd_mwave_rad (kstart:kend,:) % screen
yl_zrad (kstart:kend,:) % zenith = yd_mwave_rad (kstart:kend,:) % zenith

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
  yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

  yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
  yl_phys_fw (i) % sim            = yd_mwave_phys_fw (i) % sim      
  yl_phys_fw (i) % slat           = yd_mwave_phys_fw (i) % slat      
  yl_phys_fw (i) % slon           = yd_mwave_phys_fw (i) % slon         
  yl_phys_fw (i) % clon           = yd_mwave_phys_fw (i) % clon  
  yl_phys_fw (i) % orog           = yd_mwave_phys_fw (i) % orog  
 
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
  yl_phys_tl (i) % tsk            = yd_mwave_phys_tl (i) % tsk        

  yl_phys_tl (i) % lsm            = 0.0_JPRB  
  yl_phys_tl (i) % sim            = 0.0_JPRB      
  yl_phys_tl (i) % slat           = 0.0_JPRB      
  yl_phys_tl (i) % slon           = 0.0_JPRB         
  yl_phys_tl (i) % clon           = 0.0_JPRB  
  yl_phys_tl (i) % orog           = 0.0_JPRB 
   
enddo

call mwave_obsop_tl (kstart, kend, kproma, klev, kmaxchannels, yl_phys_fw, yl_phys_tl, yl_zrad)
                     
do i = kstart, kend
  do jsat = 1, n_satsens 
    ztb_fw (i,1:kmaxchannels,jsat) = yl_zrad (i,jsat) % fw (1:kmaxchannels)
    ztb_tl (i,1:kmaxchannels,jsat) = yl_zrad (i,jsat) % tl (1:kmaxchannels)
  enddo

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
  yl_phys_fw (i) % tsk = yd_mwave_phys_fw (i) % tsk + yd_mwave_phys_tl (i) % tsk            
enddo

call mwave_obsop (kstart, kend, kproma, klev, kmaxchannels, yl_phys_fw, yl_zrad)

do jsat = 1, n_satsens 
  inchan = mwave_id(jsat) % nchannels                   
  do i = kstart, kend 

    ! Sometimes adding FW to TL gives negative Q and a failure code, so ignore those
    ! by checking yl_zrad rather than yd_mwave_rad
    if (yl_zrad (i,jsat) % screen == mwave_active) then   

      ztb_fd  (i,1:inchan,jsat) = yl_zrad (i,jsat) % fw (1:inchan)
      ztb_lin (i,1:inchan,jsat) = 999.9_jprb

      where (ztb_tl (i,1:inchan,jsat) /= 0.0_jprb) ztb_lin (i,1:inchan,jsat) = &
        & (ztb_fd (i,1:inchan,jsat) - ztb_fw  (i,1:inchan,jsat)) / ztb_tl (i,1:inchan,jsat)

      write (nulerr,"(a23,i5,1x,i5,1x,f10.5,1x,f10.5,30(1x,f10.5))") &
        & 'MWAVE_OBSOP_TEST TL: ', i, jsat, &
        & asin(yd_mwave_phys_fw (i) % slat)/zdtor, asin(yd_mwave_phys_fw (i) % slon)/zdtor, &
        & ztb_lin (i,1:inchan,jsat)

    endif
  enddo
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
  yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

  yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
  yl_phys_fw (i) % sim            = yd_mwave_phys_fw (i) % sim      
  yl_phys_fw (i) % slat           = yd_mwave_phys_fw (i) % slat      
  yl_phys_fw (i) % slon           = yd_mwave_phys_fw (i) % slon         
  yl_phys_fw (i) % clon           = yd_mwave_phys_fw (i) % clon  
  yl_phys_fw (i) % orog           = yd_mwave_phys_fw (i) % orog  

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
  yl_phys_ad (i) % tsk            = 0.0_jprb

  yl_phys_ad (i) % lsm            = 0.0_jprb 
  yl_phys_ad (i) % sim            = 0.0_JPRB      
  yl_phys_ad (i) % slat           = 0.0_JPRB      
  yl_phys_ad (i) % slon           = 0.0_JPRB         
  yl_phys_ad (i) % clon           = 0.0_JPRB  
  yl_phys_ad (i) % orog           = 0.0_JPRB 

  do jsat = 1, n_satsens 
    yl_zrad (i,jsat) % ad (1:kmaxchannels) = ztb_tl (i,1:kmaxchannels,jsat)
    yl_zrad (i,jsat) % screen = yd_mwave_rad (i,jsat) % screen
    yl_zrad (i,jsat) % zenith = yd_mwave_rad (i,jsat) % zenith
  enddo
enddo
      
call mwave_obsop_ad (kstart, kend, kproma, klev, kmaxchannels, yl_phys_fw, yl_phys_ad, yl_zrad)

zip_tl = 0.0_jprb
zip_ad = 0.0_jprb

!* 1st scalar product: operator output   
do jsat = 1, n_satsens 
  inchan = mwave_id(jsat) % nchannels                   
 
  do i = kstart, kend                     
   
    if (yd_mwave_rad (i,jsat) % screen == mwave_active) then   
      do ichannels = 1, inchan
        zip_tl = zip_tl + ztb_tl (i,ichannels,jsat) * ztb_tl (i,ichannels,jsat)
      enddo
    endif
  enddo
enddo
         
!* 2nd scalar product: operator input   
do i = kstart, kend                     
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
  zip_ad = zip_ad + yl_phys_ad (i) % tsk * yl_phys_tl (i) % tsk 

enddo

!* Evaluate vs. machine precision  
if (any(yd_mwave_rad (:,:) % screen == mwave_active)) then 
  if (zip_tl == 0.0) then
      zz = 1.0_jprb
  else
      zz = zip_tl
  endif
  zmp = abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)

  write (nulerr,"(a23,1x,F20.1,2(1x,e30.10))") 'MWAVE_OBSOP_TEST AD: ', zmp, zip_tl, zip_ad

  ! AJGDB code from here on
  if ( zmp > 50000.0_JPRB ) then

    ! Search by profile for a single failing observation - is there one?
    do i = kstart, kend  
    
      zip_tl = 0.0_jprb
      zip_ad = 0.0_jprb
      nsat = 0
      usat = 99

      !* 1st scalar product: operator output   
      do jsat = 1, n_satsens 
        inchan = mwave_id(jsat) % nchannels                          
        if (yd_mwave_rad (i,jsat) % screen == mwave_active) then   
          nsat = nsat + 1
          usat = jsat
          do ichannels = 1, inchan
            zip_tl = zip_tl + ztb_tl (i,ichannels,jsat) * ztb_tl (i,ichannels,jsat)
          enddo
        endif

      enddo

      if ( nsat > 1 ) then
        write(nulerr,*) 'AJGDB: ',i,' too many satellites - giving up'
      else
         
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
        zip_ad = zip_ad + yl_phys_ad (i) % tsk * yl_phys_tl (i) % tsk 

        !* Evaluate vs. machine precision  
        zmp = 0.0_JPRB
        if (any(yd_mwave_rad (i,:) % screen == mwave_active)) then 
          if (zip_tl == 0.0) then
              zz = 1.0_jprb
          else
              zz = zip_tl
          endif
          zmp = abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)
        else
          write(nulerr,*) 'AJGDB: no good data in this profile: ', i
        endif

        if( zmp > 50000.0_JPRB .and.  zip_ad == 0) then 

            write(nulerr,*) 'AJGDB: 0AD P',  yl_phys_ad (i) % p  
            write(nulerr,*) 'AJGDB: 0AD PH', yl_phys_ad (i) % ph 
            write(nulerr,*) 'AJGDB: 0AD T', yl_phys_ad (i) % t   
            write(nulerr,*) 'AJGDB: 0AD Q', yl_phys_ad (i) % q  

            write(nulerr,*) 'AJGDB: 0AD RFL', yl_phys_ad (i) % rfl 
            write(nulerr,*) 'AJGDB: 0AD SFL', yl_phys_ad (i) % sfl 
            write(nulerr,*) 'AJGDB: 0AD CWC', yl_phys_ad (i) % cwc  
            write(nulerr,*) 'AJGDB: 0AD CIC', yl_phys_ad (i) % cic  
            write(nulerr,*) 'AJGDB: 0AD CC',  yl_phys_ad (i) % cc   

            write(nulerr,*) 'AJGDB: 0AD T2M etc.', ilev, yl_phys_ad (i) % t2m, yl_phys_ad (i) % q2m, &
             & yl_phys_ad (i) % u10, yl_phys_ad (i) % v10, yl_phys_ad (i) % lsm, yl_phys_ad (i) % tsk, &
             & yl_phys_ad (i) % tsk, yl_phys_ad (i) % sim, yl_phys_ad (i) % slat, yl_phys_ad (i) % slon, &
             & yl_phys_ad (i) % clon, yl_phys_ad (i) % orog 

            write(nulerr,*) 'AJGDB: 0TL P',  yl_phys_tl (i) % p  
            write(nulerr,*) 'AJGDB: 0TL PH', yl_phys_tl (i) % ph 
            write(nulerr,*) 'AJGDB: 0TL T', yl_phys_tl (i) % t   
            write(nulerr,*) 'AJGDB: 0TL Q', yl_phys_tl (i) % q  

            write(nulerr,*) 'AJGDB: 0TL RFL', yl_phys_tl (i) % rfl 
            write(nulerr,*) 'AJGDB: 0TL SFL', yl_phys_tl (i) % sfl 
            write(nulerr,*) 'AJGDB: 0TL CWC', yl_phys_tl (i) % cwc  
            write(nulerr,*) 'AJGDB: 0TL CIC', yl_phys_tl (i) % cic  
            write(nulerr,*) 'AJGDB: 0TL CC',  yl_phys_tl (i) % cc   

            write(nulerr,*) 'AJGDB: 0TL T2M etc.', ilev, yl_phys_tl (i) % t2m, yl_phys_tl (i) % q2m, &
             & yl_phys_tl (i) % u10, yl_phys_tl (i) % v10, yl_phys_tl (i) % lsm, yl_phys_tl (i) % tsk, &
             & yl_phys_tl (i) % tsk, yl_phys_tl (i) % sim, yl_phys_tl (i) % slat, yl_phys_tl (i) % slon, &
             & yl_phys_tl (i) % clon, yl_phys_tl (i) % orog 

        endif 

        if( zmp > 50.0_JPRB ) then

          write(nulerr,*) 'AJGDB: rogue profile found: ', i, nsat, usat, zmp, zip_tl, zip_ad

          write(nulerr,*) 'AJGDB: rogue tb fw:', ztb_fw (i,:,usat)
          write(nulerr,*) 'AJGDB: rogue tb tl:', ztb_tl (i,:,usat)

          write(ufname,'(f20.0)') zmp
          write(mpname,'(i3)') MYPROC
          open(unit=74,file='rogue_'//trim(adjustl(mpname))//'_'//trim(adjustl(ufname)),form='UNFORMATTED')

          write(74) usat,klev

          write(74)  yl_phys_fw (i) % p    
          write(74)  yl_phys_fw (i) % ph  
          write(74)  yl_phys_fw (i) % t    
          write(74)  yl_phys_fw (i) % q   

          write(74)  yl_phys_fw (i) % rfl  
          write(74)  yl_phys_fw (i) % sfl 
          write(74)  yl_phys_fw (i) % cwc  
          write(74)  yl_phys_fw (i) % cic 
          write(74)  yl_phys_fw (i) % cc  

          write(74)  yl_phys_fw (i) % t2m         
          write(74)  yl_phys_fw (i) % q2m         
          write(74)  yl_phys_fw (i) % u10            
          write(74)  yl_phys_fw (i) % v10           
          write(74)  yl_phys_fw (i) % lsm            
          write(74)  yl_phys_fw (i) % tsk  

          write(74)  yd_mwave_rad (i,usat) % zenith
       
          write(74)  yl_phys_tl (i) % p    
          write(74)  yl_phys_tl (i) % ph  
          write(74)  yl_phys_tl (i) % t    
          write(74)  yl_phys_tl (i) % q   

          write(74)  yl_phys_tl (i) % rfl  
          write(74)  yl_phys_tl (i) % sfl 
          write(74)  yl_phys_tl (i) % cwc  
          write(74)  yl_phys_tl (i) % cic 
          write(74)  yl_phys_tl (i) % cc  

          write(74)  yl_phys_tl (i) % t2m         
          write(74)  yl_phys_tl (i) % q2m         
          write(74)  yl_phys_tl (i) % u10            
          write(74)  yl_phys_tl (i) % v10           
          write(74)  yl_phys_tl (i) % lsm            
          write(74)  yl_phys_tl (i) % tsk   
   
          close(74)
        else
          write(nulerr,*) 'AJGDB: ',i,' zmp: ',zmp,' too low - giving up'
        endif

      endif
    enddo
  endif
  ! AJGDB end

endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',1,zhook_handle) 

end subroutine mwave_obsop_test
