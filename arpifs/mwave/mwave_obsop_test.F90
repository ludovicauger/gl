subroutine mwave_obsop_test (kobs, klev, kmaxchannels, &       ! in: dimensions     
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
!     10 June 2009    A. Geer   Passive mode enabled; per-channel status flag
!     16-Dec-2009     F. Karbou Surface emissivity estimation
!     21-Sep-2010     A. Geer   All-sky AMSU-A

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

use yomlun  , only: nulerr
!* IFS
use yommwave, only: mwave_phys_type, mwave_rad_type, n_satsens, mwave_id, &    
 & mwave_ok, mwave_ok_a1, mwave_ok_a3     
use yomcst,   only: rpi
implicit none
         
!* Common variables
integer (kind=jpim), intent    (in) :: kobs, klev, kmaxchannels

type (mwave_phys_type), intent (in) :: yd_mwave_phys_fw (kobs), yd_mwave_phys_tl (kobs)
type (mwave_rad_type) , intent (in) :: yd_mwave_rad     (kobs)

!* Local variables
integer (kind=jpim), parameter :: jphys = 3
real (kind=jprb), target :: zphys_p    (kobs,klev,jphys)
real (kind=jprb), target :: zphys_ph   (kobs,klev+1,jphys)
real (kind=jprb), target :: zphys_t    (kobs,klev,jphys)
real (kind=jprb), target :: zphys_z    (kobs,klev,jphys)
real (kind=jprb), target :: zphys_q    (kobs,klev,jphys)
real (kind=jprb), target :: zphys_cc   (kobs,klev,jphys)
real (kind=jprb), target :: zphys_cwc  (kobs,klev,jphys)
real (kind=jprb), target :: zphys_cic  (kobs,klev,jphys)
real (kind=jprb), target :: zphys_rfl  (kobs,klev,jphys)
real (kind=jprb), target :: zphys_sfl  (kobs,klev,jphys)
real (kind=jprb), target :: zphys_crfl (kobs,klev,jphys)
real (kind=jprb), target :: zphys_csfl (kobs,klev,jphys)
real (kind=jprb), target :: zphys_pfrc (kobs,klev,jphys)
real (kind=jprb), target :: zphys_u10  (kobs,jphys) 
real (kind=jprb), target :: zphys_v10  (kobs,jphys) 
real (kind=jprb), target :: zphys_t2m  (kobs,jphys)
real (kind=jprb), target :: zphys_q2m  (kobs,jphys)
real (kind=jprb), target :: zphys_tsk  (kobs,jphys) 
real (kind=jprb), target :: zphys_lsm  (kobs,jphys)
real (kind=jprb), target :: zphys_sim  (kobs,jphys)
real (kind=jprb), target :: zphys_orog (kobs,jphys)
              
type (mwave_phys_type) :: yl_phys_fw (kobs), yl_phys_tl (kobs), yl_phys_ad (kobs)
type (mwave_rad_type)  :: yl_zrad    (size(yd_mwave_rad))

real (kind=jprb), dimension (kobs,kmaxchannels) :: ztb_fw, ztb_fd, ztb_tl, ztb_lin
real (kind=jprb), dimension (kobs,kmaxchannels) :: zee_fw

real    (kind=jprb) :: zip_tl, zip_ad, zz, zmp, zdtor
integer (kind=jpim) :: i, ilev, ichannels, jsat, inchan, inallobs

integer (kind=jpim), parameter :: jpks = kind (zz)

! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "mwave_obsop.intfb.h"
#include "mwave_obsop_tl.intfb.h"
#include "mwave_obsop_ad.intfb.h"

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',0,zhook_handle)

inallobs = size(yd_mwave_rad)

zdtor = rpi / 180.0_JPRB 

!* Local allocation
do i = 1, kobs
  yl_phys_fw (i) % nlevels   = klev

  yl_phys_fw (i) % p   => zphys_p   (i,:,1)
  yl_phys_fw (i) % ph  => zphys_ph  (i,:,1)
  yl_phys_fw (i) % t   => zphys_t   (i,:,1)
  yl_phys_fw (i) % z   => zphys_z   (i,:,1)
  yl_phys_fw (i) % q   => zphys_q   (i,:,1)
  yl_phys_fw (i) % rfl => zphys_rfl (i,:,1)
  yl_phys_fw (i) % sfl => zphys_sfl (i,:,1)
  yl_phys_fw (i) % crfl => zphys_crfl (i,:,1)
  yl_phys_fw (i) % csfl => zphys_csfl (i,:,1)
  yl_phys_fw (i) % cwc => zphys_cwc   (i,:,1)
  yl_phys_fw (i) % cic => zphys_cic   (i,:,1)
  yl_phys_fw (i) % cc  => zphys_cc    (i,:,1)
  yl_phys_fw (i) % pfrc => zphys_pfrc (i,:,1)
  yl_phys_fw (i) % u10   => zphys_u10 (i,1)
  yl_phys_fw (i) % v10   => zphys_v10 (i,1)
  yl_phys_fw (i) % t2m   => zphys_t2m (i,1)
  yl_phys_fw (i) % q2m   => zphys_q2m (i,1)
  yl_phys_fw (i) % tsk   => zphys_tsk (i,1)
  yl_phys_fw (i) % lsm   => zphys_lsm (i,1)
  yl_phys_fw (i) % sim   => zphys_sim (i,1)
  yl_phys_fw (i) % orog  => zphys_orog (i,1)

  yl_phys_tl (i) % nlevels   = klev 

  yl_phys_tl (i) % p   => zphys_p   (i,:,2)
  yl_phys_tl (i) % ph  => zphys_ph  (i,:,2)
  yl_phys_tl (i) % t   => zphys_t   (i,:,2)
  yl_phys_tl (i) % z   => zphys_z   (i,:,2)
  yl_phys_tl (i) % q   => zphys_q   (i,:,2)
  yl_phys_tl (i) % rfl => zphys_rfl (i,:,2)
  yl_phys_tl (i) % sfl => zphys_sfl (i,:,2)
  yl_phys_tl (i) % crfl => zphys_crfl (i,:,2)
  yl_phys_tl (i) % csfl => zphys_csfl (i,:,2)
  yl_phys_tl (i) % cwc => zphys_cwc (i,:,2)
  yl_phys_tl (i) % cic => zphys_cic (i,:,2)
  yl_phys_tl (i) % cc  => zphys_cc  (i,:,2)
  yl_phys_tl (i) % pfrc => zphys_pfrc (i,:,2)
  yl_phys_tl (i) % u10   => zphys_u10 (i,2)
  yl_phys_tl (i) % v10   => zphys_v10 (i,2)
  yl_phys_tl (i) % t2m   => zphys_t2m (i,2)
  yl_phys_tl (i) % q2m   => zphys_q2m (i,2)
  yl_phys_tl (i) % tsk   => zphys_tsk (i,2)
  yl_phys_tl (i) % lsm   => zphys_lsm (i,2)
  yl_phys_tl (i) % sim   => zphys_sim (i,2)
  yl_phys_tl (i) % orog  => zphys_orog (i,2)

  yl_phys_ad (i) % nlevels   = klev    

  yl_phys_ad (i) % p   => zphys_p   (i,:,3)
  yl_phys_ad (i) % ph  => zphys_ph  (i,:,3)
  yl_phys_ad (i) % t   => zphys_t   (i,:,3)
  yl_phys_ad (i) % z   => zphys_z   (i,:,3)
  yl_phys_ad (i) % q   => zphys_q   (i,:,3)
  yl_phys_ad (i) % rfl => zphys_rfl (i,:,3)
  yl_phys_ad (i) % sfl => zphys_sfl (i,:,3)
  yl_phys_ad (i) % crfl => zphys_crfl (i,:,3)
  yl_phys_ad (i) % csfl => zphys_csfl (i,:,3)
  yl_phys_ad (i) % cwc => zphys_cwc (i,:,3)
  yl_phys_ad (i) % cic => zphys_cic (i,:,3)
  yl_phys_ad (i) % cc  => zphys_cc  (i,:,3)
  yl_phys_ad (i) % pfrc => zphys_pfrc (i,:,3)
  yl_phys_ad (i) % u10   => zphys_u10 (i,3)
  yl_phys_ad (i) % v10   => zphys_v10 (i,3)
  yl_phys_ad (i) % t2m   => zphys_t2m (i,3)
  yl_phys_ad (i) % q2m   => zphys_q2m (i,3)
  yl_phys_ad (i) % tsk   => zphys_tsk (i,3)
  yl_phys_ad (i) % lsm   => zphys_lsm (i,3)
  yl_phys_ad (i) % sim   => zphys_sim (i,3)
  yl_phys_ad (i) % orog  => zphys_orog (i,3)
enddo

do i = 1, inallobs       
  yl_zrad (i) = yd_mwave_rad (i)
enddo

!*** Linearity test
do i = 1, kobs
  yl_phys_fw (i) % p   (1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)  
  yl_phys_fw (i) % ph  (1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
  yl_phys_fw (i) % t   (1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev)  
  yl_phys_fw (i) % q   (1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev)  

  yl_phys_fw (i) % rfl (1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev)  
  yl_phys_fw (i) % sfl (1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev)  
  yl_phys_fw (i) % crfl (1:klev)  = yd_mwave_phys_fw (i) % crfl (1:klev)  
  yl_phys_fw (i) % csfl (1:klev)  = yd_mwave_phys_fw (i) % csfl (1:klev) 
  yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)  
  yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)  
  yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)  
  yl_phys_fw (i) % pfrc(1:klev)   = yd_mwave_phys_fw (i) % pfrc(1:klev)  

  yl_phys_fw (i) % t2m            = yd_mwave_phys_fw (i) % t2m           
  yl_phys_fw (i) % q2m            = yd_mwave_phys_fw (i) % q2m           
  yl_phys_fw (i) % u10            = yd_mwave_phys_fw (i) % u10           
  yl_phys_fw (i) % v10            = yd_mwave_phys_fw (i) % v10           
  yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

  yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
  yl_phys_fw (i) % sim            = yd_mwave_phys_fw (i) % sim      
  yl_phys_fw (i) % orog           = yd_mwave_phys_fw (i) % orog  
 
  yl_phys_tl (i) % p   (1:klev)   = yd_mwave_phys_tl (i) % p   (1:klev)  
  yl_phys_tl (i) % ph  (1:klev+1) = yd_mwave_phys_tl (i) % ph  (1:klev+1)
  yl_phys_tl (i) % t   (1:klev)   = yd_mwave_phys_tl (i) % t   (1:klev)  
  yl_phys_tl (i) % q   (1:klev)   = yd_mwave_phys_tl (i) % q   (1:klev)  

  yl_phys_tl (i) % rfl (1:klev)   = yd_mwave_phys_tl (i) % rfl (1:klev)  
  yl_phys_tl (i) % sfl (1:klev)   = yd_mwave_phys_tl (i) % sfl (1:klev)  
  yl_phys_tl (i) % crfl (1:klev)  = yd_mwave_phys_tl (i) % crfl (1:klev)  
  yl_phys_tl (i) % csfl (1:klev)  = yd_mwave_phys_tl (i) % csfl (1:klev) 
  yl_phys_tl (i) % cwc (1:klev)   = yd_mwave_phys_tl (i) % cwc (1:klev)  
  yl_phys_tl (i) % cic (1:klev)   = yd_mwave_phys_tl (i) % cic (1:klev)  
  yl_phys_tl (i) % cc  (1:klev)   = yd_mwave_phys_tl (i) % cc  (1:klev)  
  yl_phys_tl (i) % pfrc(1:klev)   = yd_mwave_phys_tl (i) % pfrc(1:klev)  

  yl_phys_tl (i) % t2m            = yd_mwave_phys_tl (i) % t2m           
  yl_phys_tl (i) % q2m            = yd_mwave_phys_tl (i) % q2m           
  yl_phys_tl (i) % u10            = yd_mwave_phys_tl (i) % u10           
  yl_phys_tl (i) % v10            = yd_mwave_phys_tl (i) % v10                  
  yl_phys_tl (i) % tsk            = yd_mwave_phys_tl (i) % tsk        

  yl_phys_tl (i) % lsm            = 0.0_JPRB  
  yl_phys_tl (i) % sim            = 0.0_JPRB      
  yl_phys_tl (i) % orog           = 0.0_JPRB 
   
enddo

call mwave_obsop_tl (kobs, klev, kmaxchannels, yl_phys_fw, yl_phys_tl, yl_zrad, ldmwave_adtest = .true.)
                     
do i = 1, kobs

  ztb_fw (i,1:kmaxchannels) = yl_zrad (i) % fw (1:kmaxchannels)
  ztb_tl (i,1:kmaxchannels) = yl_zrad (i) % tl (1:kmaxchannels)
  zee_fw (i,1:kmaxchannels) = yl_zrad (i) % pers1 (1:kmaxchannels)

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
  yl_phys_fw (i) % crfl (1:klev)   = yd_mwave_phys_fw (i) % crfl (1:klev)   &
                                  & + yd_mwave_phys_tl (i) % crfl (1:klev)   
  yl_phys_fw (i) % csfl (1:klev)   = yd_mwave_phys_fw (i) % csfl (1:klev)   &
                                  & + yd_mwave_phys_tl (i) % csfl (1:klev)   
  yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)   &
                                  & + yd_mwave_phys_tl (i) % cwc (1:klev)   
  yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)   &
                                  & + yd_mwave_phys_tl (i) % cic (1:klev)   
  yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)   &
                                  & + yd_mwave_phys_tl (i) % cc  (1:klev)   
  yl_phys_fw (i) % pfrc(1:klev)   = yd_mwave_phys_fw (i) % pfrc(1:klev)   &
                                  & + yd_mwave_phys_tl (i) % pfrc(1:klev)   

  yl_phys_fw (i) % t2m = yd_mwave_phys_fw (i) % t2m + yd_mwave_phys_tl (i) % t2m            
  yl_phys_fw (i) % q2m = yd_mwave_phys_fw (i) % q2m + yd_mwave_phys_tl (i) % q2m            
  yl_phys_fw (i) % u10 = yd_mwave_phys_fw (i) % u10 + yd_mwave_phys_tl (i) % u10            
  yl_phys_fw (i) % v10 = yd_mwave_phys_fw (i) % v10 + yd_mwave_phys_tl (i) % v10         
  yl_phys_fw (i) % tsk = yd_mwave_phys_fw (i) % tsk + yd_mwave_phys_tl (i) % tsk            
enddo

call mwave_obsop (kobs, klev, kmaxchannels, yl_phys_fw, yl_zrad)

do i = 1, kobs 

  jsat   = yl_zrad(i) % isat
  inchan = mwave_id(jsat) % nchannels                   

    ! Sometimes adding FW to TL gives negative Q and a failure code, so ignore those
    ! by checking yl_zrad rather than yd_mwave_rad
  if (mwave_ok_a1(yl_zrad (i) % screen(1:inchan))) then   

    ztb_fd  (i,1:inchan) = yl_zrad (i) % fw (1:inchan)
    ztb_lin (i,1:inchan) = 999.9_jprb

    where (ztb_tl (i,1:inchan) /= 0.0_jprb) ztb_lin (i,1:inchan) = &
      & (ztb_fd (i,1:inchan) - ztb_fw  (i,1:inchan)) / ztb_tl (i,1:inchan)

      write (nulerr,"(a23,i5,1x,i5,1x,f10.5,1x,f10.5,30(1x,f10.5))") &
        & 'MWAVE_OBSOP_TEST TL: ', i, jsat, &
        & yl_zrad (i) % lat, yl_zrad (i) % lon, &
      & ztb_lin (i,1:inchan)

    endif
  enddo

!*** Adjoint test
!* Produce RTTOVSCATT_AD input: TB's, tendencies and surface precip
do i = 1, kobs
  yl_phys_fw (i) % p   (1:klev)   = yd_mwave_phys_fw (i) % p   (1:klev)  
  yl_phys_fw (i) % ph  (1:klev+1) = yd_mwave_phys_fw (i) % ph  (1:klev+1)
  yl_phys_fw (i) % t   (1:klev)   = yd_mwave_phys_fw (i) % t   (1:klev)  
  yl_phys_fw (i) % q   (1:klev)   = yd_mwave_phys_fw (i) % q   (1:klev)  

  yl_phys_fw (i) % rfl (1:klev)   = yd_mwave_phys_fw (i) % rfl (1:klev)  
  yl_phys_fw (i) % sfl (1:klev)   = yd_mwave_phys_fw (i) % sfl (1:klev)  
  yl_phys_fw (i) % crfl (1:klev)  = yd_mwave_phys_fw (i) % crfl (1:klev)  
  yl_phys_fw (i) % csfl (1:klev)  = yd_mwave_phys_fw (i) % csfl (1:klev)  
  yl_phys_fw (i) % cwc (1:klev)   = yd_mwave_phys_fw (i) % cwc (1:klev)  
  yl_phys_fw (i) % cic (1:klev)   = yd_mwave_phys_fw (i) % cic (1:klev)  
  yl_phys_fw (i) % cc  (1:klev)   = yd_mwave_phys_fw (i) % cc  (1:klev)  
  yl_phys_fw (i) % pfrc(1:klev)   = yd_mwave_phys_fw (i) % pfrc(1:klev)

  yl_phys_fw (i) % t2m            = yd_mwave_phys_fw (i) % t2m           
  yl_phys_fw (i) % q2m            = yd_mwave_phys_fw (i) % q2m           
  yl_phys_fw (i) % u10            = yd_mwave_phys_fw (i) % u10           
  yl_phys_fw (i) % v10            = yd_mwave_phys_fw (i) % v10           
  yl_phys_fw (i) % tsk            = yd_mwave_phys_fw (i) % tsk           

  yl_phys_fw (i) % lsm            = yd_mwave_phys_fw (i) % lsm           
  yl_phys_fw (i) % sim            = yd_mwave_phys_fw (i) % sim      
  yl_phys_fw (i) % orog           = yd_mwave_phys_fw (i) % orog  

  !* Initialize
  yl_phys_ad (i) % p   (1:klev)   = 0.0_jprb
  yl_phys_ad (i) % ph  (1:klev+1) = 0.0_jprb 
  yl_phys_ad (i) % t   (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % q   (1:klev)   = 0.0_jprb 

  yl_phys_ad (i) % rfl (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % sfl (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % crfl (1:klev)  = 0.0_jprb 
  yl_phys_ad (i) % csfl (1:klev)  = 0.0_jprb 
  yl_phys_ad (i) % cwc (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % cic (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % cc  (1:klev)   = 0.0_jprb 
  yl_phys_ad (i) % pfrc(1:klev)   = 0.0_jprb 

  yl_phys_ad (i) % t2m            = 0.0_jprb 
  yl_phys_ad (i) % q2m            = 0.0_jprb 
  yl_phys_ad (i) % u10            = 0.0_jprb 
  yl_phys_ad (i) % v10            = 0.0_jprb 
  yl_phys_ad (i) % tsk            = 0.0_jprb

  yl_phys_ad (i) % lsm            = 0.0_jprb 
  yl_phys_ad (i) % sim            = 0.0_JPRB      
  yl_phys_ad (i) % orog           = 0.0_JPRB 

  jsat   = yl_zrad(i) % isat
    inchan = mwave_id(jsat) % nchannels                                       
                                    
    do ichannels = 1, inchan
    if (mwave_ok(yd_mwave_rad (i) % screen(ichannels))) then
      yl_zrad (i) % ad (ichannels) = ztb_tl (i,ichannels)
      else
      yl_zrad (i) % ad (ichannels) = 0.0_jprb
      endif
    enddo

  yl_zrad (i) % pers1 (1:kmaxchannels) = zee_fw (i,1:kmaxchannels)
  yl_zrad (i) % screen(:) = yd_mwave_rad (i) % screen(:)
  yl_zrad (i) % oerr(:)   = yd_mwave_rad (i) % oerr(:)
  yl_zrad (i) % zenith    = yd_mwave_rad (i) % zenith
  yl_zrad (i) % azimuth   = yd_mwave_rad (i) % azimuth

  enddo
      
call mwave_obsop_ad (kobs, klev, kmaxchannels, 0, yl_phys_fw, yl_phys_ad, yl_zrad, ldmwave_adtest = .true.) 

zip_tl = 0.0_jprb
zip_ad = 0.0_jprb

!* 1st scalar product: operator output   
do i = 1, kobs 

  jsat   = yl_zrad(i) % isat
  inchan = mwave_id(jsat) % nchannels                   
 
      do ichannels = 1, inchan
    if (mwave_ok(yd_mwave_rad (i) % screen(ichannels))) then
      zip_tl = zip_tl + ztb_tl (i,ichannels) * ztb_tl (i,ichannels)
      endif
      enddo
  enddo
         
!* 2nd scalar product: operator input   
do i = 1, kobs                   
  do ilev = 1, klev
    zip_ad = zip_ad + yl_phys_ad (i) % p   (ilev) * yl_phys_tl (i) % p   (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % ph  (ilev) * yl_phys_tl (i) % ph  (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % t   (ilev) * yl_phys_tl (i) % t   (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % q   (ilev) * yl_phys_tl (i) % q   (ilev) 

    zip_ad = zip_ad + yl_phys_ad (i) % rfl (ilev) * yl_phys_tl (i) % rfl (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % sfl (ilev) * yl_phys_tl (i) % sfl (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % crfl(ilev) * yl_phys_tl (i) % crfl(ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % csfl(ilev) * yl_phys_tl (i) % csfl(ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % cwc (ilev) * yl_phys_tl (i) % cwc (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % cic (ilev) * yl_phys_tl (i) % cic (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % cc  (ilev) * yl_phys_tl (i) % cc  (ilev) 
    zip_ad = zip_ad + yl_phys_ad (i) % pfrc(ilev) * yl_phys_tl (i) % pfrc(ilev) 
  enddo

  zip_ad = zip_ad + yl_phys_ad (i) % ph (klev+1) * yl_phys_tl (i) % ph (klev+1) 

  zip_ad = zip_ad + yl_phys_ad (i) % t2m * yl_phys_tl (i) % t2m 
  zip_ad = zip_ad + yl_phys_ad (i) % q2m * yl_phys_tl (i) % q2m 
  zip_ad = zip_ad + yl_phys_ad (i) % u10 * yl_phys_tl (i) % u10 
  zip_ad = zip_ad + yl_phys_ad (i) % v10 * yl_phys_tl (i) % v10 
  zip_ad = zip_ad + yl_phys_ad (i) % tsk * yl_phys_tl (i) % tsk 

enddo

!* Evaluate vs. machine precision  
if (mwave_ok_a3(inallobs,kobs,yd_mwave_rad)) then  
  if (zip_tl == 0.0) then
      zz = 1.0_jprb
  else
      zz = zip_tl
  endif
  zmp = abs(real(real(zip_tl,jpks)-real(zip_ad,jpks),jpks)/epsilon(zz)/zz)

  write (nulerr,"(a23,1x,F20.1,2(1x,e30.10))") 'MWAVE_OBSOP_TEST AD: ', zmp, zip_tl, zip_ad

endif

if (lhook) call dr_hook ('MWAVE_OBSOP_TEST',1,zhook_handle) 

end subroutine mwave_obsop_test
