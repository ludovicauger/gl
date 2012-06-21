subroutine onedvar_obsop (k1d_x, k1d_y, k1d_z, ktp_lev, &      
                       &  p1d_x5, p1d_x_xt, p1d_y)

!**** Observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Call simplified moist physics
!     2. Call RTTOV-interface of observation operator

!     ONEDVAR_OBSOP is called from ONEDVAR_RAINTB, ONEDVAR_SIMUL

!     Modifications:
!

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook

!* IFS
use yomdim  , only: nflevg                      
use yomgem  , only: vah, vbh
    
implicit none
         
!**** VARIABLES
!* IN/OUTPUT
integer (kind=jpim), intent    (in)                    :: k1d_x, k1d_y, k1d_z, ktp_lev
real    (kind=jprb), intent    (in), dimension (k1d_x) :: p1d_x5
real    (kind=jprb), intent (inout), dimension (k1d_z) :: p1d_x_xt
real    (kind=jprb), intent   (out), dimension (k1d_y) :: p1d_y   
   
!* OTHER                      
integer (kind=jpim) :: iprofiles, i_lev, i_print, i_flevg
real    (kind=jprb) :: z_sfc
real    (kind=jprb), dimension (nflevg+1) :: zphys_ph5
real    (kind=jprb), dimension (nflevg)   :: zphys_rfl5, zphys_sfl5, zphys_tet5, zphys_teq5  
real    (kind=jprb), dimension (nflevg)   :: zphys_cwc5, zphys_cic5, zphys_cc5, zphys_t5
real    (kind=jprb), dimension (nflevg)   :: zphys_q5, zphys_p5  
real    (kind=jprb), dimension (1)        :: zphys_ps5 , zphys_sh5 , zphys_lh5, zphys_us5, zphys_vs5   
real    (kind=jprb), dimension (1)        :: zphys_crf5, zphys_srf5  
             
! adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "phys_nl.intfb.h"
!#include "onedvar_obsop_rttov.intfb.h"

if (lhook) call dr_hook ('ONEDVAR_OBSOP',0,zhook_handle)

iprofiles = 1      
i_print   = 0  
i_flevg   = nflevg
  
!* Control variable 
zphys_t5  (1:nflevg)  = p1d_x5 (       1:  nflevg)
zphys_q5  (1:nflevg)  = p1d_x5 (nflevg+1:2*nflevg)
 
!* Others
zphys_tet5 (1:nflevg) = p1d_x_xt (         1:  nflevg)
zphys_teq5 (1:nflevg) = p1d_x_xt (  nflevg+1:2*nflevg)
        
zphys_ps5  (1) = p1d_x_xt (7*nflevg+11)
zphys_sh5  (1) = p1d_x_xt (7*nflevg+ 8)
zphys_lh5  (1) = p1d_x_xt (7*nflevg+ 9)
zphys_us5  (1) = p1d_x_xt (7*nflevg+ 6)
zphys_vs5  (1) = p1d_x_xt (7*nflevg+ 7)

!* Set up pressure at ML
z_sfc = p1d_x_xt (7*nflevg+11)
zphys_ph5 (1:nflevg+1) = vbh (0:nflevg) * z_sfc + vah (0:nflevg)
    
do i_lev =  nflevg, 1, -1
  zphys_p5 (i_lev) = 0.5_JPRB * (zphys_ph5 (i_lev) + zphys_ph5 (i_lev+1))
enddo
     
!* Moist physics
call phys_nl (i_print, i_flevg, iprofiles, ktp_lev, &
 &   zphys_t5                  , &            ! in:  T
 &   zphys_q5                  , &            ! in:  q, rh'
 &   zphys_p5                  , &            ! in:  p
 &   zphys_ph5                 , &            ! in:  ph
 &   zphys_tet5                , &            ! in:  ten_t
 &   zphys_teq5                , &            ! in:  ten_q
 &   zphys_ps5                 , &            ! in:  z_sfc
 &   zphys_sh5                 , &            ! in:  sh_sfc
 &   zphys_lh5                 , &            ! in:  lh_sfc
 &   zphys_us5                 , &            ! in:  u_star
 &   zphys_vs5                 , &            ! in:  v_star
 &   zphys_rfl5                , &            ! out: rain flux
 &   zphys_sfl5                , &            ! out: snow flux
 &   zphys_cwc5                , &            ! out: cloud water
 &   zphys_cic5                , &            ! out: cloud ice
 &   zphys_cc5                 , &            ! out: cloud cover
 &   zphys_srf5                , &            ! out: strt. rain flux at sfc
 &   zphys_crf5)                              ! out: conv. rain flux at sfc      
            
p1d_x_xt (2*nflevg+1:3*nflevg) = zphys_rfl5 (1:nflevg)
p1d_x_xt (3*nflevg+1:4*nflevg) = zphys_sfl5 (1:nflevg)
p1d_x_xt (4*nflevg+1:5*nflevg) = zphys_cwc5 (1:nflevg)
p1d_x_xt (5*nflevg+1:6*nflevg) = zphys_cic5 (1:nflevg)
p1d_x_xt (6*nflevg+1:7*nflevg) = zphys_cc5  (1:nflevg)

p1d_x_xt (7*nflevg+13) = zphys_srf5 (1)                  
p1d_x_xt (7*nflevg+14) = zphys_crf5 (1)
                                            
!* RTTOVSCATT-interface
call onedvar_obsop_rttov (k1d_x, k1d_y, k1d_z, &        
 &  i_flevg            , &       ! in: levels
 &  p1d_x5             , &       ! in: control var.
 &  p1d_x_xt           , &       ! in: xtra fields
 &  zphys_p5           , &       ! in: pressure
 &  zphys_ph5          , &       ! in: pressure at i/f
 &  p1d_y)                       ! out: radiances

if (lhook) call dr_hook ('ONEDVAR_OBSOP',1,zhook_handle) 

end subroutine onedvar_obsop
