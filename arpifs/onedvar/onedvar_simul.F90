subroutine onedvar_simul &
 & (k1d_x, k1d_y, k1d_z, k_max, knumb, kstglo, ktp_lev, &
 &  pxn                , &
 &  p1d_x_fg           , &
 &  p1d_x_xt           , &
 &  p1d_b_evec         , &
 &  p1d_b_eval         , &
 &  p1d_y              , &     
 &  p1d_r_inv          , &
 &  k_iter             , &
 &  pxj_o              , &
 &  pxj_b              , &
 &  pdj                )
    
!**** Interface between M1QN3 minimizer and observation operator for 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Change of control variable chi -> x
!     2. Change of control variable x = rh' -> q
!     3. Observation operator calculates TB
!     4. Cost-function Jo, Jb, gradient
!     5. Change of gradient dJ/dq -> dJ/drh'
!     6. Change of gradient dJ/drh'= dJ/dx -> dJ/dchi
!     7. Norm of gradient in x

!     ONEDVAR_SIMUL is called from ONEDVAR_RAINTB, M1QN3A_1DV, MLIS0_1DV

!     Modifications:
!
    
!**** MODULES      

use yom_ygfl, only: ygfl, yq  
use yomdim  , only: nflevg,nproma

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook,   dr_hook
        
implicit none
    
!**** VARIABLES
!* IN/OUTPUT
integer (kind=jpim), intent (   in)                          :: k1d_x, k1d_y, k1d_z, k_max, k_iter
integer (kind=jpim), intent (   in)                          :: knumb, kstglo, ktp_lev
real    (kind=jprb), intent (   in), dimension (k1d_x,k1d_x) :: p1d_b_evec
real    (kind=jprb), intent (   in), dimension (k1d_x)       :: pxn, p1d_x_fg, p1d_b_eval
real    (kind=jprb), intent (inout), dimension (k1d_z)       :: p1d_x_xt
real    (kind=jprb), intent (   in), dimension (k1d_y)       :: p1d_y   
real    (kind=jprb), intent (   in), dimension (k1d_y,k1d_y) :: p1d_r_inv  
real    (kind=jprb), intent (inout), dimension (0:k_max)     :: pxj_o, pxj_b
real    (kind=jprb), intent (  out), dimension (k1d_x)       :: pdj

!* JGNR(I)
real    (kind=jprb), dimension (nproma,nflevg)            :: zut0, zvt0, zvort0, zdivt0, ztt0 
real    (kind=jprb), dimension (nproma,nflevg)            :: zut5, zvt5, zvort5, zdivt5, ztt5
real    (kind=jprb), dimension (nproma,nflevg)            :: zvort1, zdivt1, ztt1

real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim)  :: zgfl
real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim5) :: zgfl5
real    (kind=jprb), dimension (nproma,nflevg,ygfl%ndim1) :: zgflt1
real    (kind=jprb), dimension (nproma)                   :: zspt0, zspt5, zspt1

!* OTHER
real    (kind=jprb), dimension (k1d_x)   :: zx, zdj_ox, zdj_oxn, zdj_b, zdj_x
real    (kind=jprb), dimension (k1d_y)   :: zy, zdj_o
real    (kind=jprb), dimension (0:k_max) :: zdj_n
integer (kind=jpim)                      :: ix, jx
real    (kind=jprb) :: zhook_handle

character(len=1) :: cld_conf
                     
!* INTERFACES
#include "onedvar_obsop.intfb.h"
#include "onedvar_obsop_grad.intfb.h"
#include "jgnri.intfb.h"
#include "jgnr.intfb.h"
#include "abor1.intfb.h"

if (lhook) call dr_hook('ONEDVAR_SIMUL',0,zhook_handle)

if (k_iter > k_max) call abor1 ('ONEDVAR_SIMUL: Too many iterations')

!* Initialize
zx      (:) = 0.0_JPRB
zy      (:) = 0.0_JPRB
zdj_o   (:) = 0.0_JPRB
zdj_ox  (:) = 0.0_JPRB
zdj_oxn (:) = 0.0_JPRB
zdj_b   (:) = 0.0_JPRB
pdj     (:) = 0.0_JPRB
zdj_x   (:) = 0.0_JPRB
    
zdj_n (k_iter) = 0.0_JPRB
pxj_o (k_iter) = 0.0_JPRB
pxj_b (k_iter) = 0.0_JPRB
    
cld_conf = 'G'

!* xn -> x 
do ix = 1, k1d_x
   do jx = 1, k1d_x
      zx (ix) = zx (ix) + p1d_b_evec (ix,jx) * pxn (jx) * sqrt (p1d_b_eval(jx))
   enddo
enddo

!* rh' -> q
if (k_iter > 0) then
   zspt0  (1)                  = p1d_x_xt (7*k1d_x/2+11)
   ztt0   (1,1:k1d_x/2)        = zx (1:k1d_x/2)
   zgflt1 (1,1:k1d_x/2,yq%mp1) = zx (k1d_x/2+1:k1d_x)

   call jgnri (knumb, kstglo                           ,&
    &          zut0, zvt0, zvort0, zdivt0, ztt0, zgfl  ,&
    &          zspt0                                   ,&
    &          zut5, zvt5, zvort5, zdivt5, ztt5, zgfl5 ,&
    &          zspt5,&
    &          zvort1, zdivt1, ztt1, zgflt1, zspt1)

   zx (k1d_x/2+1:k1d_x) = zgflt1 (1,1:k1d_x/2,yq%mp1)
endif  
  
zx (:) = p1d_x_fg (:) + zx (:) 
where (zx (:) < 1.0e-10) zx (:) = 1.0e-10
    
!* new y(x), trajectory
call onedvar_obsop (k1d_x, k1d_y, k1d_z, ktp_lev, &
 &    zx                 , &
 &    p1d_x_xt           , &
 &    zy)
    
!* J_o
zdj_o (:) = matmul (p1d_r_inv (:,:), zy (:) - p1d_y (:)) 
    
pxj_o (k_iter) = 0.5_JPRB * dot_product (zdj_o (:), zy (:) - p1d_y (:)) 
    
!* J_b
zdj_b (:) = pxn (:)
pxj_b (k_iter) = 0.5_JPRB * dot_product (pxn (:), pxn (:)) 

!* dJ_o in x-space
call onedvar_obsop_grad (k1d_x, k1d_y, k1d_z, ktp_lev, &
 &  zx                   , &
 &  p1d_x_xt             , &
 &  zy                   , &
 &  zdj_o                , &
 &  zdj_ox)
                     
!* q -> rh'
zgflt1 (1,1:k1d_x/2,yq%mp1) = zdj_ox (k1d_x/2+1:k1d_x)                 

call jgnr (cld_conf, knumb, kstglo, &
 &         zut0, zvt0, zvort0, zdivt0, ztt0, zgfl, &
 &         zspt0,&
 &         zut5, zvt5, zvort5, zdivt5, ztt5, zgfl5,&
 &         zspt5,&
 &         zvort1, zdivt1, ztt1, zgflt1, zspt1)  

zdj_ox (k1d_x/2+1:k1d_x) = zgflt1 (1,1:k1d_x/2,yq%mp1)
 
!* zdj_o, dJ in xn-space    
zdj_oxn (:) = sqrt (p1d_b_eval (:)) * matmul (transpose (p1d_b_evec (:,:)), zdj_ox (:))
     
pdj (:) = zdj_b (:) + zdj_oxn (:)
        
!* norm of dJ in x-space
do ix = 1, k1d_x
   do jx = 1, k1d_x
      zdj_x (ix) = zdj_x (ix) + p1d_b_evec (ix,jx) * pdj (jx) / sqrt (p1d_b_eval (jx))
   enddo
enddo

zdj_n (k_iter) = dot_product (zdj_x (:), zdj_x (:)) 
   
if (lhook) call dr_hook('ONEDVAR_SIMUL',1,zhook_handle)

end subroutine onedvar_simul
