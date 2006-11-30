      subroutine onedvar_get_bias (ptcwv, ptb_bias) 
      
!**** TB bias-correction for
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Polynominal fit with TCWV as single predictor

!     ONEDVAR_GET_BIAS is called from ONEDVAR_RAINTB

!     Modifications:

      use parkind1     , only: jpim, jprb     
      use yomhook      , only: lhook,   dr_hook

      use paronedvar, only: nchan_obs, n_bias
      use yomonedvar, only: robs_bias     
      
      implicit none 
      
      real (kind=jprb), intent ( in)                        :: ptcwv
      real (kind=jprb), intent (out), dimension (nchan_obs) :: ptb_bias
      
      integer (kind=jpim) :: i_chan, i_bias, index
      real    (kind=jprb) :: zhook_handle
            
      
      if (lhook) call dr_hook('ONEDVAR_GET_BIAS',0,zhook_handle)
      
      ptb_bias (:) = 0.0_JPRB
        
      do i_chan = 1, nchan_obs
         do i_bias = 1, n_bias
            index = (i_chan - 1) * n_bias + i_bias
            ptb_bias (i_chan) = ptb_bias (i_chan) + robs_bias (index) * (ptcwv - 40.0) ** (i_bias - 1.0_JPRB)
         enddo
      enddo
      
      if (lhook) call dr_hook('ONEDVAR_GET_BIAS',1,zhook_handle)
      end subroutine onedvar_get_bias
