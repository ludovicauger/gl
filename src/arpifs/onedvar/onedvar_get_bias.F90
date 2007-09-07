      subroutine onedvar_get_bias (ksat, kfov, pred_bias, ptb_bias) 
      
!**** TB bias-correction for
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Polynominal fit with TCWV, SWS, RWP as predictors

!     ONEDVAR_GET_BIAS is called from ONEDVAR_RAINTB

!     Modifications: More predictors/separate satellite ID's; P. Bauer, April 2006

      use parkind1     , only: jpim, jprb     
      use yomhook      , only: lhook,   dr_hook
      use yomlun       , only: nulerr

      use paronedvar, only: ns_ssmi, ne_ssmi, nchan_obs, npred_bias
      use yomonedvar, only: robs_bias     
      
      implicit none 
      
      integer (kind=jpim), intent ( in) :: ksat, kfov
      
      real (kind=jprb), intent ( in), dimension (npred_bias) :: pred_bias
      real (kind=jprb), intent (out), dimension (nchan_obs)  :: ptb_bias
      
      integer (kind=jpim) :: i_chan, ipred_bias
      real    (kind=jprb) :: zhook_handle
                  
      if (lhook) call dr_hook ('ONEDVAR_GET_BIAS',0,zhook_handle)
      
      if (ksat < ns_ssmi .or. ksat > ne_ssmi) then 
          write (nulerr,*) 'SSM/I 1D-Var Satellite IDs incorrect: ', ksat
          ptb_bias (1:nchan_obs) = 0.0_jprb
          if (lhook) call dr_hook ('ONEDVAR_GET_BIAS',1,zhook_handle)
         return
      endif

!* predictor dependent term      
      do i_chan = 1, nchan_obs
         ptb_bias (i_chan) = robs_bias (ksat,i_chan,0)
         
         do ipred_bias = 1, npred_bias
            ptb_bias (i_chan) = ptb_bias (i_chan) + robs_bias (ksat,i_chan,ipred_bias) * pred_bias (ipred_bias)
         enddo
      enddo
      
      if (lhook) call dr_hook ('ONEDVAR_GET_BIAS',1,zhook_handle)
      end subroutine onedvar_get_bias
