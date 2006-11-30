
    subroutine onedvar_set_rtindex (nprofiles, kchan_obs, kobs_chan, coef, &        
                                  & nfrequencies, nchannels, &
                                  & lprofiles, lsprofiles, &
                                  & channels, frequencies, polarisations, emissivity)
                            
!**** Set indices for channels, frequencies, polarizations for RTTOV-8 
!     1D-Var in clouds/precipitation for SSM/I radiances 

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for profiles/channels

!     ONEDVAR_SET_RTINDEX is called from ONEDVAR_OBSOP_RTTOV, ONEDVAR_OBSOP_RTTOV_GRAD

!     Modifications:
!

!**** MODULES      
    use yomlun       , only: nulout, nulerr

!* KIND     
    use parkind1     , only: jpim, jprb
    use yomhook      , only: lhook,   dr_hook      
    
    use rttov_const, only : npolar_return, npolar_compute
    use rttov_types, only : rttov_coef   
        
    implicit none
    
    integer (kind=jpim), intent ( in) :: nprofiles, kchan_obs
    integer (kind=jpim), intent ( in) :: nfrequencies, nchannels
    
    type   (rttov_coef), intent ( in) :: coef   
    
    integer (kind=jpim), intent ( in), dimension (kchan_obs)    :: kobs_chan
    integer (kind=jpim), intent (out), dimension (nfrequencies) :: lprofiles
    integer (kind=jpim), intent (out), dimension (nchannels)    :: lsprofiles    
    integer (kind=jpim), intent (out), dimension (nchannels,3)  :: polarisations
    real    (kind=jprb), intent (out), dimension (nchannels)    :: emissivity
    integer (kind=jpim), intent (out), dimension (nfrequencies) :: channels
    integer (kind=jpim), intent (out), dimension (nchannels)    :: frequencies

    integer (kind=jpim), dimension (nchannels) :: lchan, lfreq
    integer (kind=jpim) :: i_prof, i_chan, j_chan, k_chan, i_polid, i_pol, i_channels, j_channels, nchan_act
    real    (kind=jprb) :: zhook_handle

    if (lhook) call dr_hook('ONEDVAR_SET_RTINDEX',0,zhook_handle)
                                              
!* Set active channels
    nchan_act = 0
    lchan (:) = 0
    do i_chan = 1, kchan_obs
       if (kobs_chan (i_chan) /= 0) then
           nchan_act = nchan_act + 1
           lchan (nchan_act) = i_chan
           
           if (i_chan == 1 .or. i_chan == 2) lfreq (nchan_act) = 1
           if (i_chan == 3                 ) lfreq (nchan_act) = 2
           if (i_chan == 4 .or. i_chan == 5) lfreq (nchan_act) = 3
           if (i_chan == 6 .or. i_chan == 7) lfreq (nchan_act) = 4
       endif 
    end do

!* Set index arrays
    k_chan     = 0
    i_channels = 0
    
    polarisations (:,:) = 0
    emissivity    (:)   = 0.0_JPRB
    
    do i_prof = 1, nprofiles    
       do i_chan = 1, nchan_act
          j_chan = lchan (i_chan)
          k_chan = k_chan + 1
          
          i_polid = coef % fastem_polar (j_chan) + 1
          
          polarisations (k_chan,1) = i_channels + 1    
        
          do j_channels = i_channels + 1, i_channels + npolar_compute (i_polid)
             polarisations (j_channels,2) = k_chan
          enddo

          polarisations (k_chan,3) = npolar_compute (i_polid)
          
          i_channels = i_channels + npolar_compute (i_polid)

          lprofiles   (k_chan) = i_prof
          lsprofiles  (k_chan) = i_prof
          channels    (k_chan) = j_chan
          frequencies (k_chan) = lfreq (i_chan)
       enddo
    enddo
    
    if (lhook) call dr_hook('ONEDVAR_SET_RTINDEX',1,zhook_handle)
    end subroutine onedvar_set_rtindex

