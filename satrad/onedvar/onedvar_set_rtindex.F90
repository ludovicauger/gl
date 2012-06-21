    subroutine onedvar_set_rtindex (nprofiles, n1dchannels, nchannels, nfrequencies, nbtout, coef, &
                                  & polarisations, frequencies, emissivity)
                            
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
    
    integer (kind=jpim), intent ( in) :: nprofiles, n1dchannels, nchannels, nfrequencies, nbtout
    integer (kind=jpim), intent (out), dimension (nchannels,3) :: polarisations
    integer (kind=jpim), intent (out), dimension (nbtout)      :: frequencies
    real    (kind=jprb), intent (out), dimension (nchannels)   :: emissivity

    type   (rttov_coef), intent ( in)                          :: coef    ! (Only one instrument) 
    
    integer (kind=jpim) :: i_1dchan, i_prof, i_chan, i_polid, i_pol, i_channels, j_channels, i_btout
    real    (kind=jprb) :: zhook_handle

    if (lhook) call dr_hook('ONEDVAR_SET_RTINDEX',0,zhook_handle)
                                              
!* Set index arrays
    i_chan     = 0
    i_channels = 0
    i_btout    = 0
    
    polarisations (:,:) = 0
    frequencies   (:)   = 0
    emissivity    (:)   = 0.0_JPRB
    
    do i_prof = 1, nprofiles    
       do i_1dchan = 1, n1dchannels
          i_chan = i_chan + 1
          polarisations (i_chan,1) = i_channels + 1    
          i_polid = coef % fastem_polar (i_1dchan) + 1
        
          do i_pol = 1, npolar_compute (i_polid)
             emissivity (i_channels + i_pol) = 0.0
          enddo
        
          do j_channels = i_channels + 1, i_channels + npolar_compute (i_polid)
             polarisations (j_channels,2) = i_chan
          end do
          i_channels = i_channels + npolar_compute (i_polid)
        
          do i_pol = 1, npolar_return (i_polid)
             frequencies (i_btout + i_pol) = i_chan
          end do
          polarisations (i_chan,3) = npolar_compute (i_polid)
          i_btout = i_btout + npolar_return (i_polid)
       end do
    end do
    
    if (i_btout /= nbtout .or. i_channels /= nchannels) &
       &  write (*,*) ' ONEDVAR_SET_RTINDEX: mismatch in rad/channel number dimensions' 
       
    if (lhook) call dr_hook('ONEDVAR_SET_RTINDEX',1,zhook_handle)
    end subroutine onedvar_set_rtindex

 
