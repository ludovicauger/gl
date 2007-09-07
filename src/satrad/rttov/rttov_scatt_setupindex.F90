
    subroutine rttov_scatt_setupindex (nprofiles, n_chan, coef, nchannels, &        
                                     & lsprofiles, frequencies)
                            
!**** Set indices for frequencies, lsprofiles for RTTOV-8 (SCATT)

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for profiles/frequencies

!     RTTOV_SCATT_SETUPINDEX is called from MWAVE_OBSOP_RTTOV(_TL)(_AD)

!     Modifications:
!

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook , dr_hook
   
    use rttov_const, only : npolar_return, npolar_compute, &
                          & inst_id_ssmi
    use rttov_types, only : rttov_coef   
        
    implicit none
    
    integer (kind=jpim), intent ( in) :: nprofiles
    integer (kind=jpim), intent ( in) :: nchannels
    integer (kind=jpim), intent ( in) :: n_chan (nprofiles)
    
    type   (rttov_coef), intent ( in) :: coef   
    
    integer (kind=jpim), intent (out), dimension (nchannels)    :: lsprofiles    
    integer (kind=jpim), intent (out), dimension (nchannels)    :: frequencies

    integer (kind=jpim) :: i_prof, i_chan, j_chan, i_freq, i_polid, i_pol
                                              
    real(kind=jprb) :: zhook_handle
    
    if (lhook) call dr_hook('RTTOV_SCATT_SETUPINDEX',0,zhook_handle)
  
!* Set index arrays
    j_chan = 0
    
    do i_prof = 1, nprofiles    
       do i_chan = 1, n_chan (i_prof)
          i_polid = coef % fastem_polar (i_chan) + 1
          
          do i_pol = 1, npolar_compute (i_polid)
             frequencies (j_chan + i_pol) = i_chan
             lsprofiles  (j_chan + i_pol) = i_prof
          
             if (coef % id_comp_lvl < 8 .and. coef % id_inst == inst_id_ssmi) then
                 if (i_chan == 1 .or. i_chan == 2) frequencies (j_chan + i_pol) = 1
                 if (i_chan == 3                 ) frequencies (j_chan + i_pol) = 2
                 if (i_chan == 4 .or. i_chan == 5) frequencies (j_chan + i_pol) = 3
                 if (i_chan == 6 .or. i_chan == 7) frequencies (j_chan + i_pol) = 4         
             endif
           enddo
          j_chan = j_chan + npolar_compute (i_polid)
      enddo
    enddo
    
    if (lhook) call dr_hook('RTTOV_SCATT_SETUPINDEX',1,zhook_handle)
  
    end subroutine rttov_scatt_setupindex

