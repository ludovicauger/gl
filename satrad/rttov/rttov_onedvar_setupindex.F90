
    subroutine rttov_onedvar_setupindex (nprofiles,   &  ! number of profiles
                                     & n_chan,      &  ! array for number of "channels" (as determined by rttov coef file) for each profile
				     & coef,        &  ! coef structure read in from rttov coef file
				     & nchannels,   &  ! number of calculated channels
				     & nbtout,      &  ! number of output channels
				     & lsprofiles,  &  ! array, profile number for each "channel"
				     & lsprofiles2, &  ! array, profile number for each output channel
				     & frequencies)    ! array, frequency number for each "channel"
                            
!**** Set indices for frequencies, lsprofiles and lsprofiles2 for RTTOVSCATT
!     See RTTOV User guide for definitions of all these variables.

!     P. Bauer, P. Lopez, E. Moreau, D. Salmond   ECMWF    May 2004

!     1. Set up indices for profiles/channels

!     RTTOV_SCATT_SETUPINDEX is called from ONEDVAR_OBSOP_RTTOV, ONEDVAR_OBSOP_RTTOV_GRAD

!     Modifications:
!	  10/10/2006 (CO): Made to work for any sensor (removed SSM/I hardcoding).
!                        : Changed the way lsprofiles2 is assigned to be slightly more general.
!                        : Changed order of passed variables for style consistency.

!* KIND     
    use parkind1     , only: jpim, jprb
    
    use rttov_const, only : npolar_return, npolar_compute, &
                          & inst_id_ssmi
    use rttov_types, only : rttov_coef   
    use yomlun, only : nulout, nulerr
    
    implicit none
    
    integer (kind=jpim), intent ( in) :: nprofiles
    integer (kind=jpim), intent ( in) :: n_chan (nprofiles)
    type   (rttov_coef), intent ( in) :: coef 
    integer (kind=jpim), intent ( in) :: nchannels
    integer (kind=jpim), intent ( in) :: nbtout
      
    integer (kind=jpim), intent (out), dimension (nchannels)    :: lsprofiles   
    integer (kind=jpim), intent (out), dimension (nbtout)       :: lsprofiles2  
    integer (kind=jpim), intent (out), dimension (nchannels)    :: frequencies

    integer (kind=jpim) :: i_prof, i_chan, j_chan, i_freq, polid, i_pol, nch
    integer (kind=jpim) :: old_polid, j_out
    real (kind=jprb)    :: cwn, old_cwn
!- End of header ------------------------------------------------------

!* Set index arrays
    j_chan = 0  ! counter to store calculated channels
    j_out  = 0  ! counter to store output channels
    old_cwn = 0.0_jprb
    old_polid = -1

    do i_prof = 1, nprofiles
       i_freq = 0
       do i_chan = 1, n_chan (i_prof)
	  polid = coef % fastem_polar (i_chan) + 1 ! polarisation ID of this channel
	  cwn = coef % ff_cwn(i_chan)

	  ! Below is a test to see if this channel represents a new frequency.
	  ! It is written to be compatible with both RTTOV v7 and v8.
	  ! The following 3 conditions must all hold in order to be same frequency as previous channel:
	  !   1) Same central wave number as previous channel
	  !   2) Polarization ID eq 4 or 5 (single V or H polarisation only)
	  !   3) Polarization ID different from last channel
	  if ( (cwn /= old_cwn) .or. ((polid /= 4) .and. (polid /= 5)) .or. (polid == old_polid) ) then  
	     i_freq = i_freq + 1
	  endif
	
	 ! Find profile and frequency number for each calculated channel
	  do i_pol = 1, npolar_compute (polid)
	     j_chan = j_chan + 1
	     frequencies (j_chan) = i_freq
	     lsprofiles  (j_chan) = i_prof	     	               
 	  end do
	
	! Find profile number for each output channel
	  do i_pol = 1, npolar_return (polid)
	     j_out = j_out + 1
	     lsprofiles2 (j_out) = i_prof
	  enddo

	  old_polid = polid
	  old_cwn = cwn
      end do
    end do 

 end subroutine rttov_onedvar_setupindex

