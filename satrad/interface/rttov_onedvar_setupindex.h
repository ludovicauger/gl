INTERFACE
!
    subroutine rttov_scatt_setupindex (nprofiles, n_chan, coef, nchannels, &
				     & nbtout, lsprofiles,lsprofiles2, frequencies)
                            
!**** Set indices for frequencies, lsprofiles and lsprofiles2 for RTTOVSCATT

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
    Implicit none
    integer (kind=jpim), intent ( in) :: nprofiles
    integer (kind=jpim), intent ( in) :: n_chan (nprofiles)
    type   (rttov_coef), intent ( in) :: coef 
    integer (kind=jpim), intent ( in) :: nchannels
    integer (kind=jpim), intent ( in) :: nbtout
    integer (kind=jpim), intent (out), dimension (nchannels)    :: lsprofiles   
    integer (kind=jpim), intent (out), dimension (nbtout)       :: lsprofiles2  
    integer (kind=jpim), intent (out), dimension (nchannels)    :: frequencies

 end subroutine rttov_scatt_setupindex
end INTERFACE
