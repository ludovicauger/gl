    subroutine mwave_rttov_dim (kproma        , &  ! in:  #profiles
                              & kchannels     , &  ! in:  max. #channels
                              & nfrequencies  , &  ! out: #profiles*#frequencies
                              & nchannels     , &  ! out: #profiles*#channels
                              & nbtout)            ! out: #profiles*#TB's
		    
		    
!**** Set dimensions for channels, frequencies, polarizations used in RTTOV-SCATT 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up dimensions for profiles/channels

!     MWAVE_RTTOV_DIM is called from MWAVE_OBSOP(_TL)(_AD)

!     Modifications:
!

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook   
    
    use mwave_const , only: coef_rttov 
    
    use rttov_types, only: rttov_coef   
        
    implicit none
    
!**** VARIABLES
!* IN/OUTPUT
    integer (kind=jpim), intent ( in) :: kproma
    integer (kind=jpim), intent ( in) :: kchannels (kproma)
    integer (kind=jpim), intent (out) :: nfrequencies, nchannels, nbtout   
    
!* OTHER     
    type   (rttov_coef), pointer :: coef_pointer   
    
    real  (kind=jprb) :: zhook_handle

!* INTERFACES
#include "rttov_setupchan.h"

    if (lhook) call dr_hook ('MWAVE_RTTOV_DIM',0,zhook_handle)
    
    nfrequencies = 0
    nchannels    = 0
    nbtout       = 0
    
    coef_pointer => coef_rttov           

!* Set-up radiance/TB vector dimensions                                   
    call rttov_setupchan (&
       & kproma,          & ! in
       & kchannels,       & ! in
       & coef_pointer,    & ! in
       & nfrequencies,    & ! out
       & nchannels,       & ! out
       & nbtout)            ! out     
     
    if (lhook) call dr_hook ('MWAVE_RTTOV_DIM',1,zhook_handle)
    
    end subroutine mwave_rttov_dim	    
