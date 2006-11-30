!
Subroutine rttov_setupchan_scatt (&
     & k1d_y,           & ! in
     & kproma,          & ! in
     & nfrequencies,    & ! out
     & nchannels,       & ! out
     & nbtout)            ! out
  !
  ! Description:
  !
  ! Setup default number of frequencies, channels , output BTs
  ! for the coeff file. These are then used by rttov_indexsetup
  ! to set up channel and polarisation indices. 
  !
  !
  ! Copyright:
  !
  !    This software was developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !    Copyright 2004, EUMETSAT, All Rights Reserved.
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version    Date       Comment
  !  1.0    31/03/2004   Original code (R Saunders)
  !
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  !
  ! Imported Type Definitions:
  Use onedvar_const, only: coef_rttov
  Use rttov_types, Only : &
     &  rttov_coef
  Use rttov_const, Only :   &
     &  sensor_id_mw,     &
     &  npolar_return,    &
     &  npolar_compute

  Use parkind1, Only : jpim     ,jprb
  Implicit None
  !
  ! Subroutine arguments
  Integer(kind=jpim), Intent(in)   :: k1d_y,kproma
  type (rttov_coef      ), pointer :: coef_pointer         ! coefficients
  Integer(Kind=jpim),  Intent(out)   :: nchannels       ! Number of radiances computed  
  Integer(Kind=jpim),  Intent(out)   :: nfrequencies    ! Number of frequencies
                                                        !  (= channels used * profiles) 
  Integer(Kind=jpim),  Intent(out)   :: nbtout          ! Number of BTs returned 
  ! Local scalars/arrays
  Integer(Kind=jpim) :: i_channels, i_btout, i_proma, i_y        ! counters
  Integer(Kind=jpim) :: i_polid
  !- End of header --------------------------------------------------------
  !
!* Set-up RTTOV dimensions/indices
    coef_pointer       => coef_rttov
    i_channels = 0
    i_btout    = 0

    do i_proma = 1, kproma
       do i_y = 1, k1d_y
          i_polid    = coef_pointer % fastem_polar (i_y) + 1
          i_channels = i_channels + npolar_compute (i_polid)
          i_btout    = i_btout    + npolar_return  (i_polid)
       end do
    end do

    nchannels    = i_channels
    nbtout       = i_btout
    nfrequencies = kproma * nchannels
  !
End Subroutine rttov_setupchan_scatt
