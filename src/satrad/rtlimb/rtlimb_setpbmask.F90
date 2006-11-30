!+++++++++++++++++++++++++++++++++++++++++++++++++++++
Subroutine rtlimb_setpbmask(  &
                nchannels,    & ! in
                nprofiles,    & ! in
                ntan,         & ! in
                lprofiles,    & ! in
                coef,         & ! in
                lradcl_ztan,  & ! in
                ztan,         & ! in
                zftan,        & ! in
                lradcl)         ! out

  ! Description:
  ! Subroutine to determine which pencil beam calculations
  ! are rquired, based on the channel-specific mask of required
  ! FOV convolved radiances. The routine makes sure that all
  ! pencil beam radiances are calculated which are rquired by
  ! the fit used in the subsequent FOV convolution.
  !
  ! History:
  ! Version   Date       Comment
  ! -------   ----       -------
  ! Original  18/04/2004 (Niels Bormann)
  !--------------------------------------------------------
  
  Use rtlimb_types, Only :   &
        rtlimb_coef         

  Use mod_rtlimb_cparam, Only :   &
        badval

  Use parkind1, Only : jpim,    jprb

  Use yomhook   ,Only : lhook,   dr_hook

  Implicit none

  ! subroutine arguments:

  Integer(Kind=jpim),  Intent(in) :: nchannels  ! Number of output radiances
                                               !  (= channels used * profiles) 
                                               ! One rad per tan hgt.
  Integer(Kind=jpim),  Intent(in) :: nprofiles	! Number of profiles
  Integer(Kind=jpim),  Intent(in) :: ntan            ! Number of tangent heights
  Integer(Kind=jpim),  Intent(in) :: lprofiles(nchannels)! Profiles indices
  Type(rtlimb_coef),   Intent(in) :: coef                ! RT Coefficients
  Logical,             Intent(in) :: lradcl_ztan(nchannels, ntan) ! Calculation required?
  Real(Kind=jprb),     Intent(in) :: ztan(nprofiles,ntan)! Tangent heights
  Real(Kind=jprb),     Intent(in) :: zftan(nprofiles,coef%nftan)! Aux. tangent 
                                                     ! heights to calculate
  Logical,             Intent(out):: lradcl(nchannels,coef%nftan)


  ! local variables

  Real(Kind=jprb)    :: zmin(nchannels) ! Minimum height required to span FOVs
  Real(Kind=jprb)    :: zmax(nchannels) ! Maximum height required to span FOVs
  Integer(Kind=jpim) :: itan
  Integer(Kind=jpim) :: ichan

  Real(Kind=jprb)   :: zhook_handle

!================================================================

  If (lhook) Call dr_hook('RTLIMB_SETPBMASK',0,zhook_handle)

  lradcl(:,:) = .True.

  !----------------------------------------------------
  ! 1. Work out minimum and maximum of FOV tangent heights
  !    required for each channel
  !----------------------------------------------------

  Do ichan = 1, nchannels
    If (       Any( lradcl_ztan(ichan,:)                        &
         .And. ztan(lprofiles(ichan),:) /= badval ) ) Then
       zmin(ichan) = Minval(ztan(lprofiles(ichan),:),                         &
                             Mask =       lradcl_ztan(ichan,:)                &
                                    .And. ztan(lprofiles(ichan),:) /= badval )&
                    + coef % fov_z(1)
       zmax(ichan) = Maxval(ztan(lprofiles(ichan),:),                         &
                             Mask =       lradcl_ztan(ichan,:)                &
                                    .And. ztan(lprofiles(ichan),:) /= badval )&
                    + coef % fov_z(coef % nfov)
    Else
       lradcl(ichan, : ) = .False.            ! Calculation not required
       Cycle
    End If

  !----------------------------------------------------
  ! 2. See which pencil beams will be used in the FOV convolution
  !----------------------------------------------------

    Do itan = 1, coef%nftan 

       If  (     zftan(lprofiles(ichan),                                     &
                   Min(itan + 1 + coef%mfov/2,coef%nftan))                   &
                 < zmin(ichan)                                               &
            .Or. zftan(lprofiles(ichan),                                     &
                   Max(itan - 2 - coef%mfov/2,1))                            &
                 > zmax(ichan) ) Then
         lradcl(ichan,itan) = .False.        ! Calculation not required

       End If
    End Do
    ! Special case of too few pbs for polynomial fit at edges:
    If ( Count(lradcl(ichan,:)) < coef%mfov+1 ) Then
       If( lradcl(ichan,1) )Then
         lradcl(ichan,coef%mfov+1) = .True.
       Else
         lradcl(ichan,coef%nftan-coef%mfov) = .True.
       End If
    End If
  End Do

  If (lhook) Call dr_hook('RTLIMB_SETPBMASK',1,zhook_handle)

  Return

End Subroutine rtlimb_setpbmask
