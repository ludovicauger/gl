Subroutine rttov_transmit( &
     & nfrequencies, &! in
     & nchannels,    &! in
     & nprofiles,    &! in
     & nlevels,      &! in
     & channels,     &! in
     & polarisations, &! in
     & lprofiles,    &! in
     & predictors,   &! in
     & aux,          &! in
     & coef,         &! in
     & transmission, &! out
     & od_layer,     &! out
     & opdp_ref_freq) ! out 
  !
  ! Description:
  !  To calculate optical depths for a number of channels
  !  and profiles from every pressure level to space.
  ! To interpolate optical depths on to levels of radiative transfer model
  ! (which, at present, entails only surface transmittance, as
  ! other optical depths are on *rt* levels) and to convert
  ! optical depths to transmittances.
  !
  ! Code based on OPDEP and RTTAU from previous versions of RTTOV
  ! Only one profile per call
  !
  ! Copyright:
  !    This software was developed within the context of 
  !    the EUMETSAT Satellite Application Facility on 
  !    Numerical Weather Prediction (NWP SAF), under the 
  !    Cooperation Agreement dated 25 November 1998, between 
  !    EUMETSAT and the Met Office, UK, by one or more partners 
  !    within the NWP SAF. The partners in the NWP SAF are 
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  ! 
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    01/12/2002  New F90 code with structures (P Brunel A Smith) 
  !  1.1    29/01/2003  Add WV Continuum and CO2 capability (P Brunel)
  !  1.2    04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
  !  1.3    26/09/2003  Modified to allow for multiple polarisations (S English)
  !  1.4    17/08/2004    Bug fixed in setting transmission to 1 (S English)
  !  1.5    28/02/2005 Improved vectorisation (D Dent)
  !  1.6    07/07/2006 Optimisation for IBM (D Salmond)
  !  1.7    21/12/2006 Changed some arrays from static to allocatable to 
  !                    help with memory.
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  ! Imported Parameters:
  Use rttov_const, Only: &
       & mwcldtop       ,&
       & sensor_id_mw   ,&
       & max_optical_depth 

  ! Imported Type Definitions:
  Use rttov_types, Only : &
       & rttov_coef     ,&
       & predictors_Type,&
       & transmission_Type  ,&
       & profile_aux 

  Use parkind1, Only : jpim     ,jprb
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  REAL(KIND=JPRB) :: ZHOOK_HANDLE,t1,t2,t3,t4

  !subroutine arguments:
  Integer(Kind=jpim),               Intent(in)    :: nfrequencies            ! Number of frequencies
  Integer(Kind=jpim),               Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),               Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),               Intent(in)    :: nlevels                 ! Number of pressure levels
  Integer(Kind=jpim),               Intent(in)    :: channels(nfrequencies)     ! Channel indices
  Integer(Kind=jpim),               Intent(in)    :: polarisations(nchannels,3) ! polarisation indices
  Integer(Kind=jpim),               Intent(in)    :: lprofiles(nfrequencies)    ! Profiles indices
  Type(predictors_Type), Intent(in)    :: predictors( nprofiles ) ! Predictors
  Type(rttov_coef),      Intent(in)    :: coef                    ! Coefficients
  Type(transmission_Type),Intent(inout) :: transmission           ! Transmittances and single-layer od
  Type(profile_aux),     Intent(in)    :: aux( nprofiles )        ! auxillary profiles informations
  Real(Kind=jprb),                  Intent(out)   :: od_layer(nlevels,nchannels)  ! sat to layer optical depth
  Real(Kind=jprb),                  Intent(out)   :: opdp_ref_freq(nlevels,nfrequencies)  ! layer optical depth 
                                                                       !   before threshold

  !local variables:
  Real(Kind=jprb), ALLOCATABLE :: opticaldepth(:,:)   ! raw layer opt depth
  Real(Kind=jprb), ALLOCATABLE :: od_surf(:)          ! sat to surf opt depth 
  Real(Kind=jprb), ALLOCATABLE :: od_layer_freq(:,:)  ! sat to layer opt depth
  Real(Kind=jprb), ALLOCATABLE :: od_singlelayer_freq(:,:) ! sat to layer od
  Real(Kind=jprb), ALLOCATABLE :: opdp_ref(:,:)       ! layer optical depth 
  Real(Kind=jprb), ALLOCATABLE :: tau_surf_freq(:)    ! sat to surface 
                                                      ! tranmission at each 
                                                      ! frequency 
  Real(Kind=jprb), ALLOCATABLE :: tau_layer_freq(:,:) ! sat to layer transmis 
  Real(Kind=jprb),  Pointer :: debye_prof(:,:)  ! pointer on Debye profiles
  Integer(Kind=jpim) :: lev, chan, j, prof, freq, kpol        ! loop variables

  ! cloud liquid water local variables
  Real(Kind=jprb) :: zf, zf_sq, z34_dif, z45_dif, z1_sq, z2_sq, z1_div, z2_div
  Real(Kind=jprb) :: z1_den, z2_den, zastar, z1_prod, z2_prod, z3_prod, z4_prod
  Real(Kind=jprb) :: zbstar, zbstar_sq, za2star, za2star_sq, zdiv, zgstar
  Real(Kind=jprb) :: z1f_sq_z1_sq, z2f_sq_z2_sq
  Integer(Kind=jpim) :: ii

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT',0,ZHOOK_HANDLE)

  ALLOCATE( opticaldepth(nlevels,nfrequencies) )
  ALLOCATE( od_surf(nfrequencies) ) 
  ALLOCATE( od_layer_freq(nlevels,nfrequencies) )
  ALLOCATE( od_singlelayer_freq(nlevels,nfrequencies) ) 
  ALLOCATE( opdp_ref(nlevels,nchannels) ) 
  ALLOCATE( tau_surf_freq(nfrequencies) )
  ALLOCATE( tau_layer_freq(nlevels,nfrequencies) )

  !-----------------------------------------
  !1. calculate layer gaseous optical depths
  !-----------------------------------------

  !--------------------------
  !1.1 start with mixed gases
  !--------------------------
  Do j = 1, nfrequencies
     chan = channels(j)
     prof = lprofiles(j)

     if ( coef % nmixed == 10 ) then
        Do lev=1,nlevels
           t1= &
             & coef%mixedgas(lev,chan,1) * predictors( prof ) % mixedgas(1,lev) + &
             & coef%mixedgas(lev,chan,2) * predictors( prof ) % mixedgas(2,lev) + &
             & coef%mixedgas(lev,chan,3) * predictors( prof ) % mixedgas(3,lev) + &
             & coef%mixedgas(lev,chan,4) * predictors( prof ) % mixedgas(4,lev) + &
             & coef%mixedgas(lev,chan,5) * predictors( prof ) % mixedgas(5,lev)
           t2= &
             & coef%mixedgas(lev,chan,6) * predictors( prof ) % mixedgas(6,lev) + &
             & coef%mixedgas(lev,chan,7) * predictors( prof ) % mixedgas(7,lev) + &
             & coef%mixedgas(lev,chan,8) * predictors( prof ) % mixedgas(8,lev) + &
             & coef%mixedgas(lev,chan,9) * predictors( prof ) % mixedgas(9,lev) + &
             & coef%mixedgas(lev,chan,10) * predictors( prof ) % mixedgas(10,lev)
           opticaldepth(lev,j)= t1 + t2 
        End Do
     else
       Do ii=1,coef % nmixed
         Do lev=1,nlevels
          opticaldepth(lev,j)= opticaldepth(lev,j) + &
           & coef%mixedgas(lev,chan,ii) * predictors( prof ) % mixedgas(ii,lev)  
         End Do
       End Do
     endif


  !--------------------
  !1.2 add water vapour
  !--------------------

     if ( coef%nwater == 15 ) then
        Do lev=1,nlevels
           t1= &
             & coef%watervapour(lev,chan,1) * predictors( prof ) % watervapour(1,lev) + &
             & coef%watervapour(lev,chan,2) * predictors( prof ) % watervapour(2,lev) + &
             & coef%watervapour(lev,chan,3) * predictors( prof ) % watervapour(3,lev) + &
             & coef%watervapour(lev,chan,4) * predictors( prof ) % watervapour(4,lev) + &
             & coef%watervapour(lev,chan,5) * predictors( prof ) % watervapour(5,lev) + &
             & coef%watervapour(lev,chan,6) * predictors( prof ) % watervapour(6,lev) + &
             & coef%watervapour(lev,chan,7) * predictors( prof ) % watervapour(7,lev)
           t2= &
             & coef%watervapour(lev,chan,8) * predictors( prof ) % watervapour(8,lev) + &
             & coef%watervapour(lev,chan,9) * predictors( prof ) % watervapour(9,lev) + &
             & coef%watervapour(lev,chan,10) * predictors( prof ) % watervapour(10,lev) + &
             & coef%watervapour(lev,chan,11) * predictors( prof ) % watervapour(11,lev) + &
             & coef%watervapour(lev,chan,12) * predictors( prof ) % watervapour(12,lev) + &
             & coef%watervapour(lev,chan,13) * predictors( prof ) % watervapour(13,lev) + &
             & coef%watervapour(lev,chan,14) * predictors( prof ) % watervapour(14,lev) + &
             & coef%watervapour(lev,chan,15) * predictors( prof ) % watervapour(15,lev)
           opticaldepth(lev,j)= opticaldepth(lev,j) + t1 + t2
         End Do
      else
         Do ii=1,coef % nwater
           Do lev=1,nlevels
            opticaldepth(lev,j)= opticaldepth(lev,j) + &
             & coef%watervapour(lev,chan,ii) * predictors( prof ) % watervapour(ii,lev)  
           End Do
         End Do
      endif


  !-------------
  !1.3 add ozone
  !-------------

      if ( coef % nozone == 11 ) then
          Do lev=1,nlevels
           t1= &
           & coef%ozone(lev,chan,1) * predictors( prof ) % ozone(1,lev) + &
           & coef%ozone(lev,chan,2) * predictors( prof ) % ozone(2,lev) + &
           & coef%ozone(lev,chan,3) * predictors( prof ) % ozone(3,lev) + &
           & coef%ozone(lev,chan,4) * predictors( prof ) % ozone(4,lev) + &
           & coef%ozone(lev,chan,5) * predictors( prof ) % ozone(5,lev)
           t2= &
           & coef%ozone(lev,chan,6) * predictors( prof ) % ozone(6,lev) + &
           & coef%ozone(lev,chan,7) * predictors( prof ) % ozone(7,lev) + &
           & coef%ozone(lev,chan,8) * predictors( prof ) % ozone(8,lev) + &
           & coef%ozone(lev,chan,9) * predictors( prof ) % ozone(9,lev) + &
           & coef%ozone(lev,chan,10) * predictors( prof ) % ozone(10,lev) + &
           & coef%ozone(lev,chan,11) * predictors( prof ) % ozone(11,lev)
           opticaldepth(lev,j)= opticaldepth(lev,j) + t1 + t2
          End Do
      else
          Do ii=1,coef % nozone 
            Do lev=1,nlevels
             opticaldepth(lev,j)= opticaldepth(lev,j) + &
              & coef%ozone(lev,chan,ii) * predictors( prof ) % ozone(ii,lev)  
            End Do
          End Do
      endif


  !------------------------------
  !1.4 add Water Vapour Continuum
  !------------------------------

     Do ii=1,coef % nwvcont
       Do lev=1,nlevels
        opticaldepth(lev,j)= opticaldepth(lev,j) + &
              & coef%wvcont(lev,chan,ii) * predictors( prof ) % wvcont(ii,lev)  
       End Do
     End Do

  !-----------
  !1.5 add CO2
  !-----------

     Do ii=1,coef % nco2
       Do lev=1,nlevels
        opticaldepth(lev,j)= opticaldepth(lev,j) + &
             & coef%co2(lev,chan,ii) * predictors( prof ) % co2(ii,lev)  
       End Do
     End Do

  !--------------------
  !1.6 add liquid water (MW only)
  !--------------------

     If ( coef % id_sensor == sensor_id_mw ) Then
        debye_prof => aux(prof) % debye_prof
        If( predictors(prof) % ncloud >= 1 ) Then
           Do lev = mwcldtop, nlevels
              zf           = coef % frequency_ghz(chan)
              zf_sq        = zf*zf
              z1_sq        = debye_prof(1,lev) * debye_prof(1,lev)
              z2_sq        = debye_prof(2,lev) * debye_prof(2,lev)
              z34_dif      = debye_prof(3,lev) - debye_prof(4,lev)
              z45_dif      = debye_prof(4,lev) - debye_prof(5,lev)
              z1f_sq_z1_sq = zf_sq + z1_sq
              z2f_sq_z2_sq = zf_sq + z2_sq
              z1_div       = 1.0_JPRB / z1f_sq_z1_sq
              z2_div       = 1.0_JPRB / z2f_sq_z2_sq
              z1_den       = z34_dif * z1_div
              z2_den       = z45_dif * z2_div
              zastar       = debye_prof(3,lev) - zf_sq * (z1_den + z2_den)
              z1_prod      = z34_dif * debye_prof(1,lev)
              z2_prod      = z1_prod * z1_div
              z3_prod      = z45_dif * debye_prof(2,lev)
              z4_prod      = z3_prod * z2_div
              zbstar       = -zf * (z2_prod + z4_prod)
              zbstar_sq    = zbstar * zbstar
              za2star      = zastar + 2.0_JPRB
              za2star_sq   = za2star * za2star
              zdiv         = za2star_sq + zbstar_sq
              zgstar       = -3.0_JPRB * zbstar / zdiv
              opticaldepth(lev,j) = opticaldepth(lev,j) -&
                    & 1.5_JPRB * zf * zgstar * predictors ( prof ) % clw(lev) 
           End Do
        Endif
     End If
 End Do


  !----------------------------------------
  !2. Compute layer to space optical depths
  !----------------------------------------
  ! notes: apply gamma correction; check value is sensible and constrain
  ! if necessary.

  ! note that optical depth in the calculations is negative
  ! store optical depth in reference array for TL, AD and K calculations

  do j=1, nfrequencies     
     chan = channels(j)
     do lev=1, nlevels
        opdp_ref_freq(lev,j) = opticaldepth(lev,j)
        if ( opticaldepth(lev,j) > 0.0_JPRB ) then
            opticaldepth(lev,j)=0.0_JPRB
        else
            opticaldepth(lev,j) = coef%ff_gam(chan) * opticaldepth(lev,j)
        end if
        od_singlelayer_freq(lev,j) = -opticaldepth(lev,j)
     end do
  end do


!CDIR NOVECTOR
  Do j=1, nfrequencies
     od_layer_freq(1,j) = opticaldepth(1,j)
     Do lev=2, nlevels
        od_layer_freq(lev,j) = od_layer_freq(lev-1,j) + opticaldepth(lev,j)
     End Do
  End Do

  Do j=1, nfrequencies
     Do lev=1, nlevels
        od_layer_freq(lev,j) = Max(od_layer_freq(lev,j),-max_optical_depth)
        tau_layer_freq(lev,j) = Exp(od_layer_freq(lev,j))
     End Do
  End Do

  !-------------------------------------------
  !3. Convert optical depths to transmittances
  !-------------------------------------------

  ! On some computers when optical depth is too thick
  ! there is an underflow during the conversion in
  ! transmittances. In that case uncomment following line
  ! and the declaration statement of max_optical_depth

  !-----------------------------------------------------
  !4. Compute optical depth and transmittance at surface
  !-----------------------------------------------------
  Do j = 1, nfrequencies
     prof       = lprofiles(j)
     od_surf(j) = od_layer_freq(aux(prof) % nearestlev_surf,j) + &
            & aux(prof) % pfraction_surf * &
           & (  od_layer_freq(aux(prof) % nearestlev_surf-1,j) - &
              & od_layer_freq(aux(prof) % nearestlev_surf  ,j)    ) 
     tau_surf_freq(j) = Exp(od_surf(j))
  End Do

  
  !-----------------------------------------------------
  !5. Store transmittances for other polarisations
  !-----------------------------------------------------

!Setting arrays to Zero etc. not needed as reset in next loop
!transmission % tau_layer(:,:) = 1.0_JPRB
!transmission % od_singlelayer(:,:) = 1.0_JPRB
!od_layer(:,:) = 0.0_JPRB
!opdp_ref(:,:) = 0.0_JPRB

  Do j = 1, nchannels
     freq       = polarisations(j,2)               ! Frequency index
     kpol       = 1 + j - polarisations(freq,1)    ! Polarisation index
     prof       = lprofiles(freq)       ! Profile index
     Do lev=1, nlevels
       transmission % tau_layer(lev,j) = tau_layer_freq(lev,freq)
       transmission % od_singlelayer(lev,j) = od_singlelayer_freq(lev,freq)
       od_layer(lev,j) = od_layer_freq(lev,freq) 
! opdp_ref not used
!      opdp_ref(lev,j) = opdp_ref_freq(lev,freq) 
     End Do
     transmission % tau_surf(j) = tau_surf_freq(freq) 
  End Do  

  DEALLOCATE( opticaldepth )
  DEALLOCATE( od_surf ) 
  DEALLOCATE( od_layer_freq )
  DEALLOCATE( od_singlelayer_freq ) 
  DEALLOCATE( opdp_ref ) 
  DEALLOCATE( tau_surf_freq )
  DEALLOCATE( tau_layer_freq )

IF (LHOOK) CALL DR_HOOK('RTTOV_TRANSMIT',1,ZHOOK_HANDLE)
End Subroutine rttov_transmit
