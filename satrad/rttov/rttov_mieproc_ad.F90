!
Subroutine rttov_mieproc_ad (&
     & nprofiles,         &! in
     & nfrequencies,      &! in
     & nchannels,         &! in
     & lprofiles,         &! in
     & channels,          &! in
     & nwp_levels,        &! in
     & cld_profiles,      &! in
     & cld_profiles_ad,   &! inout
     & coef_rttov,        &! in
     & coef_scatt,        &! in
     & scatt_aux,         &! inout
     & scatt_aux_ad,      &! inout
     & cld_radiance)       ! inout 
  !
  ! Description:
  ! Calculates scattering parameters from Mie tables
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
  !   1.0    09/2002      Initial version (E Moreau)
  !   1.1    05/2003      RTTOV7.3 compatible (F Chevallier)
  !   1.2    07/2003      E Moreau
  !   1.3    03/2004      R Saunders Polarimetry code added 
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & profile_scatt_aux    ,&
       & profile_cloud_Type   ,&
       & radiance_cloud_Type  ,&
       & rttov_scatt_coef     
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels    ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                       ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                      ! number of vertical levels
  Integer(Kind=jpim),                  Intent(in)    :: channels(nfrequencies)          ! Channel indices
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)         ! Profiles indices
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)         ! Cloud profiles on NWP levels
  Type(profile_cloud_Type), Intent(inout) :: cld_profiles_ad(nprofiles)         ! Cloud profiles on NWP levels
  Type(rttov_coef),         Intent(in)    :: coef_rttov                      ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt                      ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux                       ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad                    ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance                    ! radiances

  !local variables:
  Integer(Kind=jpim)                                            :: iwc    ! lower integer of "wc"
  Integer(Kind=jpim)                                            :: itemp  ! lower integer of "temp"
  Integer(Kind=jpim)                                            :: itype  ! kind of particules  according to k, a, g
  Integer(Kind=jpim)                                            :: itype2 ! kind of particules according to the mie tbls
  Integer(Kind=jpim)                                            :: i, j, ido, idp, idp2, ilayer
  Integer(Kind=jpim), Dimension(nchannels)                      :: ifreq2
  Integer(Kind=jpim), Dimension(nprofiles, coef_scatt % mfreqm) :: nbfreq
  Real(Kind=jprb)                                               :: zfreq  !channel frequency in ghz
  Real(Kind=jprb)                                               :: wc     ! mie tables index of water content
  Real(Kind=jprb)                                               :: wc_ad  ! mie tables index of water content
  Real(Kind=jprb)                                               :: temp   ! mie tables index of temperature
  Real(Kind=jprb)                                               :: ztemp  ! mie tables index of temperature
  Real(Kind=jprb)                                               :: temp_ad! mie tables index of temperature
  Real(Kind=jprb), Dimension(2,4)                               :: kp_m, ap_m, gp_m ! part of the mie tables
  Real(Kind=jprb)                                               :: kp, ap, gp       ! interpolated values
  Real(Kind=jprb)                                               :: kp_ad, ap_ad, gp_ad  ! interpolated values
  Real(Kind=jprb)                                               :: dfreq ( coef_scatt % mfreqm )
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !-----------------------------------------------------------
  ! First bit of AD code
  !-----------------------------------------------------------

! do ilayer = nwp_levels, 1, -1
  IF (LHOOK) CALL DR_HOOK('RTTOV_MIEPROC_AD',0,ZHOOK_HANDLE)
  do ilayer = 1, nwp_levels
    !# re-compute intermediate values from output (faster)
    where (scatt_aux % ssa (:,ilayer) > 0.0_JPRB ) scatt_aux % ssa (:,ilayer) = &
                               & scatt_aux % ssa (:,ilayer) * scatt_aux % ext (:,ilayer) 
    where (scatt_aux % asm (:,ilayer) > 0.0_JPRB ) scatt_aux % asm (:,ilayer) = &
                               & scatt_aux % asm (:,ilayer) * scatt_aux % ssa (:,ilayer) 

    !# AD
    where (scatt_aux % ssa (:,ilayer) > 0.0_JPRB ) 
       scatt_aux_ad % ext (:,ilayer) = scatt_aux_ad % ext (:,ilayer) &
                  & - scatt_aux_ad  % ssa (:,ilayer) * scatt_aux % ssa (:,ilayer) &
                    & / scatt_aux % ext (:,ilayer) / scatt_aux % ext (:,ilayer) 
       scatt_aux_ad  % ssa (:,ilayer) = scatt_aux_ad  % ssa (:,ilayer) / scatt_aux % ext (:,ilayer)
    endwhere

    where (scatt_aux % asm (:,ilayer) > 0.0_JPRB ) 
       scatt_aux_ad  % ssa (:,ilayer) = scatt_aux_ad  % ssa (:,ilayer) &
           & - scatt_aux_ad  % asm (:,ilayer) * scatt_aux % asm (:,ilayer) &
                 & / scatt_aux % ssa (:,ilayer) / scatt_aux % ssa (:,ilayer) 
       scatt_aux_ad % asm (:,ilayer) = scatt_aux_ad  % asm (:,ilayer) / scatt_aux % ssa (:,ilayer)
    endwhere
    !# restore output values
    where (scatt_aux % asm (:,ilayer) > 0.0_JPRB ) scatt_aux % asm (:,ilayer) = &
                               & scatt_aux % asm (:,ilayer) / scatt_aux % ssa (:,ilayer) 
    where (scatt_aux % ssa (:,ilayer) > 0.0_JPRB ) scatt_aux % ssa (:,ilayer) = &
                               & scatt_aux % ssa (:,ilayer) / scatt_aux % ext (:,ilayer) 
  enddo

  !-----------------------------------------------------------
  ! End of first bit of AD code
  !-----------------------------------------------------------

  !# correspondence frequency array -> Mie tables
  ifreq2(:) = 0
  nbfreq(:,:) = 0
  do i = 1, nfrequencies
     ido = channels(i)
     idp = lprofiles(i)
     zfreq  = coef_rttov % frequency_ghz(ido)
     dfreq(:) = abs( coef_scatt % mie_freq(:) - zfreq )
     ifreq2(i) = 1
     Do j = 2, coef_scatt % mfreqm
        ! pb with Minloc -> not used
        if (dfreq( ifreq2(i) ) > dfreq(j)) ifreq2(i) = j
     Enddo
     nbfreq( idp,  ifreq2(i) ) = nbfreq(  idp, ifreq2(i) ) + 1
     cld_radiance % freq_used(i) = coef_scatt % mie_freq( ifreq2(i) )
  enddo

  !# loop over the profiles
  nprofiles_loop: do idp = 1, nprofiles

    !# loop over the frequencies in table
    nfreqmie_loop: do i = 1, coef_scatt % mfreqm

      if ( nbfreq( idp, i ) == 0 ) cycle nfreqmie_loop

      !# loop over the layer
      layer_loop: do ilayer = 1, nwp_levels

        !# select type of water
        !# units conversion & set-up for mie tables.
        type_loop: do itype = 1, coef_scatt % nhydro - 1

           wc = 0.0_JPRB
           select case (itype)
           case (1_jpim)
              if ( scatt_aux % rain(idp,ilayer) .gt. 0.0_JPRB ) &
                 & wc = coef_scatt % scale_water * log10(scatt_aux % rain(idp,ilayer)) - coef_scatt % offset_water 
              temp = cld_profiles(idp) % t(ilayer) - coef_scatt % offset_temp_rain
              itype2 = 1
           case (2_jpim)
              if ( scatt_aux % sp(idp,ilayer) .gt. 0.0_JPRB ) &
                 & wc = coef_scatt % scale_water * log10(scatt_aux % sp(idp,ilayer))  - coef_scatt % offset_water 
              temp = cld_profiles(idp) % t(ilayer) - coef_scatt % offset_temp_sp
              itype2 = 2
           case (3_jpim)
              if ( scatt_aux % clw(idp,ilayer) .gt. 0.0_JPRB ) &
                 & wc = coef_scatt % scale_water * log10(scatt_aux % clw(idp,ilayer)) - coef_scatt % offset_water 
              temp = cld_profiles(idp) % t(ilayer) - coef_scatt % offset_temp_liq
              itype2 = 3
           case (4_jpim)
              if ( scatt_aux % ciw(idp,ilayer) .gt. 0.0_JPRB ) &
                 & wc = coef_scatt % scale_water * log10(scatt_aux % ciw(idp,ilayer)) - coef_scatt % offset_water 
              temp = cld_profiles(idp) % t(ilayer) - coef_scatt % offset_temp_ice
              itype2 = 4
           end select

           !# lower value of mie-tables index
           iwc   = floor(wc)
           itemp = floor(temp)

           !# without melting-layer ~ (itemp  =/ 70 ) 
           ztemp = temp
           temp = min(max(1._JPRB,temp),real(coef_scatt % mtemp)-1._JPRB)

           !# with melting-layer ~ (itemp = 70 ) 
           ! temp = min(max(1.,temp),real(coef_scatt % mtemp))


           if (iwc > 1) then

              !# boundary verification         
              itemp = min(max(1,itemp),coef_scatt % mtemp-2)

              if (iwc < coef_scatt % mwc-2) then

                 kp_m = coef_scatt % ext (i,itype2,itemp:itemp+1,iwc-1:iwc+2)
                 call rttov_interpcubic(coef_scatt, kp_m, itemp, iwc, temp, wc, kp)

                 ap_m = coef_scatt % ssa (i,itype2,itemp:itemp+1,iwc-1:iwc+2)
                 call rttov_interpcubic(coef_scatt, ap_m, itemp, iwc, temp, wc, ap)

                 gp_m = coef_scatt % asp (i,itype2,itemp:itemp+1,iwc-1:iwc+2)
                 call rttov_interpcubic(coef_scatt, gp_m, itemp, iwc, temp, wc, gp)

              else

                 kp = coef_scatt % ext (i,itype2,itemp,coef_scatt % mwc-2)
                 ap = coef_scatt % ssa (i,itype2,itemp,coef_scatt % mwc-2)
                 gp = coef_scatt % asp (i,itype2,itemp,coef_scatt % mwc-2)

              endif

           else
              kp = 0._JPRB               
           endif

           if (kp == 0._JPRB) then
              ap = 0._JPRB
              gp = 0._JPRB
           endif

           !-----------------------------------------------------------
           ! Second bit of AD code
           !-----------------------------------------------------------

           kp_ad = 0._JPRB
           ap_ad = 0._JPRB
           gp_ad = 0._JPRB
           temp_ad = 0._JPRB
           wc_ad = 0._JPRB

!          do j = nfrequencies, 1, -1
           do j = 1, nfrequencies
              idp2 = lprofiles(j)
              if (idp == idp2 .and. i == ifreq2(j) ) then
                kp_ad = kp_ad + ap * gp * scatt_aux_ad % asm (j,ilayer)
                ap_ad = ap_ad + kp * gp * scatt_aux_ad % asm (j,ilayer)
                gp_ad = gp_ad + kp * ap * scatt_aux_ad % asm (j,ilayer)
                kp_ad = kp_ad +      ap * scatt_aux_ad % ssa (j,ilayer) 
                ap_ad = ap_ad +      kp * scatt_aux_ad % ssa (j,ilayer) 
                kp_ad = kp_ad +           scatt_aux_ad % ext (j,ilayer)
              endif
           enddo 

           if (iwc > 1 .and. iwc < coef_scatt % mwc-2) then

                 call rttov_interpcubic_ad(coef_scatt, kp_m, itemp, iwc, itype, temp, wc, kp, temp_ad, wc_ad, kp_ad)
                 call rttov_interpcubic_ad(coef_scatt, ap_m, itemp, iwc, itype, temp, wc, ap, temp_ad, wc_ad, ap_ad)
                 call rttov_interpcubic_ad(coef_scatt, gp_m, itemp, iwc, itype, temp, wc, gp, temp_ad, wc_ad, gp_ad)

           endif

           !# without melting-layer ~ (itemp  =/ 70 ) 
           If (ztemp < 1._JPRB .or. ztemp > real(coef_scatt % mtemp)-1._JPRB) temp_ad = 0.0_JPRB

           select case (itype)
           case (1_jpim)
              if ( scatt_aux % rain(idp,ilayer) .gt. 0.0_JPRB ) &
                   & scatt_aux_ad % rain(idp,ilayer) = scatt_aux_ad % rain(idp,ilayer) + wc_ad 
           case (2_jpim)
              if ( scatt_aux % sp(idp,ilayer) .gt. 0.0_JPRB ) &
                   & scatt_aux_ad % sp(idp,ilayer) = scatt_aux_ad % sp(idp,ilayer) + wc_ad 
           case (3_jpim)
              if ( scatt_aux % clw(idp,ilayer) .gt. 0.0_JPRB ) &
                   & scatt_aux_ad % clw(idp,ilayer) = scatt_aux_ad % clw(idp,ilayer) + wc_ad 
           case (4_jpim)
              if ( scatt_aux % ciw(idp,ilayer) .gt. 0.0_JPRB ) &
                   & scatt_aux_ad % ciw(idp,ilayer) = scatt_aux_ad % ciw(idp,ilayer) + wc_ad 
           end select

           cld_profiles_ad(idp) % t(ilayer) = cld_profiles_ad(idp) % t(ilayer) + temp_ad

           !-----------------------------------------------------------
           ! End of second bit of AD code
           !-----------------------------------------------------------

        enddo type_loop

      enddo layer_loop

    enddo nfreqmie_loop

  enddo nprofiles_loop
  IF (LHOOK) CALL DR_HOOK('RTTOV_MIEPROC_AD',1,ZHOOK_HANDLE)

End subroutine rttov_mieproc_ad
