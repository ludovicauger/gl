!
Subroutine rttov_mieproc_ad (&        
     & nlevels,           &! in
     & nchannels,         &! in
     & nprofiles,         &! in
     & nprofilesad,       &! in
     & frequencies,       &! in
     & lprofiles,         &! in
     & profiles,          &! in
     & coef_rttov,        &! in
     & coef_scatt,        &! in
     & scatt_aux,         &! inout
     & scatt_aux_ad)       ! inout 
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
  ! - Bauer, P., 2002: Microwave radiative transfer modeling in clouds and 
  !     precipitation. Part I: Model description.
  !     NWP SAF Report No. NWPSAF-EC-TR-005, 27 pp.
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans: comparison with SSM/I observations.
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer 
  !     modeling in clouds and precipitation. Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0    09/2002      Initial version         (E. Moreau)
  !  1.1    05/2003      RTTOV7.3 compatible     (F. Chevallier)
  !  1.3    03/2004      Polarimetry code added  (R. Saunders)
  !  1.4    11/2004      Clean-up                (P. Bauer)
  !  1.5    10/2006      Introduce interpolation to zero for scatt coeffs 
  !                      for small LWC (U.O'Keeffe). Cleaner version (A. Geer)
  !  1.6    11/2007      RTTOV9 versions         (A. Geer)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !   Documenting Exchangeable Fortran 90 Code".
  !
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:

  USE YOMHOOK, ONLY: LHOOK , DR_HOOK
  
  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & profile_scatt_aux    ,&
       & profile_Type   ,&
       & rttov_scatt_coef     

  Use rttov_const, Only: adk_adjoint, adk_k

  Use parkind1, Only : jpim     ,jprb

  Implicit None

!* Subroutine arguments:
  Integer (Kind=jpim), Intent (in) :: nlevels                 ! Number oflevels
  Integer (Kind=jpim), Intent (in) :: nchannels               ! Number of channels*profiles=radiances
  Integer (Kind=jpim), Intent (in) :: nprofiles               ! Number of profiles
  Integer (Kind=jpim), Intent (in) :: nprofilesad             ! Number of profiles in adjoint variables
  Integer (Kind=jpim), Intent (in) :: frequencies (nchannels) ! Frequency indices
  Integer (Kind=jpim), Intent (in) :: lprofiles   (nchannels) ! Profile indices

  Type (profile_Type),      Intent (in)    :: profiles    (nprofiles)  
  Type (rttov_coef),        Intent (in)    :: coef_rttov               ! RTTOV Coefficients
  Type (rttov_scatt_coef),  Intent (in)    :: coef_scatt               ! RTTOV_SCATT Coefficients
  Type (profile_scatt_aux), Intent (inout) :: scatt_aux                ! Auxiliary profile variables
  Type (profile_scatt_aux), Intent (inout) :: scatt_aux_ad             ! Auxiliary profile variables

!INTF

!* Local variables:
  Integer (Kind=jpim) :: iwc, itemp, itype, ichan, iprof, ifreq, ilayer
  Integer (Kind=jpim) :: adk, iprofad
  Real    (Kind=jprb) :: wc   , temp   ,  kp   , ap   , gp   , s_k   , s_a   , s_g   , zln10
  Real    (Kind=jprb) :: wc_ad, temp_ad,  kp_ad, ap_ad, gp_ad, s_k_ad, s_a_ad, s_g_ad    
  Real    (Kind=jprb) :: cont, cont_ad, cont_min, offset_t               
  
  Real    (Kind=jprb), dimension (nchannels,nlevels) :: ext, ssa, asm

  REAL (KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------      

  if (lhook) call dr_hook('RTTOV_MIEPROC_AD',0,zhook_handle)

  if (nprofilesad == nprofiles) then 
    adk = adk_adjoint   ! Adjoint mode
  else if (nprofilesad == nchannels) then
    adk = adk_k         ! K mode
  endif 

  zln10 = log (10.0_JPRB)
  cont_min = 10.0_JPRB ** ( (1.0_JPRB + coef_scatt % offset_water) / coef_scatt % scale_water )

!* Loops over channels, levels, hydrometeor types
  nchan_loop1: do ichan = 1, nchannels
     iprof = lprofiles   (ichan)
     ifreq = frequencies (ichan)  
    
     nlayer_loop1: do ilayer = 1, nlevels
        ntype_loop1: do itype = 1, coef_scatt % nhydro - 1

           wc = 0.0_JPRB

           select case (itype)
           case (1_jpim)
              cont     = scatt_aux % rain (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_rain
           case (2_jpim)
              cont     = scatt_aux % sp  (iprof,ilayer) 
              offset_t = coef_scatt % offset_temp_sp
           case (3_jpim)
              cont     = scatt_aux % clw (iprof,ilayer) 
              offset_t = coef_scatt % offset_temp_liq
           case (4_jpim)
              cont     = scatt_aux % ciw (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_ice
           case (5_jpim)
              cont     = scatt_aux % totalice (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_totalice
           end select
                    
!* Nearest index for Mie-table: LWC/IWC
           if (cont >= cont_min) then 
             wc = coef_scatt % scale_water * log10 (cont) - coef_scatt % offset_water 
           else if (cont < cont_min .and. cont > 0.0_JPRB) then
             wc = cont / cont_min
           else
             wc = 0.0_JPRB
           endif

           iwc = floor (wc)
           if (iwc > coef_scatt % mwc - 1) iwc = coef_scatt % mwc - 1
                    
!* Nearest index for Mie-table: T (w/o melting layer)
           temp = profiles (iprof) % t (ilayer) - offset_t

           itemp = anint (temp)
           if (itemp <                      1) itemp = 1
           if (itemp > coef_scatt % mtemp - 1) itemp = coef_scatt % mtemp - 1

           if (iwc >= 1) then
              s_k = coef_scatt % ext (ifreq,itype,itemp,iwc+1) - coef_scatt % ext (ifreq,itype,itemp,iwc)
              s_a = coef_scatt % ssa (ifreq,itype,itemp,iwc+1) - coef_scatt % ssa (ifreq,itype,itemp,iwc)
              s_g = coef_scatt % asp (ifreq,itype,itemp,iwc+1) - coef_scatt % asp (ifreq,itype,itemp,iwc)
             
              kp  = coef_scatt % ext (ifreq,itype,itemp,iwc) + s_k * (wc - iwc)
              ap  = coef_scatt % ssa (ifreq,itype,itemp,iwc) + s_a * (wc - iwc)
              gp  = coef_scatt % asp (ifreq,itype,itemp,iwc) + s_g * (wc - iwc)
           else
              ! For small water contents, interpolate linearly to zero 
	      s_k   = coef_scatt % ext (ifreq,itype,itemp,1) 
	      s_a   = coef_scatt % ssa (ifreq,itype,itemp,1) 
	      s_g   = coef_scatt % asp (ifreq,itype,itemp,1) 

              kp  = min( s_k * wc, 1E-10_JPRB )              
              ap  = s_a * wc               
              gp  = s_g * wc               
           endif

           scatt_aux % ext (ichan,ilayer) = scatt_aux % ext (ichan,ilayer) + kp
           scatt_aux % ssa (ichan,ilayer) = scatt_aux % ssa (ichan,ilayer) + kp * ap
           scatt_aux % asm (ichan,ilayer) = scatt_aux % asm (ichan,ilayer) + kp * ap * gp
        enddo ntype_loop1
     enddo nlayer_loop1
  enddo nchan_loop1
  
  ext (:,:) = scatt_aux % ext (:,:)
  ssa (:,:) = scatt_aux % ssa (:,:)
  asm (:,:) = scatt_aux % asm (:,:)

  do ilayer = 1, nlevels
     where (scatt_aux % asm (:,ilayer) >   0.0_JPRB) &
          & scatt_aux % asm (:,ilayer) = scatt_aux % asm (:,ilayer) / scatt_aux % ssa (:,ilayer) 
     where (scatt_aux % ssa (:,ilayer) >   0.0_JPRB) &
          & scatt_aux % ssa (:,ilayer) = scatt_aux % ssa (:,ilayer) / scatt_aux % ext (:,ilayer) 
     where (scatt_aux % ext (:,ilayer) >= 20.0_JPRB) &
          & scatt_aux % ext (:,ilayer)  = 20.0_JPRB
  enddo

!* ADJOINT PART
  do ilayer = 1, nlevels
     where (ssa (:,ilayer) > 0.0_JPRB ) 
        scatt_aux_ad % ext (:,ilayer) = scatt_aux_ad % ext (:,ilayer) &
          & - scatt_aux_ad % ssa (:,ilayer) * ssa (:,ilayer)          &
          & / (ext (:,ilayer) * ext (:,ilayer)) 
        scatt_aux_ad % ssa (:,ilayer) = scatt_aux_ad % ssa (:,ilayer) / ext (:,ilayer)
     endwhere

     where (asm (:,ilayer) > 0.0_JPRB ) 
        scatt_aux_ad % ssa (:,ilayer) = scatt_aux_ad % ssa (:,ilayer) &
          & - scatt_aux_ad % asm (:,ilayer) * asm (:,ilayer)          &
          & / (ssa (:,ilayer) * ssa (:,ilayer))
        scatt_aux_ad     % asm (:,ilayer) = scatt_aux_ad  % asm (:,ilayer) / ssa (:,ilayer)   
     endwhere
     
     where (ext (:,ilayer) >= 20.0_JPRB) scatt_aux_ad % ext (:,ilayer) = 0.0_JPRB
  enddo
  
!* Loops over channels, levels, hydrometeor types
  nchan_loop2: do ichan = 1, nchannels
     iprof = lprofiles   (ichan)    
 
     if (adk == adk_adjoint) then
       iprofad = iprof  
     else if (adk == adk_k) then
       iprofad = ichan  
     endif

     ifreq = frequencies (ichan)  
    
     nlayer_loop2: do ilayer = nlevels, 1, -1
        ntype_loop2: do itype = coef_scatt % nhydro - 1, 1, -1

           wc = 0.0_JPRB

           select case (itype)
           case (1_jpim)
              cont     = scatt_aux % rain (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_rain
           case (2_jpim)
              cont     = scatt_aux % sp  (iprof,ilayer) 
              offset_t = coef_scatt % offset_temp_sp
           case (3_jpim)
              cont     = scatt_aux % clw (iprof,ilayer) 
              offset_t = coef_scatt % offset_temp_liq
           case (4_jpim)
              cont     = scatt_aux % ciw (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_ice
           case (5_jpim)
              cont     = scatt_aux % totalice (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_totalice
           end select
                    
!* Nearest index for Mie-table: LWC/IWC
           if (cont >= cont_min) then 
             wc = coef_scatt % scale_water * log10 (cont) - coef_scatt % offset_water 
           else if (cont < cont_min .and. cont > 0.0_JPRB) then
             wc = cont / cont_min
           else
             wc = 0.0_JPRB
           endif

           iwc = floor (wc)
           if (iwc > coef_scatt % mwc - 1) iwc = coef_scatt % mwc - 1
                    
!* Nearest index for Mie-table: T (w/o melting layer)
           temp = profiles (iprof) % t (ilayer) - offset_t

           itemp = anint (temp)
           if (itemp <                      1) itemp = 1
           if (itemp > coef_scatt % mtemp - 1) itemp = coef_scatt % mtemp - 1
   
           if (iwc >= 1) then
              s_k = coef_scatt % ext (ifreq,itype,itemp,iwc+1) - coef_scatt % ext (ifreq,itype,itemp,iwc)
              s_a = coef_scatt % ssa (ifreq,itype,itemp,iwc+1) - coef_scatt % ssa (ifreq,itype,itemp,iwc)
              s_g = coef_scatt % asp (ifreq,itype,itemp,iwc+1) - coef_scatt % asp (ifreq,itype,itemp,iwc)
             
              kp  = coef_scatt % ext (ifreq,itype,itemp,iwc) + s_k * (wc - iwc)
              ap  = coef_scatt % ssa (ifreq,itype,itemp,iwc) + s_a * (wc - iwc)
              gp  = coef_scatt % asp (ifreq,itype,itemp,iwc) + s_g * (wc - iwc)
           else
              ! For small water contents, interpolate linearly to zero 
	      s_k   = coef_scatt % ext (ifreq,itype,itemp,1) 
	      s_a   = coef_scatt % ssa (ifreq,itype,itemp,1) 
	      s_g   = coef_scatt % asp (ifreq,itype,itemp,1) 

              kp  = min( s_k * wc, 1E-10_JPRB )              
              ap  = s_a * wc               
              gp  = s_g * wc                            
           endif
   
           kp_ad   = 0.0_JPRB
           ap_ad   = 0.0_JPRB
           gp_ad   = 0.0_JPRB
           temp_ad = 0.0_JPRB
           wc_ad   = 0.0_JPRB

           kp_ad = kp_ad + ap * gp * scatt_aux_ad % asm (ichan,ilayer)
           ap_ad = ap_ad + kp * gp * scatt_aux_ad % asm (ichan,ilayer)
           gp_ad = gp_ad + kp * ap * scatt_aux_ad % asm (ichan,ilayer)
           
           kp_ad = kp_ad +      ap * scatt_aux_ad % ssa (ichan,ilayer) 
           ap_ad = ap_ad +      kp * scatt_aux_ad % ssa (ichan,ilayer)
            
           kp_ad = kp_ad +           scatt_aux_ad % ext (ichan,ilayer)
           
           wc_ad = wc_ad + s_g * gp_ad
           gp_ad = 0.0_JPRB
           wc_ad = wc_ad + s_a * ap_ad
           ap_ad = 0.0_JPRB
           if( kp > 1E-10_JPRB) wc_ad = wc_ad + s_k * kp_ad
           kp_ad = 0.0_JPRB

           cont_ad = 0.0_JPRB
           if (cont >= cont_min) then 
             cont_ad = cont_ad + coef_scatt % scale_water * wc_ad / (zln10 * cont) 
           else if (cont < cont_min .and. cont > 0.0_JPRB) then
             cont_ad = cont_ad + wc_ad / cont_min 
           else
             cont_ad = cont_ad + 0.0_JPRB
           endif
 
           select case (itype)
           case (1_jpim)
              if (scatt_aux    % rain (iprof,ilayer) > 0.0_JPRB) &
                & scatt_aux_ad % rain (iprofad,ilayer) = scatt_aux_ad % rain (iprofad,ilayer) + cont_ad
           case (2_jpim)
              if (scatt_aux    % sp   (iprof,ilayer) > 0.0_JPRB) &
                & scatt_aux_ad % sp   (iprofad,ilayer) = scatt_aux_ad % sp   (iprofad,ilayer) + cont_ad 
           case (3_jpim) 
              if (scatt_aux    % clw  (iprof,ilayer) > 0.0_JPRB) &
                & scatt_aux_ad % clw  (iprofad,ilayer) = scatt_aux_ad % clw  (iprofad,ilayer) + cont_ad
           case (4_jpim) 
              if (scatt_aux    % ciw  (iprof,ilayer) > 0.0_JPRB ) &
                & scatt_aux_ad % ciw  (iprofad,ilayer) = scatt_aux_ad % ciw  (iprofad,ilayer) + cont_ad
           case (5_jpim) 
              if (scatt_aux    % totalice  (iprof,ilayer) > 0.0_JPRB ) &
                & scatt_aux_ad % totalice  (iprofad,ilayer) = scatt_aux_ad % totalice (iprofad,ilayer) + cont_ad
           end select            
           wc_ad = 0.0_JPRB
   
        enddo ntype_loop2
     enddo nlayer_loop2
  enddo nchan_loop2

  if (lhook) call dr_hook('RTTOV_MIEPROC_AD',1,zhook_handle)

End subroutine rttov_mieproc_ad
