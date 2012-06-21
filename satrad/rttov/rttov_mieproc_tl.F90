!
Subroutine rttov_mieproc_tl (&        
     & nlevels,           &! in
     & nchannels,         &! in
     & nprofiles,         &! in
     & frequencies,       &! in
     & lprofiles,         &! in
     & profiles,          &! in
     & profiles_tl,       &! in
     & coef_rttov,        &! in
     & coef_scatt,        &! in
     & scatt_aux,         &! inout
     & scatt_aux_tl)       ! inout 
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
  ! - Bauer, P., 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part I: Model description.
  !     NWP SAF Report No. NWPSAF-EC-TR-005, 27 pp.
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans: comparison with SSM/I observations.
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version     (P. Bauer, E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       11/2004   Clean-up            (P. Bauer)
  !  1.3       10/2006   Introduce interpolation to zero for scatt coeffs 
  !                      for small LWC (U.O'Keeffe). Cleaner version (A. Geer)
  !  1.4       11/2007   RTTOV9 version      (A. Geer)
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
  
  Use rttov_types, Only :      &
       & rttov_coef           ,&
       & profile_scatt_aux    ,&
       & profile_Type   ,&
       & rttov_scatt_coef     

  Use parkind1, Only : jpim     ,jprb

  Implicit None

!* Subroutine arguments:
  Integer (Kind=jpim), Intent (in) :: nlevels                 ! Number of  levels
  Integer (Kind=jpim), Intent (in) :: nchannels               ! Number of channels*profiles=radiances
  Integer (Kind=jpim), Intent (in) :: nprofiles               ! Number of profiles
  Integer (Kind=jpim), Intent (in) :: frequencies (nchannels) ! Frequency indices
  Integer (Kind=jpim), Intent (in) :: lprofiles   (nchannels) ! Profile indices

  Type (profile_Type),      Intent (in)    :: profiles    (nprofiles) ! profiles 
  Type (profile_Type),      Intent (in)    :: profiles_tl (nprofiles) ! profiles 
  Type (rttov_coef),        Intent (in)    :: coef_rttov              ! RTTOV Coefficients
  Type (rttov_scatt_coef),  Intent (in)    :: coef_scatt              ! RTTOV_SCATT Coefficients
  Type (profile_scatt_aux), Intent (inout) :: scatt_aux               ! Auxiliary profile variables
  Type (profile_scatt_aux), Intent (inout) :: scatt_aux_tl            ! Auxiliary profile variables

!INTF

!* Local variables:
  Integer (Kind=jpim) :: iwc, itemp, itype, ichan, ifreq, iprof, ilayer
  Real    (Kind=jprb) :: wc   , temp   ,  kp   , ap   , gp   , s_k   , s_a   , s_g   , zln10     
  Real    (Kind=jprb) :: wc_tl, temp_tl,  kp_tl, ap_tl, gp_tl, s_k_tl, s_a_tl, s_g_tl  
  Real    (Kind=jprb) :: cont, cont_tl, cont_min, offset_t               
  
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------
  
  if (lhook) call dr_hook('RTTOV_MIEPROC_TL',0,zhook_handle)

  zln10 = log (10.0_JPRB)
  cont_min = 10.0_JPRB ** ( (1.0_JPRB + coef_scatt % offset_water) / coef_scatt % scale_water )

!* Loops over channels, levels, hydrometeor types
  nchan_loop: do ichan = 1, nchannels
     iprof = lprofiles   (ichan)     
     ifreq = frequencies (ichan)  
    
     nlayer_loop: do ilayer = 1, nlevels
        ntype_loop: do itype = 1, coef_scatt % nhydro - 1

           wc_tl = 0.0_JPRB
           wc    = 0.0_JPRB

           select case (itype)
           case (1_jpim)
              cont     = scatt_aux % rain (iprof,ilayer)
              cont_tl  = scatt_aux_tl % rain (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_rain
           case (2_jpim)
              cont     = scatt_aux % sp  (iprof,ilayer) 
              cont_tl  = scatt_aux_tl % sp (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_sp
           case (3_jpim)
              cont     = scatt_aux % clw (iprof,ilayer) 
              cont_tl  = scatt_aux_tl % clw (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_liq
           case (4_jpim)
              cont     = scatt_aux % ciw (iprof,ilayer)
              cont_tl  = scatt_aux_tl % ciw (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_ice
           case (5_jpim)
              cont     = scatt_aux % totalice (iprof,ilayer)
              cont_tl  = scatt_aux_tl % totalice (iprof,ilayer)
              offset_t = coef_scatt % offset_temp_totalice
           end select
                      
!* nearest index for Mie-table: LWC/IWC
           if (cont >= cont_min) then 
             wc    = coef_scatt % scale_water * log10 (cont) - coef_scatt % offset_water
             wc_tl = coef_scatt % scale_water * cont_tl / (zln10 * cont)   
           else if (cont < cont_min .and. cont > 0.0_JPRB) then
             wc    = cont / cont_min
             wc_tl = cont_tl / cont_min
           else
             wc    = 0.0_JPRB
             wc_tl = 0.0_JPRB
           endif

           iwc = floor (wc)
           if (iwc > coef_scatt % mwc - 1) iwc = coef_scatt % mwc - 1
                    
!* nearest index for Mie-table: T (w/o melting layer)
           temp = profiles (iprof) % t (ilayer) - offset_t

           itemp = anint (temp)
           if (itemp <                      1) itemp = 1
           if (itemp > coef_scatt % mtemp - 1) itemp = coef_scatt % mtemp - 1

           if (iwc >= 1) then
              s_k   = coef_scatt % ext (ifreq,itype,itemp,iwc+1) - coef_scatt % ext (ifreq,itype,itemp,iwc)
              s_a   = coef_scatt % ssa (ifreq,itype,itemp,iwc+1) - coef_scatt % ssa (ifreq,itype,itemp,iwc)
              s_g   = coef_scatt % asp (ifreq,itype,itemp,iwc+1) - coef_scatt % asp (ifreq,itype,itemp,iwc)
                             
              kp    = coef_scatt % ext (ifreq,itype,itemp,iwc) + s_k * (wc - iwc)
              kp_tl = s_k * wc_tl
              
              ap    = coef_scatt % ssa (ifreq,itype,itemp,iwc) + s_a * (wc - iwc)
              ap_tl = s_a * wc_tl
              
              gp    = coef_scatt % asp (ifreq,itype,itemp,iwc) + s_g * (wc - iwc)
              gp_tl = s_g * wc_tl                                          
           else
              ! For small water contents, interpolate linearly to zero 
	      s_k   = coef_scatt % ext (ifreq,itype,itemp,1) 
	      s_a   = coef_scatt % ssa (ifreq,itype,itemp,1) 
	      s_g   = coef_scatt % asp (ifreq,itype,itemp,1) 	
          	   
              kp  = min( s_k * wc, 1E-10_JPRB )              
              if (kp > 1E-10_JPRB) then
                kp_tl = s_k * wc_tl 
              else 
                kp_tl = 0.0_JPRB  
              endif

              ap    = s_a * wc 
              ap_tl = s_a * wc_tl	
      
              gp    = s_g * wc 
              gp_tl = s_g * wc_tl          
           endif
           
           scatt_aux    % ext (ichan,ilayer) = scatt_aux    % ext (ichan,ilayer) + kp
           scatt_aux_tl % ext (ichan,ilayer) = scatt_aux_tl % ext (ichan,ilayer) + kp_tl
                           
           scatt_aux    % ssa (ichan,ilayer) = scatt_aux    % ssa (ichan,ilayer) + kp    * ap                
           scatt_aux_tl % ssa (ichan,ilayer) = scatt_aux_tl % ssa (ichan,ilayer) + kp_tl * ap + kp * ap_tl
                
           scatt_aux    % asm (ichan,ilayer) = scatt_aux    % asm (ichan,ilayer) + kp    * ap * gp                
           scatt_aux_tl % asm (ichan,ilayer) = scatt_aux_tl % asm (ichan,ilayer) + &
            &kp_tl * ap * gp + kp * ap_tl * gp + kp * ap * gp_tl 
         enddo ntype_loop
     enddo nlayer_loop
  enddo nchan_loop

  do ilayer = 1, nlevels
     where (scatt_aux    % asm (:,ilayer) > 0.0_JPRB) 
            scatt_aux_tl % asm (:,ilayer) = scatt_aux_tl % asm (:,ilayer) / scatt_aux % ssa (:,ilayer) &
                                        & - scatt_aux_tl % ssa (:,ilayer) * scatt_aux % asm (:,ilayer) &
                                        & / scatt_aux    % ssa (:,ilayer) / scatt_aux % ssa (:,ilayer) 
            scatt_aux    % asm (:,ilayer) = scatt_aux    % asm (:,ilayer) / scatt_aux % ssa (:,ilayer)
     endwhere
     where (scatt_aux    % ssa (:,ilayer) > 0.0_JPRB) 
            scatt_aux_tl % ssa (:,ilayer) = (scatt_aux_tl % ssa (:,ilayer) * scatt_aux    % ext (:,ilayer) &
                                        & -  scatt_aux    % ssa (:,ilayer) * scatt_aux_tl % ext (:,ilayer)) &
                                        & / (scatt_aux    % ext (:,ilayer) * scatt_aux    % ext (:,ilayer)) 
            scatt_aux    % ssa (:,ilayer) =  scatt_aux    % ssa (:,ilayer) / scatt_aux    % ext (:,ilayer)
     endwhere
     where (scatt_aux % ext (:,ilayer) >= 20.0_JPRB) 
         scatt_aux_tl % ext (:,ilayer) =  0.0_JPRB
         scatt_aux    % ext (:,ilayer) = 20.0_JPRB
     endwhere
  enddo

  if (lhook) call dr_hook('RTTOV_MIEPROC_TL',1,zhook_handle)

End subroutine rttov_mieproc_tl
