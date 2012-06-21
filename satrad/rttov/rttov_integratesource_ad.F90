!      
Subroutine rttov_integratesource_ad (&
     & nwp_levels,    &! in
     & nprofiles,     &! in
     & nfrequencies,  &! in
     & nchannels,     &! in
     & lprofiles,     &! in
     & angles,        &! in
     & scatt_aux,     &! in
     & scatt_aux_ad,  &! inout
     & dp,            &! in
     & dp_ad,         &! inout
     & dm,          &! in
     & dm_ad,          &! inout
     & j_do,          &! inout
     & j_do_ad,       &! inout
     & j_up,          &! inout
     & j_up_ad)        ! inout 

  ! Description:
  ! integrate source in Eddington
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
  !  1.0       09/2002   Initial version (E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       07/2003   E. Moreau
  !  1.3       03/2004   Added polarimetry R Saunders
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       & profile_scatt_aux    ,&
       & geometry_Type 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                   ! Number of levels
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                 ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                    ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)         ! Profiles indices
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(inout)    :: scatt_aux_ad              ! auxiliary profile variables for RTTOV_SCATT
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)            ! angles  
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dp     !D+ for boundary conditions
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dm     !D- for boundary conditions
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_do   !Downward source terms 
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_up   !Upward source terms
  Real(Kind=jprb),                     Intent(inout)  , dimension (nchannels,nwp_levels) :: dp_ad    !D+ for boundary conditions
  Real(Kind=jprb),                     Intent(inout)  , dimension (nchannels,nwp_levels) :: dm_ad    !D- for boundary conditions
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_do_ad  !Downward source terms 
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_up_ad  !Upward source terms

  !local variables
  Real(Kind=jprb), dimension (nwp_levels) :: ja1, jb1, jc1, jd1, aa, bb, cp, cm, ztmp
  Real(Kind=jprb), dimension (nwp_levels) :: ja2, jb2, jc2, jd2
  Real(Kind=jprb), dimension (nwp_levels) :: ja_ad, jb_ad, jc_ad, jd_ad, aa_ad, bb_ad, cp_ad, cm_ad, ztmp_ad
  Integer(Kind=jpim) :: j, ipf
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !# reset
  IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATESOURCE_AD',0,ZHOOK_HANDLE)

  aa_ad(:) = 0._JPRB
  bb_ad(:) = 0._JPRB
  cp_ad(:) = 0._JPRB
  cm_ad(:) = 0._JPRB
  ja_ad(:) = 0._JPRB
  jb_ad(:) = 0._JPRB
  jc_ad(:) = 0._JPRB
  jd_ad(:) = 0._JPRB
  
  !# Loop over nchannels
  do j = 1, nfrequencies
     ipf = lprofiles(j)

     !# coeffs.
     aa(:) = scatt_aux % b0(ipf,:) - 1.5_JPRB * scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) * &
          & angles(ipf) % coszen * scatt_aux % b1(ipf,:) / scatt_aux % h(j,:) 
     bb(:) = scatt_aux % b1(ipf,:)
     cp(:) = dp(j,:) * scatt_aux % ssa(j,:) * (1.0_JPRB - 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     cm(:) = dm(j,:) * scatt_aux % ssa(j,:) * (1.0_JPRB + 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 

     ja1(:) = 0.0_JPRB
     jb1(:) = 0.0_JPRB
     jc1(:) = 0.0_JPRB
     jd1(:) = 0.0_JPRB
     ja2(:) = 0.0_JPRB
     jb2(:) = 0.0_JPRB
     jc2(:) = 0.0_JPRB
     jd2(:) = 0.0_JPRB

     !# downward source terms    
     where (scatt_aux % ssa(j,:) > 1.E-08_JPRB)    ! limit depends on mie tables 
        ja1(:) = 1.0_JPRB - scatt_aux % tau(j,:)
        jb1(:) = angles(ipf) % coszen / scatt_aux % ext(j,:) *(1.0_JPRB - scatt_aux % tau(j,:)) - &
             & scatt_aux % tau(j,:) * scatt_aux % dz(ipf,:) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) - scatt_aux % ext(j,:) / angles(ipf) % coszen))
        jc1(:) = scatt_aux % ext(j,:) / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) * ( ztmp(:) - 1.0_JPRB ) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) + scatt_aux % ext(j,:) / angles(ipf) % coszen))
        jd1(:) = scatt_aux % ext(j,:) / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) * (1.0_JPRB - 1.0_JPRB / ztmp(:) ) 
        j_do(j,:) = ja1(:) * aa(:) + jb1(:) * bb(:) + jc1(:) * cp(:) + jd1(:) * cm(:)

     !# upward source terms
        ja2(:) = 1.0_JPRB - scatt_aux % tau(j,:)
        jb2(:) = scatt_aux % dz(ipf,:) - angles(ipf) % coszen / scatt_aux % ext(j,:) * &
             & (1.0_JPRB - scatt_aux % tau(j,:)) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * scatt_aux % lambda(j,:))
        jc2(:) = scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * &
             & angles(ipf) % coszen) * ( ztmp(:) - scatt_aux % tau(j,:) ) 
        jd2(:) = scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * &
             & angles(ipf) % coszen) * (1.0_JPRB / ztmp(:) - scatt_aux % tau(j,:)) 
        j_up(j,:) = ja2(:) * aa(:) + jb2(:) * bb(:) + jc2(:) * cp(:) + jd2(:) * cm(:)    

        !#
        !# Start of AD computations
        !#

        ja_ad(:) = ja_ad(:)  + j_up_ad(j,:) * aa(:)
        aa_ad(:) = aa_ad(:) + j_up_ad(j,:) * ja2(:)
        jb_ad(:) = jb_ad(:)  + j_up_ad(j,:) * bb(:)
        bb_ad(:) = bb_ad(:) + j_up_ad(j,:) * jb2(:)
        jc_ad(:) = jc_ad(:)  + j_up_ad(j,:) * cp(:)
        cp_ad(:) = cp_ad(:) + j_up_ad(j,:) * jc2(:)
        jd_ad(:) = jd_ad(:)  + j_up_ad(j,:) * cm(:)
        cm_ad(:) = cm_ad(:) + j_up_ad(j,:) * jd2(:)
        j_up_ad(j,:) = 0._JPRB

        scatt_aux_ad % ext(j,:) = scatt_aux_ad % ext(j,:) &
             & + jd_ad(:) / (scatt_aux % ext(j,:) - scatt_aux %lambda(j,:) * angles(ipf) % coszen) * (1.0_JPRB / &
             & ztmp(:) - scatt_aux % tau(j,:)) &
               & * (1 - scatt_aux % ext(j,:) /(scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen)) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
             & + jd_ad(:) * angles(ipf) % coszen * scatt_aux % ext(j,:) &
                    & / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen) &
                    & / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen) &
                    & * (1.0_JPRB / ztmp(:) - scatt_aux % tau(j,:))  
        ztmp_ad(:) = - jd_ad(:) / ztmp(:) / ztmp(:) * scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) -&
              & scatt_aux % lambda(j,:) * angles(ipf) % coszen) 
        scatt_aux_ad % tau(j,:) = scatt_aux_ad % tau(j,:) &
             & - jd_ad(:) * scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen) 
        jd_ad(:) = 0._JPRB
        
        scatt_aux_ad % ext(j,:) = scatt_aux_ad % ext(j,:) &
             & + jc_ad(:) / (scatt_aux % ext(j,:) + scatt_aux %lambda(j,:) * angles(ipf) % coszen) * &
             & (ztmp(:) - scatt_aux % tau(j,:)) &
               & * (1 - scatt_aux % ext(j,:) /(scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen)) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
             & - jc_ad(:) * angles(ipf) % coszen * scatt_aux % ext(j,:) &
                    & / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) &
                    & / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) &
                    & * (ztmp(:) - scatt_aux % tau(j,:))  
        ztmp_ad(:) = ztmp_ad(:) + jc_ad(:) * scatt_aux % ext(j,:) /(scatt_aux % ext(j,:) + scatt_aux % lambda(j,:)&
                & * angles(ipf) % coszen) 
        scatt_aux_ad % tau(j,:) = scatt_aux_ad % tau(j,:) &
             & - jc_ad(:) * scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) 
        jc_ad(:) = 0._JPRB
        
        scatt_aux_ad % dz(ipf,:) = scatt_aux_ad % dz(ipf,:) + ztmp_ad(:) * scatt_aux % lambda(j,:) * ztmp(:)
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) + ztmp_ad(:) * scatt_aux % dz(ipf,:) * ztmp(:)
        ztmp_ad(:) = 0._JPRB

        scatt_aux_ad % dz(ipf,:) = scatt_aux_ad % dz(ipf,:) + jb_ad(:)
        scatt_aux_ad % ext(j,:)  = scatt_aux_ad % ext(j,:)  + jb_ad(:) / scatt_aux % ext(j,:) / scatt_aux % ext(j,:) &
                                                              & * angles(ipf) % coszen * (1.0_JPRB - scatt_aux % tau(j,:)) 
        scatt_aux_ad % tau(j,:)  = scatt_aux_ad % tau(j,:)  + jb_ad(:) * angles(ipf) % coszen / scatt_aux % ext(j,:)
        jb_ad(:) = 0._JPRB

        scatt_aux_ad % tau(j,:)  = scatt_aux_ad % tau(j,:)  - ja_ad(:)
        ja_ad(:) = 0._JPRB

        !# downward source terms    

        ja_ad(:) = ja_ad(:)  + j_do_ad(j,:) * aa(:)
        aa_ad(:) = aa_ad(:) + j_do_ad(j,:) * ja1(:)
        jb_ad(:) = jb_ad(:)  + j_do_ad(j,:) * bb(:)
        bb_ad(:) = bb_ad(:) + j_do_ad(j,:) * jb1(:)
        jc_ad(:) = jc_ad(:)  + j_do_ad(j,:) * cp(:)
        cp_ad(:) = cp_ad(:) + j_do_ad(j,:) * jc1(:)
        jd_ad(:) = jd_ad(:)  + j_do_ad(j,:) * cm(:)
        cm_ad(:) = cm_ad(:) + j_do_ad(j,:) * jd1(:)
        j_do_ad(j,:) = 0._JPRB

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) + scatt_aux % ext(j,:) / angles(ipf) % coszen))

        scatt_aux_ad % ext(j,:)  = scatt_aux_ad % ext(j,:) &
           & + jd_ad(:)  / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) * (1.0_JPRB - 1.0_JPRB / ztmp(:) ) &
             & * (1 - scatt_aux % ext(j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) ) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
          & - jd_ad(:) * angles(ipf) % coszen * scatt_aux % ext(j,:) * (1.0_JPRB - 1.0_JPRB / ztmp(:) ) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:))  
        ztmp_ad(:) = jd_ad(:) * scatt_aux % ext(j,:) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) / ztmp(:) / ztmp(:) 
        jd_ad(:) = 0._JPRB
        
        scatt_aux_ad % dz(ipf,:) = scatt_aux_ad % dz(ipf,:) &
            & + ztmp_ad(:) * (scatt_aux % lambda(j,:) + scatt_aux % ext(j,:) / angles(ipf) % coszen) * ztmp(:) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
            & + ztmp_ad(:) * scatt_aux % dz(ipf,:) * ztmp(:) 
        scatt_aux_ad % ext(j,:) = scatt_aux_ad % ext(j,:) &
            & + ztmp_ad(:) * scatt_aux % dz(ipf,:) / angles(ipf) % coszen * ztmp(:) 
        ztmp_ad(:) = 0._JPRB

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) - scatt_aux % ext(j,:) / angles(ipf) % coszen))

        scatt_aux_ad % ext(j,:)  = scatt_aux_ad % ext(j,:) &
           & + jc_ad(:)  / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) * ( ztmp(:) - 1.0_JPRB ) &
             & * (1 + scatt_aux % ext(j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) ) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
          & - jc_ad(:) * angles(ipf) % coszen * scatt_aux % ext(j,:) * ( ztmp(:) - 1.0_JPRB ) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:))  
        ztmp_ad(:) = jc_ad(:) * scatt_aux % ext(j,:) &
            & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:))  
        jc_ad(:) = 0._JPRB
        
        scatt_aux_ad % dz(ipf,:) = scatt_aux_ad % dz(ipf,:) &
            & + ztmp_ad(:) * (scatt_aux % lambda(j,:) - scatt_aux % ext(j,:) / angles(ipf) % coszen) * ztmp(:) 
        scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) &
            & + ztmp_ad(:) * scatt_aux % dz(ipf,:) * ztmp(:) 
        scatt_aux_ad % ext(j,:) = scatt_aux_ad % ext(j,:) &
            & - ztmp_ad(:) * scatt_aux % dz(ipf,:) / angles(ipf) % coszen * ztmp(:) 
        ztmp_ad(:) = 0._JPRB

        scatt_aux_ad % ext(j,:) = scatt_aux_ad % ext(j,:) &
            & - jb_ad(:) / scatt_aux % ext(j,:) / scatt_aux % ext(j,:) * angles(ipf) % coszen *(1.0_JPRB - scatt_aux % tau(j,:)) 
        scatt_aux_ad % tau(j,:) = scatt_aux_ad % tau(j,:)  &
            & - jb_ad(:) * (angles(ipf) % coszen / scatt_aux % ext(j,:) + scatt_aux % dz(ipf,:)) 
        scatt_aux_ad % dz(ipf,:) = scatt_aux_ad % dz(ipf,:) - jb_ad(:) * scatt_aux % tau(j,:)
        jb_ad(:) = 0._JPRB

        scatt_aux_ad % tau(j,:)  = scatt_aux_ad % tau(j,:)  - ja_ad(:)
        ja_ad(:) = 0._JPRB
!       
     end where

     dm_ad(j,:) = dm_ad(j,:) + cm_ad(:) * scatt_aux % ssa(j,:) * (1.0_JPRB + 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     scatt_aux_ad % ssa(j,:) = scatt_aux_ad % ssa(j,:) + cm_ad(:) * dm(j,:) * (1.0_JPRB + 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     scatt_aux_ad % asm(j,:) = scatt_aux_ad % asm(j,:) + cm_ad(:) * dm(j,:) * scatt_aux % ssa(j,:) * 1.5_JPRB * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) 
     scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) + cm_ad(:) * dm(j,:) * scatt_aux % ssa(j,:) * &
           & 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen / scatt_aux % h(j,:) 
     scatt_aux_ad % h(j,:) = scatt_aux_ad % h(j,:) - cm_ad(:) * dm(j,:) * scatt_aux % ssa(j,:) * 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) / scatt_aux % h(j,:) 
     cm_ad(:) = 0._JPRB

     dp_ad(j,:) = dp_ad(j,:) + cp_ad(:) * scatt_aux % ssa(j,:) * (1.0_JPRB - 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     scatt_aux_ad % ssa(j,:) = scatt_aux_ad % ssa(j,:) + cp_ad(:) * dp(j,:) * (1.0_JPRB - 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     scatt_aux_ad % asm(j,:) = scatt_aux_ad % asm(j,:) - cp_ad(:) * dp(j,:) * scatt_aux % ssa(j,:) * 1.5_JPRB * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) 
     scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:)-cp_ad(:)*dp(j,:)*scatt_aux % ssa(j,:)*1.5_JPRB*scatt_aux % asm(j,:)*&
          & angles(ipf) % coszen / scatt_aux % h(j,:) 
     scatt_aux_ad % h(j,:) = scatt_aux_ad % h(j,:) + cp_ad(:) * dp(j,:) * scatt_aux % ssa(j,:) * 1.5_JPRB * scatt_aux % asm(j,:)*&
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) / scatt_aux % h(j,:) 
     cp_ad(:) = 0._JPRB

     scatt_aux_ad % b1(ipf,:) = scatt_aux_ad % b1(ipf,:) + bb_ad(:)
     bb_ad(:) = 0._JPRB

     scatt_aux_ad % b0(ipf,:) = scatt_aux_ad % b0(ipf,:) + aa_ad(:)
     scatt_aux_ad % asm(j,:) = scatt_aux_ad % asm(j,:) - aa_ad(:) * 1.5_JPRB * scatt_aux % ssa(j,:) * &
          & angles(ipf) % coszen * scatt_aux % b1(ipf,:) / scatt_aux % h(j,:) 
     scatt_aux_ad % ssa(j,:) = scatt_aux_ad % ssa(j,:) - aa_ad(:) * 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % b1(ipf,:) / scatt_aux % h(j,:) 
     scatt_aux_ad % b1(ipf,:) = scatt_aux_ad % b1(ipf,:) - aa_ad(:) * 1.5_JPRB * scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) * &
          & angles(ipf) % coszen / scatt_aux % h(j,:) 
     scatt_aux_ad % h(j,:) = scatt_aux_ad % h(j,:) + aa_ad(:) * 1.5_JPRB * scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) * &
          & angles(ipf) % coszen * scatt_aux % b1(ipf,:) / scatt_aux % h(j,:) / scatt_aux % h(j,:) 
     aa_ad(:) = 0._JPRB

  end do

  !# reset
  ja_ad(:) = 0.0_JPRB
  jb_ad(:) = 0.0_JPRB
  jc_ad(:) = 0.0_JPRB
  jd_ad(:) = 0.0_JPRB

  IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATESOURCE_AD',1,ZHOOK_HANDLE)

End subroutine rttov_integratesource_ad
