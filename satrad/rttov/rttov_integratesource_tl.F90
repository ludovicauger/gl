!      
Subroutine rttov_integratesource_tl (&
     & nwp_levels,    &! in
     & nprofiles,     &! in
     & nfrequencies,  &! in
     & nchannels,     &! in
     & lprofiles,     &! in
     & angles,        &! in
     & scatt_aux,     &! in
     & scatt_aux_tl,  &! in
     & dp,            &! in
     & dp_tl,         &! in
     & dm,            &! in
     & dm_tl,         &! in
     & j_do,          &! inout
     & j_do_tl,       &! inout
     & j_up,          &! inout
     & j_up_tl)        ! inout 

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
  !  1.2       03/2004   Polarimetry added R Saunders 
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
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux_tl                 ! auxiliary profile variables for RTTOV_SCATT
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)            ! angles  
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dp     !D+ for boundary conditions
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dm     !D- for boundary conditions
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_do   !Downward source terms 
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_up   !Upward source terms
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dp_tl    !D+ for boundary conditions
  Real(Kind=jprb),                     Intent(in)  , dimension (nchannels,nwp_levels) :: dm_tl    !D- for boundary conditions
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_do_tl  !Downward source terms 
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: j_up_tl  !Upward source terms

  !local variables
  Real(Kind=jprb), dimension (nwp_levels) :: ja, jb, jc, jd, aa, bb, cp, cm, ztmp
  Real(Kind=jprb), dimension (nwp_levels) :: ja_tl, jb_tl, jc_tl, jd_tl, aa_tl, bb_tl, cp_tl, cm_tl, ztmp_tl
  Integer(Kind=jpim) :: j, ipf
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !# Loop over nchannels
  IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATESOURCE_TL',0,ZHOOK_HANDLE)
  do j = 1, nfrequencies
     ja_tl(:) = 0.0_JPRB
     jb_tl(:) = 0.0_JPRB
     jc_tl(:) = 0.0_JPRB
     jd_tl(:) = 0.0_JPRB

     ipf = lprofiles(j)

     !# coeffs.
     aa_tl(:) = 0._JPRB
     aa_tl(:) = scatt_aux_tl % b0(ipf,:) - 1.5_JPRB * angles(ipf) % coszen *  &
                    & ( scatt_aux_tl % asm(j,:) * scatt_aux % ssa(j,:) * scatt_aux % b1(ipf,:)       &
                    & + scatt_aux % asm(j,:) * scatt_aux_tl % ssa(j,:) * scatt_aux % b1(ipf,:)        &
                    & + scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) * scatt_aux_tl % b1(ipf,:) ) &
              & / scatt_aux % h(j,:) &
              & + 1.5_JPRB *  scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) &
                    & *  angles(ipf) % coszen * scatt_aux % b1(ipf,:) * scatt_aux_tl % h(j,:) / &
         & (scatt_aux % h(j,:)*scatt_aux % h(j,:)) 
     aa(:) = scatt_aux % b0(ipf,:) - 1.5_JPRB * scatt_aux % asm(j,:) * scatt_aux % ssa(j,:) * &
          & angles(ipf) % coszen * scatt_aux % b1(ipf,:) / scatt_aux % h(j,:) 
     bb_tl(:) = 0._JPRB
     bb_tl(:) = scatt_aux_tl % b1(ipf,:)
     bb(:) = scatt_aux % b1(ipf,:)
     cp_tl(:) = 0._JPRB
     cp_tl(:) = &
             & ( dp_tl(j,:) * scatt_aux % ssa(j,:) + dp(j,:) * scatt_aux_tl % ssa(j,:) ) &
             & * (1.0_JPRB - 1.5_JPRB * angles(ipf) % coszen * scatt_aux % asm(j,:) * scatt_aux % lambda(j,:) &
          & / scatt_aux % h(j,:) ) &
           & - 1.5_JPRB * dp(j,:) * scatt_aux % ssa(j,:) * angles(ipf) % coszen * ( &
               & scatt_aux_tl % asm(j,:) * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) &
              & +scatt_aux % asm(j,:) * scatt_aux_tl % lambda(j,:) / scatt_aux % h(j,:) &
              & -scatt_aux % asm(j,:) * scatt_aux % lambda(j,:) *scatt_aux_tl % h(j,:) / &
     & (scatt_aux % h(j,:) * scatt_aux % h(j,:)) ) 
     cp(:) = dp(j,:) * scatt_aux % ssa(j,:) * (1.0_JPRB - 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     cm_tl(:) = 0._JPRB
     cm_tl(:) = &
         & ( dm_tl(j,:) * scatt_aux % ssa(j,:) + dm(j,:) * scatt_aux_tl % ssa(j,:) ) &
          & * (1.0_JPRB + 1.5_JPRB * angles(ipf) % coszen * scatt_aux % asm(j,:) * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) )&
          & + 1.5_JPRB * dm(j,:) * scatt_aux % ssa(j,:) * angles(ipf) % coszen * ( &
          & scatt_aux_tl % asm(j,:) * scatt_aux % lambda(j,:) / scatt_aux % h(j,:) &
          & +scatt_aux % asm(j,:) * scatt_aux_tl % lambda(j,:) / scatt_aux % h(j,:) &
          & -scatt_aux % asm(j,:) * scatt_aux % lambda(j,:) * scatt_aux_tl % h(j,:) / (scatt_aux % h(j,:) * scatt_aux % h(j,:)) ) 
     cm(:) = dm(j,:) * scatt_aux % ssa(j,:) * (1.0_JPRB + 1.5_JPRB * scatt_aux % asm(j,:) * &
          & angles(ipf) % coszen * scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 

     ja(:) = 0.0_JPRB
     jb(:) = 0.0_JPRB
     jc(:) = 0.0_JPRB
     jd(:) = 0.0_JPRB

     !# downward source terms    
     where (scatt_aux % ssa(j,:) > 1.E-08_JPRB)    ! limit depends on mie tables 
        ja_tl(:) = - scatt_aux_tl % tau(j,:)
        ja(:) = 1.0_JPRB - scatt_aux % tau(j,:)
        jb_tl(:) = &
              & - angles(ipf) % coszen * ( &
                  & scatt_aux_tl % ext(j,:) / (scatt_aux % ext(j,:)*scatt_aux % ext(j,:))*(1.0_JPRB - scatt_aux % tau(j,:)) &
                 & +scatt_aux_tl % tau(j,:) / scatt_aux % ext(j,:) &
                                        & ) &
              & - scatt_aux_tl % tau(j,:) * scatt_aux % dz(ipf,:) - scatt_aux % tau(j,:) * scatt_aux_tl % dz(ipf,:) 
        jb(:) = angles(ipf) % coszen / scatt_aux % ext(j,:) *(1.0_JPRB - scatt_aux % tau(j,:)) - &
             & scatt_aux % tau(j,:) * scatt_aux % dz(ipf,:) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) - scatt_aux % ext(j,:) / angles(ipf) % coszen))
        ztmp_tl(:) = ztmp(:) * ( &
                     & scatt_aux_tl % dz(ipf,:) * (scatt_aux % lambda(j,:) - scatt_aux % ext(j,:) / angles(ipf) % coszen) &
                   & + scatt_aux % dz(ipf,:) * (scatt_aux_tl % lambda(j,:) - scatt_aux_tl % ext(j,:) / angles(ipf) % coszen) ) 

        jc_tl (:) =   scatt_aux_tl % ext (j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:))&
                    & * ( ztmp(:) - 1.0_JPRB ) &
                    & - scatt_aux % ext(j,:) * (scatt_aux_tl % lambda(j,:) * angles(ipf) % coszen - scatt_aux_tl % ext(j,:)) &
                    & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) &
                    & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) * ( ztmp(:) - 1.0_JPRB ) &
                    & + scatt_aux % ext(j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) * ztmp_tl(:)  
        jc(:) = scatt_aux % ext(j,:) / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen - scatt_aux % ext(j,:)) * ( ztmp(:) - 1.0_JPRB ) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * (scatt_aux % lambda(j,:) + scatt_aux % ext(j,:) / angles(ipf) % coszen))
        ztmp_tl(:) = ztmp(:) * ( &
                     & scatt_aux_tl % dz(ipf,:) * (scatt_aux % lambda(j,:) + scatt_aux % ext(j,:) / angles(ipf) % coszen) &
                   & + scatt_aux % dz(ipf,:) * (scatt_aux_tl % lambda(j,:) + scatt_aux_tl % ext(j,:) / angles(ipf) % coszen) ) 

        jd_tl(:) =    scatt_aux_tl % ext (j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:))&
                    & * (1.0_JPRB - 1.0_JPRB / ztmp(:) ) &
                    & - scatt_aux % ext(j,:) * (scatt_aux_tl % lambda(j,:) * angles(ipf) % coszen + scatt_aux_tl % ext(j,:)) &
                                               & / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) &
                                               & / (scatt_aux %lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) *&
                   & (1.0_JPRB - 1.0_JPRB / ztmp(:) ) &
                    & + scatt_aux % ext(j,:) / (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:))&
         & * ztmp_tl(:) / ztmp(:) / ztmp(:) 
        jd(:) = scatt_aux % ext(j,:) / &
             & (scatt_aux % lambda(j,:) * angles(ipf) % coszen + scatt_aux % ext(j,:)) * (1.0_JPRB - 1.0_JPRB / ztmp(:) ) 

        j_do_tl(j,:) = ja_tl(:) * aa(:) + ja(:) * aa_tl(:) &
                     & + jb_tl(:) * bb(:) + jb(:) * bb_tl(:) &
                     & + jc_tl(:) * cp(:) + jc(:) * cp_tl(:) &
                     & + jd_tl(:) * cm(:) + jd(:) * cm_tl(:) 
        j_do(j,:) = ja(:) * aa(:) + jb(:) * bb(:) + jc(:) * cp(:) + jd(:) * cm(:)
     end where

     !# upward source terms
     where (scatt_aux % ssa(j,:) > 1.E-08_JPRB)    ! limit depends on mie tables
        ja_tl(:) = - scatt_aux_tl % tau(j,:)
        ja(:) = 1.0_JPRB - scatt_aux % tau(j,:)
        jb_tl(:) = 0._JPRB
        jb_tl(:) = &
                & angles(ipf) % coszen * ( &
                  & scatt_aux_tl % ext(j,:) / (scatt_aux % ext(j,:)*scatt_aux % ext(j,:))*(1.0_JPRB - scatt_aux % tau(j,:)) &
                 & +scatt_aux_tl % tau(j,:) / scatt_aux % ext(j,:) &
                                        & ) &
              & + scatt_aux_tl % dz(ipf,:) 
        jb(:) = scatt_aux % dz(ipf,:) - angles(ipf) % coszen / scatt_aux % ext(j,:) * &
             & (1.0_JPRB - scatt_aux % tau(j,:)) 

        ztmp(:) = exp (scatt_aux % dz(ipf,:) * scatt_aux % lambda(j,:))
        ztmp_tl(:) = 0._JPRB
        ztmp_tl(:) = (scatt_aux_tl % dz(ipf,:) * scatt_aux % lambda(j,:)+scatt_aux % dz(ipf,:)*scatt_aux_tl % lambda(j,:)) * ztmp(:)

        jc_tl(:) = &
             & scatt_aux_tl % ext(j,:) / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * &
               & angles(ipf) % coszen) * ( ztmp(:) - scatt_aux % tau(j,:) ) &
            & -scatt_aux % ext(j,:) * (scatt_aux_tl % ext(j,:) + scatt_aux_tl % lambda(j,:) * angles(ipf) % coszen) / &
               & (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) / &
               & (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) * ( ztmp(:) - scatt_aux % tau(j,:) ) &
            & +scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * angles(ipf) % coszen) * &
              & ( ztmp_tl(:) - scatt_aux_tl % tau(j,:) ) 
        jc(:) = scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) + scatt_aux % lambda(j,:) * &
             & angles(ipf) % coszen) * ( ztmp(:) - scatt_aux % tau(j,:) ) 

        jd_tl(:) = &
             & scatt_aux_tl % ext(j,:) / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * &
               & angles(ipf) % coszen) * ( 1._JPRB/ztmp(:) - scatt_aux % tau(j,:) ) &
            & -scatt_aux % ext(j,:) * (scatt_aux_tl % ext(j,:) - scatt_aux_tl % lambda(j,:) * angles(ipf) % coszen) / &
               & (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen) / &
               & (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * &
             & angles(ipf) % coszen) * ( 1._JPRB/ztmp(:) - scatt_aux % tau(j,:) ) &
            & +scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * angles(ipf) % coszen) * &
              & ( - ztmp_tl(:)/ztmp(:)/ztmp(:) - scatt_aux_tl % tau(j,:) ) 
        jd(:) = scatt_aux % ext(j,:) / (scatt_aux % ext(j,:) - scatt_aux % lambda(j,:) * &
             & angles(ipf) % coszen) * (1.0_JPRB / ztmp(:) - scatt_aux % tau(j,:)) 

        j_up_tl(j,:) = ja_tl(:) * aa(:) + ja(:) * aa_tl(:) &
                     & + jb_tl(:) * bb(:) + jb(:) * bb_tl(:) &
                     & + jc_tl(:) * cp(:) + jc(:) * cp_tl(:) &
                     & + jd_tl(:) * cm(:) + jd(:) * cm_tl(:) 
        j_up(j,:) = ja(:) * aa(:) + jb(:) * bb(:) + jc(:) * cp(:) + jd(:) * cm(:)    
     end where

  end do
  IF (LHOOK) CALL DR_HOOK('RTTOV_INTEGRATESOURCE_TL',1,ZHOOK_HANDLE)

End subroutine rttov_integratesource_tl
