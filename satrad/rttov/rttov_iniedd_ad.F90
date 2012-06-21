Subroutine rttov_iniedd_ad (&
     & nwp_levels,    &! in
     & nprofiles ,    &! in
     & nfrequencies,  &! in
     & nchannels ,    &! in
     & lprofiles ,    &! in
     & coef_scatt,    &! in
     & angles    ,    &! in
     & scatt_aux,     &! inout
     & scatt_aux_ad)   ! inout 

  ! Description:
  ! AD of routine
  ! to compute variables specific to Eddington approximation to RT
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
  !  1.3       03/2004   Added polarimetry option (R Saunders)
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
       & geometry_Type        ,&
       & profile_cloud_Type   ,&
       & rttov_scatt_coef     ,&
       & profile_scatt_aux 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                    ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                       ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                       ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                      ! number of vertical levels
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)        ! Profiles indices
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)               ! angles
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt                      ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux                       ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad                    ! auxiliary profile variables

  !local variables
  Integer(Kind=jpim) :: ilayer, j, ipf
  Real(Kind=jprb), dimension(nchannels,nwp_levels)   :: ext_in, ssa_in, asm_in
  Real(Kind=jprb), dimension(nchannels)              :: fac
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !# set up profile variables  
  IF (LHOOK) CALL DR_HOOK('RTTOV_INIEDD_AD',0,ZHOOK_HANDLE)
  scatt_aux % delta   = 0.0_JPRB
  scatt_aux % lambda  = 0.0_JPRB
  scatt_aux % h       = 0.0_JPRB
  scatt_aux % tau     = 1.0_JPRB
  scatt_aux % mclayer = 0

  ext_in = scatt_aux % ext 
  ssa_in = scatt_aux % ssa 
  asm_in = scatt_aux % asm 

  !# set b1 & b0 & bn
  do ilayer = nwp_levels, 1, -1
     scatt_aux % b0 (:,ilayer) = scatt_aux % tbd(:,ilayer+1)
     scatt_aux % bn (:,ilayer) = scatt_aux % tbd(:,ilayer  )
     scatt_aux % b1 (:,ilayer) = (scatt_aux % bn (:,ilayer) - scatt_aux % b0 (:,ilayer)) / scatt_aux % dz (:,ilayer)

     !# Start of Adjoint computation in this ilayer loop

     scatt_aux_ad % bn (:,ilayer) = scatt_aux_ad % bn (:,ilayer) + scatt_aux_ad % b1 (:,ilayer) / scatt_aux % dz (:,ilayer)
     scatt_aux_ad % b0 (:,ilayer) = scatt_aux_ad % b0 (:,ilayer) - scatt_aux_ad % b1 (:,ilayer) / scatt_aux % dz (:,ilayer)
     scatt_aux_ad % dz (:,ilayer) = scatt_aux_ad % dz (:,ilayer) &
        & - scatt_aux_ad % b1 (:,ilayer) * (scatt_aux % bn (:,ilayer) -&
     & scatt_aux % b0 (:,ilayer)) / scatt_aux % dz (:,ilayer)  &
     & / scatt_aux % dz (:,ilayer) 
     scatt_aux_ad % b1 (:,ilayer) = 0._JPRB

     scatt_aux_ad % tbd(:,ilayer  ) = scatt_aux_ad % tbd(:,ilayer  ) + scatt_aux_ad % bn (:,ilayer)
     scatt_aux_ad % bn (:,ilayer)   = 0._JPRB

     scatt_aux_ad % tbd(:,ilayer+1) = scatt_aux_ad % tbd(:,ilayer+1) + scatt_aux_ad % b0 (:,ilayer)
     scatt_aux_ad % b0 (:,ilayer)   = 0._JPRB

     !# End   of Adjoint computation in this ilayer loop

  end do
  
  !# delta-scaling of ext, ssa & asm
  !# ext' = ext*(1-ssa*asm*asm)
  !# ssa' = (1-asm)*(1-asm)*ssa/(1-asm*asm*ssa)
  !# asm' = asm/(1+asm)
  do ilayer = nwp_levels, 1, -1
     scatt_aux % ext  (:,ilayer) = (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer) &
                                 & * scatt_aux % asm (:,ilayer)) * scatt_aux % ext (:,ilayer) 
     scatt_aux % ssa  (:,ilayer) = (1.0_JPRB - scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer)) &
                                 & * scatt_aux % ssa (:,ilayer) / (1.0_JPRB - scatt_aux % asm (:,ilayer)  &
 &        * scatt_aux % asm (:,ilayer) * scatt_aux % ssa (:,ilayer)) 
     scatt_aux % asm  (:,ilayer) = scatt_aux % asm (:,ilayer) / (1.0_JPRB + scatt_aux % asm (:,ilayer))
     
     !# delta = ext*dz/coszen 
     do j = 1, nfrequencies
        ipf = lprofiles(j)
        scatt_aux % delta(j,ilayer) = (scatt_aux % ext (j,ilayer)*scatt_aux % dz (ipf,ilayer))/angles(ipf) % coszen
     end do     
  end do

  !# set tau, lambda & h
  !# tau   = sqrt(3*ext*ext*(1-ssa)*(1-ssa*asm))
  !# tau   = exp(-delta)
  !# h     = 1.5*ext(1-ssa*asm)
  do ilayer = 1, nwp_levels
     scatt_aux % tau    (:,ilayer) = 1.0_JPRB / exp (scatt_aux % delta (:,ilayer))

     scatt_aux % lambda (:,ilayer) = sqrt (3.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux % ext (:,ilayer) &
                            & * (1.0_JPRB - scatt_aux % ssa (:,ilayer)) &
                                   & * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer))) 
     scatt_aux % h (:,ilayer) = 1.5_JPRB * scatt_aux % ext (:,ilayer) * (1.0_JPRB - scatt_aux % ssa (:,ilayer) *&
      & scatt_aux % asm (:,ilayer)) 
     where (scatt_aux % h (:,ilayer) < 0.00001_JPRB)
         scatt_aux    % h    (:,ilayer) = 0.00001_JPRB

         !# Start of Adjoint computation in this ilayer loop
         scatt_aux_ad % h    (:,ilayer) = 0._JPRB
     endwhere

     scatt_aux_ad % ext (:,ilayer) = scatt_aux_ad % ext (:,ilayer) &
         & + 1.5_JPRB * scatt_aux_ad % h (:,ilayer) * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) 
     scatt_aux_ad % ssa (:,ilayer) = scatt_aux_ad % ssa (:,ilayer) &
         & - 1.5_JPRB * scatt_aux_ad % h (:,ilayer) * scatt_aux % ext (:,ilayer) * scatt_aux % asm (:,ilayer) 
     scatt_aux_ad % asm (:,ilayer) = scatt_aux_ad % asm (:,ilayer) &
         & - 1.5_JPRB * scatt_aux_ad % h (:,ilayer) * scatt_aux % ext (:,ilayer) * scatt_aux % ssa (:,ilayer) 
     scatt_aux_ad % h    (:,ilayer) = 0._JPRB

     fac(:) = (1._JPRB / ( 2._JPRB * sqrt (3.0_JPRB * scatt_aux % ext(:,ilayer) * scatt_aux % ext (:,ilayer) *  &
              & (1.0_JPRB - scatt_aux % ssa (:,ilayer)) &
             & * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer))))) 
     scatt_aux_ad % ext (:,ilayer) = &
        & scatt_aux_ad % ext (:,ilayer) + fac(:) * 6.0_JPRB * scatt_aux_ad % lambda  (:,ilayer)&
     & * scatt_aux % ext (:,ilayer) *  (1.0_JPRB - scatt_aux % ssa (:,ilayer)) &
            & * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) 
     scatt_aux_ad % ssa (:,ilayer) = &
            & scatt_aux_ad % ssa (:,ilayer) - fac(:) * 3.0_JPRB * &
     & scatt_aux_ad % lambda  (:,ilayer) *  &
     & scatt_aux % ext (:,ilayer) *  scatt_aux % ext (:,ilayer) &
            & * (1.0_JPRB + scatt_aux % asm (:,ilayer) - 2.0_JPRB * scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) 
     scatt_aux_ad % asm (:,ilayer) = &
            & scatt_aux_ad % asm (:,ilayer) - fac(:) * 3.0_JPRB *&
     & scatt_aux_ad % lambda  (:,ilayer) * &
     & scatt_aux % ext (:,ilayer) *  scatt_aux % ext (:,ilayer) &
            & * (1.0_JPRB - scatt_aux % ssa (:,ilayer)) * scatt_aux % ssa (:,ilayer) 
     scatt_aux_ad % lambda  (:,ilayer) = 0._JPRB

     scatt_aux_ad % delta (:,ilayer) = scatt_aux_ad % delta (:,ilayer) - scatt_aux_ad % tau (:,ilayer) * scatt_aux % tau (:,ilayer)
     scatt_aux_ad % tau (:,ilayer) = 0._JPRB

     !# End of Adjoint computation (in this loop)
  end do

  !# set upper level cloud layer (= mclayer)
  do j = 1, nchannels
     scatt_aux % mclayer(j) = nwp_levels
     do ilayer = 1, nwp_levels
        if (scatt_aux % ssa (j,ilayer) > 0.0_JPRB .and. ilayer < scatt_aux % mclayer(j)) scatt_aux % mclayer(j) = ilayer
     end do
  end do
  
  !#
  !# Adjoint computation
  !#
  !# delta-scaling of ext, ssa & asm
  !# ext' = ext*(1-ssa*asm*asm)
  !# ssa' = (1-asm)*(1-asm)*ssa/(1-asm*asm*ssa)
  !# asm' = asm/(1+asm)
  do ilayer = nwp_levels, 1, -1
     !# delta = ext*dz/coszen 
     do j = 1, nchannels
        ipf = lprofiles(j)
        scatt_aux_ad % ext (j,ilayer) = scatt_aux_ad % ext (j,ilayer) + scatt_aux_ad % delta(j,ilayer) *  &
        & scatt_aux % dz (ipf,ilayer) / angles(ipf) % coszen 
        scatt_aux_ad % dz  (ipf,ilayer) = scatt_aux_ad % dz (ipf,ilayer) + scatt_aux_ad % delta(j,ilayer) *  &
        & scatt_aux % ext(j,ilayer) / angles(ipf) % coszen 
        scatt_aux_ad % delta(j,ilayer) = 0._JPRB
     end do     

     scatt_aux_ad % asm (:,ilayer) = scatt_aux_ad % asm (:,ilayer) / (1.0_JPRB + asm_in (:,ilayer)) / &
        & (1.0_JPRB + asm_in (:,ilayer)) 
     fac  (:)        = 1.0_JPRB - asm_in (:,ilayer) * asm_in (:,ilayer) * ssa_in (:,ilayer)
     scatt_aux_ad % asm (:,ilayer) = scatt_aux_ad % asm (:,ilayer) - &
           & scatt_aux_ad % ssa (:,ilayer) * (1._JPRB - ssa_in(:,ilayer)) * 2.0_JPRB * asm_in(:,ilayer) * &
     & ssa_in (:,ilayer) / fac(:) / fac(:) 
     scatt_aux_ad % ssa (:,ilayer) = &
           & scatt_aux_ad % ssa (:,ilayer) * (1._JPRB - asm_in(:,ilayer) * asm_in(:,ilayer)) / fac(:) / fac(:) 
     
     scatt_aux_ad % asm (:,ilayer) = scatt_aux_ad % asm (:,ilayer) - &
           & 2.0_JPRB * scatt_aux_ad % ext (:,ilayer) * ext_in(:,ilayer) * asm_in(:,ilayer) * ssa_in (:,ilayer) 
     scatt_aux_ad % ssa (:,ilayer) = scatt_aux_ad % ssa (:,ilayer) - &
                 & scatt_aux_ad % ext (:,ilayer) * ext_in(:,ilayer) * asm_in(:,ilayer) * asm_in (:,ilayer) 
     scatt_aux_ad % ext (:,ilayer) = &
                 & scatt_aux_ad % ext (:,ilayer) * (1.0_JPRB - ssa_in(:,ilayer) * asm_in(:,ilayer) * asm_in (:,ilayer)) 

  end do
  IF (LHOOK) CALL DR_HOOK('RTTOV_INIEDD_AD',1,ZHOOK_HANDLE)

End subroutine rttov_iniedd_ad
