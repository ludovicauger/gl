Subroutine rttov_iniedd_tl (&
     & nwp_levels,    &! in
     & nprofiles ,    &! in
     & nfrequencies,  &! in
     & nchannels ,    &! in
     & lprofiles ,    &! in
     & coef_scatt,    &! in
     & angles    ,    &! in
     & scatt_aux,     &! inout
     & scatt_aux_tl)   ! inout 

  ! Description:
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
  !  1.3       03/2004   Polarimetry added (R. Saunders)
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
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)         ! Profiles indices
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)               ! angles
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt                      ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux                       ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_tl                    ! auxiliary profile variables

  !local variables
  Integer(Kind=jpim) :: ilayer, j, ipf
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  !# set up profile variables  
  IF (LHOOK) CALL DR_HOOK('RTTOV_INIEDD_TL',0,ZHOOK_HANDLE)
  scatt_aux_tl % delta   = 0.0_JPRB
  scatt_aux_tl % lambda  = 0.0_JPRB
  scatt_aux_tl % h       = 0.0_JPRB
  scatt_aux_tl % tau     = 0.0_JPRB
  scatt_aux % delta   = 0.0_JPRB
  scatt_aux % lambda  = 0.0_JPRB
  scatt_aux % h       = 0.0_JPRB
  scatt_aux % tau     = 1.0_JPRB
  scatt_aux % mclayer = 0

  !# set b1 & b0 & bn
  do ilayer = 1, nwp_levels
     scatt_aux_tl % b0 (:,ilayer) = scatt_aux_tl % tbd(:,ilayer+1)
     scatt_aux % b0 (:,ilayer) = scatt_aux % tbd(:,ilayer+1)
     scatt_aux_tl % bn (:,ilayer) = scatt_aux_tl % tbd(:,ilayer  )
     scatt_aux % bn (:,ilayer) = scatt_aux % tbd(:,ilayer  )
     scatt_aux_tl % b1 (:,ilayer) = (scatt_aux_tl % bn (:,ilayer)  &
                                   & - scatt_aux_tl % b0 (:,ilayer)) &
                                   & / scatt_aux % dz (:,ilayer) &
                                   & -(scatt_aux % bn (:,ilayer)  &
                                   & - scatt_aux % b0 (:,ilayer)) * scatt_aux_tl % dz (:,ilayer) &
                                   & / scatt_aux % dz (:,ilayer) /scatt_aux % dz (:,ilayer) 
     scatt_aux % b1 (:,ilayer) = (scatt_aux % bn (:,ilayer) - scatt_aux % b0 (:,ilayer)) / scatt_aux % dz (:,ilayer)
  end do
  
  !# delta-scaling of ext, ssa & asm
  !# ext' = ext*(1-ssa*asm*asm)
  !# ssa' = (1-asm)*(1-asm)*ssa/(1-asm*asm*ssa)
  !# asm' = asm/(1+asm)
  do ilayer = 1, nwp_levels
     scatt_aux_tl % ext  (:,ilayer) = &
      & (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer) *  &
      & scatt_aux % asm (:,ilayer)) * scatt_aux_tl % ext  (:,ilayer)    &
      & + scatt_aux % ext (:,ilayer) * scatt_aux % asm (:,ilayer) * &
      & (-1.0_JPRB * scatt_aux_tl % ssa  (:,ilayer) * scatt_aux % asm (:,ilayer)  &
      & -2.0_JPRB * scatt_aux % ssa (:,ilayer) * scatt_aux_tl % asm  (:,ilayer)) 
     scatt_aux % ext  (:,ilayer) = (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer) &
                                 & * scatt_aux % asm (:,ilayer)) * scatt_aux % ext (:,ilayer) 
     scatt_aux_tl % ssa  (:,ilayer) = &
      & ( 1._JPRB /  (1.0_JPRB - scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer)&
      & * scatt_aux % ssa (:,ilayer))**2._JPRB ) &
      & * ( (1.0_JPRB - scatt_aux % asm (:,ilayer) &
      & * scatt_aux % asm (:,ilayer) &
      & * scatt_aux % ssa (:,ilayer))         &
      & * (  ( 1.0_JPRB - scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer)) * scatt_aux_tl % ssa  (:,ilayer) &
      & +  (-2.0_JPRB * scatt_aux % asm (:,ilayer) * scatt_aux_tl % asm  (:,ilayer) * scatt_aux % ssa (:,ilayer)) ) &
      & - (1.0_JPRB - scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer)) * scatt_aux % ssa (:,ilayer) &
      & * (  (-1.0_JPRB * scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer) * scatt_aux_tl % ssa  (:,ilayer)) &
      & +  (-2.0_JPRB * scatt_aux % asm (:,ilayer) * scatt_aux_tl % asm  (:,ilayer) * scatt_aux % ssa (:,ilayer)) ) ) 
     scatt_aux % ssa  (:,ilayer) = (1.0_JPRB - scatt_aux % asm (:,ilayer) * scatt_aux % asm (:,ilayer)) &
      & * scatt_aux % ssa (:,ilayer) / (1.0_JPRB - scatt_aux % asm (:,ilayer)  &
      & * scatt_aux % asm (:,ilayer) * scatt_aux % ssa (:,ilayer)) 
     scatt_aux_tl % asm  (:,ilayer) = &
      & scatt_aux_tl % asm (:,ilayer) / (1.0_JPRB + scatt_aux % asm (:,ilayer)) &
      & -scatt_aux % asm (:,ilayer) * scatt_aux_tl % asm (:,ilayer) / (1.0_JPRB + scatt_aux % asm (:,ilayer)) /&
      & (1.0_JPRB + scatt_aux % asm (:,ilayer)) 
     scatt_aux % asm  (:,ilayer) = scatt_aux % asm (:,ilayer) / (1.0_JPRB + scatt_aux % asm (:,ilayer))
     
     !# delta = ext*dz/coszen 
     do j = 1, nfrequencies
        ipf = lprofiles(j)
        scatt_aux_tl % delta(j,ilayer) = &
         & (scatt_aux_tl % ext (j,ilayer) * scatt_aux % dz (ipf,ilayer) &
         & + scatt_aux % ext (j,ilayer) * scatt_aux_tl % dz (ipf,ilayer)) / angles(ipf) % coszen 
        scatt_aux % delta(j,ilayer) = (scatt_aux % ext (j,ilayer) * scatt_aux % dz (ipf,ilayer)) / angles(ipf) % coszen
     end do     
  end do

  !# set tau, lambda & h
  !# tau   = sqrt(3*ext*ext*(1-ssa)*(1-ssa*asm))
  !# tau   = exp(-delta)
  !# h     = 1.5*ext(1-ssa*asm)
  do ilayer = 1, nwp_levels
     scatt_aux % tau    (:,ilayer) = 1.0_JPRB / exp (scatt_aux % delta (:,ilayer))
     scatt_aux_tl % tau    (:,ilayer) = - scatt_aux_tl % delta (:,ilayer) * scatt_aux % tau    (:,ilayer)
     scatt_aux_tl % lambda (:,ilayer) = &
      & (1._JPRB / ( 2._JPRB * sqrt (3.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux % ext (:,ilayer) *  &
      & (1.0_JPRB - scatt_aux % ssa (:,ilayer)) &
      & * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer))))) &
      & * ( 6.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux_tl % ext (:,ilayer) * &
      & (1.0_JPRB - scatt_aux % ssa (:,ilayer)) * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) &
      & - 3.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux % ext(:,ilayer) &
      & *  scatt_aux_tl % ssa (:,ilayer) *  (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) &
      & - 3.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux % ext (:,ilayer) * (1.0_JPRB - scatt_aux % ssa (:,ilayer)) * &
      & (scatt_aux % ssa (:,ilayer) * scatt_aux_tl % asm (:,ilayer)+ scatt_aux_tl % ssa (:,ilayer) * &
      & scatt_aux % asm (:,ilayer)) ) 

     scatt_aux % lambda (:,ilayer) = sqrt (3.0_JPRB * scatt_aux % ext (:,ilayer) * scatt_aux % ext (:,ilayer) &
      & * (1.0_JPRB - scatt_aux % ssa (:,ilayer)) &
      & * (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer))) 
     scatt_aux_tl % h (:,ilayer) = 1.5_JPRB * scatt_aux_tl % ext(:,ilayer) * &
      & (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) &
      & -1.5_JPRB * scatt_aux % ext (:,ilayer) &
      & * (scatt_aux_tl % ssa (:,ilayer) * scatt_aux % asm (:,ilayer) + scatt_aux % ssa (:,ilayer) * scatt_aux_tl % asm (:,ilayer)) 
     scatt_aux % h (:,ilayer) = 1.5_JPRB * scatt_aux % ext (:,ilayer) * &
      & (1.0_JPRB - scatt_aux % ssa (:,ilayer) * scatt_aux % asm (:,ilayer)) 
     where (scatt_aux % h (:,ilayer) < 0.00001_JPRB)
         scatt_aux_tl % h    (:,ilayer) = 0._JPRB
         scatt_aux    % h    (:,ilayer) = 0.00001_JPRB
     endwhere
  end do

  !# set upper level cloud layer (= mclayer)
  do j = 1, nchannels
     scatt_aux % mclayer(j) = nwp_levels
     do ilayer = 1, nwp_levels
        if (scatt_aux % ssa (j,ilayer) > 0.0_JPRB .and. ilayer < scatt_aux % mclayer(j)) scatt_aux % mclayer(j) = ilayer
     end do
  end do
  IF (LHOOK) CALL DR_HOOK('RTTOV_INIEDD_TL',1,ZHOOK_HANDLE)
  
End subroutine rttov_iniedd_tl
