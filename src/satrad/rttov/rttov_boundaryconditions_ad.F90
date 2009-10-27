!
Subroutine rttov_boundaryconditions_ad (& 
     & nlevels,       &! in
     & nchannels,     &! in
     & nprofiles,     &! in
     & nprofilesad,   &! in
     & lprofiles,     &! in
     & scatt_aux,     &! in
     & scatt_aux_ad,  &! inout
     & profiles ,     &! in
     & profiles_ad ,  &! inout
     & ftop,          &! in
     & ftop_ad,       &! inout
     & dp,            &! out
     & dp_ad,         &! inout
     & dm,            &! out
     & dm_ad)          ! inout 


  ! Description:
  ! to compute boundary conditions for Eddington approximation to RT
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
  !  1.0       09/2002   Initial version     (E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       03/2004   Added polarimetry   (R. Saunders)
  !  1.3       08/2004   Polarimetry fixes   (U. O'Keefe)
  !  1.4       11/2004   Clean-up            (P. Bauer)
  !  1.5       11/2007   RTTOV9 version      (A. Geer)
  !  1.6       07/2008   Clear sky speed-ups (A. Geer)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !   Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarationsta:
  ! Modules used:
  ! Imported Type Definitions:

#ifdef _RTTOV_ECMWF   
  USE YOMLUN , ONLY: NULOUT, NULERR  
#endif
  USE YOMHOOK, ONLY: LHOOK , DR_HOOK

  Use rttov_types, Only :    &
       & profile_Type         ,&
       & profile_scatt_aux 

  Use rttov_const, Only: adk_adjoint, adk_k, ccthres

  Use parkind1, Only : jpim     ,jprb

  Implicit none

!* Subroutine arguments:
  Integer (Kind=jpim), Intent (in) :: nlevels               ! Number of levels
  Integer (Kind=jpim), Intent (in) :: nprofiles             ! Number of profiles
  Integer (Kind=jpim), Intent (in) :: nprofilesad           ! Number of profiles in adjoint variables
  Integer (Kind=jpim), Intent (in) :: nchannels             ! Number of radiances
  Integer (Kind=jpim), Intent (in) :: lprofiles (nchannels) ! Profile indices

  Type (profile_scatt_aux), Intent    (in) :: scatt_aux               ! Auxiliary profile variables for RTTOV_SCATT
  Type (profile_scatt_aux), Intent (inout) :: scatt_aux_ad            ! Auxiliary profile variables for RTTOV_SCATT
  Type (profile_Type),      Intent    (in) :: profiles    (nprofiles) ! Profiles on RTTOV levels
  Type (profile_Type),      Intent (inout) :: profiles_ad (nprofilesad) ! Profiles on RTTOV levels

  Real (Kind=jprb), Intent    (in), dimension (nchannels)            :: ftop
  Real (Kind=jprb), Intent (inout), dimension (nchannels)            :: ftop_ad
  Real (Kind=jprb), Intent   (out), dimension (nchannels,nlevels) :: dp   , dm
  Real (Kind=jprb), Intent (inout), dimension (nchannels,nlevels) :: dp_ad, dm_ad

!INTF

!* Local variables
  Real    (Kind=jprb), dimension (nchannels,nlevels) :: lh_p   , lh_m   , bh
  Real    (Kind=jprb), dimension (nchannels,nlevels) :: lh_p_ad, lh_m_ad, bh_ad
  Real    (Kind=jprb), allocatable :: a    (:,:), b    (:), dx    (:), ta(:,:)
  Real    (Kind=jprb), allocatable :: a_ad (:,:), b_ad (:), dx_ad (:)
  Real    (Kind=jprb)              :: ztmp, ztmp_ad
  Integer (Kind=jpim)              :: ilayer, jlayer, klayer, ilin, icol
  Integer (Kind=jpim)              :: ndim, nmaxdim, iprof, ichan, jj, ii, mcly
  Integer (Kind=jpim)              :: iprofad, adk
  
!* Lapack/ESSL
  Real      (Kind=jprb), allocatable :: ab   (:,:)         
  Integer   (Kind=jpim), allocatable :: ipiv (:)          
  Integer   (Kind=jpim)              :: kl, ku, ldab, info, nrhs                   
  Character (len=1)                  :: trans                                                 

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  if (lhook) call dr_hook('RTTOV_BOUNDARYCONDITIONS_AD',0,zhook_handle)        

  if (nprofilesad == nprofiles) then 
    adk = adk_adjoint   ! Adjoint mode
  else if (nprofilesad == nchannels) then
    adk = adk_k         ! K mode
  endif 

!* Init Math related variables  
  kl = 2
  ku = 2
#ifdef _RTTOV_ECMWF   
  ldab = 2 * kl + ku + 16    
#else
  ldab = 2 * kl + ku + 1      
#endif
  trans = 'N'
  nrhs  = 1
  info  = 0

  nmaxdim = 2 * (nlevels - minval(scatt_aux % mclayer (:)) + 1)

  allocate (a     (nmaxdim,nmaxdim))
  allocate (b     (nmaxdim     ))
  allocate (dx    (nmaxdim     ))
  allocate (ta    (nmaxdim,nmaxdim))
  allocate (ab    (ldab,nmaxdim))
  allocate (ipiv  (nmaxdim     ))
  allocate (dx_ad (nmaxdim     ))
  allocate (a_ad  (nmaxdim,nmaxdim))
  allocate (b_ad  (nmaxdim     ))

!* FORWARD PART
!* Reset      
  dp (:,:) = 0.0_JPRB
  dm (:,:) = 0.0_JPRB

  lh_p_ad = 0.0_JPRB
  lh_m_ad = 0.0_JPRB
  bh_ad   = 0.0_JPRB

!* Channels * Profiles  
 do ilayer=1,nlevels
  do ichan = 1, nchannels
   iprof = lprofiles (ichan)
   if( scatt_aux % cfrac (iprof) > ccthres ) then 

     bh   (ichan,ilayer) = scatt_aux % b1 (iprof,ilayer) / scatt_aux % h (ichan,ilayer)
     lh_p (ichan,ilayer) = (1.0_JPRB + scatt_aux % lambda (ichan,ilayer) / scatt_aux % h (ichan,ilayer)) 
     lh_m (ichan,ilayer) = (1.0_JPRB - scatt_aux % lambda (ichan,ilayer) / scatt_aux % h (ichan,ilayer))
   endif
  enddo
 enddo
  do ichan = 1, nchannels
   iprof = lprofiles (ichan)
   if( scatt_aux % cfrac (iprof) > ccthres ) then 

     if (adk == adk_adjoint) then
       iprofad = iprof  
     else if (adk == adk_k) then
       iprofad = ichan  
     endif
 
!    bh   (ichan,:) = scatt_aux % b1 (iprof,:) / scatt_aux % h (ichan,:)
!    lh_p (ichan,:) = (1.0_JPRB + scatt_aux % lambda (ichan,:) / scatt_aux % h (ichan,:)) 
!    lh_m (ichan,:) = (1.0_JPRB - scatt_aux % lambda (ichan,:) / scatt_aux % h (ichan,:))

     mcly = scatt_aux % mclayer (ichan)

     ndim = 2 * (nlevels - mcly + 1)

     a    (:,:) = 0.0_JPRB
     b    (:  ) = 0.0_JPRB
     ab   (:,:) = 0.0_JPRB
     ta   (:,:) = 0.0_JPRB
     ipiv (:)   = 0

     do ilayer = 2, ndim - 2, 2
        jlayer = nlevels - ilayer / 2 + 1
        klayer = jlayer - 1

        ilin =  ilayer
        icol = (ilayer - 1)

        ztmp = exp (scatt_aux % lambda (ichan,jlayer) * scatt_aux % dz (iprof,jlayer))

!* From downward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a (ilin  ,icol  ) =             lh_p (ichan,jlayer) * ztmp
        a (ilin  ,icol+1) =             lh_m (ichan,jlayer) / ztmp
        a (ilin  ,icol+2) = -1.0_JPRB * lh_p (ichan,klayer) 
        a (ilin  ,icol+3) = -1.0_JPRB * lh_m (ichan,klayer) 
        
        b (ilin  ) = bh (ichan,klayer) - bh (ichan,jlayer)

!* From upward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a (ilin+1,icol  ) =             lh_m (ichan,jlayer) * ztmp
        a (ilin+1,icol+1) =             lh_p (ichan,jlayer) / ztmp
        a (ilin+1,icol+2) = -1.0_JPRB * lh_m (ichan,klayer) 
        a (ilin+1,icol+3) = -1.0_JPRB * lh_p (ichan,klayer) 

        b (ilin+1) = bh (ichan,jlayer) - bh (ichan,klayer)
     end do

!* From boundary conditions at bottom of the atmosphere with r_sfc=1-e_sfc
     ztmp = (2.0_JPRB - scatt_aux % ems_bnd (ichan)) &
      &   * scatt_aux % lambda (ichan,nlevels) / scatt_aux % h (ichan,nlevels)

     a (1,1) = scatt_aux % ems_bnd(ichan) - ztmp
     a (1,2) = scatt_aux % ems_bnd(ichan) + ztmp

     b (1)   = scatt_aux % ems_bnd(ichan) &
           & * (profiles (iprof) % skin % t - scatt_aux % b0 (iprof,nlevels)) &
           & + (2.0_JPRB - scatt_aux % ems_bnd (ichan)) * bh (ichan,nlevels)  

!* From boundary conditions at top of the atmosphere 
     ztmp = exp (scatt_aux % lambda (ichan,mcly) * scatt_aux % dz (iprof,mcly))
     
     a (ndim,ndim-1) = lh_p (ichan,mcly) * ztmp
     a (ndim,ndim  ) = lh_m (ichan,mcly) / ztmp
     
     b (ndim) = ftop (ichan) - scatt_aux % bn (iprof,mcly) - bh (ichan,mcly)

!* Solve equations A * DX = B          
     do jj = 1, ndim
        do ii = max(1,jj-ku), min(ndim,jj+kl)
           ab (kl+ku+ii-jj+1,jj) = a (ii,jj)
        end do
     end do

#ifdef _RTTOV_ECMWF   
     call dgbf   (ab, ldab, ndim, kl, ku, ipiv)        
     if (info /= 0) write (NULERR,*) ' DGBF boundary_conditions: ', info                    
#else
     call dgbtrf (ndim, ndim, kl, ku, ab, ldab, ipiv, info)                  
#endif
      
     dx (:) = b (:)
     
#ifdef _RTTOV_ECMWF   
     call dgbs   (ab, ldab, ndim, kl, ku, ipiv, dx)       
     if (info /= 0) write (NULERR,*) ' DGBS boundary_conditions: ', info                  
#else
     call dgbtrs (trans, ndim, kl, ku, nrhs, ab, ldab, ipiv, dx, ndim, info)
#endif

!* Decompose D+ and D-
     do ilayer = 2, ndim, 2
        jlayer = nlevels - ilayer / 2 + 1
        
        dp (ichan,jlayer) = dx (ilayer-1)
        dm (ichan,jlayer) = dx (ilayer  )
     end do

!* ADJOINT PART
     dx_ad = 0.0_JPRB
     a_ad  = 0.0_JPRB
     b_ad  = 0.0_JPRB

!* Decompose D+ and D-
     do ilayer = 2, ndim, 2
        jlayer = nlevels - ilayer / 2 + 1
        
        dx_ad (ilayer  ) = dx_ad (ilayer  ) + dm_ad (ichan,jlayer)
        dx_ad (ilayer-1) = dx_ad (ilayer-1) + dp_ad (ichan,jlayer)
        
        dm_ad (ichan,jlayer) = 0.0_JPRB
        dp_ad (ichan,jlayer) = 0.0_JPRB
     end do

!* Solve equations A * DX = B          
     ta (1:ndim,1:ndim) = transpose (a (1:ndim,1:ndim))
     ab   (:,:) = 0._JPRB
     ipiv (:)   = 0
     
     do jj = 1, ndim
        do ii = max(1,jj-ku), min(ndim,jj+kl)
           ab (kl+ku+ii-jj+1,jj) = ta (ii,jj)
        end do
     end do

#ifdef _RTTOV_ECMWF   
     call dgbf   (ab, ldab, ndim, kl, ku, ipiv)  
     if (info /= 0) write (NULERR,*) ' DGBF boundary_conditions_ad_ad: ', info                          
#else
     call dgbtrf (ndim, ndim, kl, ku, ab, ldab, ipiv, info)               
#endif

     b_ad (:) = dx_ad (:) 

#ifdef _RTTOV_ECMWF   
     call dgbs   (ab, ldab, ndim, kl, ku, ipiv, b_ad)    
     if (info /= 0) write (NULERR,*) ' DGBS boundary_conditions:_ad_ad ', info
#else
     call dgbtrs (trans, ndim, kl, ku, nrhs, ab, ldab, ipiv, b_ad, ndim, info) 
#endif

     do ilayer = 1, ndim
        do jlayer = 1, ndim
           a_ad (ilayer,jlayer) = -1.0_JPRB * b_ad (ilayer) * dx (jlayer)
       enddo
     enddo

!* From boundary conditions at top of the atmosphere 
     ftop_ad (ichan) = ftop_ad (ichan) + b_ad (ndim)
     scatt_aux_ad % bn (iprofad,mcly) = scatt_aux_ad % bn (iprofad,mcly) - b_ad (ndim)
     bh_ad (ichan,mcly) = bh_ad (ichan,mcly) - b_ad (ndim)
     b_ad (ndim) = 0.0_JPRB

     ztmp_ad = -1.0_JPRB * a_ad(ndim,ndim) * lh_m (ichan,mcly) / ztmp / ztmp
     lh_m_ad (ichan,mcly) = lh_m_ad (ichan,mcly) + a_ad (ndim,ndim) / ztmp
     a_ad (ndim,ndim) = 0.0_JPRB

     ztmp_ad = ztmp_ad + a_ad (ndim,ndim-1) * lh_p (ichan,mcly) 
     lh_p_ad (ichan,mcly) = lh_p_ad (ichan,mcly) + a_ad (ndim,ndim-1) * ztmp
     a_ad (ndim,ndim-1) = 0.0_JPRB

     scatt_aux_ad % lambda (ichan,mcly)   = scatt_aux_ad % lambda (ichan,mcly)   &
      & + ztmp_ad * scatt_aux % dz (iprof,mcly) * ztmp
     scatt_aux_ad % dz     (iprofad,mcly) = scatt_aux_ad % dz     (iprofad,mcly) &
      & + ztmp_ad * scatt_aux % lambda (ichan,mcly) * ztmp
     ztmp_ad = 0.0_JPRB

!* From boundary conditions at bottom of the atmosphere with r_sfc=1-e_sfc
     scatt_aux_ad % ems_bnd (ichan) = scatt_aux_ad % ems_bnd (ichan) + b_ad (1) &
       & * (profiles (iprof) % skin % t - scatt_aux % b0 (iprof,nlevels)) &
       & - b_ad (1) * bh (ichan,nlevels) 
     profiles_ad (iprofad) % skin % t = profiles_ad (iprofad) % skin % t &
       & + b_ad (1) * scatt_aux % ems_bnd (ichan)
     scatt_aux_ad % b0 (iprofad,nlevels) = scatt_aux_ad % b0 (iprofad,nlevels) &
       & - b_ad (1) * scatt_aux % ems_bnd (ichan)
     bh_ad (ichan,nlevels) = bh_ad (ichan,nlevels) + b_ad (1) &
       & * (2.0_JPRB - scatt_aux % ems_bnd (ichan))
     b_ad (1) = 0.0_JPRB

     ztmp = (2.0_JPRB - scatt_aux % ems_bnd (ichan)) &
      &   * scatt_aux % lambda (ichan,nlevels) / scatt_aux % h (ichan,nlevels)

     scatt_aux_ad % ems_bnd (ichan) = scatt_aux_ad % ems_bnd (ichan) + a_ad (1,2)
     ztmp_ad = a_ad (1,2)
     a_ad (1,2) = 0.0_JPRB

     scatt_aux_ad % ems_bnd (ichan) = scatt_aux_ad % ems_bnd (ichan) + a_ad (1,1)
     ztmp_ad = ztmp_ad - a_ad (1,1)
     a_ad (1,1) = 0.0_JPRB

     scatt_aux_ad % ems_bnd (ichan) = scatt_aux_ad % ems_bnd (ichan) &
      & - ztmp_ad * scatt_aux % lambda (ichan,nlevels) / scatt_aux % h (ichan,nlevels) 
     scatt_aux_ad % lambda (ichan,nlevels) = scatt_aux_ad % lambda (ichan,nlevels) &
      & + ztmp_ad * (2.0_JPRB - scatt_aux % ems_bnd(ichan)) / scatt_aux % h (ichan,nlevels) 
     scatt_aux_ad % h (ichan,nlevels) = scatt_aux_ad % h (ichan,nlevels) &
      & - ztmp_ad * (2.0_JPRB - scatt_aux % ems_bnd (ichan)) &
      & * scatt_aux % lambda (ichan,nlevels) &
      & / scatt_aux % h (ichan,nlevels) / scatt_aux % h (ichan,nlevels) 
     ztmp_ad = 0.0_JPRB
     
     do ilayer = ndim - 2, 2, -2
        jlayer = nlevels - ilayer / 2 + 1
        klayer = jlayer - 1

        ilin =  ilayer
        icol = (ilayer - 1)

        ztmp = exp (scatt_aux % lambda (ichan,jlayer) * scatt_aux % dz (iprof,jlayer))

!* From upward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        bh_ad (ichan,jlayer) = bh_ad (ichan,jlayer) + b_ad (ilin+1)
        bh_ad (ichan,klayer) = bh_ad (ichan,klayer) - b_ad (ilin+1)
        b_ad  (ilin+1) = 0.0_JPRB

        lh_p_ad (ichan,klayer) = lh_p_ad (ichan,klayer) - a_ad (ilin+1,icol+3)
        a_ad (ilin+1,icol+3) = 0.0_JPRB

        lh_m_ad (ichan,klayer) = lh_m_ad (ichan,klayer) - a_ad (ilin+1,icol+2)
        a_ad (ilin+1,icol+2) = 0.0_JPRB

        lh_p_ad (ichan,jlayer) = lh_p_ad (ichan,jlayer) + a_ad (ilin+1,icol+1) / ztmp
        ztmp_ad = -1.0_JPRB * a_ad (ilin+1,icol+1) * lh_p (ichan,jlayer) / ztmp / ztmp
        a_ad (ilin+1,icol+1) = 0.0_JPRB

        lh_m_ad (ichan,jlayer) = lh_m_ad (ichan,jlayer) + a_ad (ilin+1,icol) * ztmp
        ztmp_ad = ztmp_ad + a_ad (ilin+1,icol) * lh_m (ichan,jlayer) 
        a_ad (ilin+1,icol  ) = 0.0_JPRB

!* From downward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        bh_ad (ichan,klayer) = bh_ad (ichan,klayer) + b_ad (ilin  )
        bh_ad (ichan,jlayer) = bh_ad (ichan,jlayer) - b_ad (ilin  )
        b_ad  (ilin  ) = 0.0_JPRB

        lh_m_ad (ichan,klayer) = lh_m_ad (ichan,klayer) - a_ad (ilin  ,icol+3)
        a_ad (ilin  ,icol+3) = 0.0_JPRB

        lh_p_ad (ichan,klayer) = lh_p_ad (ichan,klayer) - a_ad (ilin  ,icol+2)
        a_ad (ilin  ,icol+2) = 00._JPRB

        lh_m_ad (ichan,jlayer) = lh_m_ad (ichan,jlayer) + a_ad (ilin  ,icol+1) / ztmp
        ztmp_ad = ztmp_ad - a_ad (ilin  ,icol+1) * lh_m (ichan,jlayer) / ztmp / ztmp
        a_ad (ilin  ,icol+1) = 0.0_JPRB

        lh_p_ad (ichan,jlayer) = lh_p_ad (ichan,jlayer) + a_ad (ilin  ,icol) * ztmp
        ztmp_ad = ztmp_ad + a_ad (ilin  ,icol  ) * lh_p (ichan,jlayer) 
        a_ad (ilin  ,icol  ) = 0.0_JPRB

        scatt_aux_ad % lambda (ichan,jlayer) = scatt_aux_ad % lambda (ichan,jlayer) + &
         & ztmp_ad * ztmp * scatt_aux % dz     (iprof,jlayer)
        scatt_aux_ad % dz     (iprofad,jlayer) = scatt_aux_ad % dz (iprofad,jlayer) + &
         & ztmp_ad * ztmp * scatt_aux % lambda (ichan,jlayer)
        ztmp_ad = 0._JPRB
     enddo
    endif
  end do 

 do ilayer=1,nlevels
  do ichan = 1, nchannels
   iprof = lprofiles (ichan)
   if( scatt_aux % cfrac (iprof) > ccthres ) then 

     if (adk == adk_adjoint) then
       iprofad = iprof  
     else if (adk == adk_k) then
       iprofad = ichan  
     endif
     scatt_aux_ad % lambda (ichan,ilayer) = scatt_aux_ad % lambda (ichan,ilayer) &
      & - lh_m_ad (ichan,ilayer) / scatt_aux % h      (ichan,ilayer)
     scatt_aux_ad % h      (ichan,ilayer) = scatt_aux_ad % h      (ichan,ilayer) &
      & + lh_m_ad (ichan,ilayer) * scatt_aux % lambda (ichan,ilayer) &
      & / scatt_aux % h (ichan,ilayer) / scatt_aux % h (ichan,ilayer)
     lh_m_ad (ichan,ilayer) = 0.0_JPRB
     
     scatt_aux_ad % lambda (ichan,ilayer) = scatt_aux_ad % lambda (ichan,ilayer) &
      & + lh_p_ad (ichan,ilayer) / scatt_aux % h      (ichan,ilayer)
     scatt_aux_ad % h      (ichan,ilayer) = scatt_aux_ad % h      (ichan,ilayer) &
      & - lh_p_ad (ichan,ilayer) * scatt_aux % lambda (ichan,ilayer) &
      & / scatt_aux % h (ichan,ilayer) / scatt_aux % h (ichan,ilayer) 
     lh_p_ad (ichan,ilayer) = 0.0_JPRB
     
     scatt_aux_ad % b1 (iprofad,ilayer) = scatt_aux_ad % b1 (iprofad,ilayer) &
      & + bh_ad (ichan,ilayer) / scatt_aux % h  (ichan,ilayer)
     scatt_aux_ad % h  (ichan,ilayer)   = scatt_aux_ad % h  (ichan,ilayer)   &
      & - bh_ad (ichan,ilayer) * scatt_aux % b1 (iprof,ilayer) &
      & / scatt_aux % h (ichan,ilayer) / scatt_aux % h (ichan,ilayer)
     bh_ad   (ichan,ilayer) = 0.0_JPRB
   endif
  end do 
 end do 

!* Reset      
  dp_ad (:,:) = 0.0_JPRB
  dm_ad (:,:) = 0.0_JPRB

  deallocate (a   , b   , dx   , ta)
  deallocate (a_ad, b_ad, dx_ad)
  deallocate (ab, ipiv)

  if (lhook) call dr_hook('RTTOV_BOUNDARYCONDITIONS_AD',1,zhook_handle)

End subroutine rttov_boundaryconditions_ad
