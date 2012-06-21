!
Subroutine rttov_boundaryconditions_tl (&
     & nwp_levels,    &! in
     & nprofiles,     &! in
     & nfrequencies,  &! in
     & nchannels,     &! in
     & lprofiles,     &! in
     & scatt_aux,     &! in
     & scatt_aux_tl,  &! in
     & profiles ,     &! in
     & profiles_tl ,  &! in
     & ftop,          &! in
     & ftop_tl,       &! in
     & dp,            &! out
     & dp_tl,         &! out
     & dm,            &! out
     & dm_tl)           ! out 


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
  !  1.3       03/2004   Included polarimetry R Saunders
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
       & profile_Type         ,&
       & profile_scatt_aux 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


  Use parkind1, Only : jpim     ,jprb
  Implicit none

  !subroutine arguments:
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                   ! Number of levels
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                 ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                    ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)         ! Profiles indices
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux_tl                 ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_Type),       Intent(in)    :: profiles_tl(nprofiles)          ! Profiles on RTTOV levels
  Real(Kind=jprb),                     Intent(in),  dimension (nchannels)            :: ftop
  Real(Kind=jprb),                     Intent(in),  dimension (nchannels)            :: ftop_tl
  Real(Kind=jprb),                     Intent(out), dimension (nchannels,nwp_levels) :: dp, dm
  Real(Kind=jprb),                     Intent(out), dimension (nchannels,nwp_levels) :: dp_tl, dm_tl

  !local variables
  Real(Kind=jprb)   , dimension (nchannels,nwp_levels)     :: lh_p, lh_m, bh
  Real(Kind=jprb)   , dimension (nchannels,nwp_levels)     :: lh_p_tl, lh_m_tl, bh_tl
  Real(Kind=jprb)   , allocatable          :: a(:,:), b(:), dx(:)
  Real(Kind=jprb)   , allocatable          :: a_tl(:,:), b_tl(:), dx_tl(:)
  Real(Kind=jprb)   , allocatable                          :: ab(:,:), ipiv(:)   ! Lapack related
  Real(Kind=jprb)        :: ztmp, ztmp_tl
  Integer(Kind=jpim)     :: kl, ku, ldab, info, nrhs                             ! Lapack related 
  Character*1 :: trans                                                ! Lapack related
  Integer(Kind=jpim)     :: ilayer, jlayer, klayer, ilin, icol
  Integer(Kind=jpim)     :: dim, ipf, j, jj, ii, mcly
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !external Lapack functions
  external DGBTRF, DGBTRS

  !- End of header --------------------------------------------------------

  !# init Lapack related variables
IF (LHOOK) CALL DR_HOOK('RTTOV_BOUNDARYCONDITIONS_TL',0,ZHOOK_HANDLE)
  kl    = 2
  ku    = 2
  ldab  = 2 * kl + ku + 1
  trans = 'N'
  nrhs  = 1

  !# reset      
  dp_tl(:,:) = 0.0_JPRB
  dm_tl(:,:) = 0.0_JPRB
  dp(:,:) = 0.0_JPRB
  dm(:,:) = 0.0_JPRB

  do j = 1, nfrequencies
     ipf = lprofiles(j)
       bh_tl(j,:) = scatt_aux_tl % b1(ipf,:) / scatt_aux % h(j,:) - &
       & scatt_aux % b1(ipf,:) * scatt_aux_tl % h(j,:) &
       & / scatt_aux % h(j,:) / scatt_aux % h(j,:) 
     bh   (j,:) = scatt_aux % b1(ipf,:) / scatt_aux % h(j,:)
  end do

  do j = 1, nfrequencies
     lh_p_tl (j,:) = scatt_aux_tl % lambda(j,:) / scatt_aux % h(j,:) - &
       & scatt_aux % lambda(j,:)&
       & * scatt_aux_tl % h(j,:) / scatt_aux % h(j,:) / scatt_aux % h(j,:) 
     lh_p (j,:) = (1.0_JPRB + scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     lh_m_tl (j,:) = - lh_p_tl (j,:)
     lh_m (j,:) = (1.0_JPRB - scatt_aux % lambda(j,:) / scatt_aux % h(j,:))
  end do

  !# coeffs. from boundary conditions at layer interfaces (downward = I+dI/hdz, upward I-dI/hdz)
  loop : do j = 1, nchannels

     ipf  = lprofiles(j)
     mcly = scatt_aux % mclayer(j)
     dim  = 2 * (nwp_levels - mcly + 1)

     allocate(a_tl (dim,dim))
     allocate(b_tl (dim    ))
     allocate(dx_tl(dim    ))
     allocate(a (dim,dim))
     allocate(b (dim    ))
     allocate(dx(dim    ))

     a_tl (:,:) = 0.0_JPRB
     b_tl (:  ) = 0.0_JPRB
     a (:,:) = 0.0_JPRB
     b (:  ) = 0.0_JPRB

     do ilayer = 2, dim - 2, 2

        jlayer = nwp_levels - ilayer / 2 + 1
        klayer = jlayer - 1

        ilin =  ilayer
        icol = (ilayer - 1)

        ztmp = exp (scatt_aux % lambda (j,jlayer) * scatt_aux % dz (ipf,jlayer))
        ztmp_tl = (scatt_aux_tl % lambda (j,jlayer) * scatt_aux % dz (ipf,jlayer) + &
                   & scatt_aux % lambda (j,jlayer) * scatt_aux_tl % dz (ipf,jlayer)) * ztmp 

        !# from downward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a_tl(ilin  ,icol) = lh_p_tl(j,jlayer) * ztmp + lh_p (j,jlayer) * ztmp_tl
        a (ilin  ,icol  ) = lh_p (j,jlayer) * ztmp

        a_tl(ilin,icol+1) = lh_m_tl(j,jlayer) / ztmp - lh_m (j,jlayer) * ztmp_tl / ztmp / ztmp
        a (ilin  ,icol+1) = lh_m (j,jlayer) / ztmp

        a_tl(ilin,icol+2) = -1.0_JPRB * lh_p_tl (j,klayer) 
        a (ilin  ,icol+2) = -1.0_JPRB * lh_p (j,klayer) 

        a_tl(ilin,icol+3) = -1.0_JPRB * lh_m_tl (j,klayer) 
        a (ilin  ,icol+3) = -1.0_JPRB * lh_m (j,klayer) 

        b_tl (ilin  ) = bh_tl (j,klayer) - bh_tl (j,jlayer)
        b (ilin  ) = bh (j,klayer) - bh (j,jlayer)

        !# from upward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a_tl(ilin+1,icol) = lh_m_tl (j,jlayer) * ztmp + lh_m (j,jlayer) * ztmp_tl
        a (ilin+1,icol  ) = lh_m (j,jlayer) * ztmp

        a_tl(ilin+1,icol+1) = lh_p_tl(j,jlayer) / ztmp - lh_p (j,jlayer) * ztmp_tl / ztmp / ztmp
        a (ilin+1,icol+1) =   lh_p (j,jlayer) / ztmp

        a_tl(ilin+1,icol+2) = -1.0_JPRB * lh_m_tl (j,klayer) 
        a (ilin+1,icol+2) = -1.0_JPRB * lh_m (j,klayer) 

        a_tl(ilin+1,icol+3) = -1.0_JPRB * lh_p_tl (j,klayer) 
        a (ilin+1,icol+3) = -1.0_JPRB * lh_p (j,klayer) 

        b_tl (ilin+1) = bh_tl (j,jlayer) - bh_tl (j,klayer)
        b (ilin+1) = bh (j,jlayer) - bh (j,klayer)
     end do

     !# coeffs. from boundary conditions at bottom of the atmosphere with r_sfc=1-e_sfc
     ztmp = (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux % lambda (j,nwp_levels) / scatt_aux % h (j,nwp_levels)
     ztmp_tl = - scatt_aux_tl % ems_bnd(j) * scatt_aux % lambda (j,nwp_levels) / scatt_aux % h (j,nwp_levels) &
          & + (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux_tl % lambda (j,nwp_levels) / scatt_aux % h (j,nwp_levels) &
          & - (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux % lambda (j,nwp_levels) * scatt_aux_tl % h (j,nwp_levels) &
                & / scatt_aux % h (j,nwp_levels) / scatt_aux % h (j,nwp_levels) 

     a_tl (1,1) = scatt_aux_tl % ems_bnd(j) - ztmp_tl
     a (1,1) = scatt_aux % ems_bnd(j) - ztmp

     a_tl (1,2) = scatt_aux_tl % ems_bnd(j) + ztmp_tl
     a (1,2) = scatt_aux % ems_bnd(j) + ztmp

     b_tl(1) = scatt_aux_tl % ems_bnd(j) * (profiles(ipf) % skin % t - scatt_aux % b0 (ipf,nwp_levels)) + &
               & scatt_aux % ems_bnd(j) * (profiles_tl(ipf) % skin % t - scatt_aux_tl % b0 (ipf,nwp_levels)) - &
               & scatt_aux_tl % ems_bnd(j) * bh (j,nwp_levels) + &
               & (2.0_JPRB - scatt_aux % ems_bnd(j)) * bh_tl (j,nwp_levels) 
     b (1)   = scatt_aux % ems_bnd(j) * (profiles(ipf) % skin % t - scatt_aux % b0 (ipf,nwp_levels)) + &
               & (2.0_JPRB - scatt_aux % ems_bnd(j)) * bh (j,nwp_levels)  

     !# coeffs. from boundary conditions at top of the atmosphere 
     ztmp = exp(scatt_aux % lambda (j,mcly) * scatt_aux % dz (ipf,mcly))
     ztmp_tl = 0._JPRB
     ztmp_tl = (scatt_aux_tl % lambda (j,mcly) * scatt_aux % dz (ipf,mcly) + &
                & scatt_aux % lambda (j,mcly) * scatt_aux_tl % dz (ipf,mcly)) * ztmp 

     a_tl (dim,dim-1) = lh_p_tl (j,mcly) * ztmp + lh_p (j,mcly) * ztmp_tl
     a (dim,dim-1) = lh_p (j,mcly) * ztmp

     a_tl(dim,dim) = lh_m_tl (j,mcly) / ztmp - lh_m (j,mcly) * ztmp_tl / ztmp / ztmp
     a (dim,dim  ) = lh_m (j,mcly) / ztmp

     b_tl (dim) = ftop_tl(j) - scatt_aux_tl % bn (ipf,mcly) - bh_tl (j,mcly)
     b (dim) = ftop(j) - scatt_aux % bn (ipf,mcly) - bh (j,mcly)

     !
     !# solve equations A * DX = B
     !

     !# set ab matrix for Lapack
     allocate(ab  (ldab,dim))
     allocate(ipiv(dim     ))
!Direct
     ab(:,:) = 0._JPRB
     do jj = 1, dim
        do ii = max(1,jj-ku), min(dim,jj+kl)
           ab(kl+ku+ii-jj+1,jj) = a(ii,jj)
        end do
     end do

     !# compute an LU factorization of AB
     Call dgbtrf(dim, dim, kl, ku, ab, ldab, ipiv, info)
     if (info .ne. 0) write(*,*) ' dgbtrf pb: ', info

     !# solve a system of linear equations A * DX = B
     dx(:) = b(:)
     Call dgbtrs(trans, dim, kl, ku, nrhs, ab, ldab, ipiv, dx, dim, info)
     if (info .ne. 0) write(*,*) ' dgbtrs pb: ', info
!
!TL
     !# solve a system of linear equations A * DX = B
     dx_tl(:) = b_tl(:) - matmul(a_tl, dx)
     Call dgbtrs(trans, dim, kl, ku, nrhs, ab, ldab, ipiv, dx_tl, dim, info)
     if (info .ne. 0) write(*,*) ' dgbtrs pb: ', info
!

     deallocate(ab, ipiv)

     !# decompose D+ and D-
     do ilayer = 2, dim, 2
        jlayer = nwp_levels - ilayer / 2 +1
        dp_tl (j,jlayer) = dx_tl (ilayer-1)
        dp (j,jlayer) = dx (ilayer-1)
        dm_tl (j,jlayer) = dx_tl (ilayer  )
        dm (j,jlayer) = dx (ilayer  )
     end do

     deallocate( a, b, dx )
     deallocate( a_tl, b_tl, dx_tl )
  end do loop
IF (LHOOK) CALL DR_HOOK('RTTOV_BOUNDARYCONDITIONS_TL',1,ZHOOK_HANDLE)

End subroutine rttov_boundaryconditions_tl
