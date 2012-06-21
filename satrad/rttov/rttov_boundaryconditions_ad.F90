!
Subroutine rttov_boundaryconditions_ad (&
     & nwp_levels,    &! in
     & nprofiles,     &! in
     & nfrequencies,  &! in
     & nchannels,     &! in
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
     & dm_ad)           ! inout 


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
  !  1.2       03/2004   R Saunders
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
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(inout)    :: scatt_aux_ad                 ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_Type),       Intent(in)       :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_Type),       Intent(inout)    :: profiles_ad(nprofiles)          ! Profiles on RTTOV levels
  Real(Kind=jprb),                     Intent(in),  dimension (nchannels)            :: ftop
  Real(Kind=jprb),                     Intent(inout),  dimension (nchannels)         :: ftop_ad
  Real(Kind=jprb),                     Intent(out), dimension (nchannels,nwp_levels) :: dp, dm
  Real(Kind=jprb),                     Intent(inout), dimension (nchannels,nwp_levels) :: dp_ad, dm_ad

  !local variables
  Real(Kind=jprb)   , dimension (nchannels,nwp_levels)     :: lh_p, lh_m, bh
  Real(Kind=jprb)   , dimension (nchannels,nwp_levels)     :: lh_p_ad, lh_m_ad, bh_ad
  Real(Kind=jprb)   , allocatable          :: a(:,:), ta(:,:), b(:), dx(:)
  Real(Kind=jprb)   , allocatable          :: a_ad(:,:), b_ad(:), dx_ad(:)
  Real(Kind=jprb)   , allocatable                          :: ab(:,:), ipiv(:)   ! Lapack related
  Real(Kind=jprb)        :: ztmp, ztmp_ad
  Integer(Kind=jpim)     :: kl, ku, ldab, info, nrhs                             ! Lapack related 
  Character*1 :: trans                                                ! Lapack related
  Integer(Kind=jpim)     :: ilayer, jlayer, klayer, ilin, icol
  Integer(Kind=jpim)     :: dim, ipf, j, jj, ii, mcly
REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !external Lapack functions
  external DGBTRF, DGBTRS

  !- End of header --------------------------------------------------------

  !# init Lapack related variables
IF (LHOOK) CALL DR_HOOK('RTTOV_BOUNDARYCONDITIONS_AD',0,ZHOOK_HANDLE)
  kl    = 2
  ku    = 2
  ldab  = 2 * kl + ku + 1
  trans = 'N'
  nrhs  = 1

  !# init lical AD variables
  lh_p_ad = 0.0_JPRB
  lh_m_ad = 0.0_JPRB
  bh_ad   = 0.0_JPRB

  !# reset      
  dp(:,:) = 0.0_JPRB
  dm(:,:) = 0.0_JPRB

  do j = 1, nfrequencies
     ipf = lprofiles(j)
     bh   (j,:) = scatt_aux % b1(ipf,:) / scatt_aux % h(j,:)
  end do

  do j = 1, nchannels
     lh_p (j,:) = (1.0_JPRB + scatt_aux % lambda(j,:) / scatt_aux % h(j,:)) 
     lh_m (j,:) = (1.0_JPRB - scatt_aux % lambda(j,:) / scatt_aux % h(j,:))
  end do

  !# coeffs. from boundary conditions at layer interfaces (downward = I+dI/hdz, upward I-dI/hdz)
  loop : do j = 1, nfrequencies

     ipf  = lprofiles(j)
     mcly = scatt_aux % mclayer(j)
     dim  = 2 * (nwp_levels - mcly + 1)

     allocate(a (dim,dim))
     allocate(ta (dim,dim))
     allocate(b (dim    ))
     allocate(dx(dim    ))

     a (:,:) = 0.0_JPRB
     b (:  ) = 0.0_JPRB

     do ilayer = 2, dim - 2, 2

        jlayer = nwp_levels - ilayer / 2 + 1
        klayer = jlayer - 1

        ilin =  ilayer
        icol = (ilayer - 1)

        ztmp = exp (scatt_aux % lambda (j,jlayer) * scatt_aux % dz (ipf,jlayer))

        !# from downward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a (ilin  ,icol  ) = lh_p (j,jlayer) * ztmp
        a (ilin  ,icol+1) = lh_m (j,jlayer) / ztmp
        a (ilin  ,icol+2) = -1.0_JPRB * lh_p (j,klayer) 
        a (ilin  ,icol+3) = -1.0_JPRB * lh_m (j,klayer) 
        b (ilin  ) = bh (j,klayer) - bh (j,jlayer)

        !# from upward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        a (ilin+1,icol  ) = lh_m (j,jlayer) * ztmp
        a (ilin+1,icol+1) =   lh_p (j,jlayer) / ztmp
        a (ilin+1,icol+2) = -1.0_JPRB * lh_m (j,klayer) 
        a (ilin+1,icol+3) = -1.0_JPRB * lh_p (j,klayer) 
        b (ilin+1) = bh (j,jlayer) - bh (j,klayer)

     end do

     !# coeffs. from boundary conditions at bottom of the atmosphere with r_sfc=1-e_sfc
     ztmp = (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux % lambda (j,nwp_levels) / scatt_aux % h (j,nwp_levels)

     a (1,1) = scatt_aux % ems_bnd(j) - ztmp

     a (1,2) = scatt_aux % ems_bnd(j) + ztmp

     b (1)   = scatt_aux % ems_bnd(j) * (profiles(ipf) % skin % t - scatt_aux % b0 (ipf,nwp_levels)) + &
               & (2.0_JPRB - scatt_aux % ems_bnd(j)) * bh (j,nwp_levels)  

     !# coeffs. from boundary conditions at top of the atmosphere 
     ztmp = exp(scatt_aux % lambda (j,mcly) * scatt_aux % dz (ipf,mcly))

     a (dim,dim-1) = lh_p (j,mcly) * ztmp
     a (dim,dim  ) = lh_m (j,mcly) / ztmp
     b (dim) = ftop(j) - scatt_aux % bn (ipf,mcly) - bh (j,mcly)

     !# solve equations A * DX = B
     !

     !# set ab matrix for Lapack
     allocate(ab  (ldab,dim))
     allocate(ipiv(dim     ))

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

     !# decompose D+ and D-
     do ilayer = 2, dim, 2
        jlayer = nwp_levels - ilayer / 2 +1
        dp (j,jlayer) = dx (ilayer-1)
        dm (j,jlayer) = dx (ilayer  )
     end do

     !#
     !# Adjoint computations
     !#

     allocate(dx_ad(dim    ))
     dx_ad   = 0.0_JPRB
     allocate(a_ad (dim,dim))
     a_ad    = 0.0_JPRB
     allocate(b_ad (dim    ))
     b_ad    = 0.0_JPRB

     !# decompose D+ and D-
     do ilayer = 2, dim, 2
        jlayer = nwp_levels - ilayer / 2 +1
        dx_ad (ilayer   ) = dx_ad (ilayer  ) + dm_ad (j,jlayer)
        dx_ad (ilayer -1) = dx_ad (ilayer-1) + dp_ad (j,jlayer)
        dm_ad (j,jlayer) = 0._JPRB
        dp_ad (j,jlayer) = 0._JPRB
     end do

     !# solve a system of linear equations A * DX = B
     ta(1:dim,1:dim) = transpose( a(1:dim,1:dim) )
     ab(:,:) = 0._JPRB
     do jj = 1, dim
        do ii = max(1,jj-ku), min(dim,jj+kl)
           ab(kl+ku+ii-jj+1,jj) = ta(ii,jj)
        end do
     end do

     !# compute an LU factorization of AB
     Call dgbtrf(dim, dim, kl, ku, ab, ldab, ipiv, info)
     if (info .ne. 0) write(*,*) ' dgbtrf pb: ', info

     b_ad(:) = dx_ad(:) 
     Call dgbtrs(trans, dim, kl, ku, nrhs, ab, ldab, ipiv, b_ad, dim, info)
     if (info .ne. 0) write(*,*) ' dgbtrs pb: ', info
!
     deallocate(ab, ipiv)

     do ilayer = 1, dim
       do jlayer = 1, dim
         a_ad(ilayer,jlayer) = -b_ad(ilayer) * dx(jlayer)
       enddo
     enddo

     !# coeffs. from boundary conditions at top of the atmosphere 
     ftop_ad(j) = ftop_ad(j) + b_ad(dim)
     scatt_aux_ad % bn (ipf,mcly) = scatt_aux_ad % bn (ipf,mcly) - b_ad(dim)
     bh_ad(j,mcly) = bh_ad(j,mcly) - b_ad(dim)
     b_ad(dim) = 0._JPRB

     ztmp_ad = - a_ad(dim,dim  ) * lh_m (j,mcly) / ztmp / ztmp
     lh_m_ad(j,mcly) = lh_m_ad(j,mcly) + a_ad (dim,dim) / ztmp
     a_ad(dim,dim  ) = 0._JPRB

     ztmp_ad = ztmp_ad + a_ad(dim,dim-1  ) * lh_p (j,mcly) 
     lh_p_ad(j,mcly) = lh_p_ad(j,mcly) + a_ad (dim,dim-1 ) * ztmp
     a_ad (dim,dim-1 ) = 0._JPRB

     scatt_aux_ad % lambda (j,mcly) = scatt_aux_ad % lambda (j,mcly) + ztmp_ad * scatt_aux % dz (ipf,mcly) * ztmp
     scatt_aux_ad % dz   (ipf,mcly) = scatt_aux_ad % dz   (ipf,mcly) + ztmp_ad * scatt_aux % lambda (j,mcly) * ztmp
     ztmp_ad = 0._JPRB

     !# coeffs. from boundary conditions at bottom of the atmosphere with r_sfc=1-e_sfc
     scatt_aux_ad % ems_bnd(j) = scatt_aux_ad % ems_bnd(j)+b_ad(1)*(profiles(ipf) % skin % t-scatt_aux % b0 (ipf,nwp_levels)) &
                                                           & - b_ad(1) * bh (j,nwp_levels) 
     profiles_ad(ipf) % skin % t = profiles_ad(ipf) % skin % t + b_ad(1) * scatt_aux % ems_bnd(j)
     scatt_aux_ad % b0 (ipf,nwp_levels) = scatt_aux_ad % b0 (ipf,nwp_levels) - b_ad(1) * scatt_aux % ems_bnd(j)
     bh_ad (j,nwp_levels) = bh_ad (j,nwp_levels) + b_ad(1) * (2.0_JPRB - scatt_aux % ems_bnd(j))
     b_ad(1) = 0._JPRB

     ztmp = (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux % lambda (j,nwp_levels) / scatt_aux % h (j,nwp_levels)

     scatt_aux_ad % ems_bnd(j) = scatt_aux_ad % ems_bnd(j) + a_ad(1,2)
     ztmp_ad = a_ad(1,2)
     a_ad(1,2) = 0._JPRB

     scatt_aux_ad % ems_bnd(j) = scatt_aux_ad % ems_bnd(j) + a_ad(1,1)
     ztmp_ad = ztmp_ad - a_ad(1,1)
     a_ad(1,1) = 0._JPRB

     scatt_aux_ad % ems_bnd(j) = scatt_aux_ad % ems_bnd(j) - ztmp_ad *scatt_aux % lambda (j,nwp_levels) / &
     & scatt_aux % h (j,nwp_levels) 
     scatt_aux_ad % lambda (j,nwp_levels) = scatt_aux_ad % lambda(j,nwp_levels) + ztmp_ad * &
     & (2.0_JPRB - scatt_aux % ems_bnd(j)) / scatt_aux % h (j,nwp_levels) 
     scatt_aux_ad % h (j,nwp_levels) = scatt_aux_ad % h (j,nwp_levels) &
          & - ztmp_ad * (2.0_JPRB - scatt_aux % ems_bnd(j)) * scatt_aux % lambda (j,nwp_levels) &
                    & / scatt_aux % h (j,nwp_levels) / scatt_aux % h (j,nwp_levels) 
     ztmp_ad = 0._JPRB
     
     do ilayer = dim - 2, 2, -2

        jlayer = nwp_levels - ilayer / 2 + 1
        klayer = jlayer - 1

        ilin =  ilayer
        icol = (ilayer - 1)

        ztmp = exp (scatt_aux % lambda (j,jlayer) * scatt_aux % dz (ipf,jlayer))

        !# from upward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        bh_ad (j,jlayer) = bh_ad (j,jlayer) + b_ad (ilin+1)
        bh_ad (j,klayer) = bh_ad (j,klayer) - b_ad (ilin+1)
        b_ad (ilin+1) = 0._JPRB

        lh_p_ad (j,klayer) = lh_p_ad (j,klayer) - a_ad (ilin+1,icol+3)
        a_ad (ilin+1,icol+3) = 0._JPRB

        lh_m_ad (j,klayer) = lh_m_ad (j,klayer) - a_ad (ilin+1,icol+2)
        a_ad (ilin+1,icol+2) = 0._JPRB

        lh_p_ad(j,jlayer) = lh_p_ad(j,jlayer) + a_ad (ilin+1,icol+1) / ztmp
        ztmp_ad = - a_ad (ilin+1,icol+1) * lh_p (j,jlayer) / ztmp / ztmp
        a_ad (ilin+1,icol+1) = 0._JPRB

        lh_m_ad(j,jlayer) = lh_m_ad(j,jlayer) + a_ad (ilin+1,icol) * ztmp
        ztmp_ad = ztmp_ad + a_ad (ilin+1,icol) * lh_m(j,jlayer) 
        a_ad (ilin+1,icol) = 0._JPRB

        !# from downward fluxes at i-th interface (@ level=dz for jlayer == level=0 for klayer)
        bh_ad (j,klayer) = bh_ad (j,klayer) + b_ad(ilin  )
        bh_ad (j,jlayer) = bh_ad (j,jlayer) - b_ad(ilin  )
        b_ad(ilin  ) = 0._JPRB

        lh_m_ad (j,klayer) = lh_m_ad (j,klayer) - a_ad (ilin  ,icol+3)
        a_ad (ilin  ,icol+3) = 0._JPRB

        lh_p_ad (j,klayer) = lh_p_ad (j,klayer) - a_ad (ilin  ,icol+2)
        a_ad (ilin  ,icol+2) = 0._JPRB

        lh_m_ad (j,jlayer) = lh_m_ad (j,jlayer) + a_ad (ilin  ,icol+1) / ztmp
        ztmp_ad = ztmp_ad - a_ad (ilin  ,icol+1) * lh_m (j,jlayer) / ztmp / ztmp
        a_ad (ilin  ,icol+1) = 0._JPRB

        lh_p_ad (j,jlayer) = lh_p_ad (j,jlayer) + a_ad (ilin  ,icol) * ztmp
        ztmp_ad = ztmp_ad + a_ad (ilin  ,icol) * lh_p (j,jlayer) 
        a_ad (ilin  ,icol) = 0._JPRB

        scatt_aux_ad % lambda (j,jlayer) = scatt_aux_ad % lambda (j,jlayer) + ztmp_ad * ztmp * scatt_aux % dz (ipf,jlayer)
        scatt_aux_ad % dz (ipf,jlayer)   = scatt_aux_ad % dz (ipf,jlayer)   + ztmp_ad * ztmp * scatt_aux % lambda (j,jlayer)
        ztmp_ad = 0._JPRB

     enddo

     deallocate( a, ta, b, dx )
     deallocate( a_ad, b_ad, dx_ad )
  end do loop

  do j = 1, nchannels
     scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) - lh_m_ad (j,:) / scatt_aux % h(j,:)
     scatt_aux_ad % h(j,:) =scatt_aux_ad % h(j,:)+ lh_m_ad(j,:)*scatt_aux % lambda(j,:)/scatt_aux % h(j,:)/scatt_aux % h(j,:)
     lh_m_ad (j,:) = 0._JPRB
     
     scatt_aux_ad % lambda(j,:) = scatt_aux_ad % lambda(j,:) + lh_p_ad (j,:) / scatt_aux % h(j,:)
     scatt_aux_ad % h(j,:)      = scatt_aux_ad % h(j,:) - lh_p_ad(j,:) * scatt_aux % lambda(j,:)/&
     & scatt_aux % h(j,:)/scatt_aux % h(j,:) 
     lh_p_ad (j,:) = 0._JPRB
  end do

  do j = 1, nfrequencies
     ipf = lprofiles(j)
     scatt_aux_ad % b1(ipf,:) = scatt_aux_ad % b1(ipf,:) + bh_ad (j,:) / scatt_aux % h(j,:)
     scatt_aux_ad % h(j,:) = scatt_aux_ad % h(j,:)- bh_ad (j,:) *scatt_aux % b1(ipf,:)/scatt_aux % h(j,:)/scatt_aux % h(j,:)
     bh_ad   (j,:) = 0._JPRB
  end do

  !# reset      
  dp_ad(:,:) = 0.0_JPRB
  dm_ad(:,:) = 0.0_JPRB
IF (LHOOK) CALL DR_HOOK('RTTOV_BOUNDARYCONDITIONS_AD',1,ZHOOK_HANDLE)

End subroutine rttov_boundaryconditions_ad
