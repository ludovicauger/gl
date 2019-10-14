! Description:
!> @file
!!   TL of cloud stream (column) computation for visible/IR scattering simulations
!
!> @brief
!!   TL of cloud stream (column) computation for visible/IR scattering simulations
!!
!!
!! @param[in]     opts_rt_ir          visible/IR-specific options structure
!! @param[in]     profiles            input atmospheric profiles and surface variables
!! @param[in]     profiles_tl         atmospheric profile perturbations
!! @param[in]     profiles_int        input atmospheric profiles converted to RTTOV internal units
!! @param[in,out] ircld               cloud column data
!! @param[in,out] ircld_tl            cloud column perturbations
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
!    Copyright 2015, EUMETSAT, All Rights Reserved.
!
SUBROUTINE rttov_cldstr_tl( &
              opts_rt_ir,   &
              profiles,     &
              profiles_tl,  &
              profiles_int, &
              ircld,        &
              ircld_tl)

  USE rttov_types, ONLY : rttov_profile, rttov_ircld, rttov_opts_rt_ir
!INTF_OFF
  USE yomhook, ONLY : LHOOK, DR_HOOK
  USE parkind1, ONLY : jpim, jprb
  USE rttov_const, ONLY : cldstr_low_cloud_top
!INTF_ON
  IMPLICIT NONE

  TYPE(rttov_opts_rt_ir), INTENT(IN)    :: opts_rt_ir
  TYPE(rttov_profile),    INTENT(IN)    :: profiles(:)
  TYPE(rttov_profile),    INTENT(IN)    :: profiles_tl(SIZE(profiles))
  TYPE(rttov_profile),    INTENT(IN)    :: profiles_int(SIZE(profiles))
  TYPE(rttov_ircld),      INTENT(INOUT) :: ircld
  TYPE(rttov_ircld),      INTENT(INOUT) :: ircld_tl
!INTF_END

  INTEGER(KIND=jpim) :: i, j, istr, ijstr, ilay
  INTEGER(KIND=jpim) :: nprofiles
  INTEGER(KIND=jpim) :: ibdy_layer(1), imax_cfrac(1)
  REAL   (KIND=jprb) :: cfrac_max, cloud_tot(profiles(1)%nlayers)
  REAL   (KIND=jprb) :: cfrac_max_tl 
  REAL   (KIND=jprb) :: ntot(profiles(1)%nlevels)
  REAL   (KIND=jprb) :: ZHOOK_HANDLE
!-----End of header-------------------------------------------------------------
!      ircld_tl(:)%XSTRCLR=0._jprb
!---------Compute number of streams and cloud distribution in each stream-------
  IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_TL', 0_jpim, ZHOOK_HANDLE)
  nprofiles = SIZE(profiles)

  IF (opts_rt_ir%cldstr_simple) THEN

    ! A simpler, faster, but quite approximate "Cmax" single-stream approach. 
    ! Main benefit is that it is much more memory efficient. Intended mainly
    ! for mid- and upper-tropospheric channels.
    DO J = 1, NPROFILES

      ! Find maximum cloud fraction and cloud amount above the boundary layer
      ! NB pressure is on levels, cloud in layers, so p(1:nlevels-1) is the top of the layer
      ibdy_layer = MINLOC(ABS(profiles(j)%p(1:profiles(j)%nlevels-1) - cldstr_low_cloud_top))
      imax_cfrac = MAXLOC(profiles(j)%cfrac(1:ibdy_layer(1)))
      cfrac_max  = profiles(j)%cfrac(imax_cfrac(1))
      cfrac_max_tl = profiles_tl(j)%cfrac(imax_cfrac(1))
      cloud_tot(:) = SUM(profiles_int(j)%cloud(:,:), DIM=1)

      ! Ignoring trivial amounts of cloud and precip
      IF (ANY(cloud_tot(1:ibdy_layer(1)) > 1E-6_jprb) .AND. cfrac_max > 1E-3) THEN

        ! Cloudy stream required
        ircld_tl%XSTR(1, J)     = 0._jprb
        ircld_tl%XSTR(2, J)     = cfrac_max_tl
        ircld_tl%XSTRCLR(J)     = -1._jprb*cfrac_max_tl

      ELSE

        ! Pure clear-sky
        ircld_tl%XSTR(1:2, J)   = 0._jprb
        ircld_tl%XSTRCLR(J)     = 0._jprb

      ENDIF

    ENDDO

  ELSE

    DO J = 1, NPROFILES
      ircld_tl%CLDCFR(:, j)  = 0._jprb
      ircld_tl%XSTRMIN(:, j) = 0._jprb
      ircld_tl%XSTRMAX(:, j) = 0._jprb
      ircld_tl%XSTR(:, j) = 0._jprb ! important when there is no cloud, as it would be undefined otherwise
      ntot = 0._jprb
      DO ilay = 1, profiles(1)%nlayers
        IF (profiles(j)%cfrac(ilay) > 0.) THEN
          ircld_tl%cldcfr(ilay, J) = profiles_tl(j)%cfrac(ilay)
        ENDIF
      ENDDO
      ircld%ICOUNT(J) = 0_jpim
  !---------Compute the cumulative cloud coverage usin the maximum-random---------
  !         overlap assumption
      NTOT(1)         =  - ircld_tl%CLDCFR(1, J)
      DO ILAY = 2, profiles(1)%nlayers
        IF ((ircld%CLDCFR(ILAY - 1, J) > ircld%CLDCFR(ILAY, J))) THEN
          ircld_tl%MAXCOV(ILAY, J) =  - ircld_tl%CLDCFR(ILAY - 1, J)
        ELSE IF ((ircld%CLDCFR(ILAY - 1, J) < ircld%CLDCFR(ILAY, J))) THEN
          ircld_tl%MAXCOV(ILAY, J) =  - ircld_tl%CLDCFR(ILAY, J)
        ELSE IF ((ircld%CLDCFR(ILAY - 1, J) == ircld%CLDCFR(ILAY, J))) THEN
          ircld_tl%MAXCOV(ILAY, J) =  - ircld_tl%CLDCFR(ILAY, J)
        ENDIF
        IF (ircld%NTOTREF(ILAY - 1, J) == 0._jprb .AND. (1. - ircld%CLDCFR(ILAY - 1, J)) == 0._jprb) THEN
          NTOT(ILAY) = ircld_tl%MAXCOV(ILAY, J)
        ELSE
          NTOT(ILAY) = NTOT(ILAY - 1) * ircld%MAXCOV(ILAY, J) / (1._jprb - ircld%CLDCFR(ILAY - 1, J)) +      &
            & ircld_tl%CLDCFR(ILAY - 1, J) * ircld%NTOTREF(ILAY - 1, J) * ircld%MAXCOV(ILAY, J) /            &
            & (1._jprb - ircld%CLDCFR(ILAY - 1, J)) ** 2 +                                                   &
            & ircld_tl%MAXCOV(ILAY, J) * ircld%NTOTREF(ILAY - 1, J) / (1._jprb - ircld%CLDCFR(ILAY - 1, J))
        ENDIF
      ENDDO
      DO ILAY = 1, profiles(1)%nlayers
        IF (ircld%CLDCFR(ILAY, J) /= 0._jprb) THEN
          NTOT(ILAY)   =  - NTOT(ILAY)
        ELSE
          NTOT(ILAY)   = 0._jprb
        ENDIF
      ENDDO
  !---------Determine the limits of each stream----------------------------------
      ircld%ICOUNT(J) = 1_jpim
      DO ILAY = 1, profiles(1)%nlayers
        ircld_tl%XSTRMAX(ILAY, J) = NTOT(ILAY)
        ircld_tl%XSTRMIN(ILAY, J) = NTOT(ILAY) - ircld_tl%CLDCFR(ILAY, J)
        IF (ircld%XSTRMINREF(ILAY, J) < 0._JPRB) ircld_tl%XSTRMIN(ILAY, J) = 0._JPRB
        IF (ircld%XSTRMAX(ILAY, J) /= 0._JPRB) THEN
          ircld_tl%XSTR(ircld%ICOUNT(J), J) = ircld_tl%XSTRMIN(ILAY, J)
          ircld%ICOUNT(J)                   = ircld%ICOUNT(J) + 1
          ircld_tl%XSTR(ircld%ICOUNT(J), J) = ircld_tl%XSTRMAX(ILAY, J)
          ircld%ICOUNT(J)                   = ircld%ICOUNT(J) + 1
        ENDIF
      ENDDO
  !---------Re-arrange the limits of each stream in ascending order---------------
      LOOP1 : DO ISTR = 2, ircld%ICOUNT(J) - 1
        ircld%A(ISTR, J)    = ircld%XSTRREF(ISTR, J)
        ircld_tl%A(ISTR, J) = ircld_tl%XSTR(ISTR, J)
        DO I = ISTR - 1, 1,  - 1
          IF (ircld%XSTRREF(I, J) <= ircld%A(ISTR, J)) THEN
            ircld%XSTRREF(I + 1, J) = ircld%A(ISTR, J)
            ircld_tl%XSTR(I + 1, J) = ircld_tl%A(ISTR, J)
            CYCLE LOOP1
          ELSE
            ircld%XSTRREF(I + 1, J) = ircld%XSTRREF(I, J)
            ircld_tl%XSTR(I + 1, J) = ircld_tl%XSTR(I, J)
          ENDIF
        ENDDO
        I = 0
        ircld%XSTRREF(I + 1, J) = ircld%A(ISTR, J)
        ircld_tl%XSTR(I + 1, J) = ircld_tl%A(ISTR, J)
      ENDDO LOOP1
      OUTER : DO I = 1, ircld%ILOOP(j)
        INNER : DO ISTR = 1, ircld%ILOOPIN(I, j)
          IF (ircld%XSTRREF2(I, ISTR, j) == ircld%XSTRREF2(I, ISTR + 1, j)) THEN
            IF (ircld%XSTRREF2(I, ISTR, j) /= 1._jprb) THEN
              ircld%ICOUNT1REF(I, j) = ircld%ICOUNT1REF(I, j) - 1
              DO IJSTR = ISTR, ircld%ICOUNT1REF(I, j)
                ircld_tl%XSTR(IJSTR, j) = ircld_tl%XSTR(IJSTR + 1, j)
              ENDDO
            ENDIF
          ENDIF
        ENDDO INNER
      ENDDO OUTER
  !---------Compute the weight of the clear stream------------------------------
      ircld_tl%XSTRCLR(J) =  - ircld_tl%XSTR(ircld%NSTREAMREF(J) + 1, J) + ircld_tl%XSTR(1, J)
  !---------Consider only the streams whose weight is greater than cldstr_threshold-------
      IF (ircld%NSTREAMREF(J) /= 0_jpim) THEN
        IF (ircld%ICOUNSTR(J) /= 0_jpim) THEN
          DO ISTR = 1, ircld%ICOUNSTR(J) + 1
            IF (ISTR == 1) THEN
              ircld_tl%XSTR(ISTR, J) = ircld_tl%XSTR(ircld%INDEXSTR(ISTR, J), J)
            ELSE
              ircld_tl%XSTR(ISTR, J) = ircld_tl%XSTR(ISTR - 1, J) +      &
                & (ircld_tl%XSTR(ircld%INDEXSTR(ISTR - 1, J) + 1, J) - ircld_tl%XSTR(ircld%INDEXSTR(ISTR - 1, J), J))
            ENDIF
          ENDDO
          ircld_tl%XSTRCLR(J) =  - ircld_tl%XSTR(ircld%ICOUNSTR(J) + 1, J) + ircld_tl%XSTR(1, J)
        ELSE
          ircld_tl%XSTRCLR(J) = 0.0_JPRB
        ENDIF
      ENDIF
    ENDDO

  ENDIF

  IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_TL', 1_jpim, ZHOOK_HANDLE)
END SUBROUTINE rttov_cldstr_tl
