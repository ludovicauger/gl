      subroutine rttov_refsun_ad(                                              &
      nprofiles,                                                               &
      profiles,                                                                &
      profiles_ad ,                                                            &
      coef,                                                                    &
      aux,                                                                     &
      sunglint,                                                                &
      sunglint_ad,                                                             &
      raytracing,                                                              &
      raytracing_ad)

!     Description:
!     Compute the fraction of solar radiance that is reflected by a wind
!     roughened water surface.
!     The water surface is regarded as a collection of small mirror-like facets
!     each randomly tilted with respect to the local horizon. A time passes, the
!     tilt of a facet varies under the influence of the wind. When the open 
!     ocean reflects the solar disk, these fluctuating facets produce a dancing
!     pattern known as sun glint.
!     The fraction of solar radiance reflected by a wind roughened water surface
!     is computed assuming that the slope of the facets obey to a 
!     two-dimensional Gaussian random process  whose spectrum is specified by
!     the Joint North Sea Wave ProJect (JONSWAP) wave spectral model. 
!     The total variance of the slope of the facet is obtained from the  
!     frequency spectrum of the surface wave and the inverse function of the 
!     dispersive relation of the full-gravityity-capillary wave.
!     The shadowing of the surface of the facets on the backsides of the waves 
!     and deep in the throughs between waves is considered.
!     A coordinate system is used where the average water surface lies in the
!     X-Y plane. The coordinate system is right-handed and is located at the 
!     reflection point. The Z axis points toward the zenith and the X axis
!     points in the direction formed by the proJection of the reflected ray
!     on the average water surface. 
!
!     Method:
!     K. Yoshimori, K. Itoh and Y. Ichioka:'Optical charateristics of a
!     wind-roughened water surface:a two dimensional theory'.Applied Optics,
!     Vol.34,No.27,20 September 1995, pp.6236-6247.
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1            15/07/2003  Oroginal code. RTIASI-4. Marco Matricardi. ECMWF.
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!
!     Module used:

  Use rttov_const, Only : &
       & deg2rad      , &
       & pi           , &
       & gravity      , &
       & surftype_land, &
       & surftype_seaice,&
       & surftype_sea
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      Use rttov_types, Only :   &
!     Imported Type Definitions:
     & profile_aux          ,   &
     & profile_Type         ,   &
     & raytracing_type      ,   &
     & sunglint_type        ,   &
     & rttov_coef

      Use parkind1   , Only :   &
!     Imported parameters:
     &jpim,jprb


USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE


!     Subroutine arguments:

!       Scalar arguments with intent in:

      integer(Kind=jpim), intent(in):: nprofiles           ! Number of processed profiles

!       Array arguments with intent in:

      type(profile_type)    ,intent(in)   :: profiles     (nprofiles)
      type(profile_type)    ,intent(inout):: profiles_ad  (nprofiles)
      type(profile_aux)     ,intent(in)   :: aux          (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(inout):: raytracing_ad
      type(sunglint_type)   ,intent(in)   :: sunglint  (nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint_ad(nprofiles)
      Type(rttov_coef)      ,Intent(in)   :: coef

!INTF

!     End of subroutine arguments

!       Local arrays
      real  (Kind=jprb) ::  psi_ad(coef%ws_nomega)   ! The frequency spectrum of the surface wave
      real  (Kind=jprb) ::  ff_ad (coef%ws_nomega)   ! Working space

!       Local scalars:
      integer(Kind=jpim) :: j,jj,i,n,m,np,ilevsur,ilevwrt


      real  (Kind=jprb) ::  csi_ad         ! Angle between the zenith and the proJection of the
                                           ! incident ray on the x-z plane
      real  (Kind=jprb) ::  alfa_ad        ! Angle between the incident ray and the x-z plane
      real  (Kind=jprb) ::  c_shad_ad      ! The average magnitude of tan(alfa)
      real  (Kind=jprb) ::  p_prime_ad     ! The probability density of tan(alfa)
      real  (Kind=jprb) ::  pxy_gammaxy_ad ! The Joint  probability density of the along-view and
                                           ! cross view slope
      real  (Kind=jprb) ::  rqs_ad         ! Effective distribution function
      real  (Kind=jprb) ::  gamma_sq_ad    ! Total variance of the slope of the facet
      real  (Kind=jprb) ::  gamma_o_ad     ! The mean square of the along-view (X axis) slope
      real  (Kind=jprb) ::  gamma_p_ad     ! The mean square of the cross-view (Y axis) slope
      real  (Kind=jprb) ::  g_shad_ad      ! Normalization function
      real  (Kind=jprb) ::  gammax_ad      ! The x-slope of the facet
      real  (Kind=jprb) ::  theta_fi       ! First order shadowing factor for the reflected ray
      real  (Kind=jprb) ::  theta_csi      ! First ordesr shadowing factor for the incident ray
      real  (Kind=jprb) ::  q_shad_ad      ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_a_ad    ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_b_ad    ! Second order shadowing factor
      real  (Kind=jprb) ::  zensat_ad      ! Zenith angle of satellite viewing angle at surface
      real  (Kind=jprb) ::  zensun_ad      ! Zenith angle of sun at surface
      real  (Kind=jprb) ::  omega_1        ! Frequency of the surface wave
      real  (Kind=jprb) ::  fac1_ad
      real  (Kind=jprb) ::  a_shad_ad
      real  (Kind=jprb) ::  b_shad_ad
      real  (Kind=jprb) ::  lambda_a_ad
      real  (Kind=jprb) ::  lambda_b_ad
      real  (Kind=jprb) ::  x_u_ad
      real  (Kind=jprb) ::  alfa1_ad
      real  (Kind=jprb) ::  k
      real  (Kind=jprb) ::  sigma_a
      real  (Kind=jprb) ::  sigma_b
      real  (Kind=jprb) ::  omega_m_ad
      real  (Kind=jprb) ::  sigma
      real  (Kind=jprb) ::  beta_ad
      real  (Kind=jprb) ::  windsp_ad      ! Wind speed
      real  (Kind=jprb) ::  wangl_ad
      real  (Kind=jprb) ::  s2_ad,s4_ad,sa_ad,sb_ad
      real  (Kind=jprb) ::  bb,aa,hinc,fac,erfc,epsilon
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----End of header-------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_AD',0_jpim,ZHOOK_HANDLE)
      epsilon  = deg2rad*0.2659_jprb        
      fac      = sqrt(2_jpim*pi)

      k        =3.3_jprb
      sigma_a  =0.07_jprb
      sigma_b  =0.09_jprb


     DO J=1,nprofiles

        windsp_ad     =0._jprb
        wangl_ad      =0._jprb
        OMEGA_M_ad    =0._jprb
        RQS_ad        =0._jprb
        Q_shad_ad     =0._jprb
        Q_shad_A_ad   =0._jprb
        Q_shad_B_ad   =0._jprb
        g_shad_ad     =0._jprb
        p_prime_ad    =0._jprb
        Pxy_gammaxy_ad=0._jprb
        fac1_ad       =0._jprb
        gamma_O_ad    =0._jprb
        gammax_ad     =0._jprb
        alfa_ad       =0._jprb
        csi_ad        =0._jprb
        zensat_ad     =0._jprb
        zensun_ad     =0._jprb
        c_shad_ad     =0._jprb
        gamma_p_ad    =0._jprb
        gamma_sq_ad   =0._jprb
        lambda_a_ad   =0._jprb
        lambda_b_ad   =0._jprb
        b_shad_ad     =0._jprb
        a_shad_ad     =0._jprb
        sa_ad         =0._jprb
        sb_ad         =0._jprb
        s4_ad         =0._jprb
        s2_ad         =0._jprb
        ff_ad(:)      =0._jprb
        beta_ad       =0._jprb
        alfa1_ad      =0._jprb
        psi_ad(:)     =0._jprb
        x_u_ad        =0._jprb


        IF(profiles(j)%addsolar)THEN

          if(profiles(j)%skin%surftype==surftype_sea)then  !Water surface type

!-----------Find the index of the pressure level that is closest to the surface-
            ilevwrt=aux(j) % nearestlev_surf

            if (aux(j) %pfraction_surf < 0._jprb) then
              ilevwrt=ilevwrt+1
            end if

            if(ilevwrt.gt.100)then
              ilevsur=ilevwrt-1
            else
              ilevsur=ilevwrt
            endif

            IF(sunglint(j)%windsp==0._jprb)THEN

              IF(sunglint(j)%zensat==sunglint(j)%zensun.AND.sunglint(j)%dazng==PI)THEN
                sunglint_ad(j)%glint=0._jprb
              ELSE
                sunglint_ad(j)%glint=0._jprb
              ENDIF

            ELSE IF(sunglint(j)%windsp/=0._jprb)THEN

            
            rqs_ad=rqs_ad+sunglint_ad(j)%glint
            !write(68,*)' rqs_ad, sunglint_ad%glint ',rqs_ad,sunglint_ad(j)%glint
!-----------Compute the probability density that the slope of the facet at ----
!           a certain point is gammax when the incident ray and the ray from   |
!           the reflection of the incident ray on the local surface do not     |
!           intersect with any other surface.                                  |
!------------------------------------------------------------------------------

            q_shad_ad=q_shad_ad+RQS_ad* sunglint(j)%g_shad*sunglint(j)%p_prime*sunglint(j)%Pxy_gammaxy     / &
                                                               sunglint(j)%fac1
            g_shad_ad=g_shad_ad+RQS_ad*sunglint(j)%q_shad*sunglint(j)%p_prime*sunglint(j)%Pxy_gammaxy      / &
                                                                sunglint(j)%fac1
            p_prime_ad=p_prime_ad+RQS_ad*sunglint(j)%q_shad*sunglint(j)%g_shad *sunglint(j)%Pxy_gammaxy    / &
                                                                sunglint(j)%fac1
            Pxy_gammaxy_ad=Pxy_gammaxy_ad+RQS_ad*sunglint(j)%q_shad*sunglint(j)%g_shad *sunglint(j)%p_prime/ &
                                                                  sunglint(j)%fac1
            fac1_ad       =fac1_ad-RQS_ad* sunglint(j)%q_shad*sunglint(j)%g_shad *sunglint(j)%p_prime      * &
                                       sunglint(j)%Pxy_gammaxy/sunglint(j)%fac1**2_jpim
            RQS_ad=0._JPRB

            gamma_O_ad=gamma_O_ad+Pxy_gammaxy_ad*sunglint(j)%Pxy_gammaxy                     * &
                          (sunglint(j)%gammax**2_jpim/sunglint(j)%gamma_O**3_jpim-1/sunglint(j)%gamma_O)

            gammax_ad=gammax_ad-Pxy_gammaxy_ad*sunglint(j)%Pxy_gammaxy*sunglint(j)%gammax           / &
                          sunglint(j)%gamma_O**2_jpim

            Pxy_gammaxy_ad=0._JPRB

            alfa_ad=alfa_ad-fac1_ad*4*sunglint(j)%fac1*tan(sunglint(j)%alfa)

            csi_ad=csi_ad-fac1_ad*2_JPIM*sunglint(j)%fac1*tan((sunglint(j)%csi-sunglint(j)%zensat)/2_JPIM)

            zensat_ad=zensat_ad+fac1_ad*2._JPRB*sunglint(j)%fac1*tan((sunglint(j)%csi-sunglint(j)%zensat)/2._JPRB)

            fac1_ad=0._JPRB

            csi_ad=csi_ad-g_shad_ad                                                   * &
                 0.5_JPRB*tan(sunglint(j)%zensat)/(cos((sunglint(j)%csi-sunglint(j)%zensat)/2._JPRB))**2_jpim

            zensat_ad=zensat_ad-g_shad_ad*tan((sunglint(j)%csi-sunglint(j)%zensat)/2._JPRB)               / &
                          (cos(sunglint(j)%zensat))**2_jpim
 
            zensat_ad=zensat_ad+g_shad_ad*0.5_JPRB*tan(sunglint(j)%zensat)                        / &
                          (COS((sunglint(j)%csi-sunglint(j)%zensat)/2._JPRB))**2_jpim
            g_shad_ad=0._JPRB


            alfa_ad=alfa_ad-p_prime_ad*sunglint(j)%p_prime*tan(sunglint(j)%alfa)/(cos(sunglint(j)%alfa)    * &
                      sunglint(j)%c_shad)**2_jpim

            c_shad_ad=c_shad_ad+p_prime_ad*sunglint(j)%p_prime*((tan(sunglint(j)%alfa))**2_jpim          / &
                          sunglint(j)%c_shad**3_jpim-1._jprb/sunglint(j)%c_shad)

            p_prime_ad=0._jprb
            IF((cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))>=0._jprb)THEN

              zensat_ad=zensat_ad-c_shad_ad*sunglint(j)%gamma_P* sin(sunglint(j)%zensat)
              csi_ad=csi_ad-c_shad_ad*sunglint(j)%gamma_P* sin(sunglint(j)%csi)
              gamma_P_ad=gamma_P_ad+c_shad_ad*abs(cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))
              c_shad_ad=0._jprb

            ELSE IF((cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))<0._jprb)THEN
              zensat_ad=zensat_ad+c_shad_ad*sunglint(j)%gamma_P* sin(sunglint(j)%zensat)
              csi_ad=csi_ad+c_shad_ad*sunglint(j)%gamma_P* sin(sunglint(j)%csi)
              gamma_P_ad=gamma_P_ad+c_shad_ad*abs(cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))
              c_shad_ad=0._jprb

            ENDIF

!-----------Compute the value of the function that represents the shadowing  --
!           of the incident and reflected ray                                  |
!------------------------------------------------------------------------------

!-----------First order shadowing (the slope of the facet is negative)----------


            if((1._jprb/tan(abs(sunglint(j)%zensat))                                      - &
               sunglint(j)%gammax*sunglint(j)%zensat/abs(sunglint(j)%zensat))>=0._jprb)then
              theta_fi=1._jprb
            else
              theta_fi=0._jprb
            endif


            if((1._jprb/tan(abs(sunglint(j)%csi))                                         + &
               sunglint(j)%gammax*sunglint(j)%csi/abs(sunglint(j)%csi))>=0._jprb)then
              theta_csi=1._jprb
            else
              theta_csi=0._jprb
            endif

            if(abs(sunglint(j)%csi)>PI/2._jprb)theta_csi=0._jprb


!-----------Second order shadowing (the facet cannot be seen)-------------------

            IF((sunglint(j)%zensat*sunglint(j)%csi)<=0._jprb)THEN

              IF(sunglint(j)%zensat==0._jprb.and.sunglint(j)%csi==0._jprb)THEN
                Q_shad_ad=0._jprb

              ELSE IF(sunglint(j)%zensat>=abs(sunglint(j)%csi))THEN

                Q_shad_A_ad=Q_shad_A_ad+Q_shad_ad*theta_fi
                Q_shad_ad=0._jprb
                lambda_a_ad=lambda_a_ad-Q_shad_A_ad/(1._jprb+sunglint(j)%lambda_a)**2_jpim
                Q_shad_A_ad=0._jprb
                a_shad_ad=a_shad_ad-lambda_a_ad*(exp(-sunglint(j)%a_shad**2_jpim/2._jprb))             * &
                     (1._jprb/(fac*sunglint(j)%a_shad**2_jpim))

                lambda_a_ad=0._jprb

                zensat_ad=zensat_ad-a_shad_ad*(1._jprb/(sin(sunglint(j)%zensat))**2_jpim)*(1._jprb/sunglint(j)%gamma_O)
                gamma_O_ad=gamma_O_ad-a_shad_ad*(1._jprb/tan(sunglint(j)%zensat))*(1._jprb/sunglint(j)%gamma_O**2_jpim)

                a_shad_ad=0._jprb

              ELSE IF(abs(sunglint(j)%csi)>sunglint(j)%zensat)THEN

                Q_shad_B_ad=Q_shad_B_ad+Q_shad_ad*theta_csi
                Q_shad_ad=0._jprb
                lambda_b_ad=lambda_b_ad-Q_shad_B_ad/(1._jprb+sunglint(j)%lambda_b)**2_jpim
                Q_shad_B_ad=0._jprb
                b_shad_ad=b_shad_ad-lambda_b_ad*(exp(-sunglint(j)%b_shad**2_jpim/2._jprb))             * &
                     (1._jprb/(fac*sunglint(j)%b_shad**2_jpim))

                lambda_b_ad=0._jprb

                IF(sunglint(j)%csi>=0._jprb)THEN
                  csi_ad=csi_ad+b_shad_ad*(-1._jprb/(sin(sunglint(j)%csi))**2_jpim*1._jprb/sunglint(j)%gamma_O)
                  gamma_O_ad=gamma_O_ad-b_shad_ad*((1._jprb/tan(sunglint(j)%csi))   /sunglint(j)%gamma_O**2_jpim)

                  b_shad_ad=0._jprb

  
                ELSE IF(sunglint(j)%csi<0._jprb)THEN
                  csi_ad=csi_ad+b_shad_ad*(1/(sin(abs(sunglint(j)%csi)))**2_jpim*1._jprb/sunglint(j)%gamma_O)
                  gamma_O_ad=gamma_O_ad-b_shad_ad*((1._jprb/tan(abs(sunglint(j)%csi)))            / &
                        sunglint(j)%gamma_O**2_jpim)
                   b_shad_ad=0._jprb
                ENDIF
                
              ENDIF

            ELSE IF((sunglint(j)%zensat*sunglint(j)%csi)>0._jprb)THEN

              q_shad_ad=q_shad_ad*theta_fi*theta_csi

              lambda_a_ad=lambda_a_ad-Q_shad_ad/(1._jprb+sunglint(j)%lambda_a+sunglint(j)%lambda_b)**2_jpim
              lambda_b_ad=lambda_b_ad-Q_shad_ad/(1._jprb+sunglint(j)%lambda_a+sunglint(j)%lambda_b)**2_jpim
              Q_shad_ad=0._jprb

              b_shad_ad=b_shad_ad-lambda_b_ad*(exp(-sunglint(j)%b_shad**2_jpim/2._jprb))               * &
                     (1._jprb/(fac*sunglint(j)%b_shad**2_jpim))

              lambda_b_ad=0._jprb

              a_shad_ad=a_shad_ad-lambda_a_ad*(exp(-sunglint(j)%a_shad**2_jpim/2._jprb))               * &
                     (1._jprb/(fac*sunglint(j)%a_shad**2_jpim))

              lambda_a_ad=0._jprb

              IF(sunglint(j)%csi>=0._jprb)THEN
                csi_ad=csi_ad+b_shad_ad*(-1._jprb/(sin(sunglint(j)%csi))**2_jpim*1._jprb/sunglint(j)%gamma_O)
                gamma_O_ad=gamma_O_ad-b_shad_ad*((1._jprb/tan(sunglint(j)%csi))   /sunglint(j)%gamma_O**2_jpim)

                b_shad_ad=0._jprb


              ELSE IF(sunglint(j)%csi<0._jprb)THEN
                csi_ad=csi_ad+b_shad_ad*(1._jprb/(sin(abs(sunglint(j)%csi)))**2_jpim*1._jprb/sunglint(j)%gamma_O)
                gamma_O_ad=gamma_O_ad-b_shad_ad*((1._jprb/tan(abs(sunglint(j)%csi)))              / &
                        sunglint(j)%gamma_O**2_jpim)
                 b_shad_ad=0._jprb
              ENDIF

                zensat_ad=zensat_ad-a_shad_ad*(1._jprb/(sin(sunglint(j)%zensat))**2_jpim)*(1._jprb/sunglint(j)%gamma_O)
                gamma_O_ad=gamma_O_ad-a_shad_ad*(1._jprb/tan(sunglint(j)%zensat))*(1._jprb/sunglint(j)%gamma_O**2_jpim)
                a_shad_ad=0._jprb

            ENDIF


!-----------First order shadowing (the slope of the facet is negative)----------

            csi_ad=csi_ad+gammax_ad*(1._jprb/(cos((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb))**2_jpim)/2._jprb
            zensat_ad=zensat_ad-gammax_ad*(1._jprb/(cos((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb))**2_jpim)/2._jprb

            gammax_ad=0._jprb
            

!-----------Obtain angles csi and alfa------------------------------------------

            IF ((sunglint(j)%csi+sunglint(j)%zensat)>=0._jprb)THEN
              csi_ad=csi_ad+sunglint_ad(j)%omega/2._jprb 
              zensat_ad=zensat_ad+sunglint_ad(j)%omega/2._jprb
            ELSE IF ((sunglint(j)%csi+sunglint(j)%zensat)<0._jprb)THEN
              csi_ad=csi_ad-sunglint_ad(j)%omega/2._jprb
              zensat_ad=zensat_ad-sunglint_ad(j)%omega/2._jprb
            ENDIF


            IF((sin(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim.NE.1._jprb)THEN
              zensun_ad=zensun_ad+alfa_ad* (cos(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad) * &
                                  (1._jprb/SQRT(1-(sin(sunglint(j)%zensun)                * &
                                  sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim)))
            ELSE IF((sin(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim==1._jprb)THEN
              alfa_ad    =0._jprb
            ENDIF

            zensun_ad=zensun_ad+csi_ad*cos(PI-sunglint(j)%dazng*deg2rad)                        * &
                          (1._jprb/(cos(sunglint(j)%zensun))**2_jpim)                          * &
                          1._jprb/(1._jprb+( tan(sunglint(j)%zensun)* cos(PI-sunglint(j)%dazng*deg2rad))**2_jpim)

            csi_ad=0._jprb

!-----------Compute the rms of the slope of the facet along the X (gamma_O)----
!           and Y (gamma_P) axis.                                              |
!-------------------------------------------------------------------------------

           gamma_sq_ad=gamma_sq_ad+gamma_P_ad*(2._jprb-cos(2._jprb*sunglint(j)%wangl))/(8._jprb*sunglint(j)%gamma_P)
           wangl_ad=wangl_ad+gamma_P_ad*sin(2._jprb*sunglint(j)%wangl)*sunglint(j)%gamma_sq         / &
                    (4._jprb*sunglint(j)%gamma_P)
           gamma_P_ad=0._jprb

           gamma_sq_ad=gamma_sq_ad+gamma_O_ad*(2._jprb+cos(2._jprb*sunglint(j)%wangl))/(8._jprb*sunglint(j)%gamma_O)
           wangl_ad=wangl_ad-gamma_O_ad*sin(2._jprb*sunglint(j)%wangl)*sunglint(j)%gamma_sq         / &
                    (4._jprb*sunglint(j)%gamma_O)
           gamma_O_ad=0._jprb

!-----------Compute the Simpson's integral--------------------------------------


           BB    = 301._jprb
           AA    = 0._jprb
           NP    = 1501
           HINC  = (BB - AA)/FLOAT(2*NP)

           SA_ad=SA_ad+GAMMA_SQ_ad*HINC/3.0_jprb
           SB_ad=SB_ad+GAMMA_SQ_ad*HINC/3.0_jprb
           S4_ad=S4_ad+GAMMA_SQ_ad*HINC/3.0_jprb *4.0_jprb
           S2_ad=S2_ad+GAMMA_SQ_ad*HINC/3.0_jprb *2.0_jprb

           DO I=1,NP
           JJ=2*I
           ff_ad(JJ)=ff_ad(JJ)+S2_ad
           ENDDO
           S2_ad=0._jprb

           DO I=1,NP
           JJ=2*I - 1
           ff_ad(JJ)=ff_ad(JJ)+S4_ad
           ENDDO
           S4_ad=0._jprb

           ff_ad(1)=ff_ad(1)+SA_ad
           ff_ad(coef%ws_nomega)=ff_ad(coef%ws_nomega)+SB_ad


           SA_ad=0._jprb
           SB_ad=0._jprb

!-----------Compute the frequency spectrum of the surface wave------------------

           DO I=1,coef%ws_nomega

             omega_1=(i-1)/10._jprb

             if(omega_1<=sunglint(j)%omega_m)sigma=sigma_a
             if(omega_1> sunglint(j)%omega_m) sigma=sigma_b
             
             psi_ad(i)=psi_ad(i)+FF_ad (i)*coef%ws_k_omega(i)**2_jpim

             FF_ad (i)=0._jprb

             if(i==1)then
               psi_ad(i)=0._jprb
             else
               omega_m_ad=omega_m_ad-psi_ad(i)*sunglint(j)%psi(i)*5._jprb*sunglint(j)%omega_m**3_jpim / &
                       (omega_1**4_jpim)
               beta_ad=beta_ad+psi_ad(i)*sunglint(j)%psi(i)*LOG(k)
               alfa1_ad=alfa1_ad+psi_ad(i)*sunglint(j)%psi(i)/sunglint(j)%alfa1
             endif

              omega_m_ad=omega_m_ad+beta_ad*sunglint(j)%beta(i)*omega_1*(omega_1-sunglint(j)%omega_m)/ &
                   (sigma**2_jpim*sunglint(j)%omega_m**3_jpim)



             beta_ad=0._jprb

           ENDDO


!-----------Set up some parameters used to define the JONSWAP frequency -------
!           spectrum of the surface wave                                       |
!------------------------------------------------------------------------------



           WINDSP_ad=WINDSP_ad-omega_m_ad*2._jprb*PI*(3.5_jprb*(gravity/sunglint(j)%windsp**2_jpim)             * &
                         (1/sunglint(j)%x_u**0.33_jprb))
           x_u_ad=x_u_ad-omega_m_ad*0.33_jprb*2._jprb*PI*(3.5_jprb*(gravity/sunglint(j)%windsp)*(1/sunglint(j)%x_u**1.33_jprb))
           omega_m_ad=0._jprb

           x_u_ad=x_u_ad-alfa1_ad*0.22_jprb*0.076_jprb*sunglint(j)%x_u**(-1.22_jprb)
           alfa1_ad=0._jprb

           WINDSP_ad=WINDSP_ad-X_U_ad*2._jprb*profiles(j)%s2m%wfetc*gravity/sunglint(j)%windsp**3_jpim
           profiles_ad(j)%s2m%wfetc=profiles_ad(j)%s2m%wfetc+X_U_ad*gravity/sunglint(j)%windsp**2_jpim
           X_U_ad=0._jprb


!-----------Compute the secant of the sun zenith angle at the surface-----------

           IF(raytracing%pathsun(ilevsur,j).NE.1._jprb)THEN
             raytracing_ad%pathsun(ilevsur,j)=raytracing_ad%pathsun(ilevsur,j)+ZENSUN_ad                    * &
                                (1._jprb/raytracing%pathsun(ilevsur,j))                     * &
                                (1._jprb/SQRT(raytracing%pathsun(ilevsur,j)**2_jpim-1._jprb))
             ZENSUN_ad=0._jprb
           ELSE
             ZENSUN_ad=0._jprb
           ENDIF

!-----------Compute the secant of the satellite viewing angle at the surface----

            IF(raytracing%pathsat(ilevsur,j).NE.1._jprb)THEN
              raytracing_ad%pathsat(ilevsur,j)=raytracing_ad%pathsat(ilevsur,j)+ZENSAT_ad                   * &
                                 (1._jprb/raytracing%pathsat(ilevsur,j))                    * &
                                 (1._jprb/SQRT(raytracing%pathsat(ilevsur,j)**2_jpim-1._jprb))
              ZENSAT_ad=0._jprb
            ELSE
              ZENSAT_ad=0._jprb
            ENDIF


!-----------Compute the wind speed----------------------------------------------
            IF ( profiles(j)%s2m%u /= 0._jprb .AND. profiles(j)%s2m%v /= 0._jprb ) THEN
              profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u+WINDSP_ad*profiles(j)%s2m%u/sunglint(j)%windsp
              profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+WINDSP_ad*profiles(j)%s2m%v/sunglint(j)%windsp

              WINDSP_ad=0._jprb
            ELSE IF (profiles(j)%s2m%u==0._jprb.AND.profiles(j)%s2m%v==0._jprb)THEN
              profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u+WINDSP_ad/SQRT(2._jprb)
              profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+WINDSP_ad/SQRT(2._jprb)
              WINDSP_ad=0._jprb
            ELSE IF(profiles(j)%s2m%u==0._jprb.AND.profiles(j)%s2m%v/=0._jprb)THEN
              profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+WINDSP_ad
              WINDSP_ad=0._jprb
            ELSE IF(profiles(j)%s2m%u/=0._jprb.AND.profiles(j)%s2m%v==0._jprb)THEN
              profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u+WINDSP_ad
              WINDSP_ad=0._jprb
             END IF 

!-----------Compute the angle between the wind direction and the U axis-------
        if( profiles(j)%s2m%u >0._jprb.and. profiles(j)%s2m%v >=0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else if( profiles(j)%s2m%u <0._jprb.and. profiles(j)%s2m%v >=0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else if( profiles(j)%s2m%u <0._jprb.and.profiles(j)%s2m%v <=0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else if( profiles(j)%s2m%u >=0._jprb.and. profiles(j)%s2m%v <0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else if( profiles(j)%s2m%u ==0._jprb.and. profiles(j)%s2m%v >0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else if( profiles(j)%s2m%u ==0._jprb.and. profiles(j)%s2m%v <0._jprb)then

          profiles_ad(j)%s2m%v=profiles_ad(j)%s2m%v+(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%u*WANGL_ad

          profiles_ad(j)%s2m%u=profiles_ad(j)%s2m%u-(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*             &
                    profiles(j)%s2m%v*WANGL_ad

        else
          WANGL_ad    =0._jprb
        ENDIF

              

            ENDIF
          ENDIF
        ENDIF
      ENDDO

      sunglint_ad(:)%GLINT = 0._jprb
      sunglint_ad(:)%OMEGA = 0._jprb

IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_AD',1_jpim,ZHOOK_HANDLE)
      END SUBROUTINE RTTOV_REFSUN_AD
