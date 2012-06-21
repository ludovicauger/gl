!     Compute the fraction of solar radiance that is reflected by a wind
!     roughened water surface.
      subroutine rttov_refsun_k(                                               &
      & nprofiles,                                                               &
      & channels,                                                                &
      & nchannels,                                                               &
      & lprofiles,                                                               &
      & profiles,                                                                &
      & profiles_k  ,                                                            &
      & coef,                                                                    &
      & aux,                                                                     &
      & sunglint,                                                                &
      & sunglint_k ,                                                             &
      & raytracing,                                                              &
      & raytracing_k ) 

!     Description:
!     The water surface is regarded as a collection of small mirror-like facets
!     each randomly tilted with respect to the local horizon. A time passes, the
!     tilt of a facet varies under the influence of the wind. When the open 
!     ocean reflects the solar disk, these fluctuating facets produce a dancing
!     pattern known as sun glint.
!     The fraction of solar radiance reflected by a wind roughened water surface
!     is computed assuming that the slope of the facets obey to a 
!     two-dimensional Gaussian random process  whose spectrum is specified by
!     the Joint North Sea Wave Project (JONSWAP) wave spectral model. 
!     The total variance of the slope of the facet is obtained from the  
!     frequency spectrum of the surface wave and the inverse function of the 
!     dispersive relation of the full-gravity-capillary wave.
!     The shadowing of the surface of the facets on the backsides of the waves 
!     and deep in the throughs between waves is considered.
!     A coordinate system is used where the average water surface lies in the
!     X-Y plane. The coordinate system is right-handed and is located at the 
!     reflection point. The Z axis points toward the zenith and the X axis
!     points in the direction formed by the projection of the reflected ray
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
!     1            15/07/2003  Oroginal code. RTIASI-4. MarcoMatricardi. ECMWF.
!     2            20/02/2007  Removed polarisation  R Saunders
!     3            26/3/2007   Added R*8 definition for all reals R Saunders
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
        & pi           ,  &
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
     & jpim,jprb    

       IMPLICIT NONE

!     Subroutine arguments:

!       Scalar arguments with intent in:

      integer(Kind=jpim), intent(in):: nprofiles           ! Number of processed profiles
      integer(Kind=jpim), intent(in):: nchannels
      integer(Kind=jpim), intent(in):: lprofiles(nchannels)
      integer(Kind=jpim), intent(in):: channels(nchannels)

!       Array arguments with intent in:

      type(profile_type)    ,intent(in)   :: profiles     (nprofiles)
      type(profile_type)    ,intent(inout):: profiles_k   (nchannels)
      type(profile_aux)     ,intent(in)   :: aux          (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(inout):: raytracing_k
      type(sunglint_type)   ,intent(in)   :: sunglint  (nprofiles)
      type(sunglint_type)   ,intent(inout):: sunglint_k(nchannels)
      Type(rttov_coef)      ,Intent(in)   :: coef

!INTF

!     End of subroutine arguments

!       Local arrays
      real  (Kind=jprb) ::  psi_k (coef%ws_nomega)   ! The frequency spectrum of the surface wave
      real  (Kind=jprb) ::  ff_k  (coef%ws_nomega)   ! Working space

!       Local scalars:
      integer(Kind=jpim) :: j,jpk,jj,i,n,m,np,ilevsur,ilevwrt,freq,chan,prof

      real  (Kind=jprb) ::  csi_k          ! Angle between the zenith and the proJection of the
                                           ! incident ray on the x-z plane
      real  (Kind=jprb) ::  alfa_k        ! Angle between the incident ray and the x-z plane
      real  (Kind=jprb) ::  c_shad_k      ! The average magnitude of tan(alfa)
      real  (Kind=jprb) ::  p_prime_k     ! The probability density of tan(alfa)
      real  (Kind=jprb) ::  pxy_gammaxy_k ! The Joint  probability density of the along-view and
                                           ! cross view slope
      real  (Kind=jprb) ::  rqs_k         ! Effective distribution function
      real  (Kind=jprb) ::  gamma_sq_k    ! Total variance of the slope of the facet
      real  (Kind=jprb) ::  gamma_o_k     ! The mean square of the along-view (X axis) slope
      real  (Kind=jprb) ::  gamma_p_k     ! The mean square of the cross-view (Y axis) slope
      real  (Kind=jprb) ::  g_shad_k      ! Normalization function
      real  (Kind=jprb) ::  gammax_k      ! The x-slope of the facet
      real  (Kind=jprb) ::  theta_fi       ! First order shadowing factor for the reflected ray
      real  (Kind=jprb) ::  theta_csi      ! First ordesr shadowing factor for the incident ray
      real  (Kind=jprb) ::  q_shad_k      ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_a_k    ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_b_k    ! Second order shadowing factor
      real  (Kind=jprb) ::  zensat_k      ! Zenith angle of satellite viewing angle at surface
      real  (Kind=jprb) ::  zensun_k      ! Zenith angle of sun at surface
      real  (Kind=jprb) ::  omega_1        ! Frequency of the surface wave
      real  (Kind=jprb) ::  fac1_k
      real  (Kind=jprb) ::  a_shad_k
      real  (Kind=jprb) ::  b_shad_k
      real  (Kind=jprb) ::  lambda_a_k
      real  (Kind=jprb) ::  lambda_b_k
      real  (Kind=jprb) ::  x_u_k
      real  (Kind=jprb) ::  alfa1_k
      real  (Kind=jprb) ::  k
      real  (Kind=jprb) ::  sigma_a
      real  (Kind=jprb) ::  sigma_b
      real  (Kind=jprb) ::  omega_m_k
      real  (Kind=jprb) ::  sigma
      real  (Kind=jprb) ::  beta_k
      real  (Kind=jprb) ::  windsp_k      ! Wind speed
      real  (Kind=jprb) ::  wangl_k
      real  (Kind=jprb) ::  s2_k,s4_k,sa_k,sb_k
      real  (Kind=jprb) ::  bb,aa,hinc,fac,erfc,epsilon
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----End of header-------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_K',0_jpim,ZHOOK_HANDLE)
      epsilon  = deg2rad*0.2659
      fac      = sqrt(2*pi)
      k      = 3.3_jprb
      sigma_a= 0.07_jprb
      sigma_b= 0.09_jprb

      DO J=1,nchannels
        chan=channels(j)
        prof=lprofiles(j)
        windsp_k     =0._jprb
        wangl_k      =0._jprb
        OMEGA_M_k    =0._jprb
        RQS_k        =0._jprb
        Q_shad_k     =0._jprb
        Q_shad_A_k   =0._jprb
        Q_shad_B_k   =0._jprb
        g_shad_k     =0._jprb
        p_prime_k    =0._jprb
        Pxy_gammaxy_k=0._jprb
        fac1_k       =0._jprb
        gamma_O_k    =0._jprb
        gammax_k     =0._jprb
        alfa_k       =0._jprb
        csi_k        =0._jprb
        zensat_k     =0._jprb
        zensun_k     =0._jprb
        c_shad_k     =0._jprb
        gamma_p_k    =0._jprb
        gamma_sq_k   =0._jprb
        lambda_a_k   =0._jprb
        lambda_b_k   =0._jprb
        b_shad_k     =0._jprb
        a_shad_k     =0._jprb
        sa_k         =0._jprb
        sb_k         =0._jprb
        s4_k         =0._jprb
        s2_k         =0._jprb
        ff_k(:)      =0._jprb
        beta_k       =0._jprb
        alfa1_k      =0._jprb
        psi_k(:)     =0._jprb
        x_u_k        =0._jprb

        IF(profiles(prof)%addsolar)THEN

          if(profiles(prof)%skin%surftype==surftype_sea)then  !Water surface type

!-----------Find the index of the pressure level that is closest to the surface-

            ilevwrt=aux(prof) % nearestlev_surf

            if (aux(prof) %pfraction_surf < 0._jprb) then
              ilevwrt=ilevwrt+1
            end if

            if(ilevwrt.gt.100)then
              ilevsur=ilevwrt-1
            else
              ilevsur=ilevwrt
            endif


            IF(sunglint(prof)%windsp==0._jprb)THEN

              IF(sunglint(prof)%zensat==sunglint(prof)%zensun.AND.sunglint(prof)%dazng==PI)THEN
                sunglint_k(j)%glint=0._jprb
              ELSE
                sunglint_k(j)%glint=0._jprb
              ENDIF

            ELSE IF(sunglint(prof)%windsp/=0._jprb)THEN

            RQS_k=RQS_k+sunglint_k(j)%glint

!-----------Compute the probability density that the slope of the facet at ----
!           a certain point is gammax when the incident ray and the ray from   |
!           the reflection of the incident ray on the local surface do not     |
!           intersect with any other surface.                                  |
!------------------------------------------------------------------------------

            Q_shad_k=Q_shad_k+RQS_k*sunglint(prof)%g_shad*sunglint(prof)%p_prime*sunglint(prof)%Pxy_gammaxy/ &
                                                               & sunglint(prof)%fac1 
            g_shad_k=g_shad_k+RQS_k*sunglint(prof)%Q_shad*sunglint(prof)%p_prime*sunglint(prof)%Pxy_gammaxy/ &
                                                                & sunglint(prof)%fac1 
            p_prime_k=p_prime_k+RQS_k*sunglint(prof)%Q_shad*sunglint(prof)%g_shad                  * &
                    & sunglint(prof)%Pxy_gammaxy/sunglint(prof)%fac1  
            Pxy_gammaxy_k=Pxy_gammaxy_k+RQS_k*sunglint(prof)%Q_shad*sunglint(prof)%g_shad          * &
                        & sunglint(prof)%p_prime/sunglint(prof)%fac1  
            fac1_k     =fac1_k-RQS_k* sunglint(prof)%Q_shad*sunglint(prof)%g_shad *sunglint(prof)%p_prime* &
                                       & sunglint(prof)%Pxy_gammaxy/sunglint(prof)%fac1**2 

            RQS_k=0._jprb

            gamma_O_k=gamma_O_k+Pxy_gammaxy_k*sunglint(prof)%Pxy_gammaxy                   * &
                          & (sunglint(prof)%gammax**2/sunglint(prof)%gamma_O**3-1._jprb/sunglint(prof)%gamma_O) 

            gammax_k=gammax_k-Pxy_gammaxy_k*sunglint(prof)%Pxy_gammaxy*sunglint(prof)%gammax       / &
                          & sunglint(prof)%gamma_O**2 

            Pxy_gammaxy_k =0._jprb

            alfa_k=alfa_k-fac1_k*4._jprb*sunglint(prof)%fac1*tan(sunglint(prof)%alfa)

            csi_k=csi_k-fac1_k*2._jprb*sunglint(prof)%fac1*tan((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb)

            zensat_k=zensat_k+fac1_k*2*sunglint(prof)%fac1*tan((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb)

            fac1_k=0._jprb

            csi_k=csi_k-g_shad_k                                                   * &
                 & 0.5_jprb*tan(sunglint(prof)%zensat)/(cos((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb))**2 

            zensat_k=zensat_k-g_shad_k*tan((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb) / &
                          & (cos(sunglint(prof)%zensat))**2 

            zensat_k=zensat_k+g_shad_k*0.5_jprb*tan(sunglint(prof)%zensat)                      / &
                          & (COS((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb))**2 

            g_shad_k=0._jprb

            alfa_k=alfa_k-p_prime_k*sunglint(prof)%p_prime*tan(sunglint(prof)%alfa)                / &
                 & (cos(sunglint(prof)%alfa)*sunglint(prof)%c_shad)**2 

            c_shad_k=c_shad_k+p_prime_k*sunglint(prof)%p_prime*((tan(sunglint(prof)%alfa))**2      / &
                   & sunglint(prof)%c_shad**3-1._jprb/sunglint(prof)%c_shad) 

            p_prime_k=0._jprb

            IF((cos(sunglint(prof)%csi)+cos(sunglint(prof)%zensat))>=0._jprb)THEN

              zensat_k=zensat_k-c_shad_k*sunglint(prof)%gamma_P* sin(sunglint(prof)%zensat)
              csi_k=csi_k-c_shad_k*sunglint(prof)%gamma_P* sin(sunglint(prof)%csi)
              gamma_P_k=gamma_P_k+c_shad_k*abs(cos(sunglint(prof)%csi)+cos(sunglint(prof)%zensat))

              c_shad_k=0._jprb

            ELSE IF((cos(sunglint(prof)%csi)+cos(sunglint(prof)%zensat))<0._jprb)THEN
              zensat_k=zensat_k+c_shad_k*sunglint(prof)%gamma_P* sin(sunglint(prof)%zensat)
              csi_k=csi_k+c_shad_k*sunglint(prof)%gamma_P* sin(sunglint(prof)%csi)
              gamma_P_k=gamma_P_k+c_shad_k*abs(cos(sunglint(prof)%csi)+cos(sunglint(prof)%zensat))

              c_shad_k=0._jprb

            ENDIF

!-----------Compute the value of the function that represents the shadowing  --
!           of the incident and reflected ray                                  |
!------------------------------------------------------------------------------

!-----------First order shadowing (the slope of the facet is negative)---------

            if((1/tan(abs(sunglint(prof)%zensat))                                    - &
               & sunglint(prof)%gammax*sunglint(prof)%zensat/abs(sunglint(prof)%zensat))>=0._jprb)then 
              theta_fi=1._jprb
            else
              theta_fi=0._jprb
            endif

            if((1._jprb/tan(abs(sunglint(prof)%csi))                                       + &
               & sunglint(prof)%gammax*sunglint(prof)%csi/abs(sunglint(prof)%csi))>=0._jprb)then 
              theta_csi=1._jprb
            else
              theta_csi=0._jprb
            endif

            if(abs(sunglint(prof)%csi)>PI/2._jprb)theta_csi=0._jprb

!-----------Second order shadowing (the facet cannot be seen)-------------------

            IF((sunglint(prof)%zensat*sunglint(prof)%csi)<=0._jprb)THEN

              IF(sunglint(prof)%zensat==0._jprb .and.sunglint(prof)%csi==0._jprb)THEN
                Q_shad_k=0._jprb

              ELSE IF(sunglint(prof)%zensat>=abs(sunglint(prof)%csi))THEN

                Q_shad_A_k=Q_shad_A_k+Q_shad_k*theta_fi
                Q_shad_k=0._jprb
                lambda_a_k=lambda_a_k-Q_shad_A_k/(1._jprb+sunglint(prof)%lambda_a)**2
                Q_shad_A_k=0._jprb
                a_shad_k=a_shad_k-lambda_a_k*(exp(-sunglint(prof)%a_shad**2/2._jprb))  * &
                     & (1._jprb/(fac*sunglint(prof)%a_shad**2)) 

                lambda_a_k=0._jprb

                zensat_k=zensat_k-a_shad_k*(1._jprb/(sin(sunglint(prof)%zensat))**2)    * &
                       & (1._jprb/sunglint(prof)%gamma_O) 
                gamma_O_k=gamma_O_k-a_shad_k*(1._jprb/tan(sunglint(prof)%zensat))               * &
                       & (1._jprb/sunglint(prof)%gamma_O**2) 
                a_shad_k=0._jprb

              ELSE IF(abs(sunglint(prof)%csi)>sunglint(prof)%zensat)THEN

                Q_shad_B_k=Q_shad_B_k+Q_shad_k*theta_csi
                Q_shad_k=0._jprb
                lambda_b_k=lambda_b_k-Q_shad_B_k/(1._jprb+sunglint(prof)%lambda_b)**2
                Q_shad_B_k=0._jprb
                b_shad_k=b_shad_k-lambda_b_k*(exp(-sunglint(prof)%b_shad**2/2._jprb))           * &
                     & (1._jprb/(fac*sunglint(prof)%b_shad**2)) 

                lambda_b_k=0._jprb

                IF(sunglint(prof)%csi>=0._jprb)THEN
                  csi_k=csi_k+b_shad_k*(-1._jprb/(sin(sunglint(prof)%csi))**2*1._jprb/sunglint(prof)%gamma_O)
                  gamma_O_k=gamma_O_k-b_shad_k*((1._jprb/tan(sunglint(prof)%csi))               / &
                          & sunglint(prof)%gamma_O**2) 
                  b_shad_k=0._jprb
                ELSE IF(sunglint(prof)%csi<0._jprb)THEN
                  csi_k=csi_k+b_shad_k*(1._jprb/(sin(abs(sunglint(prof)%csi)))**2*1._jprb/sunglint(prof)%gamma_O)
                  gamma_O_k=gamma_O_k-b_shad_k*((1._jprb/tan(abs(sunglint(prof)%csi)))          / &
                        & sunglint(prof)%gamma_O**2) 
                   b_shad_k=0._jprb
                ENDIF

              ENDIF

            ELSE IF((sunglint(prof)%zensat*sunglint(prof)%csi)>0._jprb)THEN

              Q_shad_k=Q_shad_k*theta_fi*theta_csi 

              lambda_a_k=lambda_a_k-Q_shad_k/(1._jprb+sunglint(prof)%lambda_a+sunglint(prof)%lambda_b)**2
              lambda_b_k=lambda_b_k-Q_shad_k/(1._jprb+sunglint(prof)%lambda_a+sunglint(prof)%lambda_b)**2

              Q_shad_k=0._jprb

              b_shad_k=b_shad_k-lambda_b_k*(exp(-sunglint(prof)%b_shad**2/2._jprb))             * &
                     & (1._jprb/(fac*sunglint(prof)%b_shad**2)) 

              lambda_b_k=0._jprb

              a_shad_k=a_shad_k-lambda_a_k*(exp(-sunglint(prof)%a_shad**2/2._jprb))             * &
                     & (1._jprb/(fac*sunglint(prof)%a_shad**2)) 

              lambda_a_k=0._jprb

              IF(sunglint(prof)%csi>=0._jprb)THEN
                csi_k=csi_k+b_shad_k*(-1._jprb/(sin(sunglint(prof)%csi))**2*1._jprb/sunglint(prof)%gamma_O)
                gamma_O_k=gamma_O_k-b_shad_k*((1._jprb/tan(sunglint(prof)%csi))                 / &
                        & sunglint(prof)%gamma_O**2) 
                b_shad_k=0._jprb
              ELSE IF(sunglint(prof)%csi<0._jprb)THEN
                csi_k=csi_k+b_shad_k*(1._jprb/(sin(abs(sunglint(prof)%csi)))**2*1._jprb/sunglint(prof)%gamma_O)
                gamma_O_k=gamma_O_k-b_shad_k*((1._jprb/tan(abs(sunglint(prof)%csi)))            / &
                        & sunglint(prof)%gamma_O**2) 
                b_shad_k=0._jprb
              ENDIF

                ZENSAT_k =ZENSAT_k-a_shad_k*(1._jprb/(sin(sunglint(prof)%zensat))**2)             * &
                              & (1._jprb/sunglint(prof)%gamma_O) 
                gamma_O_k=gamma_O_k-a_shad_k*(1._jprb/tan(sunglint(prof)%zensat))                * &
                                & (1._jprb/sunglint(prof)%gamma_O**2) 

              a_shad_k=0._jprb
            ENDIF

!-----------First order shadowing (the slope of the facet is negative)----------

            csi_k=csi_k+gammax_k*(1._jprb/(cos((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb))**2)/2._jprb
            zensat_k=zensat_k-gammax_k*(1._jprb/(cos((sunglint(prof)%csi-sunglint(prof)%zensat)/2._jprb))**2)/2._jprb

            gammax_k=0._jprb

!-----------Obtain angles csi and alfa------------------------------------------

            IF ((sunglint(prof)%csi+sunglint(prof)%zensat)>=0._jprb)THEN
              csi_k=csi_k+sunglint_k(j)%omega/2._jprb
              zensat_k=zensat_k+sunglint_k(j)%omega/2._jprb
            ELSE IF ((sunglint(prof)%csi+sunglint(prof)%zensat)<0._jprb)THEN
              csi_k=csi_k-sunglint_k(j)%omega/2._jprb
              zensat_k=zensat_k-sunglint_k(j)%omega/2._jprb
            ENDIF

            IF((sin(sunglint(prof)%zensun)* sin(PI-sunglint(prof)%dazng*deg2rad))**2.NE.1._jprb)THEN
              ZENSUN_k=ZENSUN_k+alfa_k*(cos(sunglint(prof)%zensun)                         * &
                     & sin(PI-sunglint(prof)%dazng*deg2rad)                               * &
                     & (1._jprb/SQRT(1._jprb-(sin(sunglint(prof)%zensun)                  * &
                     & sin(PI-sunglint(prof)%dazng*deg2rad))**2))) 
              alfa_k    =0._jprb
            ELSE IF((sin(sunglint(prof)%zensun)* sin(PI-sunglint(prof)%dazng*deg2rad))**2==1._jprb)THEN
              alfa_k    =0._jprb
            ENDIF

            ZENSUN_k=ZENSUN_k+csi_k*cos(PI-sunglint(prof)%dazng*deg2rad)               * &
                          & (1._jprb/(cos(sunglint(prof)%zensun))**2)                  * &
                          & 1._jprb/(1._jprb+( tan(sunglint(prof)%zensun)              * &
                          & cos(PI-sunglint(prof)%dazng*deg2rad))**2) 

            csi_k=0._jprb

!-----------Compute the rms of the slope of the facet along the X (gamma_O)----
!           and Y (gamma_P) axis.                                              |
!------------------------------------------------------------------------------

           GAMMA_SQ_k=GAMMA_SQ_k+gamma_P_k*(2._jprb-cos(2._jprb*sunglint(prof)%WANGL))/&
                    & (8._jprb*sunglint(prof)%gamma_P)
           WANGL_k=WANGL_k+gamma_P_k*sin(2._jprb*sunglint(prof)%WANGL)*sunglint(prof)%GAMMA_SQ     / &
                    & (4._jprb*sunglint(prof)%gamma_P) 

           gamma_P_k=0._jprb

           GAMMA_SQ_k=GAMMA_SQ_k+gamma_O_k*(2._jprb+cos(2._jprb*sunglint(prof)%WANGL))/&
                    & (8._jprb*sunglint(prof)%gamma_O)
           WANGL_k=WANGL_k-gamma_O_k*sin(2._jprb*sunglint(prof)%WANGL)*sunglint(prof)%GAMMA_SQ     / &
                    & (4._jprb*sunglint(prof)%gamma_O) 
           gamma_O_k=0._jprb

!-----------Compute the Simpson's integral--------------------------------------

           BB    = 301._jprb
           AA    = 0._jprb
           NP    = 1501._jprb
           HINC  = (BB - AA)/FLOAT(2*NP)

           SA_k=SA_k+GAMMA_SQ_k*HINC/3.0_jprb
           SB_k=SB_k+GAMMA_SQ_k*HINC/3.0_jprb
           S4_k=S4_k+GAMMA_SQ_k*HINC/3._jprb *4._jprb
           S2_k=S2_k+GAMMA_SQ_k*HINC/3._jprb *2._jprb

           GAMMA_SQ_k=0._jprb

           DO I=1,NP
           jj=2*I
           ff_k(jj)=ff_k(jj)+S2_k
           ENDDO
           S2_k=0._jprb

           DO I=1,NP
           jj=2*I - 1
           ff_k(jj)=ff_k(jj)+S4_k
           ENDDO
           S4_k=0._jprb

           ff_k(1)=ff_k(1)+SA_k
           ff_k(coef%ws_nomega)=ff_k(coef%ws_nomega)+SB_k

           SA_k=0._jprb
           SB_k=0._jprb

!-----------Compute the frequency spectrum of the surface wave------------------

           DO I=1,coef%ws_nomega

             omega_1=(i-1)/10._jprb

             if(omega_1<=sunglint(prof)%omega_m)sigma=sigma_a
             if(omega_1>sunglint(prof)%omega_m) sigma=sigma_b
             
             psi_k(i)=psi_k(i)+FF_k (i)*coef%ws_k_omega(i)**2

             FF_k (i)=0._jprb

             if(i==1)then
               psi_k(i)=0._jprb
             else
               omega_m_k= omega_m_k-psi_k(i)*sunglint(prof)%psi(i)*5._jprb*sunglint(prof)%omega_m**3 / &
                        & (omega_1**4) 
               beta_k   = beta_k+psi_k(i)*sunglint(prof)%psi(i)*LOG(k)
               alfa1_k  = alfa1_k+psi_k(i)*sunglint(prof)%psi(i)/sunglint(prof)%alfa1
             endif

             omega_m_k=omega_m_k+beta_k*sunglint(prof)%beta(i)*omega_1                      * &
                     & (omega_1-sunglint(prof)%omega_m)                                / &
                     & (sigma**2*sunglint(prof)%omega_m**3) 
             beta_k=0._jprb

           ENDDO

!-----------Set up some parameters used to define the JONSWAP frequency -------
!           spectrum of the surface wave                                       |
!------------------------------------------------------------------------------

           WINDSP_k=WINDSP_k-omega_m_k*2._jprb*PI*(3.5_jprb*(gravity/sunglint(prof)%windsp**2)* &
                         & (1._jprb/sunglint(prof)%X_U**0.33_jprb)) 
           X_U_k   =X_U_k-omega_m_k*0.33_jprb*2._jprb*PI*(3.5_jprb*(gravity/sunglint(prof)%windsp)* &
                         & (1._jprb/sunglint(prof)%X_U**1.33_jprb)) 
           omega_m_k=0._jprb

           X_U_k=X_U_k-alfa1_k*0.22_jprb*0.076_jprb*sunglint(prof)%X_U**(-1.22_jprb)

           alfa1_k=0._jprb


           WINDSP_k  = WINDSP_k-X_U_k*2._jprb*profiles(prof)%s2m%wfetc*gravity/sunglint(prof)%windsp**3
           profiles_k(j)%s2m%wfetc= profiles_k(j)%s2m%wfetc+X_U_k*gravity/sunglint(prof)%windsp**2

           X_U_k=0._jprb

!-----------Compute the secant of the sun zenith angle at the surface-----------

           IF(raytracing%pathsun(ilevsur,prof).NE.1._jprb)THEN
             raytracing_k%pathsun(ilevsur,j)=raytracing_k%pathsun(ilevsur,j)+ZENSUN_k        * &
                                & (1._jprb/raytracing%pathsun(ilevsur,prof))                   * &
                                & (1._jprb/SQRT(raytracing%pathsun(ilevsur,prof)**2-1._jprb)) 
             ZENSUN_k=0._jprb
           ELSE
             ZENSUN_k=0._jprb
           ENDIF

!-----------Compute the secant of the satellite viewing angle at the surface----

            IF(raytracing%pathsat(ilevsur,prof).NE.1._jprb)THEN
              raytracing_k%pathsat(ilevsur,j)=raytracing_k%pathsat(ilevsur,j)+ZENSAT_k        * &
                                 & (1._jprb/raytracing%pathsat(ilevsur,prof))                  * &
                                 & (1._jprb/SQRT(raytracing%pathsat(ilevsur,prof)**2-1._jprb)) 
              ZENSAT_k=0._jprb
            ELSE
              ZENSAT_k=0._jprb
            ENDIF

!-----------Compute the wind speed----------------------------------------------
            IF ( profiles(prof)%s2m%u /= 0._jprb .AND. profiles(prof)%s2m%v /= 0._jprb ) THEN
              profiles_k(j)%s2m%u=profiles_k(j)%s2m%u+WINDSP_k*profiles(prof)%s2m%u/sunglint(prof)%windsp
              profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+WINDSP_k*profiles(prof)%s2m%v/sunglint(prof)%windsp

              WINDSP_k=0._jprb
            ELSE IF (profiles(prof)%s2m%u==0._jprb.AND.profiles(prof)%s2m%v==0._jprb)THEN
              profiles_k(j)%s2m%u=profiles_k(j)%s2m%u+WINDSP_k/SQRT(2._jprb)
              profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+WINDSP_k/SQRT(2._jprb)
              WINDSP_k=0._jprb

            ELSE IF(profiles(prof)%s2m%u==0._jprb.AND.profiles(prof)%s2m%v/=0._jprb)THEN
              profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+WINDSP_k
              WINDSP_k=0._jprb
            ELSE IF(profiles(prof)%s2m%u/=0._jprb.AND.profiles(prof)%s2m%v==0._jprb)THEN
              profiles_k(j)%s2m%u=profiles_k(j)%s2m%u+WINDSP_k
              WINDSP_k=0._jprb
            END IF

!-----------Compute the angle between the wind direction and the U axis-------
        if( profiles(prof)%s2m%u >0._jprb.and. profiles(prof)%s2m%v >=0._jprb)then

          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else if( profiles(j)%s2m%u <0._jprb.and. profiles(j)%s2m%v >=0._jprb)then
          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else if( profiles(j)%s2m%u <0._jprb .and.profiles(j)%s2m%v <=0._jprb)then

          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else if( profiles(j)%s2m%u >=0._jprb .and. profiles(j)%s2m%v <0._jprb)then

          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else if( profiles(j)%s2m%u ==0._jprb .and. profiles(j)%s2m%v >0._jprb)then

          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else if( profiles(j)%s2m%u ==0._jprb .and. profiles(j)%s2m%v <0._jprb)then

          profiles_k(j)%s2m%v=profiles_k(j)%s2m%v+(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%u*WANGL_k 

          profiles_k(j)%s2m%u=profiles_k(j)%s2m%u-(1._jprb/(profiles(prof)%s2m%u**2+profiles(prof)%s2m%v**2))*&
                    & profiles(prof)%s2m%v*WANGL_k 

        else
          WANGL_k    =0._jprb
        ENDIF

            ENDIF
          ENDIF
        ENDIF
  
      ENDDO

      sunglint_k(:)%GLINT = 0._jprb
      sunglint_k(:)%OMEGA = 0._jprb

IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_K',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_refsun_k 
