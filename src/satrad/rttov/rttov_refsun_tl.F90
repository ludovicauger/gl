      Subroutine rttov_refsun_tl(                                              &
      nprofiles,                                                               &
      profiles,                                                                &
      profiles_tl,                                                             &
      coef,                                                                    &
      aux,                                                                     &
      sunglint,                                                                &
      sunglint_tl,                                                             &
      raytracing,                                                              &
      raytracing_tl)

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
!     the Joint North Sea Wave Project (JONSWAP) wave spectral model. 
!     The total variance of the slope of the facet is obtained from the  
!     frequency spectrum of the surface wave and the inverse function of the 
!     dispersive relation of the full-gravityity-capillary wave.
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
      integer(kind=jpim), intent(in):: nprofiles           ! Number of processed profiles

!       Array arguments with intent in:
                                                ! the inclusion of solar
                                                ! radiation

      type(profile_type)    ,intent(in)   :: profiles   (nprofiles)
      type(profile_type)    ,intent(in)   :: profiles_tl(nprofiles)
      type(profile_aux)     ,intent(in)   :: aux        (nprofiles)
      type(raytracing_type) ,intent(in)   :: raytracing
      type(raytracing_type) ,intent(in)   :: raytracing_tl
      type(sunglint_type)   ,intent(in)   :: sunglint(nprofiles)
      type(sunglint_type)   ,intent(out)  :: sunglint_tl(nprofiles)
      Type(rttov_coef)      ,Intent(in)   :: coef 

!INTF


!     end of subroutine arguments

!       Local arrays

      real  (Kind=jprb) ::  psi_tl(coef%ws_nomega)   ! The frequency spectrum of the surface wave
      real  (Kind=jprb) ::  ff_tl (coef%ws_nomega)   ! Working space


!       Local scalars:
      integer(Kind=jpim) :: j,jj,i,n,m,np,ilevsur,ilevwrt


      real  (Kind=jprb) ::  csi_tl      ! Angle between the zenith and the projection of the
                                        ! incident ray on the x-z plane
      real  (Kind=jprb) ::  alfa_tl     ! Angle between the incident ray and the x-z plane
      real  (Kind=jprb) ::  c_shad_tl   ! The average magnitude of tan(alfa)
      real  (Kind=jprb) ::  p_prime_tl  ! The probability density of tan(alfa)
      real  (Kind=jprb) ::  pxy_gammaxy_tl ! The joint  probability density of the along-view and
                                        ! cross view slope
      real  (Kind=jprb) ::  rqs_tl      ! Effective distribution function
      real  (Kind=jprb) ::  gamma_sq_tl ! Total variance of the slope of the facet
      real  (Kind=jprb) ::  gamma_o_tl  ! The mean square of the along-view (X axis) slope
      real  (Kind=jprb) ::  gamma_p_tl  ! The mean square of the cross-view (Y axis) slope
      real  (Kind=jprb) ::  g_shad_tl   ! Normalization function
      real  (Kind=jprb) ::  gammax_tl   ! The x-slope of the facet
      real  (Kind=jprb) ::  theta_fi    ! First order shadowing factor for the reflected ray
      real  (Kind=jprb) ::  theta_csi   ! First ordesr shadowing factor for the incident ray
      real  (Kind=jprb) ::  q_shad_tl   ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_a_tl ! Second order shadowing factor
      real  (Kind=jprb) ::  q_shad_b_tl ! Second order shadowing factor
      real  (Kind=jprb) ::  zensat_tl   ! Zenith angle of satellite viewing angle at surface
      real  (Kind=jprb) ::  zensun_tl   ! Zenith angle of sun at surface
      real  (Kind=jprb) ::  omega_1     ! Frequency of the surface wave
      real  (Kind=jprb) ::  fac1_tl
      real  (Kind=jprb) ::  a_shad_tl
      real  (Kind=jprb) ::  b_shad_tl
      real  (Kind=jprb) ::  lambda_a_tl
      real  (Kind=jprb) ::  lambda_b_tl
      real  (Kind=jprb) ::  x_u_tl
      real  (Kind=jprb) ::  alfa1_tl
      real  (Kind=jprb) ::  k
      real  (Kind=jprb) ::  sigma_a
      real  (Kind=jprb) ::  sigma_b
      real  (Kind=jprb) ::  omega_m_tl
      real  (Kind=jprb) ::  sigma
      real  (Kind=jprb) ::  beta_tl
      real  (Kind=jprb) ::  windsp_tl      ! Wind speed
      real  (Kind=jprb) ::  wangl_tl
      real  (Kind=jprb) ::  s2_tl,s4_tl,sa_tl,sb_tl
      real  (Kind=jprb) ::  bb,aa,hinc,fac,erfc,epsilon
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!-----end of header-------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_TL',0_jpim,ZHOOK_HANDLE)
      epsilon  = deg2rad*0.2659_jprb
      fac      = sqrt(2_jpim*pi)

      sunglint_tl(:)%glint = 0._jprb
      sunglint_tl(:)%omega = 0._jprb



      do J=1,nprofiles

        if(profiles(j)%addsolar)then

          if(profiles(j)%skin%surftype==surftype_sea)then  !Water surface type
!-----------Compute the angle between the wind direction and the U axis-------

        if( profiles(j)%s2m%u >0._jprb.and. profiles(j)%s2m%v >=0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else if( profiles(j)%s2m%u <0._jprb.and. profiles(j)%s2m%v >=0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else if( profiles(j)%s2m%u <0._jprb.and.profiles(j)%s2m%v <=0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else if( profiles(j)%s2m%u >=0._jprb.and. profiles(j)%s2m%v <0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else if( profiles(j)%s2m%u ==0._jprb.and. profiles(j)%s2m%v >0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else if( profiles(j)%s2m%u ==0._jprb.and. profiles(j)%s2m%v <0._jprb)then
          wangl_tl    =(1._jprb/(profiles(j)%s2m%u**2_jpim+profiles(j)%s2m%v**2_jpim))*                    &
                       (profiles(j)%s2m%u*profiles_tl(j)%s2m%v-profiles(j)%s2m%v*profiles_tl(j)%s2m%u)
        else
          wangl_tl    =0._jprb
        endif


!-----------Compute the wind speed----------------------------------------------


           if ( profiles(j)%s2m%u /= 0._jprb.and. profiles(j)%s2m%v /= 0._jprb ) then
             windsp_tl  =(profiles(j)%s2m%u*profiles_tl(j)%s2m%u+profiles(j)%s2m%v*profiles_tl(j)%s2m%v)          / &
             sunglint(j)%windsp
           else if (profiles(j)%s2m%u==0._jprb.and.profiles(j)%s2m%v==0._jprb)then
             windsp_tl = (profiles_tl(j)%s2m%u+profiles_tl(j)%s2m%v)/SQRT(2._jprb)
           else if(profiles(j)%s2m%u==0._jprb.and.profiles(j)%s2m%v/=0._jprb)then
             windsp_tl =profiles_tl(j)%s2m%v
           else if(profiles(j)%s2m%u/=0._jprb.and.profiles(j)%s2m%v==0._jprb)then
             windsp_tl =profiles_tl(j)%s2m%u
           end if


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

!-----------Compute the secant of the satellite viewing angle at the surface----


            if(raytracing%pathsat(ilevsur,j).ne.1)then
              zensat_tl=raytracing_tl%pathsat(ilevsur,j)*(1._jprb/raytracing%pathsat(ilevsur,j))             * & 
                    (1._jprb/SQRT(raytracing%pathsat(ilevsur,j)**2_jpim-1._jprb))
            else
              zensat_tl=0._jprb
            endif



!-----------Compute the secant of the sun zenith angle at the surface-----------


            if(raytracing%pathsun(ilevsur,j).ne.1._jprb)then
            zensun_tl=raytracing_tl%pathsun(ilevsur,j)*(1._jprb/raytracing%pathsun(ilevsur,j))               * &
                  (1._jprb/SQRT(raytracing%pathsun(ilevsur,j)**2_jpim-1._jprb))
            else
              zensun_tl=0._jprb
            endif

            if(sunglint(j)%windsp==0._jprb)then

#ifndef SV2
              if(sunglint(j)%zensat==sunglint(j)%zensun.and.sunglint(j)%dazng==PI)then
                sunglint_tl%glint=0._jprb
              else
                sunglint_tl%glint=0._jprb
              endif
#else
              sunglint_tl%glint=0._jprb
#endif
            else if(sunglint(j)%windsp/=0._jprb)then


!-----------Set up some parameters used to define the JONSWAP frequency -------
!           spectrum of the surface wave                                       |
!------------------------------------------------------------------------------

            x_u_tl = profiles_tl(j)%s2m%wfetc*gravity/sunglint(j)%windsp**2_jpim                            - &
                             2._jprb*windsp_tl*profiles(j)%s2m%wfetc*gravity/sunglint(j)%windsp**3_jpim
            alfa1_tl  = -0.22_jprb*0.076_jprb*sunglint(j)%x_u**(-1.22_jprb)*X_U_tl
            k      = 3.3_jprb
            sigma_a= 0.07_jprb
            sigma_b= 0.09_jprb
            omega_m_tl= -windsp_tl*2_jprb*PI*(3.5_jprb*(gravity/sunglint(j)%windsp**2_jpim)                 * &
                                                        (1._jprb/sunglint(j)%x_u**0.33_jprb))  - &
                      x_u_tl*0.33_jprb*2_jprb*PI*(3.5_jprb*(gravity/sunglint(j)%windsp)*(1._jprb/sunglint(j)%x_u**1.33_jprb)) 


!-----------Compute the total variance of the slope of the facet---------------
!                                                                              |
!           To compute the total variance of the slope of the facet (or the    |
!           total variance of the displacement of the water surface) the       |
!           knowledge of the frequency spectrum of the surface wave and the    |
!           inverse function of the dispersive relation of the full-gravityity-   |
!           capillary wave is needed.                                          |
!                                                                              |
!           The dispersive relation of the full-gravityity-capillary wave is      |
!           written as:                                                        |
!                                                                              |
!           omega_1(k)=k*sqrt((gravity/k+gamma*k/ro)*tanh(h*k))                   |
!                                                                              |
!           k    = wave-number                                                 |
!           gamma= surface-tension constant                                    |
!           ro   = density of water                                            |
!           h    = water depth                                                 |
!                                                                              |
!           The inverse function of the dispersive relation of the             |
!           full-gravityity-capillary wave has been pre-computed numerically      |
!           using the following parameters:                                    |
!                                                                              |
!           gamma = 0.00735  [N/m]                                             |
!           ro    = 999.1    [kg/m^3]                                          |
!           h     = 50       [m]                                               |
!                                                                              |
!           The frequency spectrum (PSI) of the surface wave is computed       |
!           using the JONSWAP wave-spectral model.                             |
!                                                                              |
!           The total variance of the slope is then evaluated by integrating   |
!           the quantity (psi*k_omega**2):                                     |
!                                                                              |
!                     -infinity                                                |
!                    -                                                         |
!           gamma_sq=- (k_omega(omega_1)**2*psi(omega_1))  d omega_1           |
!                    -                                                         |
!                   -zero                                                      |
!                                                                              |
!           The integral is computed applying Simpson's rule using 302         | 
!           quadrature points.                                                 |
!                                                                              |
!------------------------------------------------------------------------------

!-----------Compute the frequency spectrum of the surface wave------------------

            do I=1,coef%ws_nomega
              omega_1=(i-1)/10._jprb

              if(omega_1<=sunglint(j)%omega_m)sigma=sigma_a
              if(omega_1>sunglint(j)%omega_m) sigma=sigma_b



              beta_tl=omega_m_tl*sunglint(j)%beta(i)*omega_1*(omega_1-sunglint(j)%omega_m)        / &
                   (sigma**2_jpim*sunglint(j)%omega_m**3_jpim)

              if(i==1)then
                psi_tl(i)=0._jprb
              else
                psi_tl(i)=alfa1_tl*sunglint(j)%psi(i)/sunglint(j)%alfa1                           + &
                       beta_tl*sunglint(j)%psi(i)*LOG(k)                                - &
                       omega_m_tl*sunglint(j)%psi(i)*5._jprb*sunglint(j)%omega_m**3_jpim/(omega_1**4_jpim)
              endif

              FF_tl (i)=psi_tl(i)*coef%ws_k_omega(i)**2_jpim
            endDO


!-----------Compute the Simpson's integral--------------------------------------

            bb    = 301._jprb
            aa    = 0._jprb
            np    = 1501
            hinc  = (bb - aa)/float(2*np)
            sa_tl = ff_tl(1)
            sb_tl = ff_tl(coef%ws_nomega)

            s4_tl=0._jprb
            DO I=1,NP
              jj=2*I - 1
              s4_tl=s4_tl+ff_tl(jj)
            endDO

            S2_tl=0._jprb
            DO I=1,NP
              jj=2*I
              s2_tl=s2_tl+ff_tl(jj)
            endDO
          
            gamma_sq_tl=hinc/3.0_jprb * (sa_tl + sb_tl + 4.0_jprb*s4_tl + 2.0_jprb*s2_tl)

!-------------------------------------------------------------------------------


!-----------Compute the rms of the slope of the facet along the X (gamma_O)---- 
!           and Y (gamma_P) axis.                                              |
!------------------------------------------------------------------------------


            gamma_O_tl=GAMMA_SQ_tl*(2._jprb+cos(2._jprb*sunglint(j)%wangl))/(8._jprb*sunglint(j)%gamma_O)          - &
                    wangl_tl*sin(2._jprb*sunglint(j)%wangl)*sunglint(j)%gamma_sq/(4._jprb*sunglint(j)%gamma_O)



            gamma_P_tl=GAMMA_SQ_tl*(2._jprb-cos(2*sunglint(j)%wangl))/(8._jprb*sunglint(j)%gamma_P)          + &
                    wangl_tl*sin(2._jprb*sunglint(j)%wangl)*sunglint(j)%gamma_sq/(4._jprb*sunglint(j)%gamma_P)




!-----------Obtain angles csi and alfa------------------------------------------

             csi_tl = zensun_tl*cos(PI-sunglint(j)%dazng*deg2rad)*(1._jprb/(cos(sunglint(j)%zensun))**2_jpim)  * &
                       1._jprb/(1._jprb+( tan(sunglint(j)%zensun)* cos(PI-sunglint(j)%dazng*deg2rad))**2_jpim)


            if((sin(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim.NE.1._jprb)then
              alfa_tl = zensun_tl* (cos(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad)      * &
                     (1._jprb/SQRT(1-(sin(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim))) 
            else if((sin(sunglint(j)%zensun)* sin(PI-sunglint(j)%dazng*deg2rad))**2_jpim==1._jprb)then
              alfa_tl    =0._jprb
            endif


            if ((sunglint(j)%csi+sunglint(j)%zensat)>=0._jprb)then
              sunglint_tl(j)%omega= (csi_tl+zensat_tl)/2._jprb
            else if ((sunglint(j)%csi+sunglint(j)%zensat)<0._jprb)then
              sunglint_tl(j)%omega=-(csi_tl+zensat_tl)/2._jprb
            endif

!-----------Compute the value of the function that represents the shadowing  --
!           of the incident and reflected ray                                  |
!------------------------------------------------------------------------------

!-----------First order shadowing (the slope of the facet is negative)---------


            gammax_tl      =(1._jprb/(cos((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb))**2_jpim)*(csi_tl-zensat_tl)/2._jprb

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


            if((sunglint(j)%zensat*sunglint(j)%csi)<=0._jprb)then

              if(sunglint(j)%zensat==0._jprb.and.sunglint(j)%csi==0._jprb)then
                Q_shad_tl=0._jprb

              else if(sunglint(j)%zensat>=abs(sunglint(j)%csi))then

                a_shad_tl  =-zensat_tl*(1._jprb/(sin(sunglint(j)%zensat))**2_jpim)*(1._jprb/sunglint(j)%gamma_O)  - &
                         gamma_O_tl*(1._jprb/tan(sunglint(j)%zensat))*(1._jprb/sunglint(j)%gamma_O**2_jpim)
                lambda_a_tl=-a_shad_tl                                             * &
                         (exp(-sunglint(j)%a_shad**2_jpim/2._jprb))*(1._jprb/(fac*sunglint(j)%a_shad**2_jpim))
                Q_shad_A_tl=-1._jprb/(1._jprb+sunglint(j)%lambda_a)**2_jpim*(lambda_a_tl)
                Q_shad_tl  =Q_shad_A_tl*theta_fi

              else if(abs(sunglint(j)%csi)>sunglint(j)%zensat)then

                if(sunglint(j)%csi>=0._jprb)then
                  b_shad_tl=(-1._jprb/(sin(sunglint(j)%csi))**2_jpim*1._jprb/sunglint(j)%gamma_O)*csi_tl          - &
                       ((1._jprb/tan(sunglint(j)%csi))   /sunglint(j)%gamma_O**2_jpim)*gamma_O_tl
                else if(sunglint(j)%csi<0._jprb)then
                  b_shad_tl=(1._jprb/(sin(abs(sunglint(j)%csi)))**2_jpim*1._jprb/sunglint(j)%gamma_O)*csi_tl      - &
                       ((1._jprb/tan(abs(sunglint(j)%csi)))   /sunglint(j)%gamma_O**2_jpim)*gamma_O_tl
                endif
                lambda_b_tl=-b_shad_tl                                             * &
                         (exp(-sunglint(j)%b_shad**2_jpim/2._jprb))*(1._jprb/(fac*sunglint(j)%b_shad**2_jpim))
                Q_shad_B_tl=-1._jprb/(1._jprb+sunglint(j)%lambda_b)**2_jpim*(lambda_b_tl)
                Q_shad_tl  =Q_shad_B_tl*theta_csi

              endif


            else if((sunglint(j)%zensat*sunglint(j)%csi)>0._jprb)then

              a_shad_tl=-zensat_tl*(1._jprb/(sin(sunglint(j)%zensat))**2_jpim)*(1._jprb/sunglint(j)%gamma_O)      - &
                      gamma_O_tl*(1._jprb/tan(sunglint(j)%zensat))*(1._jprb/sunglint(j)%gamma_O**2_jpim)

              if(sunglint(j)%csi>=0._jprb)then
                b_shad_tl=(-1._jprb/(sin(sunglint(j)%csi))**2_jpim*1._jprb/sunglint(j)%gamma_O)*csi_tl            - &
                       ((1._jprb/tan(sunglint(j)%csi))   /sunglint(j)%gamma_O**2_jpim)*gamma_O_tl
              else if(sunglint(j)%csi<0._jprb)then
                b_shad_tl=(1._jprb/(sin(abs(sunglint(j)%csi)))**2_jpim*1._jprb/sunglint(j)%gamma_O)*csi_tl        - &
                       ((1._jprb/tan(abs(sunglint(j)%csi)))   /sunglint(j)%gamma_O**2_jpim)*gamma_O_tl
              endif


              lambda_a_tl=-a_shad_tl                                               * &
                        (exp(-sunglint(j)%a_shad**2_jpim/2._jprb))*(1._jprb/(fac*sunglint(j)%a_shad**2_jpim))


              lambda_b_tl=-b_shad_tl                                               * &
                        (exp(-sunglint(j)%b_shad**2_jpim/2._jprb))*(1._jprb/(fac*sunglint(j)%b_shad**2_jpim))
  

              Q_shad_tl=-1._jprb/(1._jprb+sunglint(j)%lambda_a+sunglint(j)%lambda_b)**2_jpim*(lambda_a_tl+lambda_b_tl)

              Q_shad_tl=Q_shad_tl*theta_fi*theta_csi

            endif

!-------------------------------------------------------------------------------


!-----------Compute the probability density that the slope of the facet at ---- 
!           a certain point is gammax when the incident ray and the ray from   | 
!           the reflection of the incident ray on the local surface do not     |
!           intersect with any other surface.                                  |
!------------------------------------------------------------------------------


            if((cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))>=0._jprb)then
              c_shad_tl   = gamma_P_tl*abs(cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))      - &
                            csi_tl   *sunglint(j)%gamma_P* sin(sunglint(j)%csi)               - &
                            zensat_tl*sunglint(j)%gamma_P* sin(sunglint(j)%zensat)
            else if((cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))<0._jprb)then
              c_shad_tl   = gamma_P_tl*abs(cos(sunglint(j)%csi)+cos(sunglint(j)%zensat))      + &
                            csi_tl   *sunglint(j)%gamma_P* sin(sunglint(j)%csi)               + &
                            zensat_tl*sunglint(j)%gamma_P* sin(sunglint(j)%zensat)
            endif

            p_prime_tl=-alfa_tl*sunglint(j)%p_prime*tan(sunglint(j)%alfa)/(cos(sunglint(j)%alfa)        * &
                     sunglint(j)%c_shad)**2_jpim                                         + &
                     c_shad_tl*sunglint(j)%p_prime*((tan(sunglint(j)%alfa))**2_jpim                / &
                     sunglint(j)%c_shad**3_jpim-1._jprb/sunglint(j)%c_shad)

            g_shad_tl      = -csi_tl*                                                &
                 0.5_jprb*tan(sunglint(j)%zensat)/(cos((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb))**2_jpim     - &
                 zensat_tl*tan((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb)/(cos(sunglint(j)%zensat))**2_jpim  + &
                  0.5_jprb*zensat_tl*tan(sunglint(j)%zensat)/(COS((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb))**2_jpim

             fac1_tl= -alfa_tl*4._jprb*sunglint(j)%fac1*tan(sunglint(j)%alfa)                          - &
                     csi_tl *2._jprb*sunglint(j)%fac1*tan((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb)          + &
                     zensat_tl*2._jprb*sunglint(j)%fac1*tan((sunglint(j)%csi-sunglint(j)%zensat)/2._jprb)

             Pxy_gammaxy_tl =gamma_O_tl*sunglint(j)%Pxy_gammaxy                           * &
                          (sunglint(j)%gammax**2_jpim/sunglint(j)%gamma_O**3_jpim-1._jprb/sunglint(j)%gamma_O)    - &
                          gammax_tl *sunglint(j)%Pxy_gammaxy*sunglint(j)%gammax/sunglint(j)%gamma_O**2_jpim


            RQS_tl      = Q_shad_tl  * sunglint(j)%g_shad*sunglint(j)%p_prime*sunglint(j)%Pxy_gammaxy/ &
                                                               sunglint(j)%fac1     + &
                          g_shad_tl  * sunglint(j)%Q_shad*sunglint(j)%p_prime*sunglint(j)%Pxy_gammaxy/ &
                                                                sunglint(j)%fac1    + &
                          p_prime_tl * sunglint(j)%Q_shad*sunglint(j)%g_shad *sunglint(j)%Pxy_gammaxy/ &
                                                                sunglint(j)%fac1    + &
                       Pxy_gammaxy_tl* sunglint(j)%Q_shad*sunglint(j)%g_shad *sunglint(j)%p_prime    / &
                                                                  sunglint(j)%fac1  - &
                          fac1_tl    * sunglint(j)%Q_shad*sunglint(j)%g_shad *sunglint(j)%p_prime    * &
                                       sunglint(j)%Pxy_gammaxy/sunglint(j)%fac1**2_jpim

!-------------------------------------------------------------------------------


            sunglint_tl(j)%glint=rqs_tl  ! *PI*EPSILON**2

            endif

          endif
        endif
      enddo


IF (LHOOK) CALL DR_HOOK('RTTOV_REFSUN_TL',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_refsun_tl
