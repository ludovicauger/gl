!+  Adjoint of integration of radiative transfer equation in rttov.
!
SUBROUTINE RTINTAD &
!
  (knpf, kchan, kprof, knchpf, prad, ptb, prad_d, ptb_d,             &
  kinrad, ksat,                                                      &
  ems,   pref, tau,   tausfc,   b,   ba,   bs,   radov,   rado,   bdt,     &
  bdtr,   fcld,   radcl,   tbcl,                                     &
  ems_d, pref_d, tau_d, tausfc_d, b_d, ba_d, bs_d, radov_d, rado_d, bdt_d,   &
  bdtr_d, fcld_d, radcl_d, tbcl_d,nstype_d,nlevsf_d,fracps_d,&
  xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,nlevcd_d,fracpc,fracpc_d,&
  temp,temp_d,ta,ta_d,ts,ts_d,cldf,emis,emis1_d,plandfastem)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  ! Description:
  ! AD of routine to
  ! To perform integration of radiative transfer equation
  ! in rttov suite, calculating radiances and brightness temperature.
  !
  ! Method:
  ! See  J.R.EYRE :  ECMWF TECH MEM 176.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !          25/06/91.    Original code.  J.R.EYRE    *ECMWF*   
  !          21/08/00.    Emissivity and reflectivity handled separately. Steve English  
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jppf     ,&   ! Max no. profiles
  jplev  ,&     ! No. of pressure levels
  jpchpf ,&     ! Max no. of profs * chans used
  jphir    ,&   ! Max. no. of hirs channels
  ! Imported Scalar Variables with intent (in):
  njplev        ! No. of pressure levels

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knpf                 ! Number of profiles used
                                              ! ....... never used
  INTEGER(KIND=JPIM), INTENT(in) :: knchpf               ! Number of radiances 
                                              !   (chans * profs)
  INTEGER(KIND=JPIM), INTENT(in) :: ksat                 ! Satellite index
  INTEGER(KIND=JPIM), INTENT(in) :: kinrad               ! input switch: 1=rads 2=br.temps

  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: kchan(knchpf)        ! Channel indices for each rad
  INTEGER(KIND=JPIM), INTENT(in) :: kprof(knchpf)        ! Profile indices for each rad
  ! adjoint input arrays
  REAL(KIND=JPRB), INTENT(inout)    :: prad(knchpf)         ! Input array of radiances
  REAL(KIND=JPRB), INTENT(in)    :: ptb(knchpf)          ! Input array of brightness 
  ! Forward model
  REAL(KIND=JPRB), INTENT(in)   :: tau_d(knchpf,njplev) ! Transmittances from each level
                                              !   to space
  REAL(KIND=JPRB), INTENT(in)   :: tausfc_d(knchpf)     ! Transmittances from surface to
                                              ! space
  REAL(KIND=JPRB), INTENT(in)   :: prad_d(knchpf)        ! Input array of radiances
  REAL(KIND=JPRB), INTENT(in)   :: ptb_d(knchpf)         ! Input array of brightness 
                                              !   temperatures
  REAL(KIND=JPRB), INTENT(in)   :: ems_d(knchpf)         ! Surface emissivities 
  REAL(KIND=JPRB), INTENT(in)   :: b_d(knchpf,njplev)    ! PLANCK functions for 
                                              !   temperatures profiles
  REAL(KIND=JPRB), INTENT(in)   :: ba_d(knchpf)          ! PLANCK functions for
                                              !   surface air temp.
  REAL(KIND=JPRB), INTENT(in)   :: bs_d(knchpf)          ! PLANCK functions for 
                                              !   surface skin temp.
  REAL(KIND=JPRB), INTENT(in)   :: radov_d(knchpf,njplev)! Overcast radiances for cloud
                                              !   at each standard press. level
  REAL(KIND=JPRB), INTENT(in)   :: rado_d(knchpf)       ! Overcast radiances for given 
                                              !   cloud-top pressures
  REAL(KIND=JPRB), INTENT(in)   :: bdt_d(knchpf,njplev)  ! Stores upwelling radiation from
                                              !   atmosphere above each level.
        !bdt_d is not used but kept for similarity with other variables
  REAL(KIND=JPRB), INTENT(in)   :: bdtr_d(knchpf,njplev) ! Stores downwelling radiation at
                                              !   each level from atmosphere 
                                              !   above
  REAL(KIND=JPRB), INTENT(in)   :: fcld_d(knchpf)        ! Effective fractional cloud 
                                              !   cover for each chan * prof
  REAL(KIND=JPRB), INTENT(in)   :: radcl_d(knchpf)       ! Clear column radiances
  REAL(KIND=JPRB), INTENT(in)   :: tbcl_d(knchpf)        ! Clear column brightness 
                                              !   temperatures in K
        !tbcl_d is not used but kept for similarity with other variables

  ! Array  arguments with intent(out):
  ! adjoint arrays
  REAL(KIND=JPRB), INTENT(out)   :: tau(knchpf,njplev)  ! Transmittances from each level
                                              !   to space
  REAL(KIND=JPRB), INTENT(out)   :: tausfc(knchpf)      ! Transmittances from surface to
                                              ! space
  REAL(KIND=JPRB), INTENT(out)   :: ems(knchpf)          ! Surface emissivities 
  REAL(KIND=JPRB), INTENT(out)   :: b(knchpf,njplev)     ! PLANCK functions for 
                                              !   temperatures profiles
  REAL(KIND=JPRB), INTENT(out)   :: ba(knchpf)           ! PLANCK functions for
                                              !   surface air temp.
  REAL(KIND=JPRB), INTENT(out)   :: bs(knchpf)           ! PLANCK functions for 
                                              !   surface skin temp.
  REAL(KIND=JPRB), INTENT(out)   :: radov(knchpf,njplev)! Overcast radiances for cloud at
                                              !   each  standard pressure level
  REAL(KIND=JPRB), INTENT(out)   :: rado(knchpf)        ! Overcast radiances for given 
                                              !   cloud-top pressures
  REAL(KIND=JPRB), INTENT(out)   :: bdt(knchpf,njplev)   ! Stores upwelling radiation from
                                              !   atmosphere above each level.
  REAL(KIND=JPRB), INTENT(out)   :: bdtr(knchpf,njplev)  ! Stores downwelling radiation at
                                              !   each level from atmosphere 
                                              !   above
  REAL(KIND=JPRB), INTENT(out)   :: fcld(knchpf)         ! Effective fractional cloud 
                                              !   cover for each chan * prof
  REAL(KIND=JPRB), INTENT(out)   :: radcl(knchpf)        ! Clear column radiances
  REAL(KIND=JPRB), INTENT(out)   :: tbcl(knchpf)         ! Clear column brightness 

  REAL(KIND=JPRB), INTENT(inout) :: plandfastem(6,jppf)

                                              !   temperatures in K
        !tbcl is not calculated but kept for similarity with other variables

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: snad2(jppf)  ! Sine nadir angle squared
 REAL(KIND=JPRB) :: cnad2(jppf)  ! Cos nadir angle squared
 REAL(KIND=JPRB) :: czen(jppf)   ! Cosine zenith angle
 REAL(KIND=JPRB) :: czen2(jppf)  ! Cos zenith angle squared
 REAL(KIND=JPRB) :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER(KIND=JPIM) :: nstype_d(jppf)   ! Surface type index; 1=sea, 2=land.
 INTEGER(KIND=JPIM) :: nlevsf_d(jppf) ! Index of nearest std press level at/below surface
 REAL(KIND=JPRB)    :: fracps_d(jppf) ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL(KIND=JPRB)    :: surfw(jppf)    ! Surface windspeed m/s
 REAL(KIND=JPRB)    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER(KIND=JPIM) :: nlevcd_d(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL(KIND=JPRB)    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL(KIND=JPRB)    :: fracpc_d(jppf) ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL(KIND=JPRB)    :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB)    :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB)    :: ta(jppf)          ! Surface air temperature in K.
 REAL(KIND=JPRB)    :: ta_d(jppf)          ! Surface air temperature in K.
 REAL(KIND=JPRB)    :: ts(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB)    :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB)    :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL(KIND=JPRB)    :: emis(jpchpf)      ! Surface emissivity
 REAL(KIND=JPRB)    :: emis1_d(jpchpf)      ! Surface emissivity


  ! Local parameters:
  REAL(KIND=JPRB), PARAMETER :: ztaumn = 1.0E-8

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j
  INTEGER(KIND=JPIM) :: jj
  INTEGER(KIND=JPIM) :: ilev1
  INTEGER(KIND=JPIM) :: jlev
  INTEGER(KIND=JPIM) :: jlev1
  INTEGER(KIND=JPIM) :: iprof
  INTEGER(KIND=JPIM) :: icld
  REAL(KIND=JPRB)    :: za
  REAL(KIND=JPRB)    :: zic
  
  ! Local arrays:
  REAL(KIND=JPRB) :: zt(knchpf,njplev)
  REAL(KIND=JPRB) :: zt_d(knchpf,njplev)
  REAL(KIND=JPRB) :: zfrcpc(knchpf)
  REAL(KIND=JPRB) :: zbdt
  REAL(KIND=JPRB) :: zbdt_d
  REAL(KIND=JPRB) :: zbdtr
  REAL(KIND=JPRB) :: zbdtr_d
  REAL(KIND=JPRB) :: zfrac_d
  REAL(KIND=JPRB) :: pref_d(knchpf)       ! Surface reflectivities
  REAL(KIND=JPRB) :: pref(knchpf)         ! Surface reflectivities

!- End of header ------------------------------------------------------

  !* 6. Convert radiances to brightness temperatures.
  ! ------- --------- -- ---------- ------------
  IF (kinrad.EQ.2) THEN
     CALL brigvad(ptb, prad, ptb_d, prad_d, kchan, knchpf, ksat) ! cloudy
  ENDIF
  !
  !          NOTE: clear values are not an input
  !     call brigvtl(tbcl,radcl,tbcl_d,radcl_d,kchan,knchpf,ksat)
  !
  !     -----------------------------------------------------------------
  !* 5. Calculate (partly) cloudy radiances.
  !       --------- -------- ------ ---------
  DO j=1, knchpf
     radcl(j) = (1.-fcld_d(j)) *prad(j)
     rado(j)  = fcld_d(j)*prad(j)
     fcld(j)  = (rado_d(j)-radcl_d(j)) *prad(j)
  END DO
  !
  ! -----------------------------------------------------------------
  !* 4. Calculate overcast radiances.
  !       --------- -------- ---------
  !
  !* 4.2  Interpolate to given cloud-top pressures.
  !
  DO j = 1, knchpf
     iprof           = kprof(j)
     icld            = nlevcd_d(iprof)
     zfrac_d         = fracpc_d(iprof)
     radov(j,icld)   = (1.-zfrac_d)*rado(j)
     radov(j,icld-1) = zfrac_d*rado(j)
     zfrcpc(j)       = (radov_d(j,icld-1)-radov_d(j,icld)) *rado(j)
  END DO
  DO j = 1, knchpf
     iprof         = kprof(j)
     fracpc(iprof) = fracpc(iprof)+zfrcpc(j)
  END DO
  !
  !* 4.1  Add cloud emission to give overcast rads at all levels.
  !  (and store them all for possible use outside
  !  rttov, e.g. in cloud first-guess routine.)
  !
  DO j = 1, knchpf
     iprof       = kprof(j)
     jlev        = nlevcd_d(iprof)
     bdt(j,jlev) = radov(j,jlev)
     b(j,jlev)   = tau_d(j,jlev)*radov(j,jlev)
     tau(j,jlev) = b_d(j,jlev)*radov(j,jlev)
     jlev        = jlev-1
     bdt(j,jlev) = radov(j,jlev)
     b(j,jlev)   = tau_d(j,jlev)*radov(j,jlev)
     tau(j,jlev) = b_d(j,jlev)*radov(j,jlev)
  END DO
  ! *** this assumes black (non-reflective) cloud.
  !  non-black cloud could be added at this point
  !  quite easily, including reflection of
  !  downwelling radiation stored in bdtr.
  !
  ! -----------------------------------------------------------------
  !* 3.   Surface contribution.
  !       ------- ------------
  DO j = 1,knchpf
     ems(j)    = tausfc_d(j)*bs_d(j)*radcl(j)
     tausfc(j) = ems_d(j)*bs_d(j)*radcl(j)
     bs(j)     = ems_d(j)*tausfc_d(j)*radcl(j)
  END DO
  ! *** Solar reflection by surface could be added here
  !
  ! -----------------------------------------------------------------
  !* 2.   Atmospheric contribution.
  !       ----------- ------------
  ! near-surface layer + add upward and downward parts
  DO j = 1, knchpf
     ilev1  = nlevsf_d(kprof(j))-1
     IF (fracps_d(kprof(j)) < 0.) ilev1 = ilev1+1
     zbdt_d = 0.5*(ba_d(j)+b_d(j,ilev1))*(tau_d(j,ilev1)-tausfc_d(j))
     IF (tausfc_d(j) > ztaumn) THEN
        zic     = 1./(tau_d(j,ilev1)*tausfc_d(j))
        zbdtr_d = bdtr_d(j,ilev1) + zbdt_d*zic
     ELSE
        zbdtr_d = bdtr_d(j,ilev1)
     ENDIF
     zbdt          = radcl(j)
     zbdtr         = tausfc_d(j)**2*pref_d(j)*radcl(j)
     tausfc(j)     = tausfc(j) +2.*tausfc_d(j)*zbdtr_d*pref_d(j)*radcl(j)
     pref(j)       = tausfc_d(j)**2*zbdtr_d*radcl(j)
     bdt(j,ilev1)  = bdt(j,ilev1) +zbdt
     bdtr(j,ilev1) = zbdtr
     za            = 0.
     IF (tausfc_d(j) > ztaumn) THEN
        zic  = 1./(tau_d(j,ilev1)*tausfc_d(j))
        zbdt = zbdt + zic*zbdtr
        za   = -zbdt_d*zic**2*zbdtr
     ENDIF
     tau(j,ilev1) = tau(j,ilev1) +tausfc_d(j)*za
     tausfc(j)    = tausfc(j)    +tau_d(j,ilev1)*za
     za           = 0.5*(tau_d(j,ilev1)-tausfc_d(j))*zbdt
     ba(j)        = za
     b(j,ilev1)   = b(j,ilev1)   +za
     za           = 0.5*(ba_d(j)+b_d(j,ilev1))*zbdt
     tau(j,ilev1) = tau(j,ilev1) +za
     tausfc(j)    = tausfc(j)    -za
  END DO
  ! Layers between standard pressure levels
  DO jlev = njplev, 2, -1
     jlev1 = jlev-1
     DO j = 1,knchpf
        zbdt_d       = 0.5*(b_d(j,jlev)+b_d(j,jlev1))         &
                          *(tau_d(j,jlev1)-tau_d(j,jlev))
        zbdt         = 0.
        zbdtr        = bdtr(j,jlev)
        bdtr(j,jlev1)= bdtr(j,jlev1) +zbdtr
        za           = 0.
        IF (tau_d(j,jlev) > ztaumn) THEN
           zic       = 1./(tau_d(j,jlev)*tau_d(j,jlev1))
           zbdt      = zbdt  +zbdtr*zic
           za        = -zbdt_d*zic**2*zbdtr
        ENDIF
        tau(j,jlev)  = tau(j,jlev)  +tau_d(j,jlev1)*za
        tau(j,jlev1) = tau(j,jlev1) +tau_d(j,jlev)*za
        bdt(j,jlev1) = bdt(j,jlev1) +bdt(j,jlev)
        zbdt         = zbdt         +bdt(j,jlev)
        za           = 0.5*(tau_d(j,jlev1)-tau_d(j,jlev))*zbdt
        b(j,jlev)    = b(j,jlev)    +za
        b(j,jlev1)   = b(j,jlev1)   +za
        za           = 0.5*(b_d(j,jlev)+b_d(j,jlev1))*zbdt
        tau(j,jlev)  = tau(j,jlev)  -za
        tau(j,jlev1) = tau(j,jlev1) +za
     END DO
  END DO
  ! Layer above top pressure level
  DO j = 1,knchpf
     bdt(j,1) = bdt(j,1)  +bdtr(j,1)/tau_d(j,1)
     tau(j,1) = tau(j,1)  -(bdtr_d(j,1)/tau_d(j,1))*bdtr(j,1)
     b(j,1)   = b(j,1)    +(1.-tau_d(j,1))*bdt(j,1)
     tau(j,1) = tau(j,1)  -b_d(j,1)*bdt(j,1)
  END DO
  !
  ! -----------------------------------------------------------------
  !* 1.   Set up planck functions, etc.
  !       --- -- ------ ---------  ---
  ! 
  !* 1.3  Set up cloud fractional coverage
  ! currently: same for all hirs channels, 0 for mw channels
  ! 
  DO j = 1, knchpf
     IF (kchan(j) <= jphir) THEN
        jj       = kprof(j)
        cldf(jj) = cldf(jj)  +fcld(j)
     ENDIF
  END DO
  !
  !* 1.2  Set up surface emissivities.
  !
  CALL emissad(knchpf, kchan, kprof, tausfc, tausfc_d, ems, pref, ksat, &
               nstype_d,xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,&
               ts,emis,ts_d,emis1_d,plandfastem)
  !
  !* 1.1  Convert all temperatures to planck functions.
  !
  DO j = 1, knchpf
     iprof = kprof(j)
     DO jlev = 1, njplev
        zt(j,jlev)   = 0.
        zt_d(j,jlev) = temp_d(jlev,iprof)
     END DO
  END DO
  DO jlev = 1, njplev
     CALL plncxad(b(1:knchpf,jlev),kchan,zt(1:knchpf,jlev),       &
          b_d(1:knchpf,jlev),zt_d(1:knchpf,jlev),knchpf,ksat)
  END DO
  DO j = 1, knchpf
     iprof = kprof(j)
     DO jlev = 1, njplev
        temp(jlev,iprof) = temp(jlev,iprof)  +zt(j,jlev)
     END DO
  END DO
  ! Surface air and skin temperatures
  DO j = 1, knchpf
     zt(j,1)   = 0.
     zt_d(j,1) = ta_d(kprof(j))
  END DO
  CALL plncxad(ba, kchan, zt, ba_d, zt_d, knchpf, ksat)
  DO j = 1, knchpf
     iprof     = kprof(j)
     ta(iprof) = ta(iprof)  +zt(j,1)
  END DO
  DO j = 1,knchpf
     zt(j,1)   = 0.
     zt_d(j,1) = ts_d(kprof(j))
  END DO
  CALL plncxad(bs, kchan, zt, bs_d, zt_d, knchpf, ksat)
  DO j = 1,knchpf
     iprof     = kprof(j)
     ts(iprof) = ts(iprof)  +zt(j,1)
  END DO
!
! -----------------------------------------------------------------
!
  RETURN
END SUBROUTINE RTINTAD
