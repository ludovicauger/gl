!+  Tangent Linear of integration of radiative transfer equation in rttov.
!
SUBROUTINE RTINTTL &
!
     (knpf, kchan, kprof, knchpf, prad, ptb, prad_d, ptb_d, ksat, ems, refl, &
    tau, tausfc, b, ba, bs, radov, rado, bdt, bdtr, fcld, radcl, tbcl, &
    ems_d, refl_d, tau_d, tausfc_d, b_d, ba_d, bs_d, radov_d, rado_d, bdt_d,   &
     bdtr_d, fcld_d, radcl_d, tbcl_d,nstype_d,nlevsf_d,fracps_d,&
     xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,nlevcd_d,fracpc,fracpc_d,&
     temp,temp_d,ta,ta_d,ts,ts_d,cldf,emis,emis1_d,plandfastem)

#include "tsmbkind.h" 

  ! Description:
  ! TL of routine to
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
  jphir    ,&   ! Max. no. of hirs channels
  jpchpf ,&     ! Max no. of profs * chans used

  ! Imported Scalar Variables with intent (in):
  njplev        ! No. of pressure levels

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER_M, INTENT(in) :: knpf                 ! Number of profiles used
                                              ! ...... never used
  INTEGER_M, INTENT(in) :: knchpf               ! Number of radiances 
                                              !   (chans * profs)
  INTEGER_M, INTENT(in) :: ksat                 ! Satellite index
                 

  ! Array  arguments with intent(in):
  INTEGER_M, INTENT(in) :: kchan(knchpf)        ! Channel indices for each rad
  INTEGER_M, INTENT(in) :: kprof(knchpf)        ! Profile indices for each rad
  ! Tangent linear input arrays
  REAL_B, INTENT(in)    :: tau(knchpf,njplev)  ! Transmittances from each level
                                              !   to space
  REAL_B, INTENT(inout)    :: tausfc(knchpf)      ! Transmittances from surface to
                                              ! space
  ! Forward model
  REAL_B, INTENT(in)   :: tau_d(knchpf,njplev) ! Transmittances from each level
                                              !   to space
  REAL_B, INTENT(in)   :: tausfc_d(knchpf)     ! Transmittances from surface to
                                              ! space
  REAL_B, INTENT(in)   :: prad_d(knchpf)        ! Input array of radiances
  REAL_B, INTENT(in)   :: ptb_d(knchpf)         ! Input array of brightness 
                                              !   temperatures
  REAL_B, INTENT(in)   :: ems_d(knchpf)         ! Surface emissivities 
  REAL_B, INTENT(in)   :: refl_d(knchpf)        ! Surface reflectivities

  REAL_B, INTENT(in)   :: b_d(knchpf,njplev)    ! PLANCK functions for 
                                              !   temperatures profiles
  REAL_B, INTENT(in)   :: ba_d(knchpf)          ! PLANCK functions for
                                              !   surface air temp.
  REAL_B, INTENT(in)   :: bs_d(knchpf)          ! PLANCK functions for 
                                              !   surface skin temp.
  REAL_B, INTENT(in)   :: radov_d(knchpf,njplev)! Overcast radiances for cloud
                                              !   at each standard press. level
  REAL_B, INTENT(in)   :: rado_d(knchpf)       ! Overcast radiances for given 
                                              !   cloud-top pressures
  REAL_B, INTENT(in)   :: bdt_d(knchpf,njplev)  ! Stores upwelling radiation from
                                              !   atmosphere above each level.
        !bdt_d is not used but kept for similarity with other variables
  REAL_B, INTENT(in)   :: bdtr_d(knchpf,njplev) ! Stores downwelling radiation at
                                              !   each level from atmosphere 
                                              !   above
  REAL_B, INTENT(in)   :: fcld_d(knchpf)        ! Effective fractional cloud 
                                              !   cover for each chan * prof
  REAL_B, INTENT(in)   :: radcl_d(knchpf)       ! Clear column radiances
  REAL_B, INTENT(in)   :: tbcl_d(knchpf)        ! Clear column brightness 
                                              !   temperatures in K

  ! Array  arguments with intent(out):
  ! Tangent linear arrays
  REAL_B, INTENT(out)   :: prad(knchpf)         ! Output array of radiances
  REAL_B, INTENT(out)   :: ptb(knchpf)          ! Output array of brightness 
                                              !   temperatures
  REAL_B, INTENT(out)   :: ems(knchpf)          ! Surface emissivities 
  REAL_B, INTENT(out)   :: refl(knchpf)         ! Surface reflectivities

  REAL_B, INTENT(out)   :: b(knchpf,njplev)     ! PLANCK functions for 
                                              !   temperatures profiles
  REAL_B, INTENT(out)   :: ba(knchpf)           ! PLANCK functions for
                                              !   surface air temp.
  REAL_B, INTENT(out)   :: bs(knchpf)           ! PLANCK functions for 
                                              !   surface skin temp.
  REAL_B, INTENT(out)   :: radov(knchpf,njplev)! Overcast radiances for cloud at
                                              !   each  standard pressure level
  REAL_B, INTENT(out)   :: rado(knchpf)        ! Overcast radiances for given 
                                              !   cloud-top pressures
  REAL_B, INTENT(out)   :: bdt(knchpf,njplev)   ! Stores upwelling radiation from
                                              !   atmosphere above each level.
  REAL_B, INTENT(out)   :: bdtr(knchpf,njplev)  ! Stores downwelling radiation at
                                              !   each level from atmosphere 
                                              !   above
  REAL_B, INTENT(out)   :: fcld(knchpf)         ! Effective fractional cloud 
                                              !   cover for each chan * prof
  REAL_B, INTENT(out)   :: radcl(knchpf)        ! Clear column radiances
  REAL_B, INTENT(out)   :: tbcl(knchpf)         ! Clear column brightness 
                                              !   temperatures in K

  REAL_B, INTENT(inout) :: plandfastem(6,jppf)

 REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL_B :: snad2(jppf)  ! Sine nadir angle squared
 REAL_B :: cnad2(jppf)  ! Cos nadir angle squared
 REAL_B :: czen(jppf)   ! Cosine zenith angle
 REAL_B :: czen2(jppf)  ! Cos zenith angle squared
 REAL_B :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER_M :: nstype_d(jppf) ! Surface type index; 1=sea, 2=land.
 INTEGER_M :: nlevsf_d(jppf) ! Index of nearest std press level at/below surface
 REAL_B    :: fracps_d(jppf) ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: surfw(jppf)    ! Surface windspeed m/s
 REAL_B    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER_M :: nlevcd_d(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL_B    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B    :: fracpc_d(jppf) ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B    :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL_B    :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL_B    :: ta(jppf)          ! Surface air temperature in K.
 REAL_B    :: ta_d(jppf)          ! Surface air temperature in K.
 REAL_B    :: ts(jppf)          ! Surface skin temperature in K.
 REAL_B    :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL_B    :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL_B    :: emis(jpchpf)      ! Surface emissivity
 REAL_B    :: emis1_d(jpchpf)      ! Surface emissivity


  ! Local parameters:
  REAL_B, PARAMETER :: ztaumn = 1.0E-8

  ! Local scalars:
  INTEGER_M :: j
  INTEGER_M :: ilev1
  INTEGER_M :: jlev
  INTEGER_M :: jlev1
  INTEGER_M :: iprof
  INTEGER_M :: icld
  REAL_B    :: zic
  
  ! Local arrays:
  REAL_B :: zt(knchpf)
  REAL_B :: zt_d(knchpf)
  REAL_B :: zbdt
  REAL_B :: zbdt_d
  REAL_B :: zbdtr
  REAL_B :: zbdtr_d
  REAL_B :: zfrac_d

!- End of header ------------------------------------------------------

  !
  !-----------------------------------------------------------------
  !* 1.   Set up planck functions, etc.
  ! -----------------------------------------------------------------
  !
  !* 1.1  Convert all temperatures to planck functions.
  !
  DO  jlev=1, njplev
     DO  j=1,knchpf
        zt(j)   = temp(jlev,kprof(j))
        zt_d(j) = temp_d(jlev,kprof(j))
     END DO
     CALL plncxtl(b(1:knchpf,jlev), kchan, zt, &
          b_d(1:knchpf,jlev), zt_d, knchpf, ksat)
  END DO

  ! Surface air and skin temperatures
  DO  j=1,knchpf
     zt(j)   = ta(kprof(j))
     zt_d(j) = ta_d(kprof(j))
  END DO
  CALL plncxtl(ba, kchan, zt, ba_d, zt_d, knchpf, ksat)
  DO  j=1,knchpf
     zt(j)   = ts(kprof(j))
     zt_d(j) = ts_d(kprof(j))
  END DO
  CALL plncxtl(bs, kchan, zt, bs_d, zt_d, knchpf, ksat)
  !
  !* 1.2  Set up surface emissivities.
  !
  CALL emisstl(knchpf, kchan, kprof, tausfc, tausfc_d, ems, refl, ksat,&
               nstype_d,xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,&
               ts,emis,ts_d,emis1_d,plandfastem)
  !
  !* 1.3  Set up cloud fractional coverage
  ! currently: same for all hirs channels, 0 for mw channels
  !
  DO  j=1,knchpf
     IF (kchan(j) <= jphir)THEN
        fcld(j) = cldf(kprof(j))
     ELSE
        fcld(j) = 0.
     ENDIF
  END DO
  !
  ! -----------------------------------------------------------------
  !* 2.   Atmospheric contribution.
  ! -----------------------------------------------------------------
  ! Layer above top pressure level
  DO  j=1,knchpf
     bdt(j,1)  = b(j,1)*(1.-tau_d(j,1)) -   b_d(j,1)*tau(j,1)   ! Upward
     bdtr(j,1) = (bdt(j,1) - tau(j,1)*bdtr_d(j,1)) / tau_d(j,1) ! Downward
  END DO
  !
  ! Layers between standard pressure levels
  DO jlev = 2, njplev
     jlev1 = jlev-1
     DO j = 1, knchpf
        zbdt_d = 0.5*(b_d(j,jlev)+b_d(j,jlev1))*  &
                   (tau_d(j,jlev1)-tau_d(j,jlev))
        zbdt   = 0.5*((b(j,jlev)+b(j,jlev1))*        &
                      (tau_d(j,jlev1)-tau_d(j,jlev)) &
                  +(b_d(j,jlev)+b_d(j,jlev1))*       &
                      (tau(j,jlev1)-tau(j,jlev))) 
        bdt(j,jlev) = bdt(j,jlev1)+zbdt
        IF (tau_d(j,jlev) > ztaumn) THEN
           zic   = 1./(tau_d(j,jlev)*tau_d(j,jlev1))
           zbdtr = bdtr(j,jlev1) + (zbdt-(zbdt_d*zic)   &
                    *(tau(j,jlev)*tau_d(j,jlev1)        &
                    +tau_d(j,jlev)*tau(j,jlev1)))*zic
        ELSE
           zbdtr = bdtr(j,jlev1)
        ENDIF
        bdtr(j,jlev) = zbdtr
     END DO
  END DO
  !
  ! Near-surface layer + add upward and downward parts
  DO j = 1, knchpf
     ilev1 = nlevsf_d(kprof(j))-1
     IF (fracps_d(kprof(j)) < 0.) ilev1=ilev1+1
     zbdt_d = 0.5* (ba_d(j)+b_d(j,ilev1)) * (tau_d(j,ilev1)-tausfc_d(j))
     zbdt   = 0.5* ((ba(j)+b(j,ilev1)) * (tau_d(j,ilev1)-tausfc_d(j))      &
                 + (ba_d(j) + b_d(j,ilev1)) * (tau(j,ilev1)-tausfc(j)))
     IF (tausfc_d(j) > ztaumn) THEN
        zic     = 1./(tau_d(j,ilev1)*tausfc_d(j))
        zbdtr_d = bdtr_d(j,ilev1)+zbdt_d*zic
        zbdtr   = bdtr(j,ilev1) + (zbdt-(zbdt_d*zic)*(tau(j,ilev1) &
                   *tausfc_d(j)+tau_d(j,ilev1)*tausfc(j)))*zic
     else
        zbdtr_d = bdtr_d(j,ilev1)
        zbdtr   = bdtr(j,ilev1)
     endif
     zbdt     = bdt(j,ilev1)+zbdt
     radcl(j) = zbdt + tausfc_d(j)*(refl_d(j)*(tausfc_d(j)*zbdtr   &
                 +2.*tausfc(j)*zbdtr_d) + refl(j)*tausfc_d(j)*zbdtr_d)
  end do
  !
  !-----------------------------------------------------------------
  !* 3.   Surface contribution.
  !-----------------------------------------------------------------
  DO j=1,knchpf
     radcl(j) = radcl(j) + (ems(j)*tausfc_d(j)+ems_d(j)*tausfc(j)) *bs_d(j) &
               + ems_d(j)*tausfc_d(j)*bs(j)
  END DO
  !
  ! *** Solar reflection by surface could be added here
  !
  ! -----------------------------------------------------------------
  !* 4.   Calculate overcast radiances.
  ! -----------------------------------------------------------------
  !
  !* 4.1  Add cloud emission to give overcast rads at all levels.
  !  (and store them all for possible use outside
  !   rttov, e.g. in cloud first-guess routine.)
  !
  DO jlev=1, njplev
     DO j=1,knchpf
        radov(j,jlev) = bdt(j,jlev) + b(j,jlev)*tau_d(j,jlev) &
                        + b_d(j,jlev)*tau(j,jlev)
     END DO
  END DO
  ! *** This assumes black (non-reflective) cloud.
  ! non-black cloud could be added at this point
  ! quite easily, including reflection of
  ! downwelling radiation stored in bdtr.
  !
  !* 4.2  Interpolate to given cloud-top pressures.
  !
  DO j=1,knchpf
     iprof   = kprof(j)
     icld    = nlevcd_d(iprof)
     zfrac_d = fracpc_d(iprof)
     rado(j) = radov(j,icld)*(1.-zfrac_d) + radov(j,icld-1)*zfrac_d &
               + (radov_d(j,icld-1)-radov_d(j,icld))*fracpc(iprof)
  END DO
  !
  ! -----------------------------------------------------------------
  !* 5.   Calculate (partly) cloudy radiances.
  ! -----------------------------------------------------------------
  DO  j=1,knchpf
     prad(j)=radcl(j)*(1.-fcld_d(j)) + rado(j)*fcld_d(j)   &
               + (rado_d(j)-radcl_d(j))*fcld(j)
  END DO
  !
  ! -----------------------------------------------------------------
  !* 6.   Convert radiances to brightness temperatures.
  ! -----------------------------------------------------------------
  call brigvtl(ptb,  prad,  ptb_d,  prad_d,  kchan, knchpf, ksat) ! cloudy
  call brigvtl(tbcl, radcl, tbcl_d, radcl_d, kchan, knchpf, ksat) ! clear
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTINTTL
