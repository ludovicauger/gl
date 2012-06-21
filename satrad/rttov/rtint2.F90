!+  Performs integration of radiative transfer equation in rttov.
!
SUBROUTINE RTINT2 &
!
     (KNPF, KCHAN, KPROF, KNCHPF, PRAD, PTB, KSAT, EMS, REFL, &
     TAU, TAUSFC, B, BA, BS, RADOV, RADO, BDT, BDTR, FCLD, RADCL, TBCL,nstype,&
     nlevsf,fracps,xpath,snad2,cnad2,czen,czen2,szen2,surfw,nlevcd,fracpc,&
     temp,ta,ts,cldf,emis,emis1,plandfastem)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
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
  !          31/01/01.    More cloud computations. F. Chevallier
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
  jplev    ,&   ! No. of pressure levels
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
                 

  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: kchan(knchpf)        ! Channel indices for each rad
  INTEGER(KIND=JPIM), INTENT(in) :: kprof(knchpf)        ! Profile indices for each rad
  REAL(KIND=JPRB), INTENT(in)    :: tau(knchpf,njplev)  ! Transmittances from each level
                                              !   to space
  REAL(KIND=JPRB), INTENT(in)    :: tausfc(knchpf)      ! Transmittances from surface to
                                              ! space

  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out)   :: prad(knchpf)         ! Output array of radiances
  REAL(KIND=JPRB), INTENT(out)   :: ptb(knchpf)          ! Output array of brightness 
                                              !   temperatures
  REAL(KIND=JPRB), INTENT(out)   :: ems(knchpf)          ! Surface sivities 
  REAL(KIND=JPRB), INTENT(out)   :: refl(knchpf)         ! Surface reflectivitie 

  REAL(KIND=JPRB), INTENT(out)   :: b(knchpf,njplev)     ! PLANCK functions for 
                                              !   temperatures profiles
  REAL(KIND=JPRB), INTENT(out)   :: ba(knchpf)           ! PLANCK functions for
                                              !   surface air temp.
  REAL(KIND=JPRB), INTENT(out)   :: bs(knchpf)           ! PLANCK functions for 
                                              !   surface skin temp.
  REAL(KIND=JPRB), INTENT(out)   :: radov(knchpf,2*njplev+2)! RT computations for possible
                                              ! cloud computations outside RTTOV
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
                                              !   temperatures in K
  REAL(KIND=JPRB), INTENT(inout) :: plandfastem(6,jppf)

 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: snad2(jppf)  ! Sine nadir angle squared
 REAL(KIND=JPRB) :: cnad2(jppf)  ! Cos nadir angle squared
 REAL(KIND=JPRB) :: czen(jppf)   ! Cosine zenith angle
 REAL(KIND=JPRB) :: czen2(jppf)  ! Cos zenith angle squared
 REAL(KIND=JPRB) :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER(KIND=JPIM) :: nstype(jppf)   ! Surface type index; 1=sea, 2=land.
 INTEGER(KIND=JPIM) :: nlevsf(jppf)   ! Index of nearest std press level at/below surface
 REAL(KIND=JPRB)    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL(KIND=JPRB)    :: surfw(jppf)    ! Surface windspeed m/s
 REAL(KIND=JPRB)    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 INTEGER(KIND=JPIM) :: nlevcd(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: ta(jppf)          ! Surface air temperature in K.
 REAL(KIND=JPRB) :: ts(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL(KIND=JPRB) :: emis(jpchpf)      ! Surface emissivity
 REAL(KIND=JPRB) :: emis1(jpchpf)     ! Copy of input surface emissivity


 
  ! Local parameters:
  REAL(KIND=JPRB), PARAMETER :: ztaumn = 1.0E-8          ! minimum value of transmittance

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j                                ! channel indice
  INTEGER(KIND=JPIM) :: ilev1                            ! surface level
  INTEGER(KIND=JPIM) :: jlev                             ! level indice
  INTEGER(KIND=JPIM) :: jlevp                            ! level indice
  INTEGER(KIND=JPIM) :: jlev1                            ! level indice minus 1
  INTEGER(KIND=JPIM) :: iprof                            ! profile indice
  INTEGER(KIND=JPIM) :: icld                             ! cloud level
  REAL(KIND=JPRB) :: zbdt                                ! layer radiance
  REAL(KIND=JPRB) :: zbdtr                               ! layer downwelling radiance
  REAL(KIND=JPRB) :: zfrac                               ! cloud fraction (IR)
  
  ! Local arrays:
  REAL(KIND=JPRB) :: zt(knchpf)                          ! intermediate temperature array
  REAL(KIND=JPRB) :: zbdtr1(knchpf)                      ! layer downwelling radiance
  REAL(KIND=JPRB) :: bdtrc(knchpf,njplev)                ! overcast layer radiance

!- End of header ------------------------------------------------------

  !
  !-----------------------------------------------------------------
  !* 1.   Set up planck functions, etc.
  ! -----------------------------------------------------------------
  !
  !* 1.1  Convert all temperatures to planck functions.
  !
  DO  jlev=1,jplev
     DO  j=1,knchpf
        zt(j)=temp(jlev,kprof(j))
     END DO
     CALL plncx(b(1:knchpf,jlev), kchan, zt, knchpf, ksat)
  END DO

  ! Surface air and skin temperatures
  DO  j=1,knchpf
     zt(j)=ta(kprof(j))
  END DO
  CALL plncx(ba, kchan, zt, knchpf, ksat)
  DO  j=1,knchpf
     zt(j)=ts(kprof(j))
  END DO
  CALL plncx(bs, kchan, zt, knchpf, ksat)
  !
  !* 1.2  Set up surface emissivities.
  !
  CALL emiss(knchpf, kchan, kprof, tausfc, ems, refl, ksat,nstype,&
  xpath,snad2,cnad2,czen,czen2,szen2,surfw,ts,emis,emis1,&
  plandfastem)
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
  radov(:,:) = 0.
  bdtrc(:,:) = 0.
  ! Layer above top pressure level
  DO  j=1,knchpf
     bdt(j,1)  = b(j,1)*(1.-tau(j,1))     ! Upward
     bdtr(j,1) = bdt(j,1)/tau(j,1)        ! Downward
  END DO
  !
  ! Layers between standard pressure levels
  DO jlev = 2, jplev
     jlev1 = jlev-1
     DO j = 1, knchpf
        zbdt = 0.5*(b(j,jlev)+b(j,jlev1))*  &
                   (tau(j,jlev1)-tau(j,jlev))
        bdt(j,jlev) = bdt(j,jlev1)+zbdt
        zbdtr1(j) = 0.
        IF (tau(j,jlev) > ztaumn) &
          zbdtr1(j) = zbdt/(tau(j,jlev)*tau(j,jlev1))
        bdtr(j,jlev) = bdtr(j,jlev1) + zbdtr1(j)
     END DO
     DO jlevp = 1, jlev1
       DO j = 1, knchpf
         IF (jlev < nlevsf(kprof(j)) ) &
           bdtrc(j,jlevp) = bdtrc(j,jlevp) + zbdtr1(j)
       END DO
     END DO
  END DO
  !
  ! Near-surface layer + add upward and downward parts
  DO j = 1, knchpf
     ilev1 = nlevsf(kprof(j))-1
     IF (fracps(kprof(j)) < 0.) ilev1=ilev1+1
     zbdt = 0.5*(ba(j)+b(j,ilev1))*(tau(j,ilev1)-tausfc(j))
     zbdtr1(j) = 0.
     IF (tausfc(j) > ztaumn) &
        zbdtr1(j) = zbdt/(tau(j,ilev1)*tausfc(j))
     zbdtr = bdtr(j,ilev1) + zbdtr1(j)
     zbdt  = bdt(j,ilev1)+zbdt
     radcl(j) = zbdt + zbdtr*refl(j)*tausfc(j)*tausfc(j)
     radov(j,2*jplev+1) = zbdt
     radov(j,2*jplev+2) = zbdtr*refl(j)*tausfc(j)*tausfc(j)
     bdt(j,nlevsf(kprof(j))) = zbdt
     DO jlevp = 1, ilev1
       bdtrc(j,jlevp) = (bdtrc(j,jlevp) + zbdtr1(j)) * tausfc(j)
     END DO
  END DO
  !
  !-----------------------------------------------------------------
  !* 3.   Surface contribution.
  !-----------------------------------------------------------------
  DO j=1,knchpf
     radcl(j) = radcl(j) +ems(j)*tausfc(j)*bs(j)
     radov(j,2*jplev+1) = radov(j,2*jplev+1) + ems(j)*tausfc(j)*bs(j)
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
  ! Upward part
  DO jlev=1,jplev
     DO j=1,knchpf
        radov(j,jlev) = bdt(j,jlev) +b(j,jlev)*tau(j,jlev)
     END DO
  END DO
  DO j=1,knchpf
     radov(j,nlevsf(kprof(j))) = bdt(j,nlevsf(kprof(j))) + tausfc(j)*bs(j)
  END DO
  ! Downward part (takes reflection and upward clear-sky transmission into account)
  DO j=1,knchpf
     DO jlev=1,nlevsf(kprof(j)) -1
       IF (tau(j,jlev) > ztaumn ) &
	  radov(j,jplev+jlev) = &
        ( bdtrc(j,jlev) + b(j,jlev) * tausfc(j) / tau(j,jlev) ) &
          * tausfc(j) * refl(j)
     END DO
  END DO

  !
  !* 4.2  Interpolate to given cloud-top pressures.
  !
  DO j=1,knchpf
     iprof   = kprof(j)
     icld    = nlevcd(iprof)
     zfrac   = fracpc(iprof)
     rado(j) = radov(j,icld)*(1.-zfrac) + radov(j,icld-1)*zfrac
  END DO
  !
  ! -----------------------------------------------------------------
  !* 5.   Calculate (partly) cloudy radiances.
  ! -----------------------------------------------------------------
  DO  j=1,knchpf
     prad(j) = radcl(j)*(1.-fcld(j)) + rado(j)*fcld(j)
  END DO
  !
  ! -----------------------------------------------------------------
  !* 6.   Convert radiances to brightness temperatures.
  ! -----------------------------------------------------------------
  CALL brigv(ptb,  prad,  kchan, knchpf, ksat)     !    Cloudy
  CALL brigv(tbcl, radcl, kchan, knchpf, ksat)     !    Clear
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTINT2
