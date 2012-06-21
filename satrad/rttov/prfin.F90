!+ Sets up profile variables for radiative transfer calculations.
!
SUBROUTINE PRFIN & 
  !
  (ppres, pav, psav, pssv, pcv, pemis,                 &
  knpf, klenpf, knav, knsav, knssv, kncv, knchpf,      &
  pangl, panga, pangs, pangsa, pgrody, ksurf, ksat,    &
  sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, &
  debyeprof, debyesv, nstype, &
  xpath,xpath1,sqtpth,xpaths,snad2,cnad2,czen,czen2,szen2,&
  nlevsf,fracps,surfw,nlevcd,fracpc,&
  ts,temp,wmix,ozon,cldw, &
  emis,ta,wmixs,surfp,cldp,cldf,&
  plandfastem,ierr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description:
  ! To set up profile-dependent variables for subsequent
  !  radiative transfer calculations by other subroutines of rttov.
  !  A check is made that the profile is within reasonable limits.
  !
  !
  ! Method:
  !   
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !          12/8/92.  for version 2.  moves outputs to arguments.
  !          10/12/96  extended profile vector to include strat wv and ozone
  !                    and input is now q not lnq
  !          03/08/99  added call to debye for debye terms for cloud modelling
  !                    and fastem (Steve English)
  !          01/12/99  removed write statements (Roger Saunders)
  !          21/08/00  added plandfastem for land mw emissivity model (Steve English)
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
  pi       ,&   ! Pi constant
  deg2rad  ,&   ! Degrees to radians conversion factor
  rcnv     ,&   ! kg/kg--> ppmv
  
  ! Imported Scalar Variables with intent (in):
  njplev   ,&   ! No. of pressure levels
  njpnsat  ,&   ! Total max sats to be used
  njpnav   ,&   ! No. of profile variables
  njpnsav  ,&   ! No. of surface air variables
  njpnssv  ,&   ! No. of skin variables
  njpncv   ,&   ! No. of cloud variables
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo       ! Ozone coeffs (max)
  
  

  USE GEOCON , ONLY : &
  ! Imported Array Variables with intent (in):
  ratoe         ! Ratio satellite-orbit/earth radii

  USE PRFLIM , ONLY : &
  ! Imported Array Variables with intent (in):
  tmax  ,&      ! Maximum temperature limit  (K)
  tmin  ,&      ! Minimum temperature limit  (K)
  qmax  ,&      ! Maximum specific humidity limit (g/kg)
  qmin  ,&      ! Minimum specific humidity limit (g/kg)
  ozmax ,&      ! Maximum ozone limit (ppmv)
  ozmin         ! Minimum ozone limit (ppmv)

  USE PRFCON , ONLY : &
  ! Imported Array Variables with intent (in):
  xpres         ! Standard pressure levels for transmittance
                ! (and, currently, radiative transfer)
                ! calculation; from top down; in mb=hpa.


  USE YOMLUN2, ONLY : NULOUT

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knpf         ! number of profiles
  INTEGER(KIND=JPIM), INTENT(in) :: klenpf       ! length of atmospheric profile vectors 
  INTEGER(KIND=JPIM), INTENT(in) :: knav         ! no of atmospheric profile variables 
                                      ! ......never used
  INTEGER(KIND=JPIM), INTENT(in) :: knsav        ! number of surface air variables 
                                      ! ......never used
  INTEGER(KIND=JPIM), INTENT(in) :: knssv        ! number of surface skin variables
                                      ! ......never used
  INTEGER(KIND=JPIM), INTENT(in) :: kncv         ! number of cloud variables 
                                      ! ......never used
  INTEGER(KIND=JPIM), INTENT(in) :: knchpf       ! number of channels*profiles
  INTEGER(KIND=JPIM), INTENT(in) :: ksat         ! satellite index (see RTTVI)

  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: ksurf(knpf)  ! surface type index
  REAL(KIND=JPRB), INTENT(in)    :: ppres(klenpf)! pressure levels (hpa) of 
                                      !   atmospheric profile vectors
  REAL(KIND=JPRB), INTENT(in)    :: pav(klenpf,njpnav,knpf)! atmospheric profile variables
  REAL(KIND=JPRB), INTENT(in)    :: psav(njpnsav,knpf)     ! surface air variables
  REAL(KIND=JPRB), INTENT(in)    :: pssv(njpnssv,knpf)     ! surface skin variables
  REAL(KIND=JPRB), INTENT(in)    :: pcv(njpncv,knpf)       ! cloud variables 
  REAL(KIND=JPRB), INTENT(in)    :: pemis(knchpf)        ! surface emissivities
  REAL(KIND=JPRB), INTENT(in)    :: pangl(knpf)  ! satellite local zenith angle (deg)
  REAL(KIND=JPRB), INTENT(in)    :: panga(knpf)  ! satellite local azimuth angle (deg)
                                      ! ......never used
  REAL(KIND=JPRB), INTENT(in)    :: pangs(knpf)  ! solar zenith angle at surface (deg) 
  REAL(KIND=JPRB), INTENT(in)    :: pangsa(knpf) ! relative satellite solar azimuth angle.
                                      ! ......never used
  REAL(KIND=JPRB), INTENT(in)    :: pgrody(6,knpf)    ! grody type microwave emissivity coeffs

  ! Scalar arguments with intent(out):
  INTEGER(KIND=JPIM), INTENT(out) ::   ierr(knpf,njpnsat)
                                      ! set to 10-19 if profile outside limits
                                      ! set to 20-29 if profile is unphysical

  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out) :: sqwvap(njplev,knpf)  ! sqrt(total column wv above each level)
  REAL(KIND=JPRB), INTENT(out) :: sqozon(njplev,knpf)  ! sqrt(total column oz above each level)
  REAL(KIND=JPRB), INTENT(out) :: sqq(njplev,knpf)     ! sqrt(sec(view path at surface))*sqwvap
  REAL(KIND=JPRB), INTENT(out) :: sqqa(njplev,knpf)    ! sqwvap*path
  REAL(KIND=JPRB), INTENT(out) :: sqqo(njplev,knpf)    ! sqrt(sec(view path at surface))*sqoozn
  REAL(KIND=JPRB), INTENT(out) :: xxm(njplev,knpf,njpcofm) ! funcs of profile for mixed gas calc.
  REAL(KIND=JPRB), INTENT(out) :: xxw(njplev,knpf,njpcofw) ! funcs of profile for water vap calc.
  REAL(KIND=JPRB), INTENT(out) :: xxo(njplev,knpf,njpcofo) ! funcs of profile for ozone calc.
  REAL(KIND=JPRB), INTENT(out) :: xxc(njplev,knpf,1)       ! funcs of profile for cloud liquid calc.
  REAL(KIND=JPRB), INTENT(out) :: debyeprof(5,njplev,knpf) ! water debye terms for each prof. level.
  REAL(KIND=JPRB), INTENT(out) :: debyesv(5,njplev,knpf)   ! water debye terms for surf. skin temp.
  REAL(KIND=JPRB), INTENT(out)    :: plandfastem(6,jppf)

 INTEGER(KIND=JPIM) :: nstype(jppf)   ! Surface type index; 1=sea, 2=land.
 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: xpath1(jppf) ! XPATH - 1
 REAL(KIND=JPRB) :: sqtpth(jppf) ! Sqrt of XPATH
 REAL(KIND=JPRB) :: xpaths(jppf) ! Secant of solar zenith angle at surface
 REAL(KIND=JPRB) :: snad2(jppf)  ! Sine nadir angle squared
 REAL(KIND=JPRB) :: cnad2(jppf)  ! Cos nadir angle squared
 REAL(KIND=JPRB) :: czen(jppf)   ! Cosine zenith angle
 REAL(KIND=JPRB) :: czen2(jppf)  ! Cos zenith angle squared
 REAL(KIND=JPRB) :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER(KIND=JPIM) :: nlevsf(jppf)   ! Index of nearest std press level at/below surface
 REAL(KIND=JPRB)    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL(KIND=JPRB)    :: surfw(jppf)    ! Surface windspeed m/s
 INTEGER(KIND=JPIM) :: nlevcd(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL(KIND=JPRB)    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL(KIND=JPRB) :: ts(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: ozon(jplev,jppf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: cldw(jplev,jppf)  ! Cloud liquid water in kg/kg
 REAL(KIND=JPRB) :: ta(jppf)          ! Surface air temperature in K.
 REAL(KIND=JPRB) :: wmixs(jppf)       ! Surface specific humidity in g/kg
 REAL(KIND=JPRB) :: surfp(jppf)       ! Surface pressure in mb=hPa.
 REAL(KIND=JPRB) :: cldp(jppf)        ! Cloud-top pressure in mb=hPa.
 REAL(KIND=JPRB) :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL(KIND=JPRB) :: emis(jpchpf)      ! Surface emissivity

  ! Local parameters:
  REAL(KIND=JPRB), PARAMETER :: zangmx = 89.     ! maximum solar zenith angle (Deg)
  REAL(KIND=JPRB), PARAMETER :: zpthmx = 1.0E6   ! xpaths default value for "night"
  REAL(KIND=JPRB), PARAMETER :: d_360   = 360.    ! deg in circle                        

  ! Local scalars:
  INTEGER(KIND=JPIM) :: j        ! profile indice or channel indice
  INTEGER(KIND=JPIM) :: jl       ! level indice
  INTEGER(KIND=JPIM) :: jn       ! Grody indice
  REAL(KIND=JPRB)    :: theta    ! surface wind direction from East (rad)
  REAL(KIND=JPRB)    :: d        ! surface wind direction from North (deg)

  ! Local arrays:
  REAL(KIND=JPRB)    :: za(knpf)       ! sine zenith ang
  REAL(KIND=JPRB)    :: snada(knpf)    ! sine nadir angle

!- End of header ------------------------------------------------------


  !
  !      
  ierr(:,:) = 0
  !
  !     -----------------------------------------------------------------
  !*         1.   set up profile-dependent 'known' quantities.
  !               --- -- ----------------- ------- ----------
  !

  !*         1.1  satellite and solar geometry.
  !
  za(1:knpf)    = SIN(pangl(1:knpf)*deg2rad)   ! sine zenith ang
  czen(1:knpf)  = COS(pangl(1:knpf)*deg2rad)   ! cosine zenith ang
  szen2(1:knpf) = za(1:knpf)*za (1:knpf)       ! square of sine zenith angle
  czen2(1:knpf) = 1.0-szen2(1:knpf)            ! square of cos zenith angle
  xpath(1:knpf) = 1./czen(1:knpf)              ! view angle path factor
  sqtpth(1:knpf)= SQRT(xpath(1:knpf))          ! .. and its square root
  xpath1(1:knpf)= xpath(1:knpf)-1.             ! .. and path factor - 1
  snada(1:knpf) = za(1:knpf)/ratoe(ksat)       ! sine nadir angle
  snad2(1:knpf) = snada(1:knpf)*snada (1:knpf) ! sine nadir angle squared
  cnad2(1:knpf) = 1.0-snad2(1:knpf)            ! cos nadir angle squared

  DO  j=1,knpf
!!$     za=SIN(pangl(j)*deg2rad)           ! sine zenith ang
!!$     czen(j)=COS(pangl(j)*deg2rad)      ! cosine zenith ang
!!$     szen2(j)=za*za                     ! square of sine zenith angle
!!$     czen2(j)=1.0-szen2(j)              ! square of cos zenith angle
!!$     xpath(j)=1./SQRT(1.-za*za)         ! view angle path factor
!!$     sqtpth(j)=SQRT(xpath(j))           ! .. and its square root
!!$     xpath1(j)=xpath(j)-1.              ! .. and path factor - 1
!!$     snada=za/ratoe(ksat)               ! sine nadir angle
!!$     snad2(j)= snada*snada              ! sine nadir angle squared
!!$     cnad2(j)= 1.0-snad2(j)             ! cos nadir angle squared
     !
     IF (pangs(j).LE.zangmx) THEN
        xpaths(j)=1./COS(pangs(j)*deg2rad)     ! solar path factor
     ELSE                          ! if sun near/below horizon,
        xpaths(j)=zpthmx         ! set to very large value
     ENDIF
  END DO
  !
  !*         1.2  set up surface type info.
  !
  nstype(1:knpf)=ksurf(1:knpf)
  !
  !     -----------------------------------------------------------------
  !*         2.   unpack profile vectors.
  !               ------ ------- -------
  !....check input pressure consistent with rt model for first profile
  DO jl = 1 , klenpf
     IF(ABS(ppres(jl)-xpres(jl)) .GT. 0.1)THEN
        ierr(j,ksat) = 20
        RETURN
     ENDIF
  END DO
  !....temperature K
  temp(1:klenpf,1:knpf) = pav(1:klenpf,1,1:knpf)    
  !....water vapour mass mixing ratio kg/kg --> ppmv
  wmix(1:klenpf,1:knpf) = pav(1:klenpf,2,1:knpf)*1E+06*1.60771704
  !....ozone profile kg/kg -->ppmv
  ozon(1:klenpf,1:knpf) = pav(1:klenpf,3,1:knpf)*rcnv 
  !...cloud liquid water  (kg/kg)
  cldw(1:klenpf,1:knpf) = pav(1:klenpf,4,1:knpf)
  !...surface variables    
  ta(1:knpf)    = psav(1,1:knpf)             ! 2m temp  
  wmixs(1:knpf) = psav(2,1:knpf)*1E+06*1.60771704 ! q (ppmv)
  ts(1:knpf)    = pssv(1,1:knpf)             ! skin temp
  surfp(1:knpf) = psav(3,1:knpf)             ! surface pressure hpa
  surfw(1:knpf) = SQRT( psav(4,1:knpf)*psav(4,1:knpf)   &
                       +psav(5,1:knpf)*psav(5,1:knpf))!10m wind speed (m/s)
		       
  DO j=1,knpf
     IF (psav(4,j).EQ.0.) THEN
        IF (psav(5,j).GE.0.) THEN
           theta=pi/2.
        ELSE
           theta=-pi/2.
        ENDIF
     ELSE
        theta=ATAN(psav(5,j)/psav(4,j))
        IF (psav(4,j).LT.0.)theta=theta+pi
     ENDIF
     d=MOD(630.-theta/deg2rad,d_360)
!    surfd(j) = d                     ! surface wind direction (deg)
  END DO 
  !...cloud variables        
  cldp(1:knpf)  = pcv(1,1:knpf)              ! cloud top pressure (hpa)
  cldf(1:knpf)  = pcv(2,1:knpf)              ! cloud fraction (0-1)
  !.. transfer fastem parameters to common
  plandfastem(1:5,1:knpf) = pssv(2:6,1:knpf)  

!!$  DO j=1,knpf
!!$     !....temperature      
!!$     temp(1:klenpf,1:knpf) = pav(1:klenpf,1,1:knpf)         ! temp degk
!!$     DO  jl=1,klenpf
!!$        temp(jl,j) = pav(jl,1,j)         ! temp degk
!!$     END DO
!!$!....water vapour
!!$     DO  jl=1,klenpf
!!$        wmix(jl,j) = pav(jl,2,j)*1000. !water vapour mass mix 
!!$     END DO                            !ratio kg/kg --> g/kg       
!!$!....ozone
!!$     DO  jl=1,klenpf              ! ozone profile kg/kg -->ppmv
!!$        ozon(jl,j) = pav(jl,3,j)*rcnv 
!!$     END DO
!!$     !...cloud liquid water  
!!$     DO  jl=1,klenpf              ! cloud liquid water (kg/kg)
!!$        cldw(jl,j) = pav(jl,4,j) 
!!$     END DO
!!$     !...surface variables     
!!$     ta(j)    = psav(1,j)             ! 2m temp  
!!$     wmixs(j) = psav(2,j)*1000.       ! 2m q (g/kg)
!!$     ts(j)    = pssv(1,j)             ! skin temp
!!$     surfp(j) = psav(3,j)             ! surface pressure hpa
!!$     surfw(j) = SQRT(psav(4,j)*psav(4,j)+psav(5,j)*psav(5,j))!10m wind speed (m/s)
!!$     IF (psav(4,j).EQ.0.) THEN
!!$        IF (psav(5,j).GE.0.) THEN
!!$           theta=pi/2.
!!$        ELSE
!!$           theta=-pi/2.
!!$        ENDIF
!!$     ELSE
!!$        theta=ATAN(psav(5,j)/psav(4,j))
!!$        IF (psav(4,j).LT.0.)theta=theta+pi
!!$     ENDIF
!!$     d=MOD(630.-theta/deg2rad,360.)
!!$     surfd(j) = d                     ! surface wind direction (deg)
!!$     !...cloud variables        
!!$     cldp(j)  = pcv(1,j)              ! cloud top pressure (hpa)
!!$     cldf(j)  = pcv(2,j)              ! cloud fraction (0-1)
!!$     !.. transfer grody parameters to common
!!$     DO jn = 1 , 6
!!$        rgrody(jn,j) = pgrody(jn,j)  
!!$     END DO
!!$  END DO
  !
  !..surface emissivity for each channel
  emis(1:knchpf) = pemis(1:knchpf)               ! surface emissivity (0-1)
  !     -----------------------------------------------------------------
  !*         3    perform check of profile parameters.
  !               ------- ----- -- ------- -----------
  DO  j=1,knpf  ! start profile loop-----------------------
     !
     !  check surface pressure within limits
     IF ((surfp(j) .GT. 1100.0) .OR. (surfp(j).LT.400.0)) THEN
        ierr(j,ksat) = 26
     ENDIF
     !  check surface temps within hard limits, else fail
     IF ((ta(j).GT.400.0) .OR. (ta(j).LT.150.0) .OR.      &
         (ts(j).GT.400.0) .OR. (ts(j).LT.150.0)) THEN
        ierr(j,ksat) = 21
     ENDIF
     !
     !  check surface water vapour within reasonable limits 
     !      if(wmixs(j).gt.qmax(jplev,ksat).or. &
     !         wmixs(j).lt.qmin(jplev,ksat))then
     !        ierr(j,ksat) = 15
     !      endif
     !  check surface water vapour within physical limits 
     IF(wmixs(j).LT.0..OR.wmixs(j).GT.50.*1E+03*1.60771704)THEN
        ierr(j,ksat) = 25
     ENDIF
     !  check surface wind speed within physical limits 
     IF(surfw(j).LT.0..OR.surfw(j).GT.100.)THEN
        ierr(j,ksat) = 27
     ENDIF
     ! 
     DO jl = 1 , klenpf  ! start level loop---------------------
      IF (xpres(jl) .LE.surfp(j)) THEN
        !         
        !  check temperature profile within soft limits for rttov
        IF ((temp(jl,j).GT.tmax(jl,ksat)).OR.  &
            (temp(jl,j).LT.tmin(jl,ksat)))THEN
           ierr(j,ksat)=11
        ENDIF
        !  check temperature profile within hard limits
        IF ((temp(jl,j).GT.400.0)   .OR.       &
            (temp(jl,j).LT.150.0)) THEN
           ierr(j,ksat)=21
        ENDIF
        !         
        !  check water vapour profile within soft limits for rttov
        !       if ((wmix(jl,j).gt.qmax(jl,ksat)).or. &
        !      (wmix(jl,j).lt.qmin(jl,ksat)))then
        !         ierr(j,ksat)=12
        !       endif
        !  check water vapour profile within hard limits for rttov
        IF ((wmix(jl,j).LT.0.)      .OR.       &
            (wmix(jl,j).GT.50.*1E+03*1.60771704)) THEN
           ierr(j,ksat)=22
        ENDIF
        !         
        !  check ozone profile within soft limits for rttov
        IF ((ozon(jl,j).GT.ozmax(jl,ksat)).OR. &
            (ozon(jl,j).LT.ozmin(jl,ksat)))THEN
           ierr(j,ksat)=13
        ENDIF
        !  check ozone profile within hard limits for rttov
        IF ((ozon(jl,j).LT.0.)  .OR.           &
            (ozon(jl,j).GT.20)) THEN
           ierr(j,ksat)=23
        ENDIF
      ENDIF
     END DO! end level loop ------------------------------------
  END DO! end profile loop ----------------------------------
  !
  !     -----------------------------------------------------------------
  !*         4.   set related profile parameters.
  !               --- ------- ------- ----------
  !
  !*         4.1  set surface pressure parameters.
  !
  CALL prslev(surfp, nlevsf, fracps, knpf)
  !
  !*         4.2  set cloud pressure parameters.
  !
  CALL prslev(cldp, nlevcd, fracpc, knpf)
  !
  !*         4.3  set microwave cloud and surface emissivity parameters.
  ! 
  CALL debye(debyeprof, debyesv, knpf,temp,ts)
  !
  !     -----------------------------------------------------------------
  !*         5.   set up profile variables for transmittance calc.
  !               --- -- ------- --------- --- ------------- ----
  CALL prftau(knpf, sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, ksat,&
              xpath,temp,wmix,ozon,cldw)
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRFIN
