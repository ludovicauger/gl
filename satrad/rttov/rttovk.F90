!+ K of fast radiative transfer model.
!
SUBROUTINE RTTOVK &
     (knpf, klenpf, knav, knsav, knssv, kncv,                            &
     ppres, pangl, panga, pangs, pangsa, pgrody, ksurf, ksat, knchpf,    &
     kchan, kprof, pav, psav, pssv, pcv, pemis,                          &
     pav_d, psav_d, pssv_d, pcv_d, pemis_d,                              &
     prad_d, ptb_d, kinrad, ifail)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!
! Description:
! K of routine:
! to compute multi-channel radiances and brightness
! temperatures for many profiles.
!
!  The terms "constant" and "variable" are employed here in the sense used in 
!  variational analysis, i.e. an input variable is a parameter with respect to 
!  which a gradient will be calculated in the associated
!  tangent linear (TL) and adjoint (AD) routines. 
!
!  In all AD code all variables used for the direct model 
!  (input or output) are suffixed with "_d"
!
! Method
! see Saunders et al QJ 1999 
! see: ECMWF Technical Memorandum 176 (Available from ECMWF)
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!          13/8/92.  For version 2.
!                    ksat added to argument list; ssu included;
!                    internal changes to move big arrays from commons to
!                    arguments and to introduce taskcommons
!           8/7/97   added ozone and extended water vapour in control vector
!        01/05/2000     F90 code 
!        21/08/2000  Interface to rtint changed to include pref (surface reflectivity).
!                    (Stephen English)
!        17/08/2001  Thread safe (D.Salmond)
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
!
  USE CPARAM , ONLY : &
  ! Imported Scalar Variables with intent (in):
  jppf     ,&   ! Max no. profiles
  jplev  ,&     ! No. of pressure levels
  jpchpf ,&     ! Max no. of profs * chans used
  njpnsat  ,&   ! Total max sats to be used
  njplev   ,&   ! No. of pressure levels
  njpnav   ,&   ! No. of profile variables
  njpnsav  ,&   ! No. of surface air variables
  njpnssv  ,&   ! No. of skin variables
  njpncv   ,&   ! No. of cloud variables
  njpcofm  ,&   ! Mixed gas coeffs (max)
  njpcofw  ,&   ! Water vapour coeffs (max)
  njpcofo       ! Ozone coeffs (max)

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM) , INTENT(in) :: knpf           ! Number of profiles
  INTEGER(KIND=JPIM) , INTENT(in) :: klenpf         ! Length of input  profile vectors 
  INTEGER(KIND=JPIM) , INTENT(in) :: knav           ! Number of atmospheric profile vars. 
  INTEGER(KIND=JPIM) , INTENT(in) :: knsav          ! Number of surface air variables 
  INTEGER(KIND=JPIM) , INTENT(in) :: knssv          ! Number of surface skin variables
  INTEGER(KIND=JPIM) , INTENT(in) :: kncv           ! Number of cloud variables 
  INTEGER(KIND=JPIM) , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  INTEGER(KIND=JPIM) , INTENT(in) :: knchpf         ! Number of output radiances
                                         !    (= channels used * profiles) 
  INTEGER(KIND=JPIM), INTENT(in)  :: kinrad         ! Input switch: 1=rads 2=br.temps

  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM) , INTENT(in) :: kchan(knchpf)  ! Channel indices
  INTEGER(KIND=JPIM) , INTENT(in) :: kprof(knchpf)  ! Profiles indices
  INTEGER(KIND=JPIM) , INTENT(in) :: ksurf(knpf)    ! Surface type index
  REAL(KIND=JPRB) , INTENT(in)    :: ppres(njplev)  ! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors
  REAL(KIND=JPRB) , INTENT(in)    :: pangl(knpf)    ! Satellite local zenith angle (deg)
  REAL(KIND=JPRB) , INTENT(in)    :: panga(knpf)    ! Satellite local azimuth angle (deg)
  REAL(KIND=JPRB) , INTENT(in)    :: pangs(knpf)    ! Solar zenith angle at surface (deg)
  REAL(KIND=JPRB) , INTENT(in)    :: pangsa(knpf)   ! Relative sat. solar azimuth angle.
  REAL(KIND=JPRB) , INTENT(inout)    :: pgrody(6,knpf) ! Grody type MW emissivity coeffs
  ! Input Variables
  REAL(KIND=JPRB) , INTENT(in)    :: pav_d(njplev,njpnav,knpf)! Atmosp. profile variables
  REAL(KIND=JPRB) , INTENT(in)    :: psav_d(njpnsav,knpf)     ! Surface air variables
  REAL(KIND=JPRB) , INTENT(in)    :: pssv_d(njpnssv,knpf)     ! Surface skin variables
  REAL(KIND=JPRB) , INTENT(in)    :: pcv_d(njpncv,knpf)       ! Cloud variables
  REAL(KIND=JPRB) , INTENT(inout) :: pemis_d(knchpf)          ! Surface emissivities

  ! Scalar arguments with intent(out):

  ! Array  arguments with intent(out):
  INTEGER(KIND=JPIM) , INTENT(out) :: ifail(knpf,njpnsat)  !  return flag 
              !     0 = input profile OK
              ! 11-19 = outside profile limits
              !    11 =  temp profile
              !    12 =  specific humidity profile
              !    13 =  ozone profile
              !    14 =  surface temp profile
              !    15 =  surface specific humidity profile
              !    16 =  surface wind 
              ! 20-29 = unphysical profile 
              !    20 =  input pressure levels wrong
              !    21 =  temp profile
              !    22 =  specific humidity profile
              !    23 =  ozone profile
              !    24 =  surface temp profile
              !    25 =  surface specific humidity profile
              !    26 =  surface wind 
              !    27 =  surface pressure

  ! Output K variables
  REAL(KIND=JPRB) , INTENT(out)   :: pav(njplev,njpnav,knchpf)  ! Atmosp. profile variables
  REAL(KIND=JPRB) , INTENT(out)   :: psav(njpnsav,knchpf)       ! Surface air variables
  REAL(KIND=JPRB) , INTENT(out)   :: pssv(njpnssv,knchpf)       ! Surface skin variables
  REAL(KIND=JPRB) , INTENT(out)   :: pcv(njpncv,knchpf)         ! Cloud variables
  REAL(KIND=JPRB) , INTENT(out)   :: pemis(knchpf)            ! Surface emissivities
  ! Forward model output
  REAL(KIND=JPRB) , INTENT(out)    :: prad_d(knchpf)   ! radiances (mw/cm-1/ster/sq.m)
  REAL(KIND=JPRB) , INTENT(out)    :: ptb_d(knchpf)    ! brightness temperatures (K)

  ! Local arrays:
 REAL(KIND=JPRB) :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL(KIND=JPRB) :: xpath1(jppf) ! XPATH - 1
 REAL(KIND=JPRB) :: sqtpth(jppf) ! Sqrt of XPATH
 REAL(KIND=JPRB) :: xpaths(jppf) ! Secant of solar zenith angle at surface
 REAL(KIND=JPRB) :: snad2(jppf)  ! Sine nadir angle squared
 REAL(KIND=JPRB) :: cnad2(jppf)  ! Cos nadir angle squared
 REAL(KIND=JPRB) :: czen(jppf)   ! Cosine zenith angle
 REAL(KIND=JPRB) :: czen2(jppf)  ! Cos zenith angle squared
 REAL(KIND=JPRB) :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER(KIND=JPIM) :: nstype(jpchpf)   ! Surface type index; 1=sea, 2=land.
 INTEGER(KIND=JPIM) :: nlevsf(jpchpf)   ! Index of nearest std press level at/below surface
 REAL(KIND=JPRB)    :: fracps(jpchpf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL(KIND=JPRB)    :: fracps_d(jppf) ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL(KIND=JPRB)    :: surfw(jpchpf)    ! Surface windspeed m/s
 REAL(KIND=JPRB)    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER(KIND=JPIM) :: nlevcd(jpchpf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL(KIND=JPRB)    :: fracpc(jpchpf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL(KIND=JPRB)    :: fracpc_d(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL(KIND=JPRB) :: ts(jpchpf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL(KIND=JPRB) :: temp(jplev,jpchpf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL(KIND=JPRB) :: wmix(jplev,jpchpf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: wmix_d(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL(KIND=JPRB) :: ozon(jplev,jpchpf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: ozon_d(jplev,jppf)  ! Ozone profile in ppmv
 REAL(KIND=JPRB) :: cldw(jplev,jpchpf)  ! Cloud liquid water in kg/kg
 REAL(KIND=JPRB) :: cldw_d(jplev,jppf)  ! Cloud liquid water in kg/kg
 REAL(KIND=JPRB) :: ta(jpchpf)          ! Surface air temperature in K.
 REAL(KIND=JPRB) :: ta_d(jppf)          ! Surface air temperature in K.
 REAL(KIND=JPRB) :: wmixs(jpchpf)       ! Surface specific humidity in g/kg
 REAL(KIND=JPRB) :: wmixs_d(jppf)       ! Surface specific humidity in g/kg
 REAL(KIND=JPRB) :: surfp(jpchpf)       ! Surface pressure in mb=hPa.
 REAL(KIND=JPRB) :: surfp_d(jppf)       ! Surface pressure in mb=hPa.
 REAL(KIND=JPRB) :: cldp(jpchpf)        ! Cloud-top pressure in mb=hPa.
 REAL(KIND=JPRB) :: cldp_d(jppf)        ! Cloud-top pressure in mb=hPa.
 REAL(KIND=JPRB) :: cldf(jpchpf)        ! Fractional (ir) cloud cover.
 REAL(KIND=JPRB) :: cldf_d(jppf)        ! Fractional (ir) cloud cover.
 REAL(KIND=JPRB) :: emis(jpchpf)      ! Surface emissivity
 REAL(KIND=JPRB) :: emis_d(jpchpf)      ! Surface emissivity
 REAL(KIND=JPRB) :: emis1_d(jpchpf)      ! Surface emissivity

  ! K arrays
  ! K variables input
  REAL(KIND=JPRB) :: prad(knchpf)               ! radiances (mw/cm-1/ster/sq.m)
  REAL(KIND=JPRB) :: ptb(knchpf)                ! brightness temperatures (K)
  REAL(KIND=JPRB) :: opdp(knchpf,njplev)        ! Optical depth from press level to space 
  REAL(KIND=JPRB) :: sqwvap(njplev,knchpf)        ! SQRT of total column water
                                     !     vapour above each level
  REAL(KIND=JPRB) :: sqozon(njplev,knchpf)        ! SQRT of total column ozone 
                                     !     above each level
  REAL(KIND=JPRB) :: sqq(njplev,knchpf)           ! SQRT of secant(view path at surface)
  REAL(KIND=JPRB) :: sqqa(njplev,knchpf)          ! SQWVAP*PATH  (used for amsu channels)
  REAL(KIND=JPRB) :: sqqo(njplev,knchpf)          ! SQOZON * SQRT of secant(view path
                                     !      at surface)
  REAL(KIND=JPRB) :: xxm(njplev,knchpf,njpcofm)   ! Functions of profile for mixed gas 
  REAL(KIND=JPRB) :: xxw(njplev,knchpf,njpcofw)   ! Functions of profile for water vapour 
  REAL(KIND=JPRB) :: xxo(njplev,knchpf,njpcofo)   ! Functions of profile for ozone 
  REAL(KIND=JPRB) :: xxc(njplev,knchpf,1)         ! Funct. of profile for cloud liquid water

  REAL(KIND=JPRB) :: b(knchpf,njplev)           ! PLANCK functions for temp. profiles
  REAL(KIND=JPRB) :: ba(knchpf)                 ! PLANCK functions for surface air temp.
  REAL(KIND=JPRB) :: bs(knchpf)                 ! PLANCK functions for surface skin temp.
  REAL(KIND=JPRB) :: bdt(knchpf,njplev)         ! Stores upwelling radiation from
                                     !   atmosphere above each level.
  REAL(KIND=JPRB) :: bdtr(knchpf,njplev)        ! Stores downwelling radiation at
                                     !   each level from atmosphere above
  REAL(KIND=JPRB) :: fcld(knchpf)               ! Effective fractional cloud 
                                     !   cover for each chan * prof
  REAL(KIND=JPRB) :: radcl(knchpf)              ! Clear column radiances
  REAL(KIND=JPRB) :: tbcl(knchpf)               ! Clear column brightness temp. (K)
      
  REAL(KIND=JPRB) :: debyeprof(5,njplev,knchpf)   ! Functions of debye terms of 
                                     !   profile for cloud calc
  REAL(KIND=JPRB) :: debyesv(5,njplev,knchpf)     ! Functions of debye terms of 
                                     !   surface t for emiss calc
  REAL(KIND=JPRB) :: radov(knchpf,njplev)      ! overcast radiance at 
                                     !   each level in mw/m2/sr/cm-1
  REAL(KIND=JPRB) :: rado(knchpf)              ! overcast radiance at given
                                     !   cloud top in mw/m2/sr/cm-1
  REAL(KIND=JPRB) :: tau(knchpf,njplev)        ! transmittance from each 
                                     !   standard pressure level
  REAL(KIND=JPRB) :: tausfc(knchpf)            ! transmittance from surface
  REAL(KIND=JPRB) :: prefl(knchpf)              ! reflectivities

  ! Direct model arrays
  REAL(KIND=JPRB) :: opdp_d(knchpf,njplev)      ! Optical depth from press level to space 
  REAL(KIND=JPRB) :: opdpref_d(knchpf,njplev)   ! same as OPDP but without control check
  REAL(KIND=JPRB) :: sqwvap_d(njplev,knpf)      ! SQRT of total column water
                                     !     vapour above each level
  REAL(KIND=JPRB) :: sqozon_d(njplev,knpf)      ! SQRT of total column ozone 
                                     !     above each level
  REAL(KIND=JPRB) :: sqq_d(njplev,knpf)         ! SQRT of secant_d(view path at surface)
  REAL(KIND=JPRB) :: sqqa_d(njplev,knpf)        ! SQWVAP*PATH  (used for amsu channels)
  REAL(KIND=JPRB) :: sqqo_d(njplev,knpf)        ! SQOZON * SQRT of secant(view path
                                     !      at surface)
  REAL(KIND=JPRB) :: xxm_d(njplev,knpf,njpcofm) ! Functions of profile for mixed gas 
  REAL(KIND=JPRB) :: xxw_d(njplev,knpf,njpcofw) ! Functions of profile for water vapour 
  REAL(KIND=JPRB) :: xxo_d(njplev,knpf,njpcofo) ! Functions of profile for ozone 
  REAL(KIND=JPRB) :: xxc_d(njplev,knpf,1)       ! Funct. of profile for cloud liquid water

  REAL(KIND=JPRB) :: b_d(knchpf,njplev)         ! PLANCK functions for temp. profiles
  REAL(KIND=JPRB) :: ba_d(knchpf)               ! PLANCK functions for surface air temp.
  REAL(KIND=JPRB) :: bs_d(knchpf)               ! PLANCK functions for surface skin temp.
  REAL(KIND=JPRB) :: bdt_d(knchpf,njplev)       ! Stores upwelling radiation from
                                     !   atmosphere above each level.
  REAL(KIND=JPRB) :: bdtr_d(knchpf,njplev)      ! Stores downwelling radiation at
                                     !   each level from atmosphere above
  REAL(KIND=JPRB) :: fcld_d(knchpf)             ! Effective fractional cloud 
                                     !   cover for each chan * prof
  REAL(KIND=JPRB) :: radcl_d(knchpf)            ! Clear column radiances
  REAL(KIND=JPRB) :: tbcl_d(knchpf)             ! Clear column brightness temp. (K)
      
  REAL(KIND=JPRB) :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms of 
                                     !   profile for cloud calc
  REAL(KIND=JPRB) :: debyesv_d(5,njplev,knpf)   ! Functions of debye terms of 
                                     !   surface t for emiss calc
  REAL(KIND=JPRB) :: radov_d(knchpf,njplev)    ! overcast radiance at 
                                     !   each level in mw/m2/sr/cm-1
  REAL(KIND=JPRB) :: rado_d(knchpf)            ! overcast radiance at given
                                     !   cloud top in mw/m2/sr/cm-1
  REAL(KIND=JPRB) :: tau_d(knchpf,njplev)      ! transmittance from each 
                                     !   standard pressure level
  REAL(KIND=JPRB) :: tausfc_d(knchpf)          ! transmittance from surface

  REAL(KIND=JPRB) :: prefl_d(knchpf)            ! reflectivities

  REAL(KIND=JPRB) :: plandfastem(6,jppf)

!- End of header ------------------------------------------------------

  !-----------------------------------------------------------------
  ! Repeat direct calculation
  !-----------------------------------------------------------------
  !*         1.   Set up profile variables.
  !               --- -- ------- ---------
  CALL prfin(ppres, pav_d, psav_d, pssv_d, pcv_d, pemis_d, knpf, klenpf, &
       knav, knsav, knssv, kncv, knchpf,                                 &
       pangl, panga, pangs, pangsa, pgrody,                              &
       ksurf, ksat, sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d,           &
       xxm_d, xxw_d, xxo_d, xxc_d, debyeprof_d, debyesv_d, nstype,&
       xpath,xpath1,sqtpth,xpaths,snad2,cnad2,czen,czen2,szen2,&
       nlevsf,fracps_d,surfw_d,nlevcd,fracpc_d,&
       ts_d,temp_d,wmix_d,ozon_d,cldw_d,&
       emis_d,ta_d,wmixs_d,surfp_d,cldp_d,cldf_d,&
       plandfastem,ifail)

  !
  !-----------------------------------------------------------------
  !*         2.   Calculate optical depths.
  !               --------- ------- ------
  CALL opdep(knpf, kchan, kprof, knchpf, ksat,                           &
       opdp_d, opdpref_d, sqq_d, sqqa_d, sqqo_d,                         &
       xxm_d, xxw_d, xxo_d, xxc_d, debyeprof_d,sqtpth)
  !
  !-----------------------------------------------------------------
  !*         3.   Calculate transmittances on *rt* model levels.
  !               --------- -------------- -- ---- ----- ------
  CALL rttau(kprof, knchpf, opdp_d, tau_d, tausfc_d,nlevsf,fracps_d)
  !
  !-----------------------------------------------------------------
  !*         4.   Integrate *rt* equation.
  !               --------- ---- --------
  CALL rtint(knpf, kchan, kprof, knchpf, prad_d, ptb_d,                  &
       ksat, pemis_d, prefl_d, tau_d, tausfc_d, b_d, ba_d, bs_d,         &
     radov_d, rado_d, bdt_d, bdtr_d, fcld_d, radcl_d, tbcl_d,nstype,&
     nlevsf,fracps_d,xpath,snad2,cnad2,czen,czen2,szen2,surfw_d,&
     nlevcd,fracpc_d,&
     temp_d,ta_d,ts_d,cldf_d,emis_d,emis1_d,plandfastem)

  !
  !-----------------------------------------------------------------
  !
  ! Initialize K variables
  !
  xxm(:,1:knchpf,:)=0.
  xxw(:,1:knchpf,:)=0.
  xxo(:,1:knchpf,:)=0.
  xxc(:,1:knchpf,:)=0.
  debyeprof(:,:,1:knchpf)=0.
  debyesv(:,:,1:knchpf)  =0.
  sqq(:,1:knchpf)=0.
  sqqa(:,1:knchpf)=0.
  sqqo(:,1:knchpf)=0.
  !cldw(:,1:knchpf)=0.
  wmix(:,1:knchpf)=0.
  ozon(:,1:knchpf)=0.
  temp(:,1:knchpf)=0.
  fracps(1:knchpf)=0.
  fracpc(1:knchpf)=0.
  cldf  (1:knchpf)=0.
  ta    (1:knchpf)=0.
  ts    (1:knchpf)=0.
  b   (1:knchpf,:)=0.
  bdt (1:knchpf,:)=0.
  bdtr(1:knchpf,:)=0.
  tau (1:knchpf,:)=0.
  surfw(:)        =0.
  plandfastem(:,1:knchpf)=0.

  !
  !          INITIALISE K-CALCULATION
  prad(:)=1.
  ptb(:)=1.
  !
  !
  ! 4.   Integrate *rt* equation.
  CALL rtintk (knpf, kchan, kprof, knchpf, prad, ptb, prad_d, ptb_d,       &
  kinrad, ksat,                                                          &
  pemis, prefl,  tau,   tausfc,   b,   ba,   bs,   radov,   rado,   bdt, &
  bdtr,   fcld,   radcl,   tbcl,                                         &
  pemis_d, prefl_d, tau_d, tausfc_d, b_d, ba_d, bs_d, radov_d, rado_d, bdt_d,&
  bdtr_d, fcld_d, radcl_d, tbcl_d,nstype,nlevsf,fracps_d,                 &
  xpath,snad2,cnad2,czen,czen2,szen2,surfw,surfw_d,nlevcd,fracpc,fracpc_d,&
  temp,temp_d,ta,ta_d,ts,ts_d,cldf,emis,emis1_d,plandfastem)



  ! 3.   Calculate transmittances on *rt* model levels.
  CALL rttauk (kprof, knchpf, opdp, tau, tausfc, opdp_d, tau_d, tausfc_d,&
       nlevsf,fracps_d,fracps)


  ! 2.   Calculate optical depths.
  CALL opdepk                                                             &
       (knpf, kchan, kprof, knchpf, ksat,                                 &
       opdp,  sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, debyeprof ,            &
       opdp_d, opdpref_d, sqq_d, sqqa_d, sqqo_d,                          &
       xxm_d, xxw_d, xxo_d, xxc_d, debyeprof_d ,sqtpth)

  ! 1.   Set up profile variables.
  CALL prfink                                                             &
       (pav, psav, pssv, pcv, pemis,                                      &
       knpf, klenpf, knav, knsav, knssv, kncv, knchpf,                    &
       pangl, panga, pangs, pangsa, pgrody, ksurf, kprof, ksat,           &
       sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc,               &
       debyeprof, debyesv,                                                &
       psav_d, sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d,                 &
       xxm_d, xxw_d, xxo_d, xxc_d,                                        &
       debyeprof_d, debyesv_d,nlevsf,fracps,xpath,surfw,surfw_d,          &
       nlevcd,fracpc,ts,ts_d,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw,    &
       emis,ta,wmixs,surfp,cldp,cldf,plandfastem)


  RETURN
END SUBROUTINE RTTOVK
