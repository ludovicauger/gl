!+ K of fast radiative transfer model.
!
SUBROUTINE RTTOVK &
     (knpf, klenpf, knav, knsav, knssv, kncv,                            &
     ppres, pangl, panga, pangs, pangsa, pgrody, ksurf, ksat, knchpf,    &
     kchan, kprof, pav, psav, pssv, pcv, pemis,                          &
     pav_d, psav_d, pssv_d, pcv_d, pemis_d,                              &
     prad_d, ptb_d, kinrad, ifail)
#include "tsmbkind.h" 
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

  USE GRODYK , ONLY : &
  ! Imported Array Variables with intent (in):
  plandfastem            ! Fastem microwave surface emissivity coefficients

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER_M , INTENT(in) :: knpf           ! Number of profiles
  INTEGER_M , INTENT(in) :: klenpf         ! Length of input  profile vectors 
  INTEGER_M , INTENT(in) :: knav           ! Number of atmospheric profile vars. 
  INTEGER_M , INTENT(in) :: knsav          ! Number of surface air variables 
  INTEGER_M , INTENT(in) :: knssv          ! Number of surface skin variables
  INTEGER_M , INTENT(in) :: kncv           ! Number of cloud variables 
  INTEGER_M , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  INTEGER_M , INTENT(in) :: knchpf         ! Number of output radiances
                                         !    (= channels used * profiles) 
  INTEGER_M, INTENT(in)  :: kinrad         ! Input switch: 1=rads 2=br.temps

  ! Array  arguments with intent(in):
  INTEGER_M , INTENT(in) :: kchan(knchpf)  ! Channel indices
  INTEGER_M , INTENT(in) :: kprof(knchpf)  ! Profiles indices
  INTEGER_M , INTENT(in) :: ksurf(knpf)    ! Surface type index
  REAL_B , INTENT(in)    :: ppres(njplev)  ! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors
  REAL_B , INTENT(in)    :: pangl(knpf)    ! Satellite local zenith angle (deg)
  REAL_B , INTENT(in)    :: panga(knpf)    ! Satellite local azimuth angle (deg)
  REAL_B , INTENT(in)    :: pangs(knpf)    ! Solar zenith angle at surface (deg)
  REAL_B , INTENT(in)    :: pangsa(knpf)   ! Relative sat. solar azimuth angle.
  REAL_B , INTENT(inout)    :: pgrody(6,knpf) ! Grody type MW emissivity coeffs
  ! Input Variables
  REAL_B , INTENT(in)    :: pav_d(njplev,njpnav,knpf)! Atmosp. profile variables
  REAL_B , INTENT(in)    :: psav_d(njpnsav,knpf)     ! Surface air variables
  REAL_B , INTENT(in)    :: pssv_d(njpnssv,knpf)     ! Surface skin variables
  REAL_B , INTENT(in)    :: pcv_d(njpncv,knpf)       ! Cloud variables
  REAL_B , INTENT(inout) :: pemis_d(knchpf)          ! Surface emissivities

  ! Scalar arguments with intent(out):

  ! Array  arguments with intent(out):
  INTEGER_M , INTENT(out) :: ifail(knpf,njpnsat)  !  return flag 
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
  REAL_B , INTENT(out)   :: pav(njplev,njpnav,knchpf)  ! Atmosp. profile variables
  REAL_B , INTENT(out)   :: psav(njpnsav,knchpf)       ! Surface air variables
  REAL_B , INTENT(out)   :: pssv(njpnssv,knchpf)       ! Surface skin variables
  REAL_B , INTENT(out)   :: pcv(njpncv,knchpf)         ! Cloud variables
  REAL_B , INTENT(out)   :: pemis(knchpf)            ! Surface emissivities
  ! Forward model output
  REAL_B , INTENT(out)    :: prad_d(knchpf)   ! radiances (mw/cm-1/ster/sq.m)
  REAL_B , INTENT(out)    :: ptb_d(knchpf)    ! brightness temperatures (K)

  ! Local arrays:
 REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
 REAL_B :: xpath1(jppf) ! XPATH - 1
 REAL_B :: sqtpth(jppf) ! Sqrt of XPATH
 REAL_B :: xpaths(jppf) ! Secant of solar zenith angle at surface
 REAL_B :: snad2(jppf)  ! Sine nadir angle squared
 REAL_B :: cnad2(jppf)  ! Cos nadir angle squared
 REAL_B :: czen(jppf)   ! Cosine zenith angle
 REAL_B :: czen2(jppf)  ! Cos zenith angle squared
 REAL_B :: szen2(jppf)  ! Sine zenith angle squared
 INTEGER_M :: nstype(jpchpf)   ! Surface type index; 1=sea, 2=land.
 INTEGER_M :: nlevsf(jpchpf)   ! Index of nearest std press level at/below surface
 REAL_B    :: fracps(jpchpf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: fracps_d(jppf) ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: surfw(jpchpf)    ! Surface windspeed m/s
 REAL_B    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER_M :: nlevcd(jpchpf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL_B    :: fracpc(jpchpf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B    :: fracpc_d(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B :: ts(jpchpf)          ! Surface skin temperature in K.
 REAL_B :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL_B :: temp(jplev,jpchpf)  ! Temperature profile in K.
 REAL_B :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL_B :: wmix(jplev,jpchpf)  ! Specific humidity profile in g/kg
 REAL_B :: wmix_d(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL_B :: ozon(jplev,jpchpf)  ! Ozone profile in ppmv
 REAL_B :: ozon_d(jplev,jppf)  ! Ozone profile in ppmv
 REAL_B :: cldw(jplev,jpchpf)  ! Cloud liquid water in kg/kg
 REAL_B :: cldw_d(jplev,jppf)  ! Cloud liquid water in kg/kg
 REAL_B :: ta(jpchpf)          ! Surface air temperature in K.
 REAL_B :: ta_d(jppf)          ! Surface air temperature in K.
 REAL_B :: wmixs(jpchpf)       ! Surface specific humidity in g/kg
 REAL_B :: wmixs_d(jppf)       ! Surface specific humidity in g/kg
 REAL_B :: surfp(jpchpf)       ! Surface pressure in mb=hPa.
 REAL_B :: surfp_d(jppf)       ! Surface pressure in mb=hPa.
 REAL_B :: cldp(jpchpf)        ! Cloud-top pressure in mb=hPa.
 REAL_B :: cldp_d(jppf)        ! Cloud-top pressure in mb=hPa.
 REAL_B :: cldf(jpchpf)        ! Fractional (ir) cloud cover.
 REAL_B :: cldf_d(jppf)        ! Fractional (ir) cloud cover.
 REAL_B :: emis(jpchpf)      ! Surface emissivity
 REAL_B :: emis_d(jpchpf)      ! Surface emissivity
 REAL_B :: emis1_d(jpchpf)      ! Surface emissivity

  ! K arrays
  ! K variables input
  REAL_B :: prad(knchpf)               ! radiances (mw/cm-1/ster/sq.m)
  REAL_B :: ptb(knchpf)                ! brightness temperatures (K)
  REAL_B :: opdp(knchpf,njplev)        ! Optical depth from press level to space 
  REAL_B :: sqwvap(njplev,knchpf)        ! SQRT of total column water
                                     !     vapour above each level
  REAL_B :: sqozon(njplev,knchpf)        ! SQRT of total column ozone 
                                     !     above each level
  REAL_B :: sqq(njplev,knchpf)           ! SQRT of secant(view path at surface)
  REAL_B :: sqqa(njplev,knchpf)          ! SQWVAP*PATH  (used for amsu channels)
  REAL_B :: sqqo(njplev,knchpf)          ! SQOZON * SQRT of secant(view path
                                     !      at surface)
  REAL_B :: xxm(njplev,knchpf,njpcofm)   ! Functions of profile for mixed gas 
  REAL_B :: xxw(njplev,knchpf,njpcofw)   ! Functions of profile for water vapour 
  REAL_B :: xxo(njplev,knchpf,njpcofo)   ! Functions of profile for ozone 
  REAL_B :: xxc(njplev,knchpf,1)         ! Funct. of profile for cloud liquid water

  REAL_B :: b(knchpf,njplev)           ! PLANCK functions for temp. profiles
  REAL_B :: ba(knchpf)                 ! PLANCK functions for surface air temp.
  REAL_B :: bs(knchpf)                 ! PLANCK functions for surface skin temp.
  REAL_B :: bdt(knchpf,njplev)         ! Stores upwelling radiation from
                                     !   atmosphere above each level.
  REAL_B :: bdtr(knchpf,njplev)        ! Stores downwelling radiation at
                                     !   each level from atmosphere above
  REAL_B :: fcld(knchpf)               ! Effective fractional cloud 
                                     !   cover for each chan * prof
  REAL_B :: radcl(knchpf)              ! Clear column radiances
  REAL_B :: tbcl(knchpf)               ! Clear column brightness temp. (K)
      
  REAL_B :: debyeprof(5,njplev,knchpf)   ! Functions of debye terms of 
                                     !   profile for cloud calc
  REAL_B :: debyesv(5,njplev,knchpf)     ! Functions of debye terms of 
                                     !   surface t for emiss calc
  REAL_B :: radov(knchpf,njplev)      ! overcast radiance at 
                                     !   each level in mw/m2/sr/cm-1
  REAL_B :: rado(knchpf)              ! overcast radiance at given
                                     !   cloud top in mw/m2/sr/cm-1
  REAL_B :: tau(knchpf,njplev)        ! transmittance from each 
                                     !   standard pressure level
  REAL_B :: tausfc(knchpf)            ! transmittance from surface
  REAL_B :: prefl(knchpf)              ! reflectivities

  ! Direct model arrays
  REAL_B :: opdp_d(knchpf,njplev)      ! Optical depth from press level to space 
  REAL_B :: opdpref_d(knchpf,njplev)   ! same as OPDP but without control check
  REAL_B :: sqwvap_d(njplev,knpf)      ! SQRT of total column water
                                     !     vapour above each level
  REAL_B :: sqozon_d(njplev,knpf)      ! SQRT of total column ozone 
                                     !     above each level
  REAL_B :: sqq_d(njplev,knpf)         ! SQRT of secant_d(view path at surface)
  REAL_B :: sqqa_d(njplev,knpf)        ! SQWVAP*PATH  (used for amsu channels)
  REAL_B :: sqqo_d(njplev,knpf)        ! SQOZON * SQRT of secant(view path
                                     !      at surface)
  REAL_B :: xxm_d(njplev,knpf,njpcofm) ! Functions of profile for mixed gas 
  REAL_B :: xxw_d(njplev,knpf,njpcofw) ! Functions of profile for water vapour 
  REAL_B :: xxo_d(njplev,knpf,njpcofo) ! Functions of profile for ozone 
  REAL_B :: xxc_d(njplev,knpf,1)       ! Funct. of profile for cloud liquid water

  REAL_B :: b_d(knchpf,njplev)         ! PLANCK functions for temp. profiles
  REAL_B :: ba_d(knchpf)               ! PLANCK functions for surface air temp.
  REAL_B :: bs_d(knchpf)               ! PLANCK functions for surface skin temp.
  REAL_B :: bdt_d(knchpf,njplev)       ! Stores upwelling radiation from
                                     !   atmosphere above each level.
  REAL_B :: bdtr_d(knchpf,njplev)      ! Stores downwelling radiation at
                                     !   each level from atmosphere above
  REAL_B :: fcld_d(knchpf)             ! Effective fractional cloud 
                                     !   cover for each chan * prof
  REAL_B :: radcl_d(knchpf)            ! Clear column radiances
  REAL_B :: tbcl_d(knchpf)             ! Clear column brightness temp. (K)
      
  REAL_B :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms of 
                                     !   profile for cloud calc
  REAL_B :: debyesv_d(5,njplev,knpf)   ! Functions of debye terms of 
                                     !   surface t for emiss calc
  REAL_B :: radov_d(knchpf,njplev)    ! overcast radiance at 
                                     !   each level in mw/m2/sr/cm-1
  REAL_B :: rado_d(knchpf)            ! overcast radiance at given
                                     !   cloud top in mw/m2/sr/cm-1
  REAL_B :: tau_d(knchpf,njplev)      ! transmittance from each 
                                     !   standard pressure level
  REAL_B :: tausfc_d(knchpf)          ! transmittance from surface

  REAL_B :: prefl_d(knchpf)            ! reflectivities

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
       ifail)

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
     temp_d,ta_d,ts_d,cldf_d,emis_d,emis1_d)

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
  temp,temp_d,ta,ta_d,ts,ts_d,cldf,emis,emis1_d)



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
       emis,ta,wmixs,surfp,cldp,cldf)


  RETURN
END SUBROUTINE RTTOVK
