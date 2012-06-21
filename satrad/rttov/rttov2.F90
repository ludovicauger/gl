!+ Fast radiative transfer model.
 
SUBROUTINE RTTOV2 &
     (knpf, klenpf, knav, knsav, knssv, kncv,                            &
     ppres, pangl, panga, pangs, pangsa, pgrody, ksurf, ksat, knchpf,    &
     kchan, kprof, pav, psav, pssv, pcv, pemis, ifail, prad, ptb, radov, &
     rado, tau, tausfc,nstype)
#include "tsmbkind.h" 
!
! Description:
! to compute multi-channel radiances and brightness
! temperatures for many profiles.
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
!        31/01/2001  More cloud computations. stored in radov (F. Chevallier)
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
  INTEGER_M , INTENT(in) :: knpf           ! Number of profiles
  INTEGER_M , INTENT(in) :: klenpf         ! Length of input  profile vectors 
  INTEGER_M , INTENT(in) :: knav           ! Number of atmospheric profile vars. 
  INTEGER_M , INTENT(in) :: knsav          ! Number of surface air variables 
  INTEGER_M , INTENT(in) :: knssv          ! Number of surface skin variables
  INTEGER_M , INTENT(in) :: kncv           ! Number of cloud variables 
  INTEGER_M , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  INTEGER_M , INTENT(in) :: knchpf         ! Number of output radiances
                                         !    (= channels used * profiles) 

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
  REAL_B , INTENT(in)    :: pgrody(6,knpf) ! Grody type MW emissivity coeffs
  REAL_B , INTENT(in)    :: pav(njplev,njpnav,knpf)! Atmosp. profile variables
  REAL_B , INTENT(in)    :: psav(njpnsav,knpf)    ! Surface air variables
  REAL_B , INTENT(in)    :: pssv(njpnssv,knpf)    ! Surface skin variables
  REAL_B , INTENT(in)    :: pcv(njpncv,knpf)      ! Cloud variables

  ! Array  arguments with intent(inout):
  REAL_B , INTENT(inout) :: pemis(knchpf)         !  surface emissivities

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

  REAL_B , INTENT(out)    :: prad(knchpf)         ! radiances (mw/cm-1/ster/sq.m)
  REAL_B , INTENT(out)    :: ptb(knchpf)          ! brightness temperatures (K)
  REAL_B , INTENT(out)    :: radov(knchpf,2*njplev+2) 
    ! RT quantities for possible cloud computations outside RTTOV, 
    !   in mw/m2/sr/cm-1 :
    ! radov (:,1:njplev)          : overcast radiance at given cloud top 
    ! radov (:,njplev+1,2*njplev) : contribution to radiance of
    !                               downward cloud emission at given cloud top 
    ! radov (:,2*njplev+1)        : clear-sky radiance without reflection term
    ! radov (:,2*njplev+2)        : reflected clear-sky downwelling radiance 

  REAL_B , INTENT(out)    :: rado(knchpf)        ! overcast radiance at given
                                                !   cloud top in mw/m2/sr/cm-1
  REAL_B , INTENT(out)    :: tau(knchpf,njplev)  ! transmittance from each 
                                                !   standard pressure level
  REAL_B , INTENT(out)    :: tausfc(knchpf)      ! transmittance from surface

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
 INTEGER_M :: nstype(jppf)   ! Surface type index; 1=sea, 2=land.
 INTEGER_M :: nlevsf(jppf)   ! Index of nearest std press level at/below surface
 REAL_B    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: surfw(jppf)    ! Surface windspeed m/s
 INTEGER_M :: nlevcd(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL_B    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B :: ts(jppf)          ! Surface skin temperature in K.
 REAL_B :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL_B :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL_B :: ozon(jplev,jppf)  ! Ozone profile in ppmv
 REAL_B :: cldw(jplev,jppf)  ! Cloud liquid water in kg/kg
 REAL_B :: ta(jppf)          ! Surface air temperature in K.
 REAL_B :: wmixs(jppf)       ! Surface specific humidity in g/kg
 REAL_B :: surfp(jppf)       ! Surface pressure in mb=hPa.
 REAL_B :: cldp(jppf)        ! Cloud-top pressure in mb=hPa.
 REAL_B :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL_B :: emis(jpchpf)      ! Surface emissivity
 REAL_B :: emis1(jpchpf)      ! Surface emissivity


  REAL_B :: opdp(knchpf,njplev)        ! Optical depth from press level to space 
  REAL_B :: opdpref(knchpf,njplev)     ! same as OPDP but without control check
  REAL_B :: sqwvap(njplev,knpf)        ! SQRT of total column water
                                     !     vapour above each level
  REAL_B :: sqozon(njplev,knpf)        ! SQRT of total column ozone 
                                     !     above each level
  REAL_B :: sqq(njplev,knpf)           ! SQRT of secant(view path at surface)
  REAL_B :: sqqa(njplev,knpf)          ! SQWVAP*PATH  (used for amsu channels)
  REAL_B :: sqqo(njplev,knpf)          ! SQOZON * SQRT of secant(view path
                                     !      at surface)
  REAL_B :: xxm(njplev,knpf,njpcofm)   ! Functions of profile for mixed gas 
  REAL_B :: xxw(njplev,knpf,njpcofw)   ! Functions of profile for water vapour 
  REAL_B :: xxo(njplev,knpf,njpcofo)   ! Functions of profile for ozone 
  REAL_B :: xxc(njplev,knpf,1)         ! Funct. of profile for cloud liquid water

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
      
  REAL_B :: debyeprof(5,njplev,knpf)   ! Functions of debye terms of 
                                     !   profile for cloud calc
  REAL_B :: debyesv(5,njplev,knpf)     ! Functions of debye terms of 
                                     !   surface t for emiss calc
  REAL_B :: pref(knchpf)               ! reflectivities

  REAL_B :: plandfastem(6,jppf)

!- End of header ------------------------------------------------------

  !  The terms "constant" and "variable" are employed here in the sense used 
  !  in variational analysis, i.e. an input variable is a parameter with
  !  respect to which a gradient will be calculated in the associated
  !  tangent linear (TL) and adjoint (AD) routines. 
  !
  !
  !
  !-----------------------------------------------------------------
  !*         1.   Set up profile variables.
  !               --- -- ------- ---------
  CALL prfin(ppres, pav, psav, pssv, pcv, pemis, knpf, klenpf,&
       & knav, knsav, knssv, kncv, knchpf,&
       & pangl, panga, pangs, pangsa, pgrody,&
       & ksurf, ksat, sqwvap, sqozon, sqq, sqqa, sqqo,&
       & xxm, xxw, xxo, xxc, debyeprof, debyesv, nstype,&
       & xpath,xpath1,sqtpth,xpaths,snad2,cnad2,czen,czen2,szen2,&
       & nlevsf,fracps,surfw,nlevcd,fracpc,&
       & ts,temp,wmix,ozon,cldw,emis,ta,wmixs,surfp,cldp,cldf,&
       & plandfastem,ifail)

  !
  !-----------------------------------------------------------------
  !*         2.   Calculate optical depths.
  !               --------- ------- ------
  CALL opdep(knpf, kchan, kprof, knchpf, ksat,&
       & opdp, opdpref, sqq, sqqa, sqqo,&
       & xxm, xxw, xxo, xxc, debyeprof,sqtpth)
  !
  !-----------------------------------------------------------------
  !*         3.   Calculate transmittances on *rt* model levels.
  !               --------- -------------- -- ---- ----- ------
  CALL rttau(kprof, knchpf, opdp, tau, tausfc,nlevsf,fracps)
  !
  !-----------------------------------------------------------------
  !*         4.   Integrate *rt* equation.
  !               --------- ---- --------
  CALL rtint2(knpf, kchan, kprof, knchpf, prad, ptb,&
       & ksat, pemis, pref, tau, tausfc, b, ba, bs,&
       & radov, rado, bdt, bdtr, fcld, radcl, tbcl,nstype,nlevsf,fracps,&
       & xpath,snad2,cnad2,czen,czen2,szen2,surfw,nlevcd,fracpc,&
       & temp,ta,ts,cldf,emis,emis1,plandfastem)

  !
  !-----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTTOV2
