!+ K of set up for profile variables for radiative transfer calculations.
!
SUBROUTINE PRFINK &
  !
  (pav, psav, pssv, pcv, pemis,                            &
  knpf, klenpf, knav, knsav, knssv, kncv, knchpf,          &
  pangl, panga, pangs, pangsa, pgrody, ksurf, kprof, ksat, &
  sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc,     &
  debyeprof, debyesv,                                      &
  psav_d, sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d,       &
  xxm_d, xxw_d, xxo_d, xxc_d,                              &
  debyeprof_d, debyesv_d,nlevsf_d,fracps,xpath,surfw,surfw_d,nlevcd_d,fracpc,&
  ts,ts_d,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw, &
  emis,ta,wmixs,surfp,cldp,cldf)

#include "tsmbkind.h" 
  !
  ! Description:
  ! K to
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
  jpchpf ,&     ! Max no. of profs * chans used
  jplev    ,&   ! No. of pressure levels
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

  USE GRODYK , ONLY : &
  ! Imported Array Variables with intent (in):
  plandfastem   ! GRODY microwave surface emissivity coefficients


  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER_M, INTENT(in) :: knpf         ! number of profiles
  INTEGER_M, INTENT(in) :: klenpf       ! length of atmospheric profile vectors 
  INTEGER_M, INTENT(in) :: knav         ! no of atmospheric profile variables 
                                      ! ......never used
  INTEGER_M, INTENT(in) :: knsav        ! number of surface air variables 
                                      ! ......never used
  INTEGER_M, INTENT(in) :: knssv        ! number of surface skin variables
                                      ! ......never used
  INTEGER_M, INTENT(in) :: kncv         ! number of cloud variables 
                                      ! ......never used
  INTEGER_M, INTENT(in) :: knchpf       ! number of channels*profiles
  INTEGER_M, INTENT(in) :: ksat         ! satellite index (see RTTVI)
                                      ! ......never used

  ! Array  arguments with intent(in):
  INTEGER_M, INTENT(in) :: ksurf(knpf)  ! surface type index
                                      ! ......never used
  INTEGER_M, INTENT(in) :: kprof(knchpf)! profile index
  REAL_B, INTENT(in)    :: pangl(knpf)  ! satellite local zenith angle (deg)
                                      ! ......never used
  REAL_B, INTENT(in)    :: panga(knpf)  ! satellite local azimuth angle (deg)
                                      ! ......never used
  REAL_B, INTENT(in)    :: pangs(knpf)  ! solar zenith angle at surface (deg) 
                                      ! ......never used
  REAL_B, INTENT(in)    :: pangsa(knpf) ! relative satellite solar azimuth angle.
                                      ! ......never used
  ! K input variables
  REAL_B, INTENT(inout)   :: sqwvap(njplev,knchpf)! SQRT of total column water
                                           !     vapour above each level
  REAL_B, INTENT(inout)   :: sqozon(njplev,knchpf)! SQRT of total column ozone 
                                          !     above each level
  REAL_B, INTENT(inout)   :: sqq(njplev,knchpf)   ! SQRT of secant
  REAL_B, INTENT(inout)   :: sqqa(njplev,knchpf)  ! SQWVAP*PATH  (used for amsu)
  REAL_B, INTENT(inout)   :: sqqo(njplev,knchpf)  ! SQOZON * SQRT of secant
  REAL_B, INTENT(in)   :: xxm(njplev,knchpf,njpcofm) ! Func. of profile for MxG
  REAL_B, INTENT(in)   :: xxw(njplev,knchpf,njpcofw) ! .... for water vapour
  REAL_B, INTENT(in)   :: xxo(njplev,knchpf,njpcofo) ! .... for ozone 
  REAL_B, INTENT(in)   :: xxc(njplev,knchpf,1)       ! .... for cloud liquid water
  REAL_B, INTENT(inout)   :: debyeprof(5,njplev,knchpf) ! Functions of debye terms of 
                                                 !   profile for cloud calc
  REAL_B, INTENT(inout)   :: debyesv(5,njplev,knchpf)   ! Functions of debye terms of 
                                                 !   profile for cloud calc

  ! Forward model arrays
  REAL_B, INTENT(in) :: psav_d(njpnsav,knpf) ! surface air variables
  REAL_B, INTENT(in) :: sqwvap_d(njplev,knpf)! SQRT of total column water
                                           !     vapour above each level
  REAL_B, INTENT(in) :: sqozon_d(njplev,knpf)! SQRT of total column ozone 
                                           !     above each level
  REAL_B, INTENT(in) :: sqq_d(njplev,knpf)   ! SQRT of secant
  REAL_B, INTENT(in) :: sqqa_d(njplev,knpf)  ! SQWVAP*PATH  (used for amsu)
  REAL_B, INTENT(in) :: sqqo_d(njplev,knpf)  ! SQOZON * SQRT of secant
  REAL_B, INTENT(in) :: xxm_d(njplev,knpf,njpcofm) ! Func. of profile for MxG
  REAL_B, INTENT(in) :: xxw_d(njplev,knpf,njpcofw) ! ..... for water vapour
  REAL_B, INTENT(in) :: xxo_d(njplev,knpf,njpcofo) ! ..... for ozone 
  REAL_B, INTENT(in) :: xxc_d(njplev,knpf,1)       ! ..... for cloud liquid water
  REAL_B, INTENT(inout) :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms of 
                                                 !   profile for cloud calc
  REAL_B, INTENT(inout) :: debyesv_d(5,njplev,knpf)   ! Functions of debye terms of 
                                                 !   profile for cloud calc

  ! Array  arguments with intent(out):
  ! K arrays
  REAL_B, INTENT(out)    :: pav(klenpf,njpnav,knchpf)! atmospheric profile var.
  REAL_B, INTENT(out)    :: psav(njpnsav,knchpf)     ! surface air variables
  REAL_B, INTENT(out)    :: pssv(njpnssv,knchpf)     ! surface skin variables
  REAL_B, INTENT(out)    :: pcv(njpncv,knchpf)       ! cloud variables 
  REAL_B, INTENT(out)    :: pemis(knchpf)          ! surface emissivities
  REAL_B, INTENT(out)    :: pgrody(6,knpf)         ! grody type MW emiss. coeffs

 REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
 INTEGER_M :: nlevsf_d(jppf) ! Index of nearest std press level at/below surface
 REAL_B    :: fracps(jpchpf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: surfw(jpchpf)    ! Surface windspeed m/s
 REAL_B    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER_M :: nlevcd_d(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL_B    :: fracpc(jpchpf)   ! Fraction of std press level interval by which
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
 REAL_B :: ta(jpchpf)          ! Surface air temperature in K.
 REAL_B :: wmixs(jpchpf)       ! Surface specific humidity in g/kg
 REAL_B :: surfp(jpchpf)       ! Surface pressure in mb=hPa.
 REAL_B :: cldp(jpchpf)        ! Cloud-top pressure in mb=hPa.
 REAL_B :: cldf(jpchpf)        ! Fractional (ir) cloud cover.
 REAL_B :: emis(jpchpf)      ! Surface emissivity

  ! Local parameters:
  INTEGER_M  :: ipf
  INTEGER_M  :: j
  INTEGER_M  :: jl
  REAL_B, PARAMETER :: zangmx = 89.
  REAL_B, PARAMETER :: ZPTHMX = 1.0E6
  ! Local scalars:

  ! Local arrays:

!- End of header ------------------------------------------------------

  ! -----------------------------------------------------------------
  !* 4.   Set up profile variables for transmittance calc.
  ! --- -- ------- --------- --- ------------- ----
  call prftauk( knpf, kprof, knchpf,                                         &
  sqwvap  , sqozon,   sqq,   sqqa,   sqqo,   xxm,   xxw,   xxo,   xxc,  &
  sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d, xxm_d, xxw_d, xxo_d, xxc_d, ksat,&
  xpath,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw)
  !
  !     -----------------------------------------------------------------
  !* 3.   Set related profile parameters.
  ! --- ------- ------- ----------
  !
  !* 3.3  Set microwave cloud parameters.
  !
  call debyek(debyeprof, debyesv, knpf, knchpf, kprof, debyeprof_d, debyesv_d,&
              temp,ts,temp_d,ts_d)
  !
  !* 3.2  Set cloud pressure parameters.
  !
  call prslevk(cldp, nlevcd_d, fracpc, knpf, kprof, knchpf)
  !
  !* 3.1  Set surface pressure parameters.
  !
  call prslevk(surfp, nlevsf_d, fracps, knpf, kprof, knchpf)
  !
  !     -----------------------------------------------------------------
  !* 2.   Unpack profile vector.
  !               ------ ------- ------
  psav(:,:)=0.
  !
  do j = 1, knchpf
     ipf = kprof(j)
     !...temperature profile.......
     do jl = 1, klenpf
        pav(jl,1,j) = temp(jl,j)      ! temp in degk
     end do
     !....water vapour profile......
     do jl = 1, klenpf
        pav(jl,2,j) = wmix(jl,j)*1E+06*1.60771704! water in g/kg --> ppmv
     end do
     !.....ozone profile......
     do jl = 1, klenpf
        pav(jl,3,j) = ozon(jl,j)*rcnv !ozone in ppmv --> kg/kg
     end do
     !...cloud liquid water  
     do jl = 1, klenpf                ! cloud liquid water (kg/kg)
        pav(jl,4,j)  =  cldw(jl,j) 
     end do
     !
     psav(1,j) = ta(j)                ! 2m temp
     psav(2,j) = 0.                   !NOT CURRENTLY USED
     pssv(1,j) = ts(j)                ! skin temp
     psav(3,j) = surfp(j)             ! surface pressure hpa
     if ( surfw_d(ipf) > 0. ) then
        psav(4,j) = psav(4,j) + surfw(j)*psav_d(4,ipf)/surfw_d(ipf) ! u  wind 
        psav(5,j) = psav(5,j) + surfw(j)*psav_d(5,ipf)/surfw_d(ipf) ! v  wind
     endif
     !...cloud variables        
     pcv(1,j) = cldp(j)               ! cloud top pressure (hpa)
     pcv(2,j) = cldf(j)               ! cloud fraction (0-1)
  !.. transfer grody parameters to common
     do jl = 1, 5
        pssv(jl+1,j) = plandfastem(jl,j)   ! Fastem land params     
     end do
  end do!---------- End of profile loop
  !
  !
  !..surface emissivity for each channel
  do j = 1, knchpf
     pemis(j) = emis(j)               ! surface emissivity (0-1)
  end do
  do jl = 1, 6
     pgrody(jl,1)=0.0  
  end do
  !
  ! -----------------------------------------------------------------
  !* 1.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
  ! --- -- ----------------- ------- ----------
  !
  !* 1.2  SET UP SURFACE TYPE INFO.
  !
  ! NO AD REQUIRED
  !
  !* 1.1  SATELLITE AND SOLAR GEOMETRY.
  !
  ! NO AD REQUIRED
  !
  ! -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRFINK
