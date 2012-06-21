!+ Tangent linear of set up for profile variables for radiative transfer calculations.
!
SUBROUTINE PRFINTL &
  !
  (pav, psav, pssv, pcv, pemis,                 &
  knpf, klenpf, knav, knsav, knssv, kncv, knchpf,      &
  pangl, panga, pangs, pangsa, pgrody, ksurf, ksat,    &
  sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, &
  debyeprof, debyesv,                                  &
  psav_d, sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d,   &
  xxm_d, xxw_d, xxo_d, xxc_d,                          &
  debyeprof_d, debyesv_d,nlevsf_d,fracps,xpath,surfw,surfw_d,nlevcd_d,fracpc,&
  ts,ts_d,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw, &
  emis,ta,wmixs,surfp,cldp,cldf)

#include "tsmbkind.h" 
  !
  ! Description:
  ! Tangent linear to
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
  jplev    ,&   ! No. of pressure levels
  jpchpf ,&     ! Max no. of profs * chans used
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
  
  USE GRODY , ONLY : &
  ! Imported Array Variables with intent (in):
  plandfastem_d => plandfastem   ! GRODY microwave surface emissivity coefficients

  USE GRODYTL , ONLY : &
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
  REAL_B, INTENT(in)    :: pangl(knpf)  ! satellite local zenith angle (deg)
                                      ! ......never used
  REAL_B, INTENT(in)    :: panga(knpf)  ! satellite local azimuth angle (deg)
                                      ! ......never used
  REAL_B, INTENT(in)    :: pangs(knpf)  ! solar zenith angle at surface (deg) 
                                      ! ......never used
  REAL_B, INTENT(in)    :: pangsa(knpf) ! relative satellite solar azimuth angle.
                                      ! ......never used
  REAL_B, INTENT(in)    :: pgrody(6,knpf)    ! grody type MW emissivity coeffs
  ! Tangent linear input variables
  REAL_B, INTENT(in)    :: pav(klenpf,njpnav,knpf)! atmospheric profile variables
  REAL_B, INTENT(in)    :: psav(njpnsav,knpf)     ! surface air variables
  REAL_B, INTENT(in)    :: pssv(njpnssv,knpf)     ! surface skin variables
  REAL_B, INTENT(in)    :: pcv(njpncv,knpf)       ! cloud variables 
  REAL_B, INTENT(in)    :: pemis(knchpf)          ! surface emissivities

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
  REAL_B, INTENT(in) :: xxw_d(njplev,knpf,njpcofw) ! ...... for water vapour
  REAL_B, INTENT(in) :: xxo_d(njplev,knpf,njpcofo) ! ...... for ozone 
  REAL_B, INTENT(in) :: xxc_d(njplev,knpf,1)       ! ...... for cloud liquid water

  REAL_B, INTENT(inout) :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms of 
                                                 !   profile for cloud calc
  REAL_B, INTENT(inout) :: debyesv_d(5,njplev,knpf)   ! Functions of debye terms of 
                                                 !   profile for cloud calc

  ! Array  arguments with intent(out):
  ! Tangent linear arrays
  REAL_B, INTENT(out) :: sqwvap(njplev,knpf)! SQRT of total column water
                                          !     vapour above each level
  REAL_B, INTENT(out) :: sqozon(njplev,knpf)! SQRT of total column ozone 
                                          !     above each level
  REAL_B, INTENT(out) :: sqq(njplev,knpf)   ! SQRT of secant(view path at surface)
  REAL_B, INTENT(out) :: sqqa(njplev,knpf)  ! SQWVAP*PATH  (used for amsu)
  REAL_B, INTENT(out) :: sqqo(njplev,knpf)  ! SQOZON * SQRT of secant
  REAL_B, INTENT(out) :: xxm(njplev,knpf,njpcofm) ! Func. of profile for MxG
  REAL_B, INTENT(out) :: xxw(njplev,knpf,njpcofw) ! ...... for water vapour
  REAL_B, INTENT(out) :: xxo(njplev,knpf,njpcofo) ! ...... for ozone 
  REAL_B, INTENT(out) :: xxc(njplev,knpf,1)       ! ...... for cloud liquid water
  REAL_B, INTENT(out) :: debyeprof(5,njplev,knpf) ! Functions of debye terms of 
                                                !   profile for cloud calc
  REAL_B, INTENT(out) :: debyesv(5,njplev,knpf)   ! Functions of debye terms of 
                                                !   profile for cloud calc

 REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
 INTEGER_M :: nlevsf_d(jppf) ! Index of nearest std press level at/below surface
 REAL_B    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: surfw(jppf)    ! Surface windspeed m/s
 REAL_B    :: surfw_d(jppf)    ! Surface windspeed m/s
 INTEGER_M :: nlevcd_d(jppf)   ! Index of nearest std press level at/below
                            ! cloud top.
 REAL_B    :: fracpc(jppf)   ! Fraction of std press level interval by which
                            ! cloud is above level NLEVCD.
 REAL_B :: ts(jppf)          ! Surface skin temperature in K.
 REAL_B :: ts_d(jppf)          ! Surface skin temperature in K.
 REAL_B :: temp(jplev,jppf)  ! Temperature profile in K.
 REAL_B :: temp_d(jplev,jppf)  ! Temperature profile in K.
 REAL_B :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL_B :: wmix_d(jplev,jppf)  ! Specific humidity profile in g/kg
 REAL_B :: ozon(jplev,jppf)  ! Ozone profile in ppmv
 REAL_B :: ozon_d(jplev,jppf)  ! Ozone profile in ppmv
 REAL_B :: cldw(jplev,jppf)  ! Cloud liquid water in kg/kg
 REAL_B :: ta(jppf)          ! Surface air temperature in K.
 REAL_B :: wmixs(jppf)       ! Surface specific humidity in g/kg
 REAL_B :: surfp(jppf)       ! Surface pressure in mb=hPa.
 REAL_B :: cldp(jppf)        ! Cloud-top pressure in mb=hPa.
 REAL_B :: cldf(jppf)        ! Fractional (ir) cloud cover.
 REAL_B :: emis(jpchpf)      ! Surface emissivity


  ! Local parameters:
  INTEGER_M   :: j
  INTEGER_M   :: jl
  INTEGER_M   :: jn
  REAL_B, PARAMETER :: zangmx = 89.
  REAL_B, PARAMETER :: ZPTHMX = 1.0E6

  ! Local scalars:

  ! Local arrays:

!- End of header ------------------------------------------------------

  !
  !     -----------------------------------------------------------------
  !*         1.   set up profile-dependent 'known' quantities.
  !               --- -- ----------------- ------- ----------
  !
  !*         1.1  satellite and solar geometry.
  !
  ! NO TL REQUIRED
  !
  !*         1.2  set up surface type info.
  !
  ! NO TL REQUIRED
  !
  !     -----------------------------------------------------------------
  !*         2.   unpack profile vectors.
  !               ------ ------- -------
  DO j=1,knpf
     !....temperature      
     DO  jl=1,klenpf
        temp(jl,j) = pav(jl,1,j)         ! temp degk
     END DO
     !....water vapour
     DO  jl=1,klenpf
        wmix(jl,j) = pav(jl,2,j)*1E+06*1.60771704 !convesion to ppmv    
     END DO                            !ratio kg/kg --> g/kg       
     !....ozone
     DO  jl=1,klenpf              ! ozone profile kg/kg -->ppmv
        ozon(jl,j) = pav(jl,3,j)*rcnv 
     END DO
     !...cloud liquid water  
     DO  jl=1,klenpf              ! cloud liquid water (kg/kg)
        cldw(jl,j) = pav(jl,4,j) 
     END DO
     !...surface variables     
     ta(j)    = psav(1,j)             ! 2m temp  
     wmixs(j) = 0.0		      ! NOT CURRENTLY USED
     ts(j)    = pssv(1,j)             ! skin temp
     surfp(j) = psav(3,j)             ! surface pressure hpa
     if( surfw_d(j) > 0.) then
        surfw(j) = (psav(4,j)*psav_d(4,j)+psav(5,j)*psav_d(5,j)) &
                    /surfw_d(j)       !10m wind speed (m/s)
     ELSE
        surfw(j) = 0.
     ENDIF
!    surfd(j) = 0.                     ! ! No TL of surf wind direction (deg)
     !...cloud variables        
     cldp(j)  = pcv(1,j)              ! cloud top pressure (hpa)
     cldf(j)  = pcv(2,j)              ! cloud fraction (0-1)
     !.. transfer grody parameters to common
     DO jn = 1 , 5
        plandfastem(jn,j) = pssv(jn+1,j)    ! Fastem land params  
     END DO
  END DO
  !
  !..surface emissivity for each channel
  DO  j = 1 , knchpf
     emis(j) = pemis(j)               ! surface emissivity (0-1)
  END DO
  !     -----------------------------------------------------------------
  !*         3    No check of profile parameters for TL
  !
  !     -----------------------------------------------------------------
  !*         4.   set related profile parameters.
  !               --- ------- ------- ----------
  !
  !*         4.1  set surface pressure parameters.
  !
  CALL prslevtl(surfp, nlevsf_d, fracps, knpf)
  !
  !*         4.2  set cloud pressure parameters.
  !
  CALL prslevtl(cldp, nlevcd_d, fracpc, knpf)
  !
  !*         4.3  set microwave cloud and surface emissivity parameters.
  ! 
  CALL debyetl(debyeprof, debyesv, knpf, debyeprof_d, debyesv_d,&
               temp,ts,temp_d,ts_d)
  !
  !     -----------------------------------------------------------------
  !*         5.   set up profile variables for transmittance calc.
  !               --- -- ------- --------- --- ------------- ----
  CALL prftautl(knpf, sqwvap, sqozon, sqq, sqqa, sqqo, xxm, xxw, xxo, xxc, &
       sqwvap_d, sqozon_d, sqq_d, sqqa_d, sqqo_d, xxm_d, xxw_d, xxo_d, xxc_d,&
       ksat,xpath,temp,temp_d,wmix,wmix_d,ozon,ozon_d,cldw)
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRFINTL
