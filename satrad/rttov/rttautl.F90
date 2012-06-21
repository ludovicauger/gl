!+ Tangent linear of calculation of transmittance on levels of
!  radiative transfer model.
!
SUBROUTINE RTTAUTL (kprof, knchpf, opdp, tau, tausfc, opdp_d, tau_d, tausfc_d,&
                    nlevsf_d,fracps_d,fracps)
#include "tsmbkind.h" 

  !
  ! Description:
  ! TL of routine to
  ! To interpolate optical depths on to levels of radiative transfer model
  ! (which, at present, entails only surface transmittance, as
  ! other optical depths are on *rt* levels) and to convert
  ! optical depths to transmittances.
  !
  ! Method:
  ! See  J.R.EYRE :  ECMWF TECH MEM 176.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  !          6/12/90    Original code.  J.R.EYRE    *ECMWF*   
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
  njplev        ! No. of pressure levels

  IMPLICIT NONE
  
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER_M, INTENT(in) :: knchpf               ! Number of radiances 
                                              !   (chans * profs)
  ! Array  arguments with intent(in):
  INTEGER_M, INTENT(in) :: kprof(knchpf)        ! Profile indices for each rad
  ! From Forward model:
  REAL_B, INTENT(in)    :: opdp_d(knchpf,njplev)! Optical depth from press level
                                              !   to space
  REAL_B, INTENT(in)    :: tau_d(knchpf,njplev) ! Transmittances from each level
                                              !   to space
  REAL_B, INTENT(in)    :: tausfc_d(knchpf)     ! Transmittances from surface to
  ! from Tangent linear :
  REAL_B, INTENT(in)    :: opdp(knchpf,njplev)  ! Optical depth from press level
                                              !   to space
                                              ! space
  
  ! Array  arguments with intent(out):
  ! Tangent linear of:
  REAL_B, INTENT(out)   :: tau(knchpf,njplev)   ! Transmittances from each level
                                              !   to space
  REAL_B, INTENT(out)   :: tausfc(knchpf)       ! Transmittances from surface to
                                              ! space
 INTEGER_M :: nlevsf_d(jppf) ! Index of nearest std press level at/below surface
 REAL_B    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
 REAL_B    :: fracps_d(jppf) ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.

  ! Local scalars:
  INTEGER_M :: j                                ! channel indice
  INTEGER_M :: jl                               ! level indice
  INTEGER_M :: ipf                              ! profile indice
  INTEGER_M :: isf                              ! nearest surface level
  REAL_B    :: za                               ! optical depth

!- End of header ------------------------------------------------------


  !
  ! -----------------------------------------------------------------
  !* 1. Interpolate optical depths to *rt* model levels.
  !               ----------- ------- ------ -- ---- ----- ------
  !          not required (yet), except for ...
  !
  ! -----------------------------------------------------------------
  !* 2. Calculate optical depth and transmittance at surface.
  ! --------- ------- ----- --- ------------- -- -------
  DO j=1,knchpf
     ipf = kprof(j)
     isf = nlevsf_d(ipf)
     za  = opdp(j,isf)  &
           + fracps_d(ipf)*(opdp(j,isf-1) - opdp(j,isf)) &
           + fracps(ipf)*(opdp_d(j,isf-1) - opdp_d(j,isf))
     tausfc(j) = -za * tausfc_d(j)
  END DO
  !
  ! -----------------------------------------------------------------
  !*3. Convert optical depths to transmittances.
  ! -----------------------------------------------------------------
  DO jl=1,njplev
     DO j=1,knchpf
        tau(j,jl) = -opdp(j,jl) * tau_d(j,jl)
     END DO
  END DO
  !
  ! -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTTAUTL
