!+ Calculate transmittance on levels of radiative transfer model.
!
SUBROUTINE RTTAU (kprof, knchpf, opdp, tau, tausfc,nlevsf,fracps)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  !
  ! Description:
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
  jplev    ,&   ! No. of pressure levels
  njplev        ! No. of pressure levels

  IMPLICIT NONE
  
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: knchpf               ! Number of radiances 
                                              !   (chans * profs)
  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: kprof(knchpf)        ! Profile indices for each rad
  REAL(KIND=JPRB), INTENT(in)    :: opdp(knchpf,njplev) ! Optical depth from press level
                                             !   to space
  
  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out)   :: tau(knchpf,njplev)  ! Transmittances from each level
                                             !   to space
  REAL(KIND=JPRB), INTENT(out)   :: tausfc(knchpf)      ! Transmittances from surface to
                                             ! space

 INTEGER(KIND=JPIM) :: nlevsf(jppf)   ! Index of nearest std press level at/below surface
 REAL(KIND=JPRB)    :: fracps(jppf)   ! Fraction of std press level interval by which
                                ! surface is above level NLEVSF.
  ! Local scalars:
  INTEGER(KIND=JPIM) :: j				     ! channel indice
!!$  INTEGER_M :: jl	                             ! level indice
  INTEGER(KIND=JPIM) :: ipf                             ! profile indice
  INTEGER(KIND=JPIM) :: isf                             ! nearest surface level
  REAL(KIND=JPRB)    :: za                              ! optical depth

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
     isf = nlevsf(ipf)
     za  = opdp(j,isf) + fracps(ipf)*(opdp(j,isf-1) - opdp(j,isf))
     tausfc(j) = EXP(-za)
  END DO
  !
  ! -----------------------------------------------------------------
  !*3. Convert optical depths to transmittances.
  ! -----------------------------------------------------------------
  tau(1:knchpf,1:jplev) = EXP(-opdp(1:knchpf,1:jplev))
!!$  DO jl=1,jplev
!!$     DO j=1,knchpf
!!$        tau(j,jl)=EXP(-opdp(j,jl))
!!$     END DO
!!$  END DO
  !
  ! -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTTAU
