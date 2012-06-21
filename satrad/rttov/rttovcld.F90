!+ Fast radiative transfer model. 
!  Cloud package
!
SUBROUTINE RTTOVCLD &
     (knpf, klenpf, knav, knsav, knssv, klevm,                        &
      ppres, pangl, panga, pangs, pangsa, pgrody, ksurf, ksat, knchpf,&
      kchan, kprof, pav, psav, pssv, pcvm, pap, paph,                 &
      pemis, ifail, prad, ptb, pradcld, ptbcld, tau, tausfc,          &
      pradovm, pcldemis, pait, pais)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

!
! Description:
! to compute multi-channel radiances and brightness
! temperatures for many profiles in cloudy sky.
!
! Method
! see Saunders et al QJ 1999  for the clear-sky part
! see comments for cloudy sky part
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!           03/2001     Initial version (F. Chevallier)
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
  INTEGER(KIND=JPIM) , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  INTEGER(KIND=JPIM) , INTENT(in) :: knchpf         ! Number of output radiances
                                         !    (= channels used * profiles) 
  INTEGER(KIND=JPIM) , INTENT(in) :: klevm          ! Number of model levels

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
  REAL(KIND=JPRB) , INTENT(in)    :: pgrody(6,knpf) ! Grody type MW emissivity coeffs
  REAL(KIND=JPRB) , INTENT(in)    :: pav(njplev,njpnav,knpf)! Atmosp. profile variables
  REAL(KIND=JPRB) , INTENT(in)    :: psav(njpnsav,knpf)    ! Surface air variables
  REAL(KIND=JPRB) , INTENT(in)    :: pssv(njpnssv,knpf)    ! Surface skin variables
  REAL(KIND=JPRB) , INTENT(in)    :: pap(knpf,klevm)       ! Full-level model pressures (hPa) of 
                                                !   atmospheric profile vectors
  REAL(KIND=JPRB) , INTENT(in)    :: paph(knpf,klevm+1)    ! Half-level model pressures (hPa) of 
                                                !   atmospheric profile vectors
  REAL(KIND=JPRB) , INTENT(in)    :: pcvm(knpf,klevm,4)    ! Temperature and
                                                ! cloud variables on klevm layers
                                                ! 1 = temperature (K)
                                                ! 2 = cloud cover
                                                ! 3 = cloud liquid water (kg/kg)
                                                ! 4 = cloud ice water (kg/kg)

  ! Array  arguments with intent(inout):
  REAL(KIND=JPRB) , INTENT(inout) :: pemis(knchpf)         !  surface emissivities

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

  REAL(KIND=JPRB) , INTENT(out) :: prad(knchpf)         ! radiances (mw/cm-1/ster/sq.m)
  REAL(KIND=JPRB) , INTENT(out) :: ptb(knchpf)          ! brightness temperatures (K)
  REAL(KIND=JPRB) , INTENT(out) :: pradcld(knchpf)      ! cloud-affected radiance
  REAL(KIND=JPRB) , INTENT(out) :: ptbcld(knchpf)       ! cloud-affected brightness temperature
  REAL(KIND=JPRB) , INTENT(out) :: tau(knchpf,njplev)  ! clear-sky transmittance from each 
                                                !   standard pressure level
  REAL(KIND=JPRB) , INTENT(out) :: tausfc(knchpf)      ! clear-sky transmittance from surface
  REAL(KIND=JPRB) , INTENT(out) :: pradovm(knchpf,2*klevm+2)   
              ! RT quantities for cloud computation (see def. of radov in rttov.f90)
  REAL(KIND=JPRB) , INTENT(out) :: pcldemis(knchpf,klevm) ! cloud emissivity
  REAL(KIND=JPRB) , INTENT(out) :: pait(knchpf,klevm+1)   ! toa weights of the cloud layers
  REAL(KIND=JPRB) , INTENT(out) :: pais(knchpf,klevm+1)   ! surface weights of the cloud layers


!
! Local scalars
!
  INTEGER(KIND=JPIM), PARAMETER :: novlp = 2    ! overlap scheme
                                     ! 1 => Geleyn and Hollingsworth (1979)
                                     ! 2 => Raisanen (1998)
  INTEGER(KIND=JPIM) :: jk, jl
  INTEGER(KIND=JPIM) :: kncv           ! Number of 1-layer cloud variables 
!
! Local arrays
!
  REAL(KIND=JPRB), DIMENSION(njpncv,knpf)        :: zcv      ! Cloud variables (1 layer)
  REAL(KIND=JPRB), DIMENSION(knchpf)             :: zrado    ! overcast radiance
  REAL(KIND=JPRB), DIMENSION(knchpf,2*njplev+2)  :: zradov   ! RT quantities for cloud computations

!- End of header ------------------------------------------------------

  !
  !-----------------------------------------------------------------
  !*         0.   Initialisation
  !               --------------

  kncv = njpncv
  zcv(1,:) = 500.
  zcv(2,:) = 0.

  !
  !-----------------------------------------------------------------
  !*         1.   Gas absorption
  !               --------------
  CALL RTTOV2 &
     (knpf, klenpf, knav, knsav, knssv, kncv,                             &
     ppres, pangl, panga, pangs, pangsa, pgrody, ksurf, ksat, knchpf,     &
     kchan, kprof, pav, psav, pssv, zcv, pemis, ifail, prad, ptb, zradov, &
     zrado, tau, tausfc)
  !
  !-----------------------------------------------------------------
  !*         2.   Interpolate cloud contribution to model levels
  !               ----------------------------------------------
  CALL INTRADOV &
     (knchpf, knpf, kprof, njplev, klevm, ppres, pap, zradov, pradovm)
  !
  !-----------------------------------------------------------------
  !*         3.   Calculate cloud emissivity
  !               --------------------------
  CALL EMISCLD &
     (knchpf, knpf, klevm, ksat, kchan, kprof, ksurf, pangl,         &
      pcvm(1,1,1), pcvm(1,1,2), pcvm(1,1,3), pcvm(1,1,4), pap, paph, &
      pcldemis )
  !
  !-----------------------------------------------------------------
  !*         4.   Compute the weights of the cloud layers
  !               ---------------------------------------
  CALL AITOSU &
     (knchpf, knpf, klevm, kprof, novlp, pcvm(1,1,2), pcldemis, pait, pais)
  !
  !-----------------------------------------------------------------
  !*         5.   Integrate *rt* equation.
  !               --------- ---- --------
! clear-sky contribution
  DO jl = 1, knchpf
! without the surface reflection
    pradcld(jl) = pait(jl,klevm+1) * pradovm(jl,2*klevm+1) 
! with the surface-reflected clear-sky downward radiance
    pradcld(jl) = pradcld(jl) &
      + pais(jl,klevm+1) * pait(jl,klevm+1) * pradovm(jl,2*klevm+2)
  END DO
!
! cloud contribution
  DO jk = 1, klevm
    DO jl = 1, knchpf
! cloud upward emission
      pradcld(jl) = pradcld(jl) + pait(jl,jk) * pradovm(jl,jk)
! cloud downward emission, reflected at the surface
      pradcld(jl) = pradcld(jl) &
         + pais(jl,jk) * pait(jl,klevm+1) * pradovm(jl, klevm + jk)
    END DO
  END DO
  !
  ! -----------------------------------------------------------------
  !*          6.  Convert radiances to brightness temperatures.
  !               ---------------------------------------------

  CALL brigv(ptbcld, pradcld, kchan, knchpf, ksat)
  !
  !-----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE RTTOVCLD
