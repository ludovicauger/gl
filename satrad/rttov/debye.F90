!+  Sets up debye terms for *rt* calculations.
!
SUBROUTINE  DEBYE &
     !
  (debyeprof, debyesv, knpf,temp,ts)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  !   To calculate individual debye terms for temperature
  !   at each level. There are five debye terms. These
  !   will be used in fastem and opdep to calculate 
  !   permittivity which is required for surface emissivity
  !   and cloud modelling
  !
  ! Method:
  !   The model is a hybrid of LIEBE MPM 1993 and the PIOM laboratory
  !   measurements reported by ELLISON et al. 1999.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date        Comment
  ! -------   ----        -------
  ! 1         01/05/2000  Original code.
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:

  USE CPARAM , ONLY : &
       
  ! Imported Scalar Variables with intent (in):
  jplev  ,&     ! No. of pressure levels
  jppf   ,&     ! Max no. profiles
  njplev, &       ! No. of pressure levels
  nmwcldtop       ! Upper level for lwp calcs

  USE YOMLUN2, ONLY : NULOUT

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in):: knpf                     !  Number of profiles

  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out)  :: debyeprof(5,njplev,knpf) ! Functions of debye terms 
                                                 !  of  profile for cloud calc
  REAL(KIND=JPRB), INTENT(out)  :: debyesv(5,njplev,knpf)   ! Functions of debye terms 
                                                 !  of surface t for emiss calc

  ! Local parameters:
  REAL(KIND=JPRB) , DIMENSION(8), PARAMETER :: dcoeff =    &
       (/ 17.1252, 134.2450, 310.2125, 5.667,   &
         188.7979,  80.5419, 0.1157,   4.8417/)

  REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
  REAL(KIND=JPRB) :: ts(jppf)          ! Surface skin temperature in K.

  ! Local scalars:
  INTEGER(KIND=JPIM)    :: j		! profile indice
  INTEGER(KIND=JPIM)    :: jl		! level indice
  REAL(KIND=JPRB)       :: v		! temperature ratio
  REAL(KIND=JPRB)       :: vs		! surface temperature ratio

  !- End of header ------------------------------------------------------
  DO j = 1, knpf
     DO jl = nmwcldtop, njplev
        !
        !  calculate profile elements
        !
        v                 = 300./temp(jl,j)
        debyeprof(1,jl,j) = dcoeff(1) - dcoeff(2)*(v-1) + dcoeff(3)*(v-1)*(v-1)
        debyeprof(2,jl,j) = dcoeff(4)*debyeprof(1,jl,j)
        debyeprof(3,jl,j) = dcoeff(5)*(v-1) + dcoeff(6)
        debyeprof(4,jl,j) = dcoeff(7)*debyeprof(3,jl,j)
        debyeprof(5,jl,j) = dcoeff(8)
     ENDDO

     !  calculate surface element
     !
     vs             = 300./ts(j)
     debyesv(1,1,j) = dcoeff(1) - dcoeff(2)*(vs-1) + dcoeff(3)*(vs-1)*(vs-1)
     debyesv(2,1,j) = dcoeff(4)*debyesv(1,1,j)
     debyesv(3,1,j) = dcoeff(5)*(v-1) + dcoeff(6)
     debyesv(4,1,j) = dcoeff(7)*debyesv(3,1,j)
     debyesv(5,1,j) = dcoeff(8)
  ENDDO

  RETURN
END SUBROUTINE DEBYE
