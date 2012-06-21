!+  Adjoint of debye terms for *rt* calculations.
!
SUBROUTINE  DEBYEAD &
     !
  (debyeprof, debyesv, knpf, debyeprof_d, debyesv_d,temp,ts,temp_d,ts_d)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  !   Adjoint to calculate individual debye terms for temperature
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

  IMPLICIT NONE
  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in):: knpf                     !  Number of profiles
  ! Array  arguments with intent(in):
  ! Direct model functions
  REAL(KIND=JPRB), INTENT(inout)  :: debyeprof_d(5,njplev,knpf) ! Functions of debye terms 
                                                 !  of  profile for cloud calc
  REAL(KIND=JPRB), INTENT(inout)  :: debyesv_d(5,njplev,knpf)   ! Functions of debye terms 
                                                 !  of surface t for emiss calc

  ! Array  arguments with intent(out):
  ! Adjoint functions
  REAL(KIND=JPRB), INTENT(out)  :: debyeprof(5,njplev,knpf) ! Functions of debye terms 
                                                 !  of  profile for cloud calc
  REAL(KIND=JPRB), INTENT(out)  :: debyesv(5,njplev,knpf)   ! Functions of debye terms 
                                                 !  of surface t for emiss calc

  REAL(KIND=JPRB) :: temp(jplev,jppf)  ! Temperature profile in K.
  REAL(KIND=JPRB) :: ts(jppf)          ! Surface skin temperature in K.
  REAL(KIND=JPRB) :: temp_d(jplev,jppf)  ! Temperature profile in K.
  REAL(KIND=JPRB) :: ts_d(jppf)          ! Surface skin temperature in K.

  ! Local parameters:
  REAL(KIND=JPRB) , DIMENSION(8), PARAMETER :: dcoeff = &
       (/ 17.1252, 134.2450, 310.2125, 5.667, &
         188.7979,  80.5419, 0.1157,   4.8417/)

  ! Local scalars:
  INTEGER(KIND=JPIM)    :: j		! profile indice
  INTEGER(KIND=JPIM)    :: jl		! level indice
  REAL(KIND=JPRB)       :: v_d		! temp. ratio
  REAL(KIND=JPRB)       :: vs_d		! temp. ratio at surface
  REAL(KIND=JPRB)       :: v		! adjoint temp. ratio
  REAL(KIND=JPRB)       :: vs		! adjoint temp. ratio at surface

  !- End of header ------------------------------------------------------

  !variables  debyeprof, debyesv, temp, ts, v, vs
  !Rem: debyesv and debyeprof temp and ts are zeroed in rttovad 

  DO j=1,knpf
     !  calculate surface element
     !
     ! repeat direct
     vs_d             = 300./ts_d(j)
     debyesv_d(1,1,j) = dcoeff(1) - dcoeff(2)*(vs_d-1) &
                        + dcoeff(3)*(vs_d-1)*(vs_d-1)
     debyesv_d(2,1,j) = dcoeff(4)*debyesv_d(1,1,j)
     debyesv_d(3,1,j) = dcoeff(5)*(vs_d-1)+dcoeff(6)
     debyesv_d(4,1,j) = dcoeff(7)*debyesv_d(3,1,j)
     debyesv_d(5,1,j) = dcoeff(8)

     ! adjoint
     vs             = 0.0
     debyesv(3,1,j) = debyesv(3,1,j) + dcoeff(7)*debyesv(4,1,j)
     debyesv(1,1,j) = debyesv(1,1,j) + dcoeff(4)*debyesv(2,1,j)
     vs             = vs + dcoeff(5)*debyesv(3,1,j)
     vs             = vs + (-dcoeff(2)+2.0*dcoeff(3)*(vs_d-1))*debyesv(1,1,j)
     ts(j)          = ts(j) - 300.*vs/(ts_d(j)*ts_d(j))

     DO jl=nmwcldtop,njplev
        !
        !  calculate profile elements
        !
	! repeat direct
        v_d                 = 300./temp_d(jl,j)
        debyeprof_d(1,jl,j) = dcoeff(1) - dcoeff(2)*(v_d-1)  &
                              + dcoeff(3)*(v_d-1)*(v_d-1)
        debyeprof_d(2,jl,j) = dcoeff(4)*debyeprof_d(1,jl,j)
        debyeprof_d(3,jl,j) = dcoeff(5)*(v_d-1)+dcoeff(6)
        debyeprof_d(4,jl,j) = dcoeff(7)*debyeprof_d(3,jl,j)
        debyeprof_d(5,jl,j) = dcoeff(8)

        ! adjoint
        v                 = 0.0
        debyeprof(3,jl,j) = debyeprof(3,jl,j) + dcoeff(7)*debyeprof(4,jl,j)
        debyeprof(1,jl,j) = debyeprof(1,jl,j) + dcoeff(4)*debyeprof(2,jl,j)
        v                 = v + dcoeff(5)*debyeprof(3,jl,j)
        v                 = v + (-dcoeff(2) + 2.0*dcoeff(3)*(v_d-1)) &
                                 *debyeprof(1,jl,j)
        temp(jl,j)        = temp(jl,j) - 300.*v/(temp_d(jl,j)*temp_d(jl,j))
     ENDDO

  ENDDO

  RETURN
END SUBROUTINE DEBYEAD
