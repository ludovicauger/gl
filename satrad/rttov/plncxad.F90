!+ adjoint of atmospheric temps to planck functions in many channels.
!
SUBROUTINE PLNCXAD (prad, kchan, ptemp, prad_d, ptemp_d, knchpf, ksat)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description
  ! adjoint to
  ! To convert an array of atmospheric temperatures
  !   to planck functions in many channels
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
  ! 1         01/05/2000  Original code.
  !
  ! Code Description:
  !   Language:          Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  
  USE TOVCHN , ONLY : &

  ! Imported Array Variables with intent (in):
  bcon1, &   ! 1st PLANCK function constant in mW/m**2/sr/cm**-4
  bcon2, &   ! 2nd PLANCK function constant in K/cm**-1
  tc1,   &   ! Band correction coefficient: offset in K
  tc2        ! Band correction coefficient: slope in K/K

  IMPLICIT NONE

  ! Subroutine arguments
  !       Scalar arguments with intent in:
  INTEGER(KIND=JPIM), INTENT(IN) :: knchpf       ! Number of processed radiances.
  INTEGER(KIND=JPIM), INTENT(IN) :: ksat         ! Satellite index

  !       Array arguments with intent in:
  INTEGER(KIND=JPIM),INTENT(IN)  :: kchan(knchpf)  ! Array of channel indices.
  REAL(KIND=JPRB),INTENT(IN)     :: ptemp_d(knchpf)! Forward brightness temperatures.
  REAL(KIND=JPRB),INTENT(IN)     :: prad_d(knchpf) ! Forward radiances.
  REAL(KIND=JPRB),INTENT(IN)     :: prad(knchpf)   ! adjoint radiances.

  !       Array arguments with intent inout:
  REAL(KIND=JPRB),INTENT(INOUT)  :: ptemp(knchpf)  ! adjoint brightness temp.

  ! Local scalars:
  INTEGER(KIND=JPIM)             :: j		! channel indice
  INTEGER(KIND=JPIM)             :: ichan		! channel number
  REAL(KIND=JPRB)                :: zt		! Effective temp.
  REAL(KIND=JPRB)                :: ztemp(knchpf)  ! local adjoint brightness temp
  !
  !- End of header ------------------------------------------------------
  !
  !         1.   calculate planck functions.
  !               --------- ------ ---------
  DO  j = 1, knchpf
     ichan   = kchan(j)
     zt      = tc1(ichan,ksat) + tc2(ichan,ksat)*ptemp_d(j)
     ztemp(j)=  (prad_d(j)*(prad_d(j)+bcon1(ichan,ksat))*bcon2(ichan,ksat)/  &
                  (bcon1(ichan,ksat)*zt**2))                                 &
                * tc2(ichan,ksat) * prad(j)
  end do

  do j = 1, knchpf
     ptemp(j) = ptemp(j) + ztemp(j)
  end do
  !
  RETURN
END SUBROUTINE PLNCXAD
