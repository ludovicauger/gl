!+ Atmospheric temps to planck functions in many channels.
!
SUBROUTINE PLNCX (prad, kchan, ptemp, knchpf, ksat)
#include "tsmbkind.h" 
  !
  ! Description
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
  
  USE YOMLUN2 , ONLY : NULOUT
  USE TOVCHN , ONLY : &

  ! Imported Array Variables with intent (in):
  bcon1, &   ! 1st PLANCK function constant in mW/m**2/sr/cm**-4
  bcon2, &   ! 2nd PLANCK function constant in K/cm**-1
  tc1,   &   ! Band correction coefficient: offset in K
  tc2        ! Band correction coefficient: slope in K/K

  IMPLICIT NONE

  ! Subroutine arguments
  !       Scalar arguments with intent in:
  INTEGER_M, INTENT(IN) :: knchpf       ! Number of processed radiances.
  INTEGER_M, INTENT(IN) :: ksat         ! Satellite index

  !       Array arguments with intent in:
  INTEGER_M,INTENT(IN)  :: kchan(knchpf)! Array of channel indices.
  REAL_B,INTENT(IN)     :: ptemp(knchpf)! Brightness temperatures.

  !       Array arguments with intent out:
  REAL_B,INTENT(OUT)    :: prad(knchpf) ! Radiances.

  ! Local scalars:
  INTEGER_M             :: j            ! channel indice
  INTEGER_M             :: ichan        ! channel number
  REAL_B                :: zteff        ! effective temperature
  !
  !- End of header ------------------------------------------------------
  !
  !         1.   calculate planck functions.
  !               --------- ------ ---------
  DO  j = 1, knchpf
     ichan  = kchan(j)
     zteff  = tc1(ichan,ksat)+tc2(ichan,ksat)*ptemp(j)
     prad(j)= bcon1(ichan,ksat)/(EXP(bcon2(ichan,ksat)/zteff)-1.)
  END DO

  !
  RETURN
END SUBROUTINE PLNCX
