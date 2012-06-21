!+ Radiance to brightness temperature in many channels.
!
SUBROUTINE  BRIGV &
  !
  (ptb, prad, kchan, knchpf, ksat)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description:
  ! To convert an array of radiances in many channels
  ! to brightness temperatures.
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
  INTEGER(KIND=JPIM),INTENT(IN)  :: kchan(knchpf)! Array of channel indices.
  REAL(KIND=JPRB),INTENT(IN)     :: prad(knchpf) ! Radiances.

  !       Array arguments with intent out:
  REAL(KIND=JPRB),INTENT(OUT)    :: ptb(knchpf)  ! Brightness temperatures.

  ! Local scalars:
  INTEGER(KIND=JPIM)             :: j            ! channel indice
  INTEGER(KIND=JPIM)             :: ichan        ! channel number
  REAL(KIND=JPRB)                :: zteff        ! Effective temp.

  ! Local arrays:

!- End of header ------------------------------------------------------

  !
  !----------------------------------------------------------------------
  !         1.   Calculate brightness temperatures.
  !----------------------------------------------------------------------
  DO j = 1, knchpf
     ichan = kchan(j)
     zteff = bcon2(ichan,ksat)/LOG(1.+bcon1(ichan,ksat)/prad(j))
     ptb(j)= (zteff-tc1(ichan,ksat))/tc2(ichan,ksat)
  END DO
  !
  !
  RETURN
END SUBROUTINE BRIGV
