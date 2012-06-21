!+ TL of radiance to brightness temperature in many channels.
!
SUBROUTINE  BRIGVTL &
  !
  (ptb, prad, ptb_d, prad_d, kchan, knchpf, ksat)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
  !
  ! Description:
  ! TL of routine:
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
  INTEGER(KIND=JPIM), INTENT(IN) :: knchpf         ! Number of processed radiances.
  INTEGER(KIND=JPIM), INTENT(IN) :: ksat           ! Satellite index

  !       Array arguments with intent in:
  INTEGER(KIND=JPIM),INTENT(IN)  :: kchan(knchpf)  ! Array of channel indices.
  REAL(KIND=JPRB),INTENT(IN)     :: prad(knchpf)   ! Tangent linear radiances.
  REAL(KIND=JPRB),INTENT(IN)     :: prad_d(knchpf) ! Forward radiances.
  REAL(KIND=JPRB),INTENT(IN)     :: ptb_d(knchpf)  ! Forward brightness temperatures.

  !       Array arguments with intent out:
  REAL(KIND=JPRB),INTENT(OUT)    :: ptb(knchpf)    ! Tangent linear brightness temp.

  ! Local scalars:
  INTEGER(KIND=JPIM)             :: j		! channel indice
  INTEGER(KIND=JPIM)             :: ichan		! channel number
  REAL(KIND=JPRB)                :: zt		! Effective temp.
  REAL(KIND=JPRB)                :: zteff		! Tangent linear effective temp

  ! Local arrays:

  !- End of header ------------------------------------------------------

  !
  !----------------------------------------------------------------------
  !         1.   Calculate brightness temperatures.
  !----------------------------------------------------------------------
  DO  j=1,knchpf
     ichan = kchan(j)
     zt    = tc1(ichan,ksat) + tc2(ichan,ksat)*ptb_d(j)
     zteff = ( bcon1(ichan,ksat) * zt**2 /                                  &
              (prad_d(j)* (bcon1(ichan,ksat)+prad_d(j))* bcon2(ichan,ksat)) &
             ) * prad(j)
     ptb(j) = zteff / tc2(ichan,ksat)
  END DO
  !
  !
  RETURN
END SUBROUTINE BRIGVTL
