!+ Satellite and solar geometry variables
!
MODULE GEOPTH
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! Satellite and solar geometry variables
  !
  ! Owner:
  ! SAF NWP
  !
  ! History:
  ! Version      Date        Comment
  ! 1            01/05/2000  Original code. 
  !
  ! Code description:
  ! Language:              Fortran 90.
  ! Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".
  
  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jppf          ! Max no. profiles


  IMPLICIT NONE


  ! Module arguments:

  ! Global arrays:
! REAL_B :: xpath(jppf)  ! Secant of viewing path angle at surface
! REAL_B :: xpath1(jppf) ! XPATH - 1
! REAL_B :: sqtpth(jppf) ! Sqrt of XPATH
! REAL_B :: xpaths(jppf) ! Secant of solar zenith angle at surface
! REAL_B :: snad2(jppf)  ! Sine nadir angle squared
! REAL_B :: cnad2(jppf)  ! Cos nadir angle squared
! REAL_B :: czen(jppf)   ! Cosine zenith angle
! REAL_B :: czen2(jppf)  ! Cos zenith angle squared
! REAL_B :: szen2(jppf)  ! Sine zenith angle squared

  ! End of module arguments


!-----End of header-----------------------------------------------------


END MODULE GEOPTH
