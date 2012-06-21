!+ Profile variables
! 
MODULE PRFVAR
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! Profile variables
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
  !   Software Standards:    "European Standards for Writing and Documenting
  !                              Exchangeable Fortran 90 code".

  ! Module used
  USE CPARAM , ONLY : &
  ! Imported Paramters:
  jplev  ,&     ! No. of pressure levels
  jppf   ,&     ! Max no. profiles
  jpchpf        ! Max no. of profs * chans used

  IMPLICIT NONE
  
  ! Global arrays
! REAL_B :: temp(jplev,jppf)  ! Temperature profile in K.
! REAL_B :: wmix(jplev,jppf)  ! Specific humidity profile in g/kg
! REAL_B :: ozon(jplev,jppf)  ! Ozone profile in ppmv
! REAL_B :: cldw(jplev,jppf)  ! Cloud liquid water in kg/kg
! REAL_B :: ta(jppf)          ! Surface air temperature in K.
! REAL_B :: wmixs(jppf)       ! Surface specific humidity in g/kg
! REAL_B :: ts(jppf)          ! Surface skin temperature in K.
! REAL_B :: surfp(jppf)       ! Surface pressure in mb=hPa.
! REAL_B :: cldp(jppf)        ! Cloud-top pressure in mb=hPa.
! REAL_B :: cldf(jppf)        ! Fractional (ir) cloud cover.
! REAL_B :: emis(jpchpf)      ! Surface emissivity 
! REAL_B :: emis1(jpchpf)     ! Copy of input surface emissivity 

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE PRFVAR
