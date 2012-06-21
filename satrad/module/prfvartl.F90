!+ TL of profile variables
!
MODULE PRFVARTL
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! TL of profile variables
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
! REAL_B :: temp(jplev,jppf)  ! TL of Temperature profile in K.
! REAL_B :: wmix(jplev,jppf)  ! TL of Specific humidity profile in g/kg
! REAL_B :: ozon(jplev,jppf)  ! TL of Ozone profile in ppmv
! REAL_B :: cldw(jplev,jppf)  ! TL of Cloud liquid water in kg/kg
! REAL_B :: ta(jppf)          ! TL of Surface air temperature in K.
! REAL_B :: wmixs(jppf)       ! TL of Surface specific humidity in g/kg
! REAL_B :: ts(jppf)          ! TL of Surface skin temperature in K.
! REAL_B :: surfp(jppf)       ! TL of Surface pressure in mb=hPa.
! REAL_B :: cldp(jppf)        ! TL of Cloud-top pressure in mb=hPa.
! REAL_B :: cldf(jppf)        ! TL of Fractional (ir) cloud cover.
! REAL_B :: emis(jpchpf)      ! TL of Surface emissivity 

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE PRFVARTL
