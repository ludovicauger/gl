!+ K of profile variables
!
MODULE PRFVARK
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

  ! Description:
  ! K of profile variables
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
! REAL_B :: temp(jplev,jpchpf)  ! K of Temperature profile in K.
! REAL_B :: wmix(jplev,jpchpf)  ! K of Specific humidity profile in g/kg
! REAL_B :: ozon(jplev,jpchpf)  ! K of Ozone profile in ppmv
! REAL_B :: cldw(jplev,jpchpf)  ! K of Cloud liquid water in kg/kg
! REAL_B :: ta(jpchpf)          ! K of Surface air temperature in K.
! REAL_B :: wmixs(jpchpf)       ! K of Surface specific humidity in g/kg
! REAL_B :: ts(jpchpf)          ! K of Surface skin temperature in K.
! REAL_B :: surfp(jpchpf)       ! K of Surface pressure in mb=hPa.
! REAL_B :: cldp(jpchpf)        ! K of Cloud-top pressure in mb=hPa.
! REAL_B :: cldf(jpchpf)        ! K of Fractional (ir) cloud cover.
! REAL_B :: emis(jpchpf)        ! K of Surface emissivity 

  ! End of module arguments


!-----End of header-----------------------------------------------------

END MODULE PRFVARK
