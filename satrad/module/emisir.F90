!+	INFRA RED OCEAN SURFACE EMISSIVITY MODEL SSIREM 
MODULE EMISIR
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
!
!     Description:
!     INFRA RED OCEAN SURFACE EMISSIVITY MODEL SSIREM 
!
! EMCIR(JPTOVS,JPHIR+JPMSU+JPSSU,5): Satellite and IR channel dependent 
! regression coeficients describing the satelite zenith angle dependence
! of the sea surface emissivity.
!
! Dimension JPHIR+JPMSU+JPSSU: 
! EMCIR array is accessed by instrument channel number, thus the maximum
! dimension of the array is JPHIR+JPMSU+JPSSU for the TOVS instrument.
! If in the future instrument-by-instrument processing is adopted then
! EMCIR should be dimensioned for the max number of IR channels on any of
! the IR instruments. 
!
!     Owner:
!     SAF NWP
!
!     History:
!     Version      Date        Comment
!     1            01/05/2000  Original code.
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".

!     Module used

  USE CPARAM,ONLY : &
  !     Imported parameters:
  jpnsat      ,&   ! Total max to be used
  jphir       ,&   ! Max. no. of hirs channels
  jpmsu       ,&   ! Max. no. of msu channels
  jpssu		  ! Max. no. of ssu channels


  IMPLICIT NONE
  !
  !     Module arguments:
  
  !       Global arrays:
  REAL(KIND=JPRB) :: emcir(jpnsat,jphir+jpmsu+jpssu,5) ! Satellite and IR channel for
                                            ! surf. emissivity model ssirem
  !     End of module arguments


!- End of header--------------------------------------------------------


      END MODULE EMISIR
