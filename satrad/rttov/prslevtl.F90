!+ Tangent linear of location given pressures on array of fixed levels.
!
SUBROUTINE PRSLEVTL (pres, klev, pfrac, knpf)
USE PARKIND1  ,ONLY : JPIM     ,JPRB 

! Description:
! Tangent linear of routine to:
! Finds the indices and fractional levels locating
! given pressures on an array of fixed pressure levels
!
! Method:
! Linear interpolation in pressure.
!   
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!           6/12/90.    Original code. J.R.EYRE       *ECMWF*  
! 
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!
! Declarations:
! Modules used:
  USE CPARAM, ONLY : &
  ! Imported Paramters:
  jplev        ! No. of pressure levels

  USE PRFCON , ONLY : &
  ! Imported Array Variables with intent (in):
  dpres          ! Intervals between standard pressure levels in mb. 

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(IN) :: knpf         ! no. of pressures to be processed .
  ! Array  arguments with intent(in):
  INTEGER(KIND=JPIM), INTENT(in) :: klev(knpf)  ! Level indices (nearest
                                     !   levels .ge. given pressures)
  REAL(KIND=JPRB), INTENT(in)    :: pres(knpf)  ! TL of pressures to be located
  ! Array  arguments with intent(out):
  REAL(KIND=JPRB), INTENT(out)   :: pfrac(knpf) ! TL of fractions by which given
                                     !  pressures are between level klev and
                                     !  adjacent level of lower pressure
  ! Local scalars:
  INTEGER(KIND=JPIM) :: j
  INTEGER(KIND=JPIM) :: ilev

!- End of header ------------------------------------------------------
!
  !     -----------------------------------------------------------------
  !*         1.   find nearest level and calculate fractional pressure.
  !               ---- ------- ----- --- --------- ---------- --------
  DO  j  = 1, knpf
     ilev     = klev(j)
     pfrac(j) = -pres(j)/dpres(ilev)
  END DO
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRSLEVTL
