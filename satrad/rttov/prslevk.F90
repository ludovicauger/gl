!+ K of location given pressures on array of fixed levels.
!
SUBROUTINE PRSLEVK (pres, klev, pfrac, knpf, kprof, knchpf)
#include "tsmbkind.h" 

! Description:
! K of routine to:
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
  INTEGER_M, INTENT(IN) :: knpf         ! no. of pressures to be processed .
  INTEGER_M, INTENT(in) :: knchpf       ! Number of radiances (chans * profs).

  ! Array  arguments with intent(in):
  INTEGER_M, INTENT(in) :: kprof(knchpf)! Profile indices for each rad
  INTEGER_M, INTENT(in) :: klev(knpf)   ! Level indices (nearest
                                      !   levels .ge. given pressures)
  REAL_B, INTENT(in)    :: pfrac(knchpf)! K of fractions by which given
                                      !  pressures are between level klev and
                                      !  adjacent level of lower pressure
  ! Array  arguments with intent(out):
  REAL_B, INTENT(out)   :: pres(knchpf) ! K of pressures to be located

  ! Local scalars:
  INTEGER_M :: j
  INTEGER_M :: jpk
  INTEGER_M :: ilev

!- End of header ------------------------------------------------------
!
  !     -----------------------------------------------------------------
  !*         1.   find nearest level and calculate fractional pressure.
  !               ---- ------- ----- --- --------- ---------- --------
  DO  j  = 1, knchpf
     jpk     = kprof(j)
     ilev    = klev(jpk)
     pres(j) = -pfrac(j)/dpres(ilev)
  END DO
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRSLEVK
