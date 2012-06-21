!+ Locate given pressures on array of fixed levels.
!
SUBROUTINE PRSLEV (pres, klev, pfrac, knpf)
#include "tsmbkind.h" 

! Description:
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
  xpres   ,&     ! Standard pressure levels for transmittance
                 ! (and, currently, radiative transfer)
                 ! calculation; from top down; in mb=hpa.
  dpres          ! Intervals between standard pressure levels in mb. 

  IMPLICIT NONE

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  INTEGER_M, INTENT(IN) :: knpf  ! no. of pressures to be processed .
  ! Array  arguments with intent(in):
  REAL_B, INTENT(in)    :: pres(knpf) ! Pressures to be located
  ! Array  arguments with intent(out):
  INTEGER_M, INTENT(out):: klev(knpf)  ! Level indices (nearest
                                     !   levels .ge. given pressures)
  REAL_B, INTENT(out)   :: pfrac(knpf) ! Fractions by which given
                                     !  pressures are between level klev and
                                     !  adjacent level of lower pressure
  ! Local scalars:
  INTEGER_M :: j                       ! profile indice
  INTEGER_M :: jl                      ! level indice
  INTEGER_M :: ilev                    ! nearest level

!- End of header ------------------------------------------------------
!
  !     -----------------------------------------------------------------
  !*         1.   find nearest level and calculate fractional pressure.
  !               ---- ------- ----- --- --------- ---------- --------
  profile :  DO  j  = 1, knpf
     level : DO  jl = jplev, 2, -1
        IF (pres(j) > xpres(jl)) THEN
           ilev     = MIN((jl+1),jplev)
           klev(j)  = ilev
           pfrac(j) = (xpres(ilev)-pres(j))/dpres(ilev)
           EXIT level
        ENDIF
     END DO level
  END DO profile
  !
  !     -----------------------------------------------------------------
  !
  RETURN
END SUBROUTINE PRSLEV
