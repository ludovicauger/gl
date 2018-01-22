!
SUBROUTINE rttov_nullify_prof( &
            & nprof,    &
            & profiles)
! Description:
!
! Copyright:
!
! Method:
!
! Imported Type Definitions:
  USE rttov_types, ONLY : rttov_profile
  USE parkind1, ONLY : jpim
  IMPLICIT NONE
! subroutine arguments
! scalar arguments with intent(out):
  INTEGER(KIND=jpim) , INTENT(IN)              :: nprof          ! number of profiles
  TYPE(rttov_profile ), INTENT(INOUT)           :: profiles(nprof)! profiles
!INTF_END
! Local Arrays and Scalars:
  INTEGER(KIND=jpim) :: j
!- End of header --------------------------------------------------------
  DO j = 1, nprof
    NULLIFY (profiles(j)%p)
    NULLIFY (profiles(j)%t)
    NULLIFY (profiles(j)%q)
    NULLIFY (profiles(j)%o3)
    NULLIFY (profiles(j)%co2)
    NULLIFY (profiles(j)%n2o)
    NULLIFY (profiles(j)%co)
    NULLIFY (profiles(j)%ch4)
    NULLIFY (profiles(j)%clw)
    NULLIFY (profiles(j)%aerosols)
    NULLIFY (profiles(j)%cloud)
    NULLIFY (profiles(j)%cfrac)
  ENDDO
END SUBROUTINE rttov_nullify_prof
