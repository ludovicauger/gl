SUBROUTINE SETIMZERO(cv)

!     Purpose.
!     --------
!       Set imaginary coef of spectral part of the control
!       variable for m=0 to zero.
!
!     Author.
!     -------
!       Yannick Tremolet *ECMWF*
!
!     Modifications.
!     --------------
!       Original  : 02-11-12
! ----------------------------------------------

#include "tsmbkind.h"

USE YOMMP ,  ONLY: MYSETW, NPROCM
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: cv
TYPE(SPECTRAL_FIELD) :: zspec
INTEGER_M :: jf,jn,ii,j3d,joff,ioff,jl

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (MYSETW==NPROCM(0)) THEN
  CALL inq_spec(zspec,cv%nsmax,cv%ns3d,cv%ns2d)
  DO jf=1,zspec%ns2d
    ii=(jf-1)*zspec%nspec2
    DO jn=0,zspec%NSMAX
      ii=ii+2  ! skip real part
      cv%data(ii)=_ZERO_
    ENDDO
  ENDDO
  j3d=zspec%ns2d*zspec%nspec2
  DO jf=1,zspec%ns3d
    ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
    DO jn=0,zspec%NSMAX
      joff=ioff+(2*jn+1)*zspec%nflevl  ! skip real part
      DO jl=1,zspec%nflevl
        cv%data(joff+jl)=_ZERO_
      ENDDO
    ENDDO
  ENDDO
  CALL deallocate_spec(zspec)

  IF (cv%lmoderr) THEN
    CALL inq_spec(zspec,cv%nserr,cv%ns3d,cv%ns2d)
    ioff=cv%bgn_me-1
    DO jf=1,zspec%ns2d
      ii=ioff+(jf-1)*zspec%nspec2
      DO jn=0,zspec%NSMAX
        ii=ii+2  ! skip real part
        cv%data(ii)=_ZERO_
      ENDDO
    ENDDO
    j3d=cv%bgn_me+zspec%ns2d*zspec%nspec2-1
    DO jf=1,zspec%ns3d
      ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
      DO jn=0,zspec%NSMAX
        joff=ioff+(2*jn+1)*zspec%nflevl  ! skip real part
        DO jl=1,zspec%nflevl
          cv%data(joff+jl)=_ZERO_
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(zspec)
  ENDIF
ENDIF

RETURN
END SUBROUTINE SETIMZERO
