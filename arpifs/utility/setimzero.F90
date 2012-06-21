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
!     C.Fischer   03-03-31 Aladin spectral treatment added.
! ----------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETW, NPROCM
USE YOMLAP   , ONLY : MYMS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(control_vector), INTENT(INOUT) :: cv
TYPE(SPECTRAL_FIELD) :: zspec
INTEGER_M :: jf,jn,ii,j3d,joff,ioff,jl,jm,im

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF ((MYSETW==NPROCM(0)).AND.(.NOT.LELAM)) THEN   ! IFS imaginary coeffs
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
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
    CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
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
ELSEIF ((MYSETW==NPROCM(0)).AND.(LELAM)) THEN   ! Aladin imaginary coeffs m=0
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  DO jf=1,zspec%ns2d
    ii=(jf-1)*zspec%nspec2
    DO jn=0,zspec%NSMAX
      ii=ii+3  ! skip real part to coeff number 3
      cv%data(ii)=_ZERO_
      ii=ii+1  ! skip real part to coeff number 4
      cv%data(ii)=_ZERO_
    ENDDO
  ENDDO
  j3d=zspec%ns2d*zspec%nspec2
  DO jf=1,zspec%ns3d
    ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
    DO jn=0,zspec%NSMAX
      joff=ioff+(4*jn+2)*zspec%nflevl  ! skip real part from coeffs 1 and 2
      DO jl=1,zspec%nflevl
        cv%data(joff+jl)=_ZERO_              ! go to imaginary part of coeff number 3
        cv%data(joff+jl+zspec%nflevl)=_ZERO_ ! go to imaginary part of coeff number 4
      ENDDO
    ENDDO
  ENDDO
  CALL deallocate_spec(zspec)

  IF (cv%lmoderr) THEN
    CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
    ioff=cv%bgn_me-1
    DO jf=1,zspec%ns2d
      ii=ioff+(jf-1)*zspec%nspec2
      DO jn=0,zspec%NSMAX
        ii=ii+3  ! skip real part to coeff number 3
        cv%data(ii)=_ZERO_
        ii=ii+1  ! skip real part to coeff number 4
        cv%data(ii)=_ZERO_
      ENDDO
    ENDDO
    j3d=cv%bgn_me+zspec%ns2d*zspec%nspec2-1
    DO jf=1,zspec%ns3d
      ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
      DO jn=0,zspec%NSMAX
        joff=ioff+(4*jn+2)*zspec%nflevl  ! skip real part from coeffs 1 and 2
        DO jl=1,zspec%nflevl
          cv%data(joff+jl)=_ZERO_              ! go to imaginary part of coeff number 3
          cv%data(joff+jl+zspec%nflevl)=_ZERO_ ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(zspec)
  ENDIF
ENDIF

IF (LELAM) THEN   ! Aladin imaginary coeffs n=0
  CALL inq_spec(zspec,cv%nsmax,cv%nmsmax,cv%ns3d,cv%ns2d,cv%ns1d)
  DO jf=1,zspec%ns2d
    ii=(jf-1)*zspec%nspec2
    DO jm=1,zspec%NUMP
      im=MYMS(jm)
      ii=ii+zspec%NESM0(im)+1  ! go to imaginary part of coeff number 2
      cv%data(ii)=_ZERO_
      ii=ii+2                  ! go to imaginary part of coeff number 4
      cv%data(ii)=_ZERO_
    ENDDO
  ENDDO
  j3d=zspec%ns2d*zspec%nspec2
  DO jf=1,zspec%ns3d
    ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
    joff=ioff
    DO jm=1,zspec%NUMP
      im=MYMS(jm)
      joff=joff+(zspec%NESM0(im)-1)*zspec%nflevl  ! skip to next segment n=0
      DO jl=1,zspec%nflevl
        cv%data(joff+jl+zspec%nflevl)=_ZERO_    ! go to imaginary part of coeff number 2
        cv%data(joff+jl+3*zspec%nflevl)=_ZERO_  ! go to imaginary part of coeff number 4
      ENDDO
    ENDDO
  ENDDO
  CALL deallocate_spec(zspec)

  IF (cv%lmoderr) THEN
    CALL inq_spec(zspec,cv%nserr,cv%nserr,cv%ns3d,cv%ns2d,cv%ns1d)
    ioff=cv%bgn_me-1
    DO jf=1,zspec%ns2d
      ii=ioff+(jf-1)*zspec%nspec2
      DO jm=1,zspec%NUMP
        im=MYMS(jm)
        ii=ii+zspec%NESM0(im)+1  ! go to imaginary part of coeff number 2
        cv%data(ii)=_ZERO_
        ii=ii+2                  ! go to imaginary part of coeff number 4
        cv%data(ii)=_ZERO_
      ENDDO
    ENDDO
    j3d=cv%bgn_me+zspec%ns2d*zspec%nspec2-1
    DO jf=1,zspec%ns3d
      ioff=j3d+(jf-1)*zspec%nspec2*zspec%nflevl
      joff=ioff
      DO jm=1,zspec%NUMP
        im=MYMS(jm)
        joff=joff+(zspec%NESM0(im)-1)*zspec%nflevl  ! skip to next segment n=0
        DO jl=1,zspec%nflevl
          cv%data(joff+jl+zspec%nflevl)=_ZERO_    ! go to imaginary part of coeff number 2
          cv%data(joff+jl+3*zspec%nflevl)=_ZERO_  ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(zspec)
  ENDIF
ENDIF

RETURN
END SUBROUTINE SETIMZERO
