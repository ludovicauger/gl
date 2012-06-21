SUBROUTINE SETIMZERO(YD_CV)

!     Purpose.
!     --------
!       Set imaginary coef of spectral part of the control
!       variable for m=0 to zero.

!     Author.
!     -------
!       Yannick Tremolet *ECMWF*

!     Modifications.
!     --------------
!       Original  : 02-11-12
!     C.Fischer   03-03-31 Aladin spectral treatment added.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
! ----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM
USE YOMMP    , ONLY : MYSETW, NPROCM
USE YOMLAP   , ONLY : MYMS
USE SPECTRAL_FIELDS
USE CONTROL_VECTORS

IMPLICIT NONE
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_CV 
TYPE(SPECTRAL_FIELD) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: jf,jn,ii,j3d,joff,ioff,jl,jm,im
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('SETIMZERO',0,ZHOOK_HANDLE)
IF ((MYSETW==NPROCM(0)).AND.(.NOT.LELAM)) THEN   ! IFS imaginary coeffs
  IF (YD_CV%linitcv) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nsmax,YD_CV%nmsmax,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jn=0,YL_ZSPEC%NSMAX
        ii=ii+2  ! skip real part
        YD_CV%initcv(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      DO jn=0,YL_ZSPEC%NSMAX
        joff=ioff+(2*jn+1)*YL_ZSPEC%nflevl  ! skip real part
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%initcv(joff+jl)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF

  IF (YD_CV%lmoderr) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nserr,YD_CV%nserr,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jn=0,YL_ZSPEC%NSMAX
        ii=ii+2  ! skip real part
        YD_CV%moderr(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2-1
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      DO jn=0,YL_ZSPEC%NSMAX
        joff=ioff+(2*jn+1)*YL_ZSPEC%nflevl  ! skip real part
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%moderr(joff+jl)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF
ELSEIF ((MYSETW==NPROCM(0)).AND.(LELAM)) THEN   ! Aladin imaginary coeffs m=0
  IF (YD_CV%linitcv) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nsmax,YD_CV%nmsmax,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jn=0,YL_ZSPEC%NSMAX
        ii=ii+3  ! skip real part to coeff number 3
        YD_CV%initcv(ii)=0.0_JPRB
        ii=ii+1  ! skip real part to coeff number 4
        YD_CV%initcv(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      DO jn=0,YL_ZSPEC%NSMAX
        joff=ioff+(4*jn+2)*YL_ZSPEC%nflevl  ! skip real part from coeffs 1 and 2
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%initcv(joff+jl)=0.0_JPRB              ! go to imaginary part of coeff number 3
          YD_CV%initcv(joff+jl+YL_ZSPEC%nflevl)=0.0_JPRB ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF

  IF (YD_CV%lmoderr) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nserr,YD_CV%nserr,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jn=0,YL_ZSPEC%NSMAX
        ii=ii+3  ! skip real part to coeff number 3
        YD_CV%moderr(ii)=0.0_JPRB
        ii=ii+1  ! skip real part to coeff number 4
        YD_CV%moderr(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2-1
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      DO jn=0,YL_ZSPEC%NSMAX
        joff=ioff+(4*jn+2)*YL_ZSPEC%nflevl  ! skip real part from coeffs 1 and 2
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%moderr(joff+jl)=0.0_JPRB              ! go to imaginary part of coeff number 3
          YD_CV%moderr(joff+jl+YL_ZSPEC%nflevl)=0.0_JPRB ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF
ENDIF

IF (LELAM) THEN   ! Aladin imaginary coeffs n=0
  IF (YD_CV%linitcv) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nsmax,YD_CV%nmsmax,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jm=1,YL_ZSPEC%NUMP
        im=MYMS(jm)
        ii=ii+YL_ZSPEC%NESM0(im)+1  ! go to imaginary part of coeff number 2
        YD_CV%initcv(ii)=0.0_JPRB
        ii=ii+2                  ! go to imaginary part of coeff number 4
        YD_CV%initcv(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      joff=ioff
      DO jm=1,YL_ZSPEC%NUMP
        im=MYMS(jm)
        joff=joff+(YL_ZSPEC%NESM0(im)-1)*YL_ZSPEC%nflevl  ! skip to next segment n=0
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%initcv(joff+jl+YL_ZSPEC%nflevl)=0.0_JPRB    ! go to imaginary part of coeff number 2
          YD_CV%initcv(joff+jl+3*YL_ZSPEC%nflevl)=0.0_JPRB  ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF

  IF (YD_CV%lmoderr) THEN
    CALL inq_spec(YL_ZSPEC,YD_CV%nserr,YD_CV%nserr,YD_CV%ns3d,YD_CV%ns2d,YD_CV%ns1d)
    DO jf=1,YL_ZSPEC%ns2d
      ii=(jf-1)*YL_ZSPEC%nspec2
      DO jm=1,YL_ZSPEC%NUMP
        im=MYMS(jm)
        ii=ii+YL_ZSPEC%NESM0(im)+1  ! go to imaginary part of coeff number 2
        YD_CV%moderr(ii)=0.0_JPRB
        ii=ii+2                  ! go to imaginary part of coeff number 4
        YD_CV%moderr(ii)=0.0_JPRB
      ENDDO
    ENDDO
    j3d=YL_ZSPEC%ns2d*YL_ZSPEC%nspec2-1
    DO jf=1,YL_ZSPEC%ns3d
      ioff=j3d+(jf-1)*YL_ZSPEC%nspec2*YL_ZSPEC%nflevl
      joff=ioff
      DO jm=1,YL_ZSPEC%NUMP
        im=MYMS(jm)
        joff=joff+(YL_ZSPEC%NESM0(im)-1)*YL_ZSPEC%nflevl  ! skip to next segment n=0
        DO jl=1,YL_ZSPEC%nflevl
          YD_CV%moderr(joff+jl+YL_ZSPEC%nflevl)=0.0_JPRB    ! go to imaginary part of coeff number 2
          YD_CV%moderr(joff+jl+3*YL_ZSPEC%nflevl)=0.0_JPRB  ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL deallocate_spec(YL_ZSPEC)
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SETIMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SETIMZERO
