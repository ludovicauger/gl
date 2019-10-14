SUBROUTINE SETIMZERO(YDLAP,YDMP,YDCV)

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
!        M.Fisher 15-Feb-2013 JB_CONTROL_VECTORS
!        Y. Michel, MF, June 2018 Extention of the control variable for sqrt EnVar
! ----------------------------------------------

USE YOMLAP   , ONLY : TLAP
USE YOMMP    , ONLY : TMP
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : MYSETW
USE YOMCVA   , ONLY : CVA_DATA
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD , DEALLOCATE_SPEC, INQ_SPEC
USE CONTROL_VECTORS_MOD

IMPLICIT NONE
TYPE(TLAP)          , INTENT(IN)   :: YDLAP
TYPE(TMP)           , INTENT(IN)   :: YDMP
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD) :: YLSP
INTEGER(KIND=JPIM) :: JF,JN,II,J3D,JOFF,IOFF,JL,JM,IM,ICOMP,JCOMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! @@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@

IF (LHOOK) CALL DR_HOOK('SETIMZERO',0,ZHOOK_HANDLE)
ASSOCIATE(NPROCM=>YDMP%NPROCM)
IF ((MYSETW==NPROCM(0)).AND.(.NOT.LELAM)) THEN   ! IFS imaginary coeffs
  IF (YDCV%LINITCV .AND..NOT.YDCV%LWAVELETJB) THEN

  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NS3D,YDCV%NS2D)

    DO JF=1,YLSP%NS2D
      II=(JF-1)*YLSP%NSPEC2
      DO JN=0,YLSP%NSMAX
        II=II+2                          ! skip real part
        YDCV%INITCV%DATA(II)=0.0_JPRB
      ENDDO
    ENDDO
    J3D=YLSP%NS2D*YLSP%NSPEC2
    DO JF=1,YLSP%NS3D
      IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
      DO JN=0,YLSP%NSMAX
        JOFF=IOFF+(2*JN+1)*YLSP%NFLEVL   ! skip real part
        DO JL=1,YLSP%NFLEVL
          YDCV%INITCV%DATA(JOFF+JL)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
      
  IF (YDCV%NMODERR>0) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSERR,YDCV%NSERR,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NVE3D,YDCV%NVE2D)

    ICOMP=0
    DO JCOMP=1,YDCV%NMODERR
      DO JF=1,YLSP%NS2D
        II=ICOMP+(JF-1)*YLSP%NSPEC2
        DO JN=0,YLSP%NSMAX
          II=II+2                        ! skip real part
          YDCV%MODERR(II)=0.0_JPRB
        ENDDO
      ENDDO
      J3D=YLSP%NS2D*YLSP%NSPEC2-1
      DO JF=1,YLSP%NS3D
        IOFF=ICOMP+J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
        DO JN=0,YLSP%NSMAX
          JOFF=IOFF+(2*JN+1)*YLSP%NFLEVL ! skip real part
          DO JL=1,YLSP%NFLEVL
            YDCV%MODERR(JOFF+JL)=0.0_JPRB
          ENDDO
        ENDDO
      ENDDO
      ICOMP=ICOMP+YLSP%NSPSIZEL
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF

ELSEIF ((MYSETW==NPROCM(0)).AND.(LELAM)) THEN   ! Aladin imaginary coeffs m=0
  IF (YDCV%LINITCV.AND..NOT.YDCV%LWAVELETJB) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NS3D,YDCV%NS2D)

    DO JF=1,YLSP%NS2D
      II=(JF-1)*YLSP%NSPEC2
      DO JN=0,YLSP%NSMAX
        II=II+3  ! skip real part to coeff number 3
        YDCV%INITCV%DATA(II)=0.0_JPRB
        II=II+1  ! skip real part to coeff number 4
        YDCV%INITCV%DATA(II)=0.0_JPRB
      ENDDO
    ENDDO
    J3D=YLSP%NS2D*YLSP%NSPEC2
    DO JF=1,YLSP%NS3D
      IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
      DO JN=0,YLSP%NSMAX
        JOFF=IOFF+(4*JN+2)*YLSP%NFLEVL  ! skip real part from coeffs 1 and 2
        DO JL=1,YLSP%NFLEVL
          YDCV%INITCV%DATA(JOFF+JL)=0.0_JPRB              ! go to imaginary part of coeff number 3
          YDCV%INITCV%DATA(JOFF+JL+YLSP%NFLEVL)=0.0_JPRB ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
<<<<<<< HEAD

  IF (CVA_DATA%NALPHA>0) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG,&
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NS3D,CVA_DATA%NCA2D)
!  CALL INQ_SPEC(YLSP,YDCV%NSMAX,YDCV%NMSMAX,0,CVA_DATA%NCA2D,0)
   DO jf=1,ylsp%ns2d
      ii=(jf-1)*ylsp%nspec2
      DO jn=0,ylsp%nsmax
        ii=ii+3  ! skip real part to coeff number 3
        ydcv%alpha(ii)=0.0_JPRB
        ii=ii+1  ! skip real part to coeff number 4
        ydcv%alpha(ii)=0.0_JPRB
      ENDDO
    ENDDO
   CALL deallocate_spec(ylsp)
  ENDIF 
=======
 
  IF (YDCV%LENSCV.AND..NOT.YDCV%LWAVELETJB) THEN
     CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
          & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
          & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
          & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NENS,YDCV%NENS)
     DO JF=1,YLSP%NS2D
        II=(JF-1)*YLSP%NSPEC2
        DO JN=0,YLSP%NSMAX
           II=II+3  ! skip real part to coeff number 3
           YDCV%ENSCV%DATA(II)=0.0_JPRB
           II=II+1  ! skip real part to coeff number 4
           YDCV%ENSCV%DATA(II)=0.0_JPRB
        ENDDO
     ENDDO
     J3D=YLSP%NS2D*YLSP%NSPEC2
     DO JF=1,YLSP%NS3D
        IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
        DO JN=0,YLSP%NSMAX
           JOFF=IOFF+(4*JN+2)*YLSP%NFLEVL  ! skip real part from coeffs 1 and 2
           DO JL=1,YLSP%NFLEVL
              YDCV%ENSCV%DATA(JOFF+JL)=0.0_JPRB              ! go to imaginary part of coeff number 3
              YDCV%ENSCV%DATA(JOFF+JL+YLSP%NFLEVL)=0.0_JPRB ! go to imaginary part of coeff number 4
           ENDDO
        ENDDO
     ENDDO
     CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
  
>>>>>>> mf-CY46T1_bf.02
  IF (YDCV%NMODERR>0) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSERR,YDCV%NSERR,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NVE3D,YDCV%NVE2D)

    DO JF=1,YLSP%NS2D
      II=(JF-1)*YLSP%NSPEC2
      DO JN=0,YLSP%NSMAX
        II=II+3  ! skip real part to coeff number 3
        YDCV%MODERR(II)=0.0_JPRB
        II=II+1  ! skip real part to coeff number 4
        YDCV%MODERR(II)=0.0_JPRB
      ENDDO
    ENDDO
    J3D=YLSP%NS2D*YLSP%NSPEC2-1
    DO JF=1,YLSP%NS3D
      IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
      DO JN=0,YLSP%NSMAX
        JOFF=IOFF+(4*JN+2)*YLSP%NFLEVL  ! skip real part from coeffs 1 and 2
        DO JL=1,YLSP%NFLEVL
          YDCV%MODERR(JOFF+JL)=0.0_JPRB              ! go to imaginary part of coeff number 3
          YDCV%MODERR(JOFF+JL+YLSP%NFLEVL)=0.0_JPRB ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
ENDIF

IF (LELAM) THEN   ! Aladin imaginary coeffs n=0
  IF (YDCV%LINITCV.AND..NOT.YDCV%LWAVELETJB) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NS3D,YDCV%NS2D)

    DO JF=1,YLSP%NS2D
      II=(JF-1)*YLSP%NSPEC2
      DO JM=1,YLSP%NUMP
        IM=YDLAP%MYMS(JM)
        JOFF=II+YLSP%NESM0(IM)+1  ! go to imaginary part of coeff number 2
        YDCV%INITCV%DATA(JOFF)=0.0_JPRB
        JOFF=JOFF+2                  ! go to imaginary part of coeff number 4
        YDCV%INITCV%DATA(JOFF)=0.0_JPRB
      ENDDO
    ENDDO
    J3D=YLSP%NS2D*YLSP%NSPEC2
    DO JF=1,YLSP%NS3D
      IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
      DO JM=1,YLSP%NUMP
        IM=YDLAP%MYMS(JM)
        JOFF=IOFF+(YLSP%NESM0(IM)-1)*YLSP%NFLEVL  ! skip to next segment n=0
        DO JL=1,YLSP%NFLEVL
          YDCV%INITCV%DATA(JOFF+JL+YLSP%NFLEVL)=0.0_JPRB    ! go to imaginary part of coeff number 2
          YDCV%INITCV%DATA(JOFF+JL+3*YLSP%NFLEVL)=0.0_JPRB  ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
  IF (CVA_DATA%NALPHA>0) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG,&
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSMAX,YDCV%NMSMAX,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NS3D,CVA_DATA%NCA2D)
!  CALL INQ_SPEC(YLSP,YDCV%NSMAX,YDCV%NMSMAX,0,CVA_DATA%NCA2D,0)
    DO jf=1,ylsp%ns2d
      ii=(jf-1)*ylsp%nspec2
      DO jm=1,ylsp%nump
        im=ydlap%myms(jm)
        ii=ii+ylsp%nesm0(im)+1  ! go to imaginary part of coeff number 2
        ydcv%alpha(ii)=0.0_JPRB
        ii=ii+2                  ! go to imaginary part of coeff number 4
        ydcv%alpha(ii)=0.0_JPRB
      ENDDO
    ENDDO
   CALL DEALLOCATE_SPEC(ylsp)   
  ENDIF
  IF (YDCV%NMODERR>0) THEN
  CALL INQ_SPEC(YLSP,YDCV%STRUCT%NFLEVL,YDCV%STRUCT%NFLEVG, &
        & YDCV%STRUCT%NUMP,YDCV%STRUCT%MYMS,YDCV%NSERR,YDCV%NSERR,&
        & YDCV%STRUCT%NALLMS,YDCV%STRUCT%NPTRMS,YDCV%STRUCT%NUMLL,&
        & YDCV%STRUCT%NPTRLL,YDCV%STRUCT%NPSURF,YDCV%NVE3D,YDCV%NVE2D)

    DO JF=1,YLSP%NS2D
      II=(JF-1)*YLSP%NSPEC2
      DO JM=1,YLSP%NUMP
        IM=YDLAP%MYMS(JM)
        II=II+YLSP%NESM0(IM)+1  ! go to imaginary part of coeff number 2
        YDCV%MODERR(II)=0.0_JPRB
        II=II+2                  ! go to imaginary part of coeff number 4
        YDCV%MODERR(II)=0.0_JPRB
      ENDDO
    ENDDO
    J3D=YLSP%NS2D*YLSP%NSPEC2-1
    DO JF=1,YLSP%NS3D
      IOFF=J3D+(JF-1)*YLSP%NSPEC2*YLSP%NFLEVL
      JOFF=IOFF
      DO JM=1,YLSP%NUMP
        IM=YDLAP%MYMS(JM)
        JOFF=JOFF+(YLSP%NESM0(IM)-1)*YLSP%NFLEVL  ! skip to next segment n=0
        DO JL=1,YLSP%NFLEVL
          YDCV%MODERR(JOFF+JL+YLSP%NFLEVL)=0.0_JPRB    ! go to imaginary part of coeff number 2
          YDCV%MODERR(JOFF+JL+3*YLSP%NFLEVL)=0.0_JPRB  ! go to imaginary part of coeff number 4
        ENDDO
      ENDDO
    ENDDO
    CALL DEALLOCATE_SPEC(YLSP)
  ENDIF
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SETIMZERO',1,ZHOOK_HANDLE)
END SUBROUTINE SETIMZERO
