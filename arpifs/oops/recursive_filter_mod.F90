MODULE RECURSIVE_FILTER_MOD

  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMCST   , ONLY : RPI
  USE YOMLUN   , ONLY : NULOUT
  USE RANDOM_NUMBERS_MIX

  PUBLIC :: CALCRECFALPHA, APPLYRECF1D, APPLYRECF1D_AD, &
    & APPLYRECF2D, APPLYRECF2D_AD, &
    & APPLY_HPGAUSS1D, APPLY_HP_GAUSS1D_AD, &
    & INTERPCUBIC1D, INTERPCUBIC1DAD, &
    & APPLY_HPGAUSS2D, APPLY_HPGAUSS2D_AD, &
    & TEST_RECF

  INTERFACE APPLY_HPGAUSS1D
    MODULE PROCEDURE APPLYHPGAUSS1D
  END INTERFACE
  INTERFACE APPLY_HPGAUSS2D
    MODULE PROCEDURE APPLYHPGAUSS2D
  END INTERFACE

CONTAINS
  !-------------------------------------------------------------
  SUBROUTINE CALCRECFALPHA(PSIGMA,PALPHA,PMATG)
    !
    !**** *CALCRECFALPHA*
    !
    !     PURPOSE.
    !     --------
    !     Calculate coefficients for homogeneous high order recursive filters
    !
    !     INTERFACE.
    !     ----------
    !       CALL CALCRECFALPHA(RF_LENGTHSCALE,PALPHA,PMATG)
    !
    !     METHOD.
    !     -------
    !     from Purser et.al. MWR 2003 Part I
    !
    !     EXTERNALS.
    !     ----------
    !     ABOR1
    !     Uses LAPACK: DPOTRF
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2008 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, 2014: change arguments.
    !-------------------------------------------------------------------------------

  
    IMPLICIT NONE

    REAL(KIND=JPRB),   INTENT(IN)     :: PSIGMA      ! NON-DIM. R.F. LENGTHSCALE.
    REAL(KIND=JPRB),   INTENT(INOUT)  :: PALPHA(:)   ! RF ALPHA FACTOR
    REAL(KIND=JPRB),   INTENT(INOUT)  :: PMATG(:,:)  ! MATRIX FOR BC

    INTEGER(KIND=JPIM),PARAMETER  :: INGRID = 100    ! GRID DIMENSION

    INTEGER(KIND=JPIM)   :: JI,JJ,JK,JN,I,J          ! LOOP COUNTERS
    INTEGER (KIND=JPIM)  :: INFO_LAPACK
    INTEGER(KIND=JPIM)   :: INORDER,INNP

    REAL(KIND=JPRB)      :: Z_BETA
    REAL(KIND=JPRB), ALLOCATABLE :: ZB(:,:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZSUMB(:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZMATA(:,:),ZMATK(:,:),ZMATDNSTAR(:,:),ZMATKN(:,:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZMATL(:,:),ZMATU(:,:),ZMATINVL(:,:),ZAP(:)
    REAL(KIND=JPRB) :: ZHOOK_HANDLE


    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:CALCRECFALPHA',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! 1.0 ORDER OF THE RECURSIVE FILTER AND ALLOCATE
    !-------------------------------------------------------------------------
    INORDER = SIZE(PALPHA)
    IF (INORDER<1 .OR. SIZE(PMATG,1)/=INORDER .OR. SIZE(PMATG,2)/=INORDER) &
      & CALL ABOR1('CALCRECFALPHA:: DIMENSION PROBLEM')
    ALLOCATE(ZB(1:INORDER,1:INORDER))
    ALLOCATE(ZSUMB(1:INORDER))
    ALLOCATE(ZMATA(1:INGRID,1:INGRID))
    ALLOCATE(ZMATK(1:INGRID,1:INGRID))
    ALLOCATE(ZMATDNSTAR(1:INGRID,1:INGRID))
    ALLOCATE(ZMATKN(1:INGRID,1:INGRID))
    !-------------------------------------------------------------------------
    ! 1.1 INITIALIZE B COEFFICIENTS
    !-------------------------------------------------------------------------
    ZB(:,:)=0.0_JPRB
    DO JJ=1,INORDER
      ZB(1,JJ)=2.0*GAMMA(REAL(JJ+1,JPRB))**2/((JJ**2)*GAMMA(REAL(2*JJ+1,JPRB)))
      ZB(JJ,JJ)=1.0_JPRB
      DO JI=2,(JJ-1)
        DO JK=1,(JJ+1-JI)
          ZB(JI,JJ)=ZB(JI,JJ)+ZB(1,JK)*ZB(JI-1,JJ-JK)
        ENDDO
      ENDDO
    ENDDO
    !-------------------------------------------------------------------------
    ! 1.2 INITIALIZE DIFFERENTIAL OPERATOR K
    !-------------------------------------------------------------------------
    ZMATK(:,:)=0.0_JPRB
    DO JI=1,INGRID
      ZMATK(JI,JI)=2.0_JPRB
    ENDDO
    DO JI=1,(INGRID-1)
      ZMATK(JI,JI+1)=-1.0_JPRB
    ENDDO
    DO JI=2,INGRID
      ZMATK(JI,JI-1)=-1.0_JPRB
    ENDDO
    !-------------------------------------------------------------------------
    ! 2.1 COMPUTE ZMATDNSTAR DIFFERENTIAL OPERATOR
    !-------------------------------------------------------------------------
    ZSUMB(:) = 0.0_JPRB
    ZMATDNSTAR(:,:)=0.0_JPRB
    DO JI=1,INGRID
      ZMATDNSTAR(JI,JI)=1.0_JPRB
    ENDDO
    ZMATKN(:,:)=ZMATK(:,:)
    DO JN=1,INORDER
      DO JJ=1,JN
        ZSUMB(JN)=ZSUMB(JN)+ZB(JJ,JN)/GAMMA(REAL(JJ+1,JPRB))*(0.5_JPRB*PSIGMA**2)**JJ
      ENDDO
      ZMATDNSTAR(:,:)=ZMATDNSTAR(:,:)+ZSUMB(JN)*ZMATKN(:,:)
      ZMATKN=MATMUL(ZMATKN,ZMATK)
    ENDDO
    !-------------------------------------------------------------------------
    ! 2.2: CHOLESKI ALGORITHM TO COMPUTE A - USE LAPACK ROUTINE DPOTRF
    !-------------------------------------------------------------------------
    ZMATA(:,:)=ZMATDNSTAR(:,:)
    CALL DPOTRF('L', INGRID, ZMATA, INGRID, INFO_LAPACK )
    IF (INFO_LAPACK/=0) CALL ABOR1 ('CALCRECFALPHA:: FAILURE OF DPOTRF')
    !-------------------------------------------------------------------------
    ! 2.4: COMPUTE ALPHA VALUES FROM A, THE LOWER TRIANGULAR MATRIX DN=A A**T
    !-------------------------------------------------------------------------
    Z_BETA=1.0_JPRB/ZMATA(INGRID-INORDER,INGRID-INORDER)
    DO JJ=1,INORDER
      PALPHA(JJ)=-Z_BETA*ZMATA(INGRID-INORDER,INGRID-INORDER-JJ)
    ENDDO
    !-------------------------------------------------------------------------
    ! 2.5: COMPUTE MATRIX FOR BOUNDARY CONDITIONS
    !-------------------------------------------------------------------------
    ALLOCATE(ZMATL(1:INORDER,1:INORDER))
    ALLOCATE(ZMATINVL(1:INORDER,1:INORDER))
    ALLOCATE(ZMATU(1:INORDER,1:INORDER))
    INNP = (INORDER*(INORDER+1))/2
    ALLOCATE(ZAP(1:INNP))
     ! [2.5.1] DEFINE L
    ZMATL(:,:)=0.0_JPRB
    DO I=1,INORDER
      ZMATL(I,I)=1.0_JPRB
      DO J=1,INORDER-I
        ZMATL(I+J,I)=-PALPHA(J)
      ENDDO
    ENDDO
    ! [2.5.2] DEFINE U
    ZMATU(1:INORDER,1:INORDER)=0.0_JPRB
    DO I=1,INORDER
      DO J=0,INORDER-I
        ZMATU(I,I+J)=-PALPHA(INORDER-J)
      ENDDO
    ENDDO
    ! [2.5.3] COMPUTE INVL FROM LAPACK LOWER TRIANGULAR MATRIX, DOUBLE PRECISION DTPTRI
    JK=1
    DO J=1,INORDER
      DO I=J,INORDER
        ZAP(JK+I-J)=ZMATL(I,J)
      ENDDO
      JK = JK+INORDER-J+1
    ENDDO
    CALL DTPTRI('L','N',INORDER,ZAP,INFO_LAPACK)
    ZMATINVL(:,:)=0.0_JPRB
    JK=1
    DO J=1,INORDER
      DO I=J,INORDER
        ZMATINVL(I,J)=ZAP(JK+I-J)
      ENDDO
      JK=JK+INORDER-J+1
    ENDDO
    ! [2.5.4] COMPUTE G
    PMATG=TRANSPOSE(ZMATL)-MATMUL(MATMUL(TRANSPOSE(ZMATU),ZMATINVL),ZMATU)
    !-------------------------------------------------------------------------
    ! 2.6: DEALLOCATE
    !-------------------------------------------------------------------------
    DEALLOCATE(ZMATL)
    DEALLOCATE(ZMATINVL)
    DEALLOCATE(ZMATU)
    DEALLOCATE(ZB)
    DEALLOCATE(ZSUMB)
    DEALLOCATE(ZMATA)
    DEALLOCATE(ZMATK)
    DEALLOCATE(ZMATDNSTAR)
    DEALLOCATE(ZMATKN)

    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:CALCRECFALPHA',1,ZHOOK_HANDLE)

  END SUBROUTINE CALCRECFALPHA
  !-------------------------------------------------------------
  SUBROUTINE APPLYRECF1D(PFIELDIN,PFIELDOUT,PALPHA,PMATG)
    !
    !     *APPLYRECF1D*
    !
    !     PURPOSE.
    !     --------
    !     Apply one pass of homogeneous high order recursive filter
    !
    !     INTERFACE.
    !     ----------
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     Lapack DGESV
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:)  ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:) ! FILTERED ARRAY
    REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)    ! ALPHA COEFFICIENTS
    REAL(KIND=JPRB),     INTENT(IN)    :: PMATG(:,:)   ! MATG FOR BC

    INTEGER(KIND=JPIM) :: INGRID          ! SIZE OF THE GRID
    INTEGER(KIND=JPIM) :: INORDER         ! ORDER OF THE RECURSIVE FILTER

    INTEGER(KIND=JPIM) :: I,J,JC                   ! LOOP COUNTER.
    INTEGER(KIND=JPIM) :: INFO_LAPACK

    REAL(KIND=JPRB)    :: ZBETA                    ! RF PARAMETER = 1-SUM(PALPHA)
    REAL(KIND=JPRB)    :: ZTMPSUM                  ! TEMPORARY SUM FOR THE HIGH ORDER RF
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
    INTEGER(KIND=JPIM), ALLOCATABLE    :: IPIV(:)
    REAL(KIND=JPRB), ALLOCATABLE    :: ZQ(:),ZBETA_Q(:)
    REAL(KIND=JPRB), ALLOCATABLE    :: ZMATG(:,:)


    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF1D',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] INITIALIZE
    !-------------------------------------------------------------------------
    INGRID=SIZE(PFIELDIN)
    INORDER=SIZE(PALPHA)
    IF (SIZE(PMATG,1)/=INORDER .OR. SIZE(PMATG,2)/=INORDER) THEN
      CALL ABOR1('APPLYRECF1D: MATG DIMENSION PB')
    ELSEIF (SIZE(PFIELDOUT)/=INGRID) THEN
      CALL ABOR1('APPLYRECF1D: GRID DIMENSION PB')
    ENDIF
    ALLOCATE(ZQ(1:INGRID))
    ALLOCATE(ZBETA_Q(1:INORDER))
    ALLOCATE(IPIV(1:INORDER))
    ALLOCATE(ZMATG(1:INORDER,1:INORDER))
    ZQ(:) = 0.0_JPRB
    PFIELDOUT(:) = 0.0_JPRB
    ZBETA = 1-SUM(PALPHA)
    ZMATG(:,:)=PMATG(:,:)
    !-------------------------------------------------------------------------
    ! [2.0] PERFORM RIGHT-MOVING FILTER
    !-------------------------------------------------------------------------
    ZQ(1)=ZBETA*PFIELDIN(1)
    DO I=2,INGRID
      ZTMPSUM=0.0_JPRB
      DO J=1,MIN(I-1,INORDER)
        ZTMPSUM=ZTMPSUM+PALPHA(J)*ZQ(I-J)
      ENDDO
      ZQ(I)=ZBETA*PFIELDIN(I)+ZTMPSUM
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] DEFINE PROPER END CONDITIONS
    !-------------------------------------------------------------------------
    ! [3.5] SOLVE G SN_CHAP=ZBETA*QN_CHAP FROM LAPACK DOUBLE PRECISION DGSEV
    DO I = 1,INORDER
      ZBETA_Q(I)=ZBETA*ZQ(INGRID-(INORDER-I))
    ENDDO
    CALL DGESV(INORDER,1,ZMATG,INORDER,IPIV,ZBETA_Q,INORDER,INFO_LAPACK)
    IF (INFO_LAPACK/=0) CALL ABOR1 ('APPLYRECF1D:: FAILURE OF DGESV')
    DO I = 1,INORDER
      PFIELDOUT(INGRID-(INORDER-I))=ZBETA_Q(I)
    ENDDO
    !-------------------------------------------------------------------------
    ! [4.0] PERFORM LEFT-MOVING FILTER:
    !-------------------------------------------------------------------------
    DO I=INGRID-INORDER,1,-1
      ZTMPSUM=0.0_JPRB
      DO J=1,INORDER
        ZTMPSUM=ZTMPSUM+PALPHA(J)*PFIELDOUT(I+J)
      ENDDO
      PFIELDOUT(I)=ZBETA*ZQ(I)+ZTMPSUM
    ENDDO
    !-------------------------------------------------------------------------
    ! [5.0] DEALLOCATE
    !-------------------------------------------------------------------------
    DEALLOCATE(ZQ)
    DEALLOCATE(ZBETA_Q)
    DEALLOCATE(IPIV)
    DEALLOCATE(ZMATG)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF1D',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYRECF1D

  !-------------------------------------------------------------
  SUBROUTINE APPLYRECF1D_AD(PFIELDIN,PFIELDOUT,PALPHA,PMATG)
    !
    !     *APPLYRECF1D_AD*
    !
    !     PURPOSE.
    !     --------
    !     Apply one pass of homogeneous high order recursive filter
    !     Adjoint
    !
    !     INTERFACE.
    !     ----------
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     Lapack DGESV
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:)  ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:) ! FILTERED ARRAY
    REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)    ! ALPHA COEFFICIENTS
    REAL(KIND=JPRB),     INTENT(IN)    :: PMATG(:,:)   ! MATG FOR BC

    INTEGER(KIND=JPIM) :: INGRID          ! SIZE OF THE GRID
    INTEGER(KIND=JPIM) :: INORDER         ! ORDER OF THE RECURSIVE FILTER

    INTEGER(KIND=JPIM) :: I,J,JC                   ! LOOP COUNTER.
    INTEGER(KIND=JPIM) :: INFO_LAPACK

    REAL(KIND=JPRB)    :: ZBETA                    ! RF PARAMETER = 1-SUM(PALPHA)
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

    INTEGER(KIND=JPIM), ALLOCATABLE    :: IPIV(:)
    REAL(KIND=JPRB), ALLOCATABLE    :: ZQ(:),ZS(:),ZBETA_Q(:)
    REAL(KIND=JPRB), ALLOCATABLE    :: ZMATG(:,:)


    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF1D_AD',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] INITIALIZE
    !-------------------------------------------------------------------------
    INGRID=SIZE(PFIELDIN)
    INORDER=SIZE(PALPHA)
    IF (SIZE(PMATG,1)/=INORDER .OR. SIZE(PMATG,2)/=INORDER) THEN
      CALL ABOR1('APPLYRECF1D_AD: MATG DIMENSION PB')
    ELSEIF (SIZE(PFIELDOUT)/=INGRID) THEN
      CALL ABOR1('APPLYRECF1D_AD: GRID DIMENSION PB')
    ENDIF
    ALLOCATE(ZQ(1:INGRID))
    ALLOCATE(ZS(1:INGRID))
    ALLOCATE(ZBETA_Q(1:INORDER))
    ALLOCATE(IPIV(1:INORDER))
    ALLOCATE(ZMATG(1:INORDER,1:INORDER))
    ZS(:) = PFIELDIN(:)
    ZQ(:) = 0.0_JPRB
    PFIELDOUT(:) = 0.0_JPRB
    ZBETA = 1-SUM(PALPHA)
    ZMATG=TRANSPOSE(PMATG)
    !-------------------------------------------------------------------------
    ! [4.0] PERFORM LEFT-MOVING FILTER - ADJOINT
    !-------------------------------------------------------------------------
    DO I=1,INGRID-INORDER
      ZQ(I)=ZQ(I)+ZBETA*ZS(I)
      DO J=1,INORDER
        ZS(I+J)=ZS(I+J)+PALPHA(J)*ZS(I);
      ENDDO
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] DEFINE PROPER END CONDITIONS
    !-------------------------------------------------------------------------
    ! [3.5] SOLVE G*SN_CHAP=ZBETA*QN_CHAP FROM LAPACK DOUBLE PRECISION DGSEV - ADJOINT
    DO I=1,INORDER
      ZBETA_Q(I)=ZBETA*ZS(INGRID-(INORDER-I))
    ENDDO
    CALL DGESV(INORDER,1,ZMATG,INORDER,IPIV,ZBETA_Q,INORDER,INFO_LAPACK)
    IF (INFO_LAPACK/=0) CALL ABOR1 ('APPLYRECF1D:: FAILURE OF DGESV')
    DO I=1,INORDER
      ZQ(INGRID-(INORDER-I))=ZBETA_Q(I)
    ENDDO
    !-------------------------------------------------------------------------
    ! [2.0] PERFORM RIGHT-MOVING FILTER - ADJOINT
    !-------------------------------------------------------------------------
    DO I=INGRID,2,-1
      PFIELDOUT(I)=PFIELDOUT(I)+ZBETA*ZQ(I)
      DO J=1,MIN(I-1,INORDER)
        ZQ(I-J)=ZQ(I-J)+PALPHA(J)*ZQ(I)
      ENDDO
    ENDDO
    PFIELDOUT(1)=PFIELDOUT(1)+ZBETA*ZQ(1)
    !-------------------------------------------------------------------------
    ! [5.0] DEALLOCATE
    !-------------------------------------------------------------------------
    DEALLOCATE(ZQ)
    DEALLOCATE(ZS)
    DEALLOCATE(ZBETA_Q)
    DEALLOCATE(IPIV)
    DEALLOCATE(ZMATG)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF1D_AD',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYRECF1D_AD

  !-------------------------------------------------------------
  SUBROUTINE APPLYRECF2D(PFIELDIN,PFIELDOUT,PALPHA,PMATG)
    !
    !    *APPLYRECF2D*
    !
    !     PURPOSE.
    !     --------
    !     Apply one pass of homogeneous high order recursive filter
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF1D
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:,:)     ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:,:)    ! FILTERED ARRAY
    REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)       ! PALPHA COEFFICIENTS FOR RF.
    REAL(KIND=JPRB),     INTENT(IN)    :: PMATG(:,:)   ! MATG FOR BC

    REAL(KIND=JPRB),    ALLOCATABLE :: ZFIELD(:,:)

    INTEGER(KIND=JPIM) :: INORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) :: JI, JJ
    INTEGER(KIND=JPIM) :: JIGRID, JJGRID

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE


    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF2D',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    JIGRID=SIZE(PFIELDIN,1)
    JJGRID=SIZE(PFIELDIN,2)
    INORDER=SIZE(PALPHA,1)
    ALLOCATE(ZFIELD(1:JIGRID,1:JJGRID))
    ZFIELD(:,:)=0.0_JPRB
    PFIELDOUT(:,:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply recursive filter in 2 directions
    !-------------------------------------------------------------------------
    DO JI=1,JIGRID
      CALL APPLYRECF1D(PFIELDIN(JI,:),ZFIELD(JI,:),PALPHA(:),PMATG(:,:))
    ENDDO
    DO JJ=1,JJGRID
      CALL APPLYRECF1D(ZFIELD(:,JJ),PFIELDOUT(:,JJ),PALPHA(:),PMATG(:,:))
    ENDDO
    DEALLOCATE(ZFIELD)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF2D',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYRECF2D

  !-------------------------------------------------------------
  SUBROUTINE APPLYRECF2D_AD(PFIELDIN,PFIELDOUT,PALPHA,PMATG)
    !
    !    *APPLYRECF2D_AD*
    !
    !     PURPOSE.
    !     --------
    !     Apply one pass of homogeneous high order recursive filter
    !     Adjoint
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF1D_AD
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:,:)     ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:,:)    ! FILTERED ARRAY
    REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)       ! PALPHA COEFFICIENTS FOR RF.
    REAL(KIND=JPRB),     INTENT(IN)    :: PMATG(:,:)   ! MATG FOR BC

    REAL(KIND=JPRB),    ALLOCATABLE :: ZFIELD(:,:)

    INTEGER(KIND=JPIM) :: INORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) :: JI, JJ
    INTEGER(KIND=JPIM) :: JIGRID, JJGRID

    REAL(KIND=JPRB)    :: ZHOOK_HANDLE


    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF2D_AD',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    JIGRID=SIZE(PFIELDIN,1)
    JJGRID=SIZE(PFIELDIN,2)
    INORDER=SIZE(PALPHA,1)
    ALLOCATE(ZFIELD(1:JIGRID,1:JJGRID))
    ZFIELD(:,:)=0.0_JPRB
    PFIELDOUT(:,:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply recursive filter in 2 directions - ADJOINT
    !-------------------------------------------------------------------------
    DO JJ=JJGRID,1,-1
      CALL APPLYRECF1D_AD(PFIELDIN(:,JJ),ZFIELD(:,JJ),PALPHA(:),PMATG(:,:))
    ENDDO
    DO JI=JIGRID,1,-1
      CALL APPLYRECF1D_AD(ZFIELD(JI,:),PFIELDOUT(JI,:),PALPHA(:),PMATG(:,:))
    ENDDO
    DEALLOCATE(ZFIELD)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYRECF2D_AD',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYRECF2D_AD

  !-------------------------------------------------------------
  SUBROUTINE APPLYHPGAUSS1D(PSIGMA,PGAMMA,PFIELDIN,PFIELDOUT,KNORDER,KNPASSES,KNOCTAVES)
    !
    !    *APPLYHPGAUSS1D*
    !
    !     PURPOSE.
    !     --------
    !     APPLY SEVERAL PASSES OF HOMOGENEOUS 1D RECURSIVE FILTER
    !     TO CONVOLVE WITH FAT-TAILED HYPERGAUSSIANS
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part II
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF1D
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel add options for applying several passes of recursive filters
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PSIGMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PGAMMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:)     ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:)    ! FILTERED ARRAY
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNPASSES        ! NUMBER OF RECURSIVE FILTER PASSES
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNOCTAVES       ! NUMBER OF OCTAVES FOR HYPERGAUSSIANS

    INTEGER(KIND=JPIM) :: JK,JP,JGRID

    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:),ZFIELDI(:),ZFIELDC(:)
    REAL(KIND=JPRB)    :: ZALPHA(1:KNORDER),ZMATG(1:KNORDER,1:KNORDER)
    REAL(KIND=JPRB)    :: ZSCALE, ZWEIGHT
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYHPGAUSS1D',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    IF (PSIGMA<=0.0 .OR. PGAMMA<=0.0) &
      & CALL ABOR1("Bad parameters in APPLYHPGAUSS1D")
    JGRID=SIZE(PFIELDIN,1)
    IF (JGRID/=SIZE(PFIELDIN,1)) &
      & CALL ABOR1("Bad size in APPLY_HPGAUSS1D_AD")
    ZSCALE=PSIGMA/(2.0_JPRB**KNOCTAVES)
    ALLOCATE(ZFIELD(1:JGRID))
    ALLOCATE(ZFIELDI(1:JGRID))
    ALLOCATE(ZFIELDC(1:JGRID))
    ZFIELD(:)=0.0_JPRB
    ZFIELDI(:)=0.0_JPRB
    ZFIELDC(:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply 1D weigthed recursive filters
    !-------------------------------------------------------------------------
    DO JK=1,(6*KNOCTAVES+1)
      CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(KNPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
      ZFIELDI(:)=PFIELDIN(:)
      DO JP=1,KNPASSES
        CALL APPLYRECF1D(ZFIELDI(:),ZFIELD(:),ZALPHA(:),ZMATG(:,:))
        ZFIELDI(:)=ZFIELD(:)
      ENDDO
      ZWEIGHT=1.0_JPRB/SQRT(2*RPI*PGAMMA)*&
        & EXP(-0.5_JPRB/PGAMMA*(LOG(ZSCALE)/LOG(2.0_JPRB)-LOG(PSIGMA)/LOG(2.0_JPRB))**2)
      ZFIELDC(:)=ZFIELDC(:)+ZWEIGHT*ZFIELD(:)
      ZSCALE=((2.0_JPRB)**(1.0_JPRB/3.0_JPRB))*ZSCALE
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] End
    !-------------------------------------------------------------------------
    PFIELDOUT(:)=ZFIELDC(:)
    DEALLOCATE(ZFIELD)
    DEALLOCATE(ZFIELDI)
    DEALLOCATE(ZFIELDC)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYHPGAUSS1D',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYHPGAUSS1D

  !-------------------------------------------------------------
  SUBROUTINE APPLY_HPGAUSS1D_AD(PSIGMA,PGAMMA,PFIELDIN,PFIELDOUT,KNORDER,KNPASSES,KNOCTAVES)
    !
    !    *APPLY_HPGAUSS1D_AD*
    !
    !     PURPOSE.
    !     --------
    !     APPLY SEVERAL PASSES OF HOMOGENEOUS 1D RECURSIVE FILTER
    !     TO CONVOLVE WITH FAT-TAILED HYPERGAUSSIANS
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part II
    !     and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF1D
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel add options for applying several passes of recursive filters
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PSIGMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PGAMMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:)     ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:)    ! FILTERED ARRAY
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNPASSES        ! NUMBER OF RECURSIVE FILTER PASSES
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNOCTAVES       ! NUMBER OF OCTAVES FOR HYPERGAUSSIANS

    INTEGER(KIND=JPIM) :: JK,JP,JGRID,JJ

    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:),ZFIELDI(:),ZFIELDC(:)

    REAL(KIND=JPRB)    :: ZALPHA(1:KNORDER),ZMATG(1:KNORDER,1:KNORDER)
    REAL(KIND=JPRB)    :: ZSCALE, ZWEIGHT
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLY_HPGAUSS1D_AD',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    IF (PSIGMA<=0.0 .OR. PGAMMA<=0.0) &
      & CALL ABOR1("Bad parameters in APPLY_HPGAUSS1D_AD")
    JGRID=SIZE(PFIELDIN,1)
    IF (JGRID/=SIZE(PFIELDIN,1)) &
      & CALL ABOR1("Bad size in APPLY_HPGAUSS1D_AD")
    ZSCALE=PSIGMA/(2.0_JPRB**KNOCTAVES)
    ALLOCATE(ZFIELD(1:JGRID))
    ALLOCATE(ZFIELDI(1:JGRID))
    ALLOCATE(ZFIELDC(1:JGRID))
    ZFIELD(:)=0.0_JPRB
    ZFIELDI(:)=0.0_JPRB
    ZFIELDC(:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply 1D weigthed recursive filters
    !-------------------------------------------------------------------------
    DO JK=1,(6*KNOCTAVES+1)
      CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(KNPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
      ZFIELDI(:)=PFIELDIN(:)
      DO JP=1,KNPASSES
        CALL APPLYRECF1D_AD(ZFIELDI(:),ZFIELD(:),ZALPHA(:),ZMATG(:,:))
        ZFIELDI(:)=ZFIELD(:)
      ENDDO
      ZWEIGHT=1.0_JPRB/SQRT(2*RPI*PGAMMA)*&
        & EXP(-0.5_JPRB/PGAMMA*(LOG(ZSCALE)/LOG(2.0_JPRB)-LOG(PSIGMA)/LOG(2.0_JPRB))**2)
      ZFIELDC(:)=ZFIELDC(:)+ZWEIGHT*ZFIELD(:)
      ZSCALE=((2.0_JPRB)**(1.0_JPRB/3.0_JPRB))*ZSCALE
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] End
    !-------------------------------------------------------------------------
    PFIELDOUT(:)=ZFIELDC(:)
    DEALLOCATE(ZFIELD)
    DEALLOCATE(ZFIELDI)
    DEALLOCATE(ZFIELDC)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLY_HPGAUSS1D_AD',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLY_HPGAUSS1D_AD

  !-------------------------------------------------------------
  SUBROUTINE APPLYHPGAUSS2D(PSIGMA,PGAMMA,PFIELDIN,PFIELDOUT,KNORDER,KNPASSES,KNOCTAVES)
    !
    !    *APPLYHPGAUSS2D*
    !
    !     PURPOSE.
    !     --------
    !     APPLY SEVERAL PASSES OF HOMOGENEOUS 2D RECURSIVE FILTER
    !     TO CONVOLVE WITH FAT-TAILED HYPERGAUSSIANS
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part II
    !      and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF2D
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel add options for applying several passes of recursive filters
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PSIGMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PGAMMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:,:)   ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:,:)  ! FILTERED ARRAY

    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNPASSES        ! NUMBER OF RECURSIVE FILTER PASSES
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNOCTAVES       ! NUMBER OF OCTAVES FOR HYPERGAUSSIANS

    INTEGER(KIND=JPIM) :: JK,JP
    INTEGER(KIND=JPIM) :: JIGRID,JJGRID

    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:),ZFIELDI(:,:),ZFIELDC(:,:)
    REAL(KIND=JPRB)    :: ZALPHA(1:KNORDER),ZMATG(1:KNORDER,1:KNORDER)
    REAL(KIND=JPRB)    :: ZSCALE, ZWEIGHT
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYHPGAUSS2D',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    IF (PSIGMA<=0.0 .OR. PGAMMA<=0.0) &
      & CALL ABOR1("Bad parameters in APPLYHPGAUSS2D")
    JIGRID=SIZE(PFIELDIN,1)
    JJGRID=SIZE(PFIELDIN,2)
    ZSCALE=PSIGMA/(2.0_JPRB**KNOCTAVES)
    ALLOCATE(ZFIELD(1:JIGRID,1:JJGRID))
    ALLOCATE(ZFIELDI(1:JIGRID,1:JJGRID))
    ALLOCATE(ZFIELDC(1:JIGRID,1:JJGRID))
    ZFIELD(:,:)=0.0_JPRB
    ZFIELDI(:,:)=0.0_JPRB
    ZFIELDC(:,:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply recursive filter in 2 directions
    !-------------------------------------------------------------------------
    DO JK=1,(6*KNOCTAVES+1)
      CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(KNPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
      ZFIELDI(:,:)=PFIELDIN(:,:)
      DO JP=1,KNPASSES
        CALL APPLYRECF2D(ZFIELDI(:,:),ZFIELD(:,:),ZALPHA(:),ZMATG(:,:))
        ZFIELDI(:,:)=ZFIELD(:,:)
      ENDDO
      ZWEIGHT=1.0_JPRB/SQRT(2*RPI*PGAMMA)*&
        & EXP(-0.5_JPRB/PGAMMA*(LOG(ZSCALE)/LOG(2.0_JPRB)-LOG(PSIGMA)/LOG(2.0_JPRB))**2)
      ZFIELDC(:,:)=ZFIELDC(:,:)+ZWEIGHT*ZFIELD(:,:)
      ZSCALE=((2.0_JPRB)**(1.0_JPRB/3.0_JPRB))*ZSCALE
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] End
    !-------------------------------------------------------------------------
    PFIELDOUT(:,:)=ZFIELDC(:,:)
    DEALLOCATE(ZFIELD)
    DEALLOCATE(ZFIELDI)
    DEALLOCATE(ZFIELDC)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLYHPGAUSS2D',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLYHPGAUSS2D

  !-------------------------------------------------------------
  SUBROUTINE APPLY_HPGAUSS2D_AD(PSIGMA,PGAMMA,PFIELDIN,PFIELDOUT,KNORDER,KNPASSES,KNOCTAVES)
    !
    !    *APPLY_HPGAUSS2D_AD*
    !
    !     PURPOSE.
    !     --------
    !     APPLY SEVERAL PASSES OF HOMOGENEOUS 2D RECURSIVE FILTER
    !     TO CONVOLVE WITH FAT-TAILED HYPERGAUSSIANS. ADJOINT.
    !
    !     METHOD.
    !     -------
    !     from Purser, Wu, Parrish and Roberts MWR 2002 Part II
    !      and Michel and Auligne MWR 2010
    !
    !     EXTERNALS.
    !     ----------
    !     APPLYRECF2D
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel add options for applying several passes of recursive filters
    !     Y. Michel, Dec. 2014: Change arguments.
    !-------------------------------------------------------------------------------


    IMPLICIT NONE

    REAL(KIND=JPRB),     INTENT(IN)    :: PSIGMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PGAMMA
    REAL(KIND=JPRB),     INTENT(IN)    :: PFIELDIN(:,:)   ! ARRAY TO BE FILTERED.
    REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELDOUT(:,:)  ! FILTERED ARRAY

    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNPASSES        ! NUMBER OF RECURSIVE FILTER PASSES
    INTEGER(KIND=JPIM) , INTENT(IN)    :: KNOCTAVES       ! NUMBER OF OCTAVES FOR HYPERGAUSSIANS

    INTEGER(KIND=JPIM) :: JK,JP
    INTEGER(KIND=JPIM) :: JIGRID,JJGRID

    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD(:,:),ZFIELDI(:,:),ZFIELDC(:,:)
    REAL(KIND=JPRB)    :: ZALPHA(1:KNORDER),ZMATG(1:KNORDER,1:KNORDER)
    REAL(KIND=JPRB)    :: ZSCALE, ZWEIGHT
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
  
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLY_HPGAUSS2D_AD',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] Initialize
    !-------------------------------------------------------------------------
    IF (PSIGMA<=0.0 .OR. PGAMMA<=0.0) &
      & CALL ABOR1("Bad parameters in APPLY_HPGAUSS2D_AD")
    JIGRID=SIZE(PFIELDIN,1)
    JJGRID=SIZE(PFIELDIN,2)
    ZSCALE=PSIGMA/(2.0_JPRB**KNOCTAVES)
    ALLOCATE(ZFIELD(1:JIGRID,1:JJGRID))
    ALLOCATE(ZFIELDI(1:JIGRID,1:JJGRID))
    ALLOCATE(ZFIELDC(1:JIGRID,1:JJGRID))
    ZFIELD(:,:)=0.0_JPRB
    ZFIELDI(:,:)=0.0_JPRB
    ZFIELDC(:,:)=0.0_JPRB
    !-------------------------------------------------------------------------
    ! [2.0] Apply recursive filter in 2 directions
    !-------------------------------------------------------------------------
    DO JK=1,(6*KNOCTAVES+1)
      CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(KNPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
      ZFIELDI(:,:)=PFIELDIN(:,:)
      DO JP=1,KNPASSES
        CALL APPLYRECF2D_AD(ZFIELDI(:,:),ZFIELD(:,:),ZALPHA(:),ZMATG(:,:))
        ZFIELDI(:,:)=ZFIELD(:,:)
      ENDDO
      ZWEIGHT=1.0_JPRB/SQRT(2*RPI*PGAMMA)*&
        & EXP(-0.5_JPRB/PGAMMA*(LOG(ZSCALE)/LOG(2.0_JPRB)-LOG(PSIGMA)/LOG(2.0_JPRB))**2)
      ZFIELDC(:,:)=ZFIELDC(:,:)+ZWEIGHT*ZFIELD(:,:)
      ZSCALE=((2.0_JPRB)**(1.0_JPRB/3.0_JPRB))*ZSCALE
    ENDDO
    !-------------------------------------------------------------------------
    ! [3.0] End
    !-------------------------------------------------------------------------
    PFIELDOUT(:,:)=ZFIELDC(:,:)
    DEALLOCATE(ZFIELD)
    DEALLOCATE(ZFIELDI)
    DEALLOCATE(ZFIELDC)
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:APPLY_HPGAUSS2D_AD',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE APPLY_HPGAUSS2D_AD

  !-------------------------------------------------------------
  SUBROUTINE INTERPCUBIC1D(PDCOORD,PFIELD_IN,PFIELD_OUT)
    !
    !     *INTERPCUBIC1D*
    !
    !     PURPOSE.
    !     --------
    !     Interpolation based on cubic convolution
    !
    !     INTERFACE.
    !     ----------
    !
    !     METHOD.
    !     -------
    !     Keys R.G., IEEE 1981
    !
    !     EXTERNALS.
    !     ----------
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - Meteo-France, 2013 (WRF), 2014 (ARPEGE/IFS).
    !
    !     MODIFICATIONS.
    !     --------------
    !
    !-------------------------------------------------------------------------------

    IMPLICIT NONE

    REAL(KIND=JPRB), INTENT(IN)    :: PDCOORD(:)       ! INTERPOLATING POINTS (COORDINATE)
    REAL(KIND=JPRB), INTENT(IN)    :: PFIELD_IN(:)     ! ARRAY TO BE INTERPOLATED
    REAL(KIND=JPRB), INTENT(INOUT) :: PFIELD_OUT(:)    ! INTERPOLATED ARRAY

    INTEGER(KIND=JPIM) :: JGRID, JFLOOR_ZC,JNGRID_IN,JNGRID_OUT
    REAL(KIND=JPRB)    :: ZC,ZDZC
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
    REAL(KIND=JPRB), PARAMETER :: ZTOL = 1.0E-9
    REAL(KIND=JPRB), DIMENSION(1:4)      :: ZVECTF
    REAL(KIND=JPRB), DIMENSION(1:4,1:4)  :: ZMATCUBIC
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:INTERPCUBIC1D',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] INITIALIZE
    !-------------------------------------------------------------------------
    ZMATCUBIC= TRANSPOSE(RESHAPE((/0,2,0,0,-1,0,1,0,2,-5,4,-1,-1,3,-3,1/),(/4,4/)))
    JNGRID_IN = SIZE(PFIELD_IN,1)
    JNGRID_OUT = SIZE(PFIELD_OUT,1)
    IF (SIZE(PDCOORD,1)/=JNGRID_OUT) CALL ABOR1("INTERPCUBIC1D:: BAD SHAPE OF ARG.")
    PFIELD_OUT(:)=0.0
    !-------------------------------------------------------------------------
    ! [2.0] INTERPOLATE
    !-------------------------------------------------------------------------
    DO JGRID=1,JNGRID_OUT
      ! NEW COORDINATE
      ZC = MAX(1.0+ZTOL,MIN(REAL(JNGRID_IN,JPRB)-ZTOL,1.0+REAL(JNGRID_IN-1,JPRB)*PDCOORD(JGRID)))
      JFLOOR_ZC = INT(FLOOR(ZC))
      ZDZC = ZC-FLOOR(ZC)
      ! FIND VALUES AT NEIGHBORING POINTS
      IF (JFLOOR_ZC<2) THEN
        ZVECTF=(/3.0*PFIELD_IN(JFLOOR_ZC)-3.0*PFIELD_IN(JFLOOR_ZC+1)+PFIELD_IN(JFLOOR_ZC+2),&
          & PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),PFIELD_IN(JFLOOR_ZC+2)/)
      ELSEIF (JFLOOR_ZC>=(JNGRID_IN-1)) THEN
        ZVECTF=(/PFIELD_IN(JFLOOR_ZC-1),PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),&
          & 3.0*PFIELD_IN(JFLOOR_ZC+1)-3.0*PFIELD_IN(JFLOOR_ZC)+PFIELD_IN(JFLOOR_ZC-1)/)
      ELSE
        ZVECTF=(/PFIELD_IN(JFLOOR_ZC-1),PFIELD_IN(JFLOOR_ZC),PFIELD_IN(JFLOOR_ZC+1),PFIELD_IN(JFLOOR_ZC+2)/)
      ENDIF
      ! CUBIC INTERPOLATION
      ZVECTF=MATMUL(ZMATCUBIC,ZVECTF)
      PFIELD_OUT(JGRID)=0.5*(ZVECTF(1)+ZVECTF(2)*ZDZC+ZVECTF(3)*ZDZC*ZDZC+ZVECTF(4)*ZDZC*ZDZC*ZDZC)
    ENDDO
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:INTERPCUBIC1D',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE INTERPCUBIC1D
  !-------------------------------------------------------------
  SUBROUTINE INTERPCUBIC1DAD(PDCOORD,PFIELD_IN,PFIELD_OUT)
    !
    !     *INTERPCUBIC1D*
    !
    !     PURPOSE.
    !     --------
    !     Interpolation based on cubic convolution. Adjoint.
    !
    !     INTERFACE.
    !     ----------
    !
    !     METHOD.
    !     -------
    !     Keys R.G., IEEE 1981
    !
    !     EXTERNALS.
    !     ----------
    !
    !     AUTHORS.
    !     --------
    !     Y. Michel - Meteo-France, 2013 (WRF), 2014 (ARPEGE/IFS).
    !
    !     MODIFICATIONS.
    !     --------------
    !
    !-------------------------------------------------------------------------------

    IMPLICIT NONE

    REAL(KIND=JPRB),    INTENT(IN)    :: PDCOORD(:)      ! INTERPOLATING POINTS (COORDINATE)
    REAL(KIND=JPRB),    INTENT(IN)    :: PFIELD_IN(:)    ! ARRAY TO BE INTERPOLATED
    REAL(KIND=JPRB),    INTENT(INOUT) :: PFIELD_OUT(:)   ! INTERPOLATED ARRAY
  
    INTEGER(KIND=JPIM) :: JGRID,JFLOOR_ZC,JNGRID_IN,JNGRID_OUT
    REAL(KIND=JPRB)    :: ZC,ZDZC
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE
    REAL(KIND=JPRB), PARAMETER :: ZTOL = 1.0E-9
    REAL(KIND=JPRB), DIMENSION(1:4)               :: ZVECTF
    REAL(KIND=JPRB), DIMENSION(1:4,1:4)           :: ZMATCUBIC
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:INTERPCUBIC1DAD',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! [1.0] INITIALIZE
    !-------------------------------------------------------------------------
    ZMATCUBIC= RESHAPE((/0,2,0,0,-1,0,1,0,2,-5,4,-1,-1,3,-3,1/),(/4,4/))
    JNGRID_IN = SIZE(PFIELD_OUT,1)
    JNGRID_OUT = SIZE(PFIELD_IN,1)
    IF (SIZE(PDCOORD,1)/=JNGRID_OUT) CALL ABOR1("INTERPCUBIC1DAD:: BAD SHAPE OF ARG.")
    PFIELD_OUT(:)=0.0
    !-------------------------------------------------------------------------
    ! [2.0] INTERPOLATE - ADJOINT
    !-------------------------------------------------------------------------
    DO JGRID=JNGRID_OUT,1,-1
      ! NEW COORDINATE
      ZC = MAX(1.0+ZTOL,MIN(REAL(JNGRID_IN,JPRB)-ZTOL,1.0+REAL(JNGRID_IN-1,JPRB)*PDCOORD(JGRID)))
      JFLOOR_ZC = INT(FLOOR(ZC))
      ZDZC = ZC-FLOOR(ZC)
      ZVECTF(:)=0.5*PFIELD_IN(JGRID)*MATMUL(ZMATCUBIC,(/1.0_JPRB,ZDZC,ZDZC*ZDZC,ZDZC*ZDZC*ZDZC/))
      IF (JFLOOR_ZC<2) THEN
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)+3*ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)-3*ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC+2)=PFIELD_OUT(JFLOOR_ZC+2)+ZVECTF(4)+ZVECTF(1)
      ELSEIF (JFLOOR_ZC>=(JNGRID_IN-1)) THEN
        PFIELD_OUT(JFLOOR_ZC-1)=PFIELD_OUT(JFLOOR_ZC-1)+ZVECTF(1)+ZVECTF(4)
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)-3*ZVECTF(4)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)+3*ZVECTF(4)
      ELSE
        PFIELD_OUT(JFLOOR_ZC-1)=PFIELD_OUT(JFLOOR_ZC-1)+ZVECTF(1)
        PFIELD_OUT(JFLOOR_ZC)=PFIELD_OUT(JFLOOR_ZC)+ZVECTF(2)
        PFIELD_OUT(JFLOOR_ZC+1)=PFIELD_OUT(JFLOOR_ZC+1)+ZVECTF(3)
        PFIELD_OUT(JFLOOR_ZC+2)=PFIELD_OUT(JFLOOR_ZC+2)+ZVECTF(4)
      ENDIF
    ENDDO
    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:INTERPCUBIC1DAD',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
  END SUBROUTINE INTERPCUBIC1DAD
  !-------------------------------------------------------------
  SUBROUTINE TEST_RECF(KNORDER)
    !
    !    *TEST_RECF*
    !
    !     PURPOSE.
    !     --------
    !     TEST ROUTINE FOR RECURSIVE FILTERS AND DEFORMATION
    !
    !     METHOD.
    !     -------
    !
    !     EXTERNALS.
    !     ----------
    !
    !     AUTHORS.
    !     --------
    !     Y. MICHEL - 2009 (WRF), 2012 (ARPEGE/IFS)
    !
    !     MODIFICATIONS.
    !     --------------
    !     Y. Michel, Dec. 2014: Change arguments. Adjoint Tests.
    !-------------------------------------------------------------------------------



    IMPLICIT NONE

    INTEGER(KIND=JPIM), INTENT(IN)  :: KNORDER          ! ORDER OF THE RECURSIVE FILTER

    INTEGER(KIND=JPIM) :: JI,JJ,JC
    INTEGER(KIND=JPIM) :: INOCTAVES, INPASSES
    INTEGER(KIND=JPIM) :: JNGRID, INSEED

    TYPE(randomNumberStream) :: YL_RanNumStream

    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD1D(:,:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZFIELD2D(:,:,:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZALPHA(:), ZMATG(:,:), ZRFIELD2D(:)
    REAL(KIND=JPRB), ALLOCATABLE :: ZDCOORD(:), ZFIELDO1(:), ZFIELDO2(:)

    REAL(KIND=JPRB)    :: ZSCALE, ZGAMMA
    REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "setran.intfb.h"

    !-------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:TEST_RECF',0,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------
    ! 1.0 Initialize
    !-------------------------------------------------------------------------
    INSEED=1
    JNGRID=100
    ZSCALE=5.0_JPRB
    ALLOCATE(ZFIELD1D(1:JNGRID,1:6))
    ALLOCATE(ZFIELD2D(1:JNGRID,1:JNGRID,1:4))
    ALLOCATE(ZALPHA(1:KNORDER))
    ALLOCATE(ZMATG(1:KNORDER,1:KNORDER))
    !-------------------------------------------------------------------------
    ! 2.0 TEST 1D VERSION
    !-------------------------------------------------------------------------
    CALL CALCRECFALPHA(ZSCALE,ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "TEST_RECF:: SCALE=",ZSCALE," ALPHA=",(ZALPHA(JC),JC=1,KNORDER)
    WRITE(NULOUT,*) "TEST_RECF:: ZMATG="
    DO JI=1,KNORDER
      WRITE(NULOUT,*) (ZMATG(JI,JC),JC=1,KNORDER)
    ENDDO
    ZFIELD1D(:,:)=0.0_JPRB
    ZFIELD1D(1,1)=1.0_JPRB
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    ZFIELD1D(:,1)=0.0_JPRB
    ZFIELD1D(JNGRID/2,1)=1.0_JPRB
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,3),ZALPHA(:),ZMATG(:,:))
    ZFIELD1D(:,1)=0.0_JPRB
    ZFIELD1D(JNGRID,1)=1.0_JPRB
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D RECURSIVE FILTER"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD1D(JI,2),ZFIELD1D(JI,3),ZFIELD1D(JI,4)
    ENDDO
    ZFIELD1D(:,:)=0.0_JPRB
    ZFIELD1D(1,1)=1.0_JPRB
    CALL APPLYRECF1D_AD(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    ZFIELD1D(:,1)=0.0_JPRB
    ZFIELD1D(JNGRID/2,1)=1.0_JPRB
    CALL APPLYRECF1D_AD(ZFIELD1D(:,1),ZFIELD1D(:,3),ZALPHA(:),ZMATG(:,:))
    ZFIELD1D(:,1)=0.0_JPRB
    ZFIELD1D(JNGRID,1)=1.0_JPRB
    CALL APPLYRECF1D_AD(ZFIELD1D(:,1),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D RECURSIVE FILTER (AD)"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD1D(JI,2),ZFIELD1D(JI,3),ZFIELD1D(JI,4)
    ENDDO
    ! TEST FOR ANALYTICAL AMPLITUDE
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZMATG)
    DO JC=1,5
      ZSCALE=2.0*JC
      DO JI=1,4
        ALLOCATE(ZALPHA(1:JI))
        ALLOCATE(ZMATG(1:JI,1:JI))
        CALL CALCRECFALPHA(ZSCALE,ZALPHA(:),ZMATG(:,:))
        CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
        WRITE(NULOUT,*) 'AMPLITUDE AT ORDER ',JI,' IS ',ZFIELD1D((JNGRID/2),2), &
          & ' ANALYTICAL IS ',1.0/(SQRT(2.0*RPI)*ZSCALE)
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZMATG)
      ENDDO
    ENDDO
    ! REVERT BACK
    ZSCALE=5.0_JPRB
    ALLOCATE(ZALPHA(1:KNORDER))
    ALLOCATE(ZMATG(1:KNORDER,1:KNORDER))
    CALL CALCRECFALPHA(ZSCALE,ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "TEST_RECF:: SCALE=",ZSCALE," ALPHA=",(ZALPHA(JC),JC=1,KNORDER)
    ! DEFORMATION
    ZFIELD1D(:,:)=0.0_JPRB
    ZFIELD1D(JNGRID/2,1)=1.0_JPRB
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    ALLOCATE(ZDCOORD(1:(JNGRID/2)))
    ALLOCATE(ZFIELDO1(1:(JNGRID/2)))
    ALLOCATE(ZFIELDO2(1:(JNGRID/2)))
    DO JI=1,(JNGRID/2)
      ZDCOORD(JI)=REAL(JI-1,JPRB)/REAL(JNGRID/2-1,JPRB)
    ENDDO
    CALL INTERPCUBIC1D(ZDCOORD,ZFIELD1D(:,2),ZFIELDO1(:))
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D DEFORMED RECURSIVE FILTER"
    DO JI=1,(JNGRID/2)
      WRITE(NULOUT,*) ZFIELDO1(JI)
    ENDDO
    ! ADJOINT TEST
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    CALL APPLYRECF1D_AD(ZFIELD1D(:,3),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYRECF1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    INPASSES=5
    CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(INPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
    DO JI=1,INPASSES
      CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
      ZFIELD1D(:,1)=ZFIELD1D(:,2)
    ENDDO
    DO JI=1,INPASSES
      CALL APPLYRECF1D_AD(ZFIELD1D(:,3),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
      ZFIELD1D(:,3)=ZFIELD1D(:,4)
    ENDDO
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - INPASSES - APPLYRECF1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    ! SELF ADJOINT TEST
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    CALL APPLYRECF1D(ZFIELD1D(:,3),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF SELF ADJOINT TEST - APPLYRECF1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    INPASSES=5
    CALL CALCRECFALPHA(ZSCALE/SQRT(REAL(INPASSES,JPRB)),ZALPHA(:),ZMATG(:,:))
    DO JI=1,INPASSES
      CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
      ZFIELD1D(:,1)=ZFIELD1D(:,2)
    ENDDO
    DO JI=1,INPASSES
      CALL APPLYRECF1D(ZFIELD1D(:,3),ZFIELD1D(:,4),ZALPHA(:),ZMATG(:,:))
      ZFIELD1D(:,3)=ZFIELD1D(:,4)
    ENDDO
    WRITE(NULOUT,*) "RESULT OF SELF ADJOINT TEST - INPASSES - APPLYRECF1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    ! ADJOINT TEST FOR DEFORMATION
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL APPLYRECF1D(ZFIELD1D(:,1),ZFIELD1D(:,2),ZALPHA(:),ZMATG(:,:))
    CALL INTERPCUBIC1D(ZDCOORD,ZFIELD1D(:,2),ZFIELDO1(:))
    CALL GAUSSIAN_DISTRIBUTION(ZFIELDO2(:),YL_RanNumStream)
    CALL INTERPCUBIC1DAD(ZDCOORD,ZFIELDO2(:),ZFIELD1D(:,5))
    CALL APPLYRECF1D_AD(ZFIELD1D(:,5),ZFIELD1D(:,6),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYRECF1D/INTERPCUBIC1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELDO1(:),ZFIELDO2(:))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,6))
    DEALLOCATE(ZFIELDO1)
    DEALLOCATE(ZFIELDO2)
    DEALLOCATE(ZDCOORD)
    !-------------------------------------------------------------------------
    ! 3.0 TEST 1D HYPERGAUSSIAN VERSION
    !-------------------------------------------------------------------------
    ZFIELD1D(:,:)=0.0_JPRB
    ZFIELD1D(JNGRID/2,:)=1.0_JPRB
    ZGAMMA=1.5_JPRB
    WRITE(NULOUT,*) "TEST_RECF:: SCALE=",ZSCALE," GAMMA=",ZGAMMA
    INOCTAVES=1
    INPASSES=1
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLY_HPGAUSS1D_AD(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,3),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 1D HYPERGAUSSIAN/AD"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD1D(JI,2), ZFIELD1D(JI,3)
    ENDDO
    ! ADJOINT TEST
    INPASSES=1
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLY_HPGAUSS1D_AD(ZSCALE,ZGAMMA,ZFIELD1D(:,3),ZFIELD1D(:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYHPGAUSS1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    INPASSES=5
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLY_HPGAUSS1D_AD(ZSCALE,ZGAMMA,ZFIELD1D(:,3),ZFIELD1D(:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYHPGAUSS1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    ! SELF-ADJOINT TEST
    INPASSES=1
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,3),ZFIELD1D(:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF SELF ADJOINT TEST - APPLYHPGAUSS1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    INPASSES=5
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,1),YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZFIELD1D(:,3),YL_RanNumStream)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,1),ZFIELD1D(:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLYHPGAUSS1D(ZSCALE,ZGAMMA,ZFIELD1D(:,3),ZFIELD1D(:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF SELF ADJOINT TEST - APPLYHPGAUSS1D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(ZFIELD1D(:,2),ZFIELD1D(:,3))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(ZFIELD1D(:,1),ZFIELD1D(:,4))
    !-------------------------------------------------------------------------
    ! 4.0 TEST 2D VERSION
    !-------------------------------------------------------------------------
    ZFIELD2D(:,:,:)=0.0_JPRB
    ZFIELD2D(JNGRID/2,JNGRID/2,:)=1.0_JPRB
    CALL APPLYRECF2D(ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D RECURSIVE FILTER, CUT X / CUT Y"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2,2), ZFIELD2D(JNGRID/2,JI,2)
    ENDDO
    CALL APPLYRECF2D_AD(ZFIELD2D(:,:,1),ZFIELD2D(:,:,3),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D RECURSIVE FILTER ADJOINT, CUT X / CUT Y"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2,3), ZFIELD2D(JNGRID/2,JI,3)
    ENDDO
    ! TEST FOR ANALYTICAL AMPLITUDE
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZMATG)
    DO JC=1,5
      ZSCALE=2.0*JC
      DO JI=1,4
        ALLOCATE(ZALPHA(1:JI))
        ALLOCATE(ZMATG(1:JI,1:JI))
        CALL CALCRECFALPHA(ZSCALE,ZALPHA(:),ZMATG(:,:))
        CALL APPLYRECF2D(ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),ZALPHA(:),ZMATG(:,:))
        WRITE(NULOUT,*) 'AMPLITUDE AT ORDER ',JI,' IS ',ZFIELD2D((JNGRID/2),(JNGRID/2),2), &
          & ' ANALYTICAL IS ',1.0/(2.0*RPI*ZSCALE**2)
        DEALLOCATE(ZALPHA)
        DEALLOCATE(ZMATG)
      ENDDO
    ENDDO
    ! REVERT BACK
    ZSCALE=5.0_JPRB
    ALLOCATE(ZALPHA(1:KNORDER))
    ALLOCATE(ZMATG(1:KNORDER,1:KNORDER))
    CALL CALCRECFALPHA(ZSCALE,ZALPHA(:),ZMATG(:,:))
    ! ADJOINT TEST
    CALL SETRAN(INSEED,YL_RanNumStream)
    ALLOCATE(ZRFIELD2D(1:(JNGRID*JNGRID)))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYRECF2D(ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),ZALPHA(:),ZMATG(:,:))
    CALL APPLYRECF2D_AD(ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYRECF2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    ! SELF-ADJOINT TEST
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYRECF2D(ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),ZALPHA(:),ZMATG(:,:))
    CALL APPLYRECF2D(ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),ZALPHA(:),ZMATG(:,:))
    WRITE(NULOUT,*) "RESULT OF SELF-ADJOINT TEST - APPLYRECF2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    !-------------------------------------------------------------------------
    ! 5.0 TEST 2D HYPERGAUSSIAN VERSION
    !-------------------------------------------------------------------------
    ZFIELD2D(:,:,:)=0.0_JPRB
    ZFIELD2D(JNGRID/2,JNGRID/2,:)=1.0_JPRB
    INPASSES=5
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D HYPERGAUSSIAN, CUT X / CUT Y"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2,2), ZFIELD2D(JNGRID/2,JI,2)
    ENDDO
    CALL APPLY_HPGAUSS2D_AD(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,3),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ONE PASS OF 2D HYPERGAUSSIAN ADJOINT, CUT X / CUT Y"
    DO JI=1,JNGRID
      WRITE(NULOUT,*) ZFIELD2D(JI,JNGRID/2,3), ZFIELD2D(JNGRID/2,JI,3)
    ENDDO
    ! ADJOINT TEST
    INPASSES=1
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLY_HPGAUSS2D_AD(ZSCALE,ZGAMMA,ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYHPGAUSS2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    INPASSES=5
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLY_HPGAUSS2D_AD(ZSCALE,ZGAMMA,ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF ADJOINT TEST - APPLYHPGAUSS2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    ! SELF-ADJOINT TEST
    INPASSES=1
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF SELF-ADJOINT TEST - APPLYHPGAUSS2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    INPASSES=5
    CALL SETRAN(INSEED,YL_RanNumStream)
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,1)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL GAUSSIAN_DISTRIBUTION(ZRFIELD2D(:),YL_RanNumStream)
    ZFIELD2D(:,:,3)=RESHAPE(ZRFIELD2D(:),(/JNGRID,JNGRID/))
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,1),ZFIELD2D(:,:,2),KNORDER,INPASSES,INOCTAVES)
    CALL APPLYHPGAUSS2D(ZSCALE,ZGAMMA,ZFIELD2D(:,:,3),ZFIELD2D(:,:,4),KNORDER,INPASSES,INOCTAVES)
    WRITE(NULOUT,*) "RESULT OF SELF-ADJOINT TEST - APPLYHPGAUSS2D"
    WRITE(NULOUT,*) "PS1=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,2),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,3),(/JNGRID*JNGRID/)))
    WRITE(NULOUT,*) "PS2=",DOT_PRODUCT(RESHAPE(ZFIELD2D(:,:,1),(/JNGRID*JNGRID/)),&
      & RESHAPE(ZFIELD2D(:,:,4),(/JNGRID*JNGRID/)))
    !-------------------------------------------------------------------------------
    DEALLOCATE(ZFIELD1D)
    DEALLOCATE(ZFIELD2D)
    DEALLOCATE(ZALPHA)
    DEALLOCATE(ZMATG)
    DEALLOCATE(ZRFIELD2D)
    !-------------------------------------------------------------------------------
    IF (LHOOK) CALL DR_HOOK('RECURSIVE_FILTER_MOD:TEST_RECF',1,ZHOOK_HANDLE)
    !-------------------------------------------------------------------------------
  END SUBROUTINE TEST_RECF
!-------------------------------------------------------------
END MODULE RECURSIVE_FILTER_MOD
