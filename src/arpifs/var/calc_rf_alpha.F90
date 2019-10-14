SUBROUTINE CALC_RF_ALPHA(PSIGMA,PALPHA,PMATG)
  !
  !**** *CALC_RF_ALPHA*
  !
  !     PURPOSE.
  !     --------
  !     Calculate coefficients for homogeneous high order recursive filters
  !
  !     INTERFACE.
  !     ----------
  !       CALL CALC_RF_ALPHA(RF_LENGTHSCALE,PALPHA,PMATG)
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
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMCST   , ONLY : RPI
  USE YOMLUN   , ONLY : NULOUT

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
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('CALC_RF_ALPHA',0,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
  ! 1.0 ORDER OF THE RECURSIVE FILTER AND ALLOCATE
  !-------------------------------------------------------------------------
  INORDER = SIZE(PALPHA) 
  IF (INORDER<1) CALL ABOR1('CALC_RF_ALPHA:: ORDER DIMENSION PROBLEM')
  IF (SIZE(PMATG,1)/=INORDER) CALL ABOR1('CALC_RF_ALPHA:: MATG 1ST DIMENSION PROBLEM')
  IF (SIZE(PMATG,2)/=INORDER) CALL ABOR1('CALC_RF_ALPHA:: MATG 2ND DIMENSION PROBLEM')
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
  IF (INFO_LAPACK/=0) CALL ABOR1 ('CALC_RF_ALPHA:: FAILURE OF DPOTRF')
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
  !-------------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('CALC_RF_ALPHA',1,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
END SUBROUTINE CALC_RF_ALPHA

