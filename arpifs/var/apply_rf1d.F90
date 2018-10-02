SUBROUTINE APPLY_RF1D(PFIELDIN,PFIELDOUT,PALPHA,PMATG)
  !
  !     *APPLY_RF1D*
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
  USE PARKIND1 , ONLY : JPIM, JPRB
  USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
  USE YOMCST   , ONLY : RPI
  USE YOMLUN   , ONLY : NULOUT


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
  IF (LHOOK) CALL DR_HOOK('APPLY_RF1D',0,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
  ! [1.0] INITIALIZE
  !-------------------------------------------------------------------------
  INGRID=SIZE(PFIELDIN)
  INORDER=SIZE(PALPHA)
  IF (SIZE(PMATG,1)/=INORDER .OR. SIZE(PMATG,2)/=INORDER) THEN
     CALL ABOR1('APPLY_RF1D: MATG DIMENSION PB')
  ELSEIF (SIZE(PFIELDOUT)/=INGRID) THEN
     CALL ABOR1('APPLY_RF1D: GRID DIMENSION PB')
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
  IF (INFO_LAPACK/=0) CALL ABOR1 ('APPLY_RF1D:: FAILURE OF DGESV')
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
  IF (LHOOK) CALL DR_HOOK('APPLY_RF1D',1,ZHOOK_HANDLE)
  !-------------------------------------------------------------------------
END SUBROUTINE APPLY_RF1D
