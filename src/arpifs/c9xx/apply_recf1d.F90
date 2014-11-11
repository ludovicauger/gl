SUBROUTINE APPLY_RECF1D(PALPHA,PFIELD,KNGRID,KNORDER)

!**** *APPLY_RECF1D*

!     PURPOSE.
!     --------


!     INTERFACE.
!     ----------


!     METHOD.
!     -------
!     from Purser, Wu, Parrish and Roberts MWR 2002 Part I
!      and Michel and Auligné MWR 2010

!     EXTERNALS.
!     ----------


!     AUTHORS.
!     --------
!     Y. MICHEL - 2009 (WRF), 2012 (ARPEGE/IFS)

!     MODIFICATIONS.
!     --------------
!
!-------------------------------------------------------------------------------

  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  IMPLICIT NONE

  REAL(KIND=JPRB),     INTENT(IN)    :: PALPHA(:)       ! PALPHA COEFFICIENTS FOR RF.
  REAL(KIND=JPRB),     INTENT(INOUT) :: PFIELD(:)       ! ARRAY TO BE FILTERED.
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNGRID          ! SIZE OF THE GRID
  INTEGER(KIND=JPIM) , INTENT(IN)    :: KNORDER         ! ORDER OF THE RECURSIVE FILTER

  INTEGER(KIND=JPIM) :: I,J,JC                          ! LOOP COUNTER.
  INTEGER(KIND=JPIM) :: INFO_LAPACK, IPIV

  REAL(KIND=JPRB)    :: ZBETA                           ! RF PARAMETER = 1-SUM(PALPHA)
  REAL(KIND=JPRB)    :: ZTMPSUM                         ! TEMPORARY SUM FOR THE HIGH ORDER RF
  REAL(KIND=JPRB)    :: P(1:KNGRID)                     ! INPUT PFIELD.
  REAL(KIND=JPRB)    :: Q(1:KNGRID)                     ! PFIELD AFTER LEFT-RIGHT PASS.
  REAL(KIND=JPRB)    :: S(1:KNGRID)                     ! PFIELD AFTER RIGHT-LEFT PASS.
  REAL(KIND=JPRB)    :: ZMATL(1:KNORDER,1:KNORDER)      ! L MATRIX FOR CONDITIONS
  REAL(KIND=JPRB)    :: ZMATINVL(1:KNORDER,1:KNORDER)   ! INVERSE OF L MATRIX FOR CONDITIONS
  REAL(KIND=JPRB)    :: ZMATU(1:KNORDER,1:KNORDER)      ! U MATRIX FOR CONDITIONS
  REAL(KIND=JPRB)    :: ZMATG(1:KNORDER,1:KNORDER)      ! G MATRIX FOR CONDITIONS = L'-U'L^{-1}U
  REAL(KIND=JPRB)    :: ZAP(1:(KNORDER/2*(KNORDER+1)))  ! CONDENSED L MATRIC FOR LAPACK
  REAL(KIND=JPRB)    :: ZBETA_Q(1:KNORDER)              ! ZBETA*S(LAST VALUES)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  IF (LHOOK) CALL DR_HOOK('APPLY_RECF1D',0,ZHOOK_HANDLE)

  !-------------------------------------------------------------------------
  ! [1.0] INITIALIZE
  !-------------------------------------------------------------------------
  P(1:KNGRID) = PFIELD(1:KNGRID)
  S(1:KNGRID) = 0.0
  Q(1:KNGRID) = 0.0 
  ZBETA = 1-SUM(PALPHA(1:KNORDER))
  !-------------------------------------------------------------------------
  ! [2.0] PERFORM RIGHT-MOVING FILTER
  !-------------------------------------------------------------------------
  DO I = 1,KNGRID
     ZTMPSUM=0.0
     DO J=1,MIN(I-1,KNORDER)
        ZTMPSUM=ZTMPSUM+PALPHA(J)*Q(I-J)
     ENDDO
     Q(I)=ZBETA*P(I)+ZTMPSUM
  ENDDO
  !-------------------------------------------------------------------------
  ! [3.0] DEFINE PROPER END CONDITIONS
  !-------------------------------------------------------------------------
  ! [3.1] DEFINE L
  ZMATL(:,:)=0.0
  DO I=1,KNORDER
     ZMATL(I,I)=1.0
     DO J=1,KNORDER-I
        ZMATL(I+J,I)=-PALPHA(J)
     ENDDO
  ENDDO
  ! [3.2] DEFINE U
  ZMATU(1:KNORDER,1:KNORDER)=0.0
  DO I=1,KNORDER
     DO J=0,KNORDER-I
        ZMATU(I,I+J)=-PALPHA(KNORDER-J)
     ENDDO
  ENDDO
  ! [3.3] COMPUTE INVL FROM LAPACK LOWER TRIANGULAR MATRIX, DOUBLE PRECISION DTPTRI
  JC=1
  DO J=1,KNORDER
     DO I=J,KNORDER
        ZAP(JC+I-J) = ZMATL(I,J)
     ENDDO
     JC = JC+KNORDER-J+1
  ENDDO
  CALL DTPTRI('L','N',KNORDER,ZAP,INFO_LAPACK)
  ZMATINVL(:,:)=0.0
  JC=1
  DO J=1,KNORDER
     DO I=J,KNORDER
        ZMATINVL(I,J)=ZAP(JC+I-J)
     ENDDO
     JC = JC+KNORDER-J+1
  ENDDO
  ! [3.4] COMPUTE G
  ZMATG=TRANSPOSE(ZMATL)-MATMUL(MATMUL(TRANSPOSE(ZMATU),ZMATINVL),ZMATU)
  ! [3.5] SOLVE G SN_CHAP = ZBETA * QN_CHAP FROM LAPACK DOUBLE PRECISION DGSEV
  DO I = 1,KNORDER
     ZBETA_Q(I)=ZBETA*Q(KNGRID-(KNORDER-I))
  ENDDO
  CALL DGESV(KNORDER,1,ZMATG,KNORDER,IPIV,ZBETA_Q,KNORDER,INFO_LAPACK)
  ! [3.6] COMPUTE CONDITIONS: SN_CHAP=INVG*QN_CHAP*ZBETA
  DO I = 1, KNORDER
     S(KNGRID-(KNORDER-I))=ZBETA_Q(I)
  ENDDO
  !-------------------------------------------------------------------------
  ! [4.0] PERFORM LEFT-MOVING FILTER:
  !-------------------------------------------------------------------------
  DO I = KNGRID-KNORDER,1, -1
     ZTMPSUM=0.0
     DO J=1,KNORDER
        ZTMPSUM=ZTMPSUM+PALPHA(J)*S(I+J)
     ENDDO
     S(I)=ZBETA*Q(I)+ZTMPSUM
  ENDDO
  PFIELD(1:KNGRID) = S(1:KNGRID)
  IF (LHOOK) CALL DR_HOOK('APPLY_RECF1D',1,ZHOOK_HANDLE)
END SUBROUTINE APPLY_RECF1D

