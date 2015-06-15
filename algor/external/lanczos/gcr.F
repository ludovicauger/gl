      SUBROUTINE GCR(YDFIELDS,YDMTRAJ, R, U, NEQ, INNER )
!AUTOPROMOTE
!O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
      USE FIELDS_MOD , ONLY : FIELDS
      USE MTRAJ_MOD  , ONLY : MTRAJ
      USE PARKIND1, ONLY : JPRD, JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      USE CONTROL_VECTORS
!
!**** *GCR*   - Routine to determine inverse of operator
!
!
!     Purpose.
!     --------
!        Given vector r, the vector u so that OPM(u)=r is approximated
!        using the conjugate residual method.
!
!**   Interface.
!     ----------
!        ??????
!
!        Explicit arguments :
!        --------------------
!        None
!
!        Implicit arguments :
!        --------------------
!        None
!
!     Method.
!     -------
!        See documentation
!
!     Externals.
!     ----------
!     None
!
!     Reference.
!     ----------
!        See documentation
!
!
!     Author.
!     -------
!        Martin van Gijzen *Utrecht University*
!
!     Modifications.
!     --------------
!        Original : 95-10-5
!     F. Vana  05-Mar-2015  Support for single precision
!
!**********************************************************************
!
      IMPLICIT NONE
!
      TYPE(FIELDS), INTENT(INOUT) :: YDFIELDS
      TYPE(MTRAJ), INTENT(INOUT) :: YDMTRAJ
      REAL(KIND=JPRB),EXTERNAL :: DDOT, DNRM2, SDOT, SNRM2
      INTEGER(KIND=JPIM) :: NEQ
      INTEGER(KIND=JPIM) :: INNER
      REAL(KIND=JPRB) :: R(NEQ)
      REAL(KIND=JPRB) :: U(NEQ)
      REAL(KIND=JPRB) :: P(NEQ), Q(NEQ), CK(NEQ), UK(NEQ)
!
      INTEGER(KIND=JPIM) :: ITS, I
      REAL(KIND=JPRB) :: ALPHA, BETA, CT
      LOGICAL :: LLDOUBLE
!
!...     blas routines

      TYPE (CONTROL_VECTOR) :: ZVAZY,ZVAZH
!
!...
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('GCR',0,ZHOOK_HANDLE)
      LLDOUBLE = (JPRB == JPRD)

      DO I = 1, NEQ
        U(I) = 0.
      ENDDO
!
      DO ITS = 1, INNER
!
!...        Preconditioning can be performed here: take
!...                 q = ( I-BuuH )P( I-uuHB )r
!...        with P some approximation for the inverse of ( A - evB )
!
        IF (LLDOUBLE) THEN
          CALL DCOPY( NEQ, R, 1, Q, 1 )
        ELSE
          CALL SCOPY( NEQ, R, 1, Q, 1 )
        ENDIF

        CALL ALLOCATE_CTLVEC(ZVAZY)
        CALL ALLOCATE_CTLVEC(ZVAZH)

        ZVAZY = Q(:)
        CALL OPM(YDFIELDS,YDMTRAJ,ZVAZY,ZVAZH)
        CALL ALLGATHER_CTLVEC_LANCZOS(ZVAZH,NEQ,P(:))

        CALL DEALLOCATE_CTLVEC(ZVAZY)
        CALL DEALLOCATE_CTLVEC(ZVAZH)

          IF ( ITS .GT. 1 ) THEN
            IF (LLDOUBLE) THEN 
              ALPHA = DDOT( NEQ, CK, 1, P, 1 )
              CALL DAXPY( NEQ, -ALPHA, CK, 1, P, 1 )
              CALL DAXPY( NEQ, -ALPHA, UK, 1, Q, 1 )
            ELSE
              ALPHA = SDOT( NEQ, CK, 1, P, 1 )
              CALL SAXPY( NEQ, -ALPHA, CK, 1, P, 1 )
              CALL SAXPY( NEQ, -ALPHA, UK, 1, Q, 1 )
            ENDIF
          END IF
!
        IF (LLDOUBLE) THEN
          BETA = DNRM2( NEQ, P, 1 )
        ELSE
          BETA = SNRM2( NEQ, P, 1 )
        ENDIF
!
        IF ( BETA .LE. 0.0_JPRB ) THEN
          BETA = 0.
        ELSE
          BETA = 1. / BETA
        END IF
!
        IF (LLDOUBLE) THEN
          CALL DSCAL( NEQ, BETA, P, 1 )
          CALL DSCAL( NEQ, BETA, Q, 1 )
!
          CALL DCOPY( NEQ, P, 1, CK, 1 )
          CALL DCOPY( NEQ, Q, 1, UK, 1 )
!
          BETA = DDOT( NEQ, R, 1, P, 1 )
          CALL DAXPY( NEQ,  BETA, Q, 1, U, 1 )
          CALL DAXPY( NEQ, -BETA, P, 1, R, 1 )
        ELSE
          CALL SSCAL( NEQ, BETA, P, 1 )
          CALL SSCAL( NEQ, BETA, Q, 1 )
!
          CALL SCOPY( NEQ, P, 1, CK, 1 )
          CALL SCOPY( NEQ, Q, 1, UK, 1 )
!
          BETA = SDOT( NEQ, R, 1, P, 1 )
          CALL SAXPY( NEQ,  BETA, Q, 1, U, 1 )
          CALL SAXPY( NEQ, -BETA, P, 1, R, 1 )
        ENDIF
!
      ENDDO
!
      IF (LHOOK) CALL DR_HOOK('GCR',1,ZHOOK_HANDLE)
      ENDSUBROUTINE GCR
