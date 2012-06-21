      SUBROUTINE CVAR2

!     CVAR2 : Transformation of model fields

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals: TRJDIFS CVARU2 MLTEPS BALSTAT BALVERTI CVARU3
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPS
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2 and MLTEPS
!        F. Bouttier   96-07-17   Clean comments
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM for LSTABAL option
!     ------------------------------------------------------------------

      USE YOMJG    , ONLY : LSUBFG   ,LMVCHV   ,LSTABAL  ,LJBENER  ,
     &                      RAMENER  ,BFACT1   ,BFACT2   ,BFACT
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPQ
      USE YOMCT0   , ONLY : LELAM
      USE YEMLAP   , ONLY : NESM0
      USE YOMLAP   , ONLY : NASM0
      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2
      USE YOMCVA   , ONLY : NVADIM
      USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFROT   ,SKFMAT
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YOM_DISTRIBUTED_VECTORS
      USE YOM_LCZTOIFS

      IMPLICIT LOGICAL(L)
      REAL ZZP(NFLSUR,NSPEC2)
      TYPE (distributed_vector) :: ZVAZX, ZCHI
      REAL, ALLOCATABLE         :: ZWORK1(:),ZWORK2(:)
!     ------------------------------------------------------------------
!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

      IF (LSUBFG) CALL TRJDIFS

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

      IF (.NOT.(LJBENER.OR.(RAMENER.GE.0))) THEN
        IF (.NOT.LSTABAL) THEN
!         P to (T,ps) transform
          CALL CVARU2

!         Weigh Gravity/Rossby components by EPSBAL in (T,ps) space
          IF (LMVCHV) CALL MLTEPS

        ELSE

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
          IF (LELAM) THEN
            CALL EBALSTAT(NFLEVL,NSMAX,NESM0,NSPEC2,SPVOR,SPDIV,SPQ,
     &                    ZZP,BFACT)
            CALL EBALVERTI(ZZP)
          ELSE
            CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &                 BFACT1,BFACT2)
            CALL BALVERTI(ZZP)
          ENDIF
        ENDIF
      ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3(LLTOUCHQ)

!     4.    Simplified Kalman Filter
!           ------------------------

      IF (LSKF) THEN
        CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
        CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
        ALLOCATE (ZWORK1(NSKFVECS))
        ALLOCATE (ZWORK2(NSKFVECS))

        CALL CAININ (ZCHI)
        CALL LCZTOIFS (2,ZCHI,ZVAZX)

!*     Apply the rotation matrix

        DO JJ=1,NSKFVECS
          ZPS = DOT_PRODUCT (ZVAZX,SKFROT(JJ))
          ISTART = MAX(JJ, ZVAZX%local_start)
          IEND   = ZVAZX%local_end
          ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)
     &                              -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

!*     Apply the square root inverse covariance matrix

        ISTART = ZCHI%local_start
        IEND   = MIN(NSKFVECS, ZCHI%local_end)
        ZCHI%local(ISTART:IEND) = 0.

        ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
        IEND   = ZVAZX%local_end
        ZCHI%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)

        ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)

        DO JI=1,NSKFVECS
          DO JJ=JI,NSKFVECS
            ZWORK2(JI:JI) = DVSECTION (SKFMAT(JJ),JI,JI)
            IF (JI.GE.ZCHI%local_start .AND. JI.LE.ZCHI%local_end)
     &        ZCHI%local(JI) = ZCHI%local(JI) + ZWORK2(JI)*ZWORK1(JJ)
          ENDDO
        ENDDO

        ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
        IEND   = ZVAZX%local_end
        DO JJ=1,NSKFVECS
          ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)
     &                     +SKFMAT(JJ)%local(ISTART:IEND)*ZWORK1(JJ)
        ENDDO

!*     Apply the inverse of the rotation matrix

        DO JJ=NSKFVECS,1,-1
          ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
          ISTART = MAX(JJ, ZVAZX%local_start)
          IEND   = ZVAZX%local_end
          ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)
     &                             -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

        CALL LCZTOIFS (1,ZCHI,ZVAZX)
        CALL CAIN (ZVAZX)

        CALL DEALLOCATE_VECTOR (ZVAZX)
        CALL DEALLOCATE_VECTOR (ZCHI)
        DEALLOCATE (ZWORK1)
        DEALLOCATE (ZWORK2)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVAR2
