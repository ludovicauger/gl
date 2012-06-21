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
!     ------------------------------------------------------------------

      USE YOMJG    , ONLY : LSUBFG   ,LMVCHV   ,LSTABAL  ,BFACT1   ,
     &            BFACT2
      USE YOMSP    , ONLY : SPVOR    ,SPDIV
      USE YOMLAP   , ONLY : NASM0
      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2
      USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT
      USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFPRJ   ,SKFMAT

      IMPLICIT LOGICAL(L)
      REAL ZZP(NFLSUR,NSPEC2)
      REAL, ALLOCATABLE :: ZPROJC(:),ZUPROJ(:),ZVAZX(:)
!     ------------------------------------------------------------------
!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

      IF (LSUBFG) CALL TRJDIFS

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

      IF (.NOT.LSTABAL) THEN
!         P to (T,ps) transform
        CALL CVARU2

!         Weigh Gravity/Rossby components by EPSBAL in (T,ps) space
        IF (LMVCHV) CALL MLTEPS

      ELSE

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
        CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &               BFACT1,BFACT2)
        CALL BALVERTI(ZZP)
      ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3(LLTOUCHQ)

!     4.    Simplified Kalman Filter
!           ------------------------

      IF (LSKF) THEN
        ALLOCATE(ZVAZX(NVADIM))
        ALLOCATE(ZPROJC(NSKFVECS))
        ALLOCATE(ZUPROJ(NSKFVECS))

!*     Project onto the unstable subspace

        CALL CAININ (NVADIM,ZVAZX)
        ZVAZX(:) = ZVAZX(:)*SCALPSQRT(:)

        DO JVEC=1,NSKFVECS
          ZPROJC(JVEC) = DOT_PRODUCT(SKFPRJ(:,JVEC),ZVAZX(:))
        ENDDO

!*      Calculate the correction

        I=0
        ZUPROJ(:) = 0.
        DO JJ=1,NSKFVECS
          DO JI=1,JJ
            I=I+1
            ZUPROJ(JI) = ZUPROJ(JI) + SKFMAT(I)*ZPROJC(JJ)
          ENDDO
        ENDDO

        ZUPROJ(:) = ZUPROJ(:) - ZPROJC(:)

!*      Project back

        DO JVEC=1,NSKFVECS
          ZVAZX(:) = ZVAZX(:) + ZUPROJ(JVEC)*SKFPRJ(:,JVEC)
        ENDDO

        WHERE (SCALPSQRT(:).NE.0.)
        ZVAZX(:) = ZVAZX(:)/SCALPSQRT(:)
      ELSEWHERE
        ZVAZX(:) = 0.
        ENDWHERE

        CALL CAIN (NVADIM,ZVAZX)

        DEALLOCATE (ZVAZX)
        DEALLOCATE (ZPROJC)
        DEALLOCATE (ZUPROJ)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CVAR2
