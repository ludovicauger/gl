      SUBROUTINE CVAR2AD

!     CVAR2AD : Transformation of model fields, adjoint

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background, adjoint

!     Externals: CVARU3AD CVARU2AD MLTEPSAD BALVERTIAD BALSTATAD TRJDIFSA
!     ----------

!     Author.     W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1 ,cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2AD and MLTEPSAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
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

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3AD(LLTOUCHQ)

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

      IF (.NOT.LSTABAL) THEN
!         P to (T,ps) transform
        CALL CVARU2AD

!         Weigh Gravity/Rossby components by EPSBAL in (T,ps) space
        IF (LMVCHV) CALL MLTEPSAD

      ELSE

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
        CALL BALVERTIAD(ZZP)
        CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &               BFACT1,BFACT2)
      ENDIF

!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

      IF (LSUBFG) CALL TRJDIFSA

      RETURN
      END SUBROUTINE CVAR2AD
