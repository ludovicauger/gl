      SUBROUTINE CVAR2INAD

!     CVAR2INAD : Transformation of model fields, inverse adjoint

!     Purpose: Transform from Jb-normalized departures w.r.t. background
!     --------           to model variables

!     Externals: ADDFGSA MLTEPSINAD CVARU2IAD BALVERTAD BALSTATAD CVARU3IAD
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  21:02:92 - Use of eigenvectors of vertical correlations
!        Bill Heckley  15:06:92 - Remove the 2 delta eta wave in the T feled
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        F. Bouttier   94-10-07   LLTOUCHQ switch = if humidity is changed
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPSINAD
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne.1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2IAD and MLTEPSINAD
!        F. Bouttier   96-07-17   Clean comments
!        John Derber   96-07-17   No call to MLTEPS if LSTABAL
!        John Derber   96-08-27   No call to CVARU2I if LSTABAL
!        F. Bouttier   96-12-13   Change STABAL scalar product
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!     ------------------------------------------------------------------

      USE YOMJG    , ONLY : LSUBFG   ,LMVCHV   ,LSTABAL  ,BFACT1   ,
     &            BFACT2
      USE YOMSP    , ONLY : SPVOR    ,SPDIV
      USE YOMLAP   , ONLY : NASM0
      USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NSPEC2
      USE YOMCVA   , ONLY : NVADIM   ,SCALPSQRT
      USE YOMSKF   , ONLY : LSKF     ,NSKFVECS ,SKFPRJ   ,SKFMAT
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)
      REAL ZZP(NFLSUR,NSPEC2)
      REAL, ALLOCATABLE :: ZPROJC(:),ZUPROJ(:),ZVAZX(:)
!     ------------------------------------------------------------------

!     1.    Convert X into X+Xb : add first-guess
!           -------------------------------------

      IF (LSUBFG) CALL ADDFGSA

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

      IF (.NOT.LSTABAL) THEN

!         2.2  P to (T,ps) transform

        CALL CVARU2IAD

!         2.1 Weight gravity and Rossby components by EPSBAL in (T,ps) space

        IF (LMVCHV) CALL MLTEPSINAD

      ELSE

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
        CALL BALVERTAD(ZZP)
        CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &                 BFACT1,BFACT2)
      ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3IAD(LLTOUCHQ)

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

!*      Calculate the correction (back substitution)

        ZUPROJ(:) = ZPROJC(:)

        INFO=0
        CALL F07UEF ('U','N','N',NSKFVECS,1,SKFMAT(:),ZUPROJ(:),
     &               NSKFVECS,INFO)

        IF (INFO.NE.0) THEN
          WRITE (NULOUT,*) 'Error: Backsubstitution failed in CVAR2IN'
          CALL ABOR1 ('Backsubstitution failed in CVAR2IN')
        ENDIF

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

      RETURN
      END SUBROUTINE CVAR2INAD
