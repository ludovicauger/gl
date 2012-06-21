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
!        M. Siroka     98-06-16   LSTABAL & LELAM option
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
      REAL, ALLOCATABLE :: ZWORK1(:),ZWORK2(:)
!     ------------------------------------------------------------------

!     4.    Simplified Kalman Filter
!           ------------------------

      IF (LSKF) THEN
        CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
        CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
        ALLOCATE(ZWORK1(NSKFVECS))
        ALLOCATE(ZWORK2(NSKFVECS))

        CALL CAININ (ZVAZX)
        CALL LCZTOIFS (2,ZVAZX,ZCHI)

!*     Apply the inverse transpose of the rotation matrix

        DO JJ=1,NSKFVECS
          ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
          ISTART = MAX(JJ, ZCHI%local_start)
          IEND   = ZCHI%local_end
          ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)
     &                             -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

!*     Apply the square root inverse covariance matrix

        ISTART = MAX(NSKFVECS+1, ZVAZX%local_start)
        IEND   = ZVAZX%local_end
        ZVAZX%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)

        ZWORK1(:) = DVSECTION (ZCHI,1,NSKFVECS)
        DO JJ=1,NSKFVECS
          ZWORK2(:) = DVSECTION (SKFMAT(JJ),1,NSKFVECS)
          ZZ = DOT_PRODUCT (SKFMAT(JJ),ZCHI)
     &        -DOT_PRODUCT (ZWORK2(1:NSKFVECS),ZWORK1(1:NSKFVECS))
          IF (JJ.GE.ZVAZX%local_start .AND. JJ.LE.ZVAZX%local_end)
     &      ZVAZX%local(JJ) = ZZ
        ENDDO

        ZWORK1(1:NSKFVECS) = DVSECTION (ZCHI,1,NSKFVECS)
        DO JI=1,NSKFVECS
          DO JJ=JI,NSKFVECS
            ZWORK2(JI:JI) = DVSECTION (SKFMAT(JJ),JI,JI)
            IF (JJ.GE.ZVAZX%local_start .AND. JJ.LE.ZVAZX%local_end)
     &        ZVAZX%local(JJ) = ZVAZX%local(JJ) + ZWORK2(JI)*ZWORK1(JI)
          ENDDO
        ENDDO

!*     Apply the transpose of the rotation matrix

        DO JJ=NSKFVECS,1,-1
          ZPS =  DOT_PRODUCT (ZVAZX,SKFROT(JJ))
          ISTART = MAX(JJ, ZVAZX%local_start)
          IEND   = ZVAZX%local_end
          ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)
     &                              -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

        CALL LCZTOIFS (1,ZVAZX,ZCHI)
        CALL CAIN (ZCHI)

        CALL DEALLOCATE_VECTOR (ZVAZX)
        CALL DEALLOCATE_VECTOR (ZCHI)
        DEALLOCATE(ZWORK1)
        DEALLOCATE(ZWORK2)
      ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3AD(LLTOUCHQ)

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

      IF (.NOT.(LJBENER.OR.(RAMENER.GE.0))) THEN
        IF (.NOT.LSTABAL) THEN
!         P to (T,ps) transform
          CALL CVARU2AD

!         Weigh Gravity/Rossby components by EPSBAL in (T,ps) space
          IF (LMVCHV) CALL MLTEPSAD

        ELSE

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
          IF (LELAM) THEN
            CALL EBALVERTIAD(ZZP)
            CALL EBALSTATAD(NFLEVL,NSMAX,NESM0,NSPEC2,SPVOR,SPDIV,SPQ,
     &                      ZZP,BFACT)
          ELSE
            CALL BALVERTIAD(ZZP)
            CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &                 BFACT1,BFACT2)
          ENDIF
        ENDIF
      ENDIF

!     1.    Convert X into X-Xb : subtract first-guess
!           ------------------------------------------

      IF (LSUBFG) CALL TRJDIFSA

      RETURN
      END SUBROUTINE CVAR2AD
