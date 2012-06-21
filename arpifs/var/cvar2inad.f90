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
!        M. Siroka     98-06-16   LSTABAL & LELAM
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
      TYPE(distributed_vector) :: ZVAZX,ZCHI
      REAL, ALLOCATABLE :: ZWORK1(:),ZWORK2(:)
!     ------------------------------------------------------------------

!     1.    Convert X into X+Xb : add first-guess
!           -------------------------------------

      IF (LSUBFG) CALL ADDFGSA

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

      IF (.NOT.(LJBENER.OR.(RAMENER.GE.0))) THEN
        IF (.NOT.LSTABAL) THEN

!         2.2  P to (T,ps) transform

          CALL CVARU2IAD

!         2.1 Weight gravity and Rossby components by EPSBAL in (T,ps) space

          IF (LMVCHV) CALL MLTEPSINAD

        ELSE

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
          IF (LELAM) THEN
            CALL EBALVERTAD(ZZP)
            CALL EBALSTATAD(NFLEVL,NSMAX,NESM0,NSPEC2,SPVOR,SPDIV,SPQ,
     &                    ZZP,BFACT)
          ELSE
            CALL BALVERTAD(ZZP)
            CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,
     &                     BFACT1,BFACT2)
          ENDIF
        ENDIF
      ENDIF

!     3.    Square root of correlation operator
!           -----------------------------------

      LLTOUCHQ=.TRUE.
      CALL CVARU3IAD(LLTOUCHQ)

!     4.    Simplified Kalman Filter
!           ------------------------

      IF (LSKF) THEN
        CALL ALLOCATE_VECTOR (ZVAZX,NVADIM)
        CALL ALLOCATE_VECTOR (ZCHI ,NVADIM)
        ALLOCATE(ZWORK1(NSKFVECS))
        ALLOCATE(ZWORK2(NSKFVECS))

        CALL CAININ (ZCHI)
        CALL LCZTOIFS (2,ZCHI,ZVAZX)

        DO JJ=1,NSKFVECS
          ZPS =  DOT_PRODUCT (ZVAZX,SKFROT(JJ))
          ISTART = MAX(JJ, ZVAZX%local_start)
          IEND   = ZVAZX%local_end
          ZVAZX%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)
     &                              -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

        ZWORK1(:) = DVSECTION (ZVAZX,1,NSKFVECS)
        DO JJ=1,NSKFVECS
          ZWORK2(:) = DVSECTION (SKFMAT(JJ),1,NSKFVECS)
          ZWORK1(JJ) = ZWORK1(JJ)
     &       -DOT_PRODUCT (SKFMAT(JJ),ZVAZX)
     &       +DOT_PRODUCT (ZWORK2(1:NSKFVECS),ZWORK1(1:NSKFVECS))
          IF (JJ.GE.ZVAZX%local_start .AND. JJ.LE.ZVAZX%local_end)
     &      ZVAZX%local(JJ) = ZWORK1(JJ)
        ENDDO

        ISTART = MAX(NSKFVECS+1, ZCHI%local_start)
        IEND   = ZCHI%local_end
        ZCHI%local(ISTART:IEND) = ZVAZX%local(ISTART:IEND)

        DO JI=1,NSKFVECS
          IF (JI.GE.ZVAZX%local_start .AND. JI.LE.ZVAZX%local_end)
     &      ZVAZX%local(JI) = ZVAZX%local(JI)/SKFMAT(JI)%local(JI)
          ZWORK1(JI:JI) = DVSECTION (ZVAZX,JI,JI)
          DO JJ=JI+1,NSKFVECS
            ZWORK2(JI:JI) = DVSECTION (SKFMAT(JJ),JI,JI)
            IF (JJ.GE.ZVAZX%local_start .AND. JJ.LE.ZVAZX%local_end)
     &        ZVAZX%local(JJ) = ZVAZX%local(JJ)
     &                         -ZWORK1(JI)*ZWORK2(JI)
          ENDDO
          IF (JI.GE.ZVAZX%local_start .AND. JI.LE.ZVAZX%local_end)
     &      ZCHI%local(JI) = ZVAZX%local(JI)
        ENDDO

        DO JJ=NSKFVECS,1,-1
          ZPS =  DOT_PRODUCT (ZCHI,SKFROT(JJ))
          ISTART = MAX(JJ, ZVAZX%local_start)
          IEND   = ZVAZX%local_end
          ZCHI%local(ISTART:IEND) = ZCHI%local(ISTART:IEND)
     &                             -ZPS*SKFROT(JJ)%local(ISTART:IEND)
        ENDDO

        CALL LCZTOIFS (1,ZCHI,ZVAZX)
        CALL CAIN     (ZVAZX)

        CALL DEALLOCATE_VECTOR (ZVAZX)
        CALL DEALLOCATE_VECTOR (ZCHI )
        DEALLOCATE(ZWORK1)
        DEALLOCATE(ZWORK2)
      ENDIF

      RETURN
      END SUBROUTINE CVAR2INAD
