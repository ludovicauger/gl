      SUBROUTINE GPTF1AD(KSTART,KPROF,LDLSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,
     & PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,PSPT9L,
     & PSPT9M)

!**** *GPTF1AD* - Timefilter part 1. adjoint.

!     Purpose.
!     --------
!           Performs part 1 of the time-filtering for the t-dt array.adjoint

!**   Interface.
!     ----------
!        *CALL* *GPTF1AD(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              P.T0 - timestep t
!                              P.T9 - timestep t-dt
!                              LDLSTEP - check on the last time step.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel THEPAUT  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-03-17
!        Modified 96-02-20 by L.Isaksen (Adapted for Message Passing)
!        Modified 98-01-08 by E.Holm (Included ozone)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            LSPO3
      USE YOMDYN   , ONLY : REPS1    ,REPS2    ,RKROMA

      IMPLICIT LOGICAL(L)
      REAL PUT0(NPROMA,NFLEVG),PUT9(NPROMA,NFLEVG)
      REAL PVT0(NPROMA,NFLEVG),PVT9(NPROMA,NFLEVG)
      REAL PTT0(NPROMA,NFLEVG),PTT9(NPROMA,NFLEVG)
      REAL PQT0(NPROMA,NFLEVG),PQT9(NPROMA,NFLEVG)
      REAL PO3T0(NPROMA,NFLEVG),PO3T9(NPROMA,NFLEVG)
      REAL PDIVT0(NPROMA,NFLEVG),PDIVT9(NPROMA,NFLEVG)
      REAL PTT0L(NPROMA,NFLEVG),PTT9L(NPROMA,NFLEVG)
      REAL PTT0M(NPROMA,NFLEVG),PTT9M(NPROMA,NFLEVG)
      REAL PSVT0(NPROMA,NFLEVG,NFPASS),PSVT9(NPROMA,NFLEVG,NFPASS)
      REAL PSPT0 (NPROMA),PSPT9 (NPROMA)
      REAL PSPT0L(NPROMA),PSPT9L(NPROMA)
      REAL PSPT0M(NPROMA),PSPT9M(NPROMA)

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER (PART 1)
!           ----------------------------


      ZREST=(1.-(REPS1+REPS2))*RKROMA
      IF(.NOT.LDLSTEP) THEN
        DO JK=1,NFLEVG
          DO JROF=KSTART,KPROF
            PUT0(JROF,JK)  =PUT0(JROF,JK)  +ZREST*PUT9(JROF,JK)
            PUT9(JROF,JK)  =REPS1*PUT9(JROF,JK)
            PVT0(JROF,JK)  =PVT0(JROF,JK)  +ZREST*PVT9(JROF,JK)
            PVT9(JROF,JK)  =REPS1*PVT9(JROF,JK)
            PDIVT0(JROF,JK)=PDIVT0(JROF,JK)+ZREST*PDIVT9(JROF,JK)
            PDIVT9(JROF,JK)=REPS1*PDIVT9(JROF,JK)
            IF(NFTHER.GE.2) THEN
              PTT0(JROF,JK)  =PTT0(JROF,JK)  +ZREST*PTT9(JROF,JK)
              PTT9(JROF,JK)  =REPS1*PTT9(JROF,JK)
              PQT0(JROF,JK)  =PQT0(JROF,JK)  +ZREST*PQT9(JROF,JK)
              PQT9(JROF,JK)  =REPS1*PQT9(JROF,JK)
              PTT0L(JROF,JK) =PTT0L(JROF,JK) +ZREST*PTT9L(JROF,JK)
              PTT9L(JROF,JK) =REPS1*PTT9L(JROF,JK)
              PTT0M(JROF,JK) =PTT0M(JROF,JK) +ZREST*PTT9M(JROF,JK)
              PTT9M(JROF,JK) =REPS1*PTT9M(JROF,JK)
              IF (LSPO3) THEN
                PO3T0(JROF,JK)  =PO3T0(JROF,JK)  +ZREST*PO3T9(JROF,JK)
                PO3T9(JROF,JK)  =REPS1*PO3T9(JROF,JK)
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        DO JVAR=1,NFPASS
          DO JK=1,NFLEVG
            DO JROF=KSTART,KPROF
              PSVT0(JROF,JK,JVAR)  =PSVT0(JROF,JK,JVAR)
     &         +ZREST*PSVT9(JROF,JK,JVAR)
              PSVT9(JROF,JK,JVAR)  =REPS1*PSVT9(JROF,JK,JVAR)
            ENDDO
          ENDDO
        ENDDO
        DO JROF=KSTART,KPROF
          PSPT0(JROF) =PSPT0(JROF) +ZREST*PSPT9(JROF)
          PSPT9(JROF) =REPS1*PSPT9(JROF)
          PSPT0L(JROF)=PSPT0L(JROF)+ZREST*PSPT9L(JROF)
          PSPT9L(JROF)=REPS1*PSPT9L(JROF)
          PSPT0M(JROF)=PSPT0M(JROF)+ZREST*PSPT9M(JROF)
          PSPT9M(JROF)=REPS1*PSPT9M(JROF)
        ENDDO

      ELSE
        DO JK=1,NFLEVG
          DO JROF=KSTART,KPROF
            PUT9(JROF,JK)  = 0.0
            PVT9(JROF,JK)  = 0.0
            PDIVT9(JROF,JK)= 0.0
            IF(NFTHER.GE.2) THEN
              PTT9(JROF,JK)  = 0.0
              PQT9(JROF,JK)  = 0.0
              PTT9L(JROF,JK) = 0.0
              PTT9M(JROF,JK) = 0.0
              IF (LSPO3) PO3T9(JROF,JK)  = 0.0
            ENDIF
          ENDDO
        ENDDO
        DO JVAR=1,NFPASS
          DO JK=1,NFLEVG
            DO JROF=KSTART,KPROF
              PSVT9(JROF,JK,JVAR)  = 0.0
            ENDDO
          ENDDO
        ENDDO
        DO JROF=KSTART,KPROF
          PSPT9(JROF) = 0.0
          PSPT9L(JROF)= 0.0
          PSPT9M(JROF)= 0.0
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTF1AD
