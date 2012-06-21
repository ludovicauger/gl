      SUBROUTINE GPTF2AD(KSTART,KPROF,LDFSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,
     & PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,PSPT9L,
     & PSPT9M)

!**** *GPTF2AD* - Timefilter part 2. adjoint

!     Purpose.
!     --------
!           Performs part 2 of the time-filtering.adjoint

!**   Interface.
!     ----------
!        *CALL* *GPTF2AD(...)

!        Explicit arguments :
!        --------------------
!                              KSTART -  start of work
!                              KPROF  -  depth of work
!                              P.T0 - timestep t
!                              P.T9 - timestep t-dt
!                              LDFSTEP - .TRUE. if first step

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
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-03-17
!        Modified : 96-02-20 L.Isaksen (Adapted for Message Passing)
!        Modified : 98-01-07 E.Holm (Included ozone)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            LSPO3
      USE YOMDYN   , ONLY : REPS2    ,RKROMA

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

!*       1. PERFORM TIME FILTER (PART 2)
!           ----------------------------


      IF(LDFSTEP) THEN
        DO JK=1,NFLEVG
          DO JROF=KSTART,KPROF
            PUT0(JROF,JK)  = PUT0(JROF,JK)+PUT9(JROF,JK)
            PUT9(JROF,JK)  = 0.
            PVT0(JROF,JK)  = PVT0(JROF,JK)+PVT9(JROF,JK)
            PVT9(JROF,JK)  = 0.
            PDIVT0(JROF,JK)= PDIVT0(JROF,JK)+PDIVT9(JROF,JK)
            PDIVT9(JROF,JK)= 0.
            IF(NFTHER.GE.2) THEN
              PTT0(JROF,JK)  = PTT0(JROF,JK)+PTT9(JROF,JK)
              PTT9(JROF,JK)  = 0.
              PQT0(JROF,JK)  = PQT0(JROF,JK)+PQT9(JROF,JK)
              PQT9(JROF,JK)  = 0.
              PTT0L(JROF,JK) = PTT0L(JROF,JK)+PTT9L(JROF,JK)
              PTT9L(JROF,JK) = 0.
              PTT0M(JROF,JK) = PTT0M(JROF,JK)+PTT9M(JROF,JK)
              PTT9M(JROF,JK) = 0.
              IF (LSPO3) THEN
                PO3T0(JROF,JK)  = PO3T0(JROF,JK)+PO3T9(JROF,JK)
                PO3T9(JROF,JK)  = 0.
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        DO JVAR=1,NFPASS
          DO JK=1,NFLEVG
            DO JROF=KSTART,KPROF
              PSVT0(JROF,JK,JVAR)  = PSVT0(JROF,JK,JVAR)+PSVT9(JROF,JK,
     &         JVAR)
              PSVT9(JROF,JK,JVAR)  = 0.
            ENDDO
          ENDDO
        ENDDO
        DO JROF=KSTART,KPROF
          PSPT0(JROF) =PSPT0(JROF)+PSPT9(JROF)
          PSPT9(JROF) =0.
          PSPT0L(JROF)=PSPT0L(JROF)+PSPT9L(JROF)
          PSPT9L(JROF)=0.
          PSPT0M(JROF)=PSPT0M(JROF)+PSPT9M(JROF)
          PSPT9M(JROF)=0.
        ENDDO
      ELSE
        DO JK=1,NFLEVG
          DO JROF=KSTART,KPROF
            PUT0(JROF,JK)  =PUT0(JROF,JK)  +REPS2*PUT9(JROF,JK)
            PUT9(JROF,JK)  =RKROMA*PUT9(JROF,JK)
            PVT0(JROF,JK)  =PVT0(JROF,JK)  +REPS2*PVT9(JROF,JK)
            PVT9(JROF,JK)  =RKROMA*PVT9(JROF,JK)
            PDIVT0(JROF,JK)=PDIVT0(JROF,JK)+REPS2*PDIVT9(JROF,JK)
            PDIVT9(JROF,JK)=RKROMA*PDIVT9(JROF,JK)
            IF(NFTHER.GE.2) THEN
              PTT0(JROF,JK)  =PTT0(JROF,JK)  +REPS2*PTT9(JROF,JK)
              PTT9(JROF,JK)  =RKROMA*PTT9(JROF,JK)
              PQT0(JROF,JK)  =PQT0(JROF,JK)  +REPS2*PQT9(JROF,JK)
              PQT9(JROF,JK)  =RKROMA*PQT9(JROF,JK)
              PTT0L(JROF,JK) =PTT0L(JROF,JK) +REPS2*PTT9L(JROF,JK)
              PTT9L(JROF,JK) =RKROMA*PTT9L(JROF,JK)
              PTT0M(JROF,JK) =PTT0M(JROF,JK) +REPS2*PTT9M(JROF,JK)
              PTT9M(JROF,JK) =RKROMA*PTT9M(JROF,JK)
              IF (LSPO3) THEN
                PO3T0(JROF,JK)  =PO3T0(JROF,JK)  +REPS2*PO3T9(JROF,JK)
                PO3T9(JROF,JK)  =RKROMA*PO3T9(JROF,JK)
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        DO JVAR=1,NFPASS
          DO JK=1,NFLEVG
            DO JROF=KSTART,KPROF
              PSVT0(JROF,JK,JVAR)  =PSVT0(JROF,JK,JVAR)
     &         +REPS2*PSVT9(JROF,JK,JVAR)
              PSVT9(JROF,JK,JVAR)  =RKROMA*PSVT9(JROF,JK,JVAR)
            ENDDO
          ENDDO
        ENDDO
        DO JROF=KSTART,KPROF
          PSPT0(JROF) =PSPT0(JROF) +REPS2*PSPT9(JROF)
          PSPT9(JROF) =RKROMA*PSPT9(JROF)
          PSPT0L(JROF)=PSPT0L(JROF)+REPS2*PSPT9L(JROF)
          PSPT9L(JROF)=RKROMA*PSPT9L(JROF)
          PSPT0M(JROF)=PSPT0M(JROF)+REPS2*PSPT9M(JROF)
          PSPT9M(JROF)=RKROMA*PSPT9M(JROF)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTF2AD
