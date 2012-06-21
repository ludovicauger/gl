      SUBROUTINE GPTF2(KSTART,KPROF,LDFSTEP,
     & PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,
     & PSPT0M,PLT0,PIT0,PAT0,PSPD0,PSVD0,PSPD0L,PSVD0L,PSPD0M,PSVD0M,
     & PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,PSPT9L,
     & PSPT9M,PLT9,PIT9,PAT9,PSPD9,PSVD9,PSPD9L,PSVD9L,PSPD9M,PSVD9M,
     & PVORT0,PUT0L,PVT0L,PVORT9,PUT9L,PVT9L)

!**** *GPTF2* - Timefilter part 2

!     Purpose.
!     --------
!           Performs part 2 of the time-filtering.

!**   Interface.
!     ----------
!        *CALL* *GPTF2(...)

!        Explicit arguments :
!        --------------------
!                              KSTART  - start of work
!                              KPROF   - depth of work
!                              P..T0   - timestep t
!                              P..T9   - timestep t-dt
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
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!      Original : 92-02-01
!      Modified 94-06-20 by M.Hamrud : upper air grid-point file
!      Modified 93-11-10 by R. EL Khatib (Non hydrostatic variables)
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 96-03-07 by C. Temperton (no time-filter if LTWOTL)
!      Modified 96-02-20 by L.Isaksen (Adapted for Message Passing)
!      Modified 96-03 by A. Untch : grid-point prognostic ozone (EC)
!      Modified 98-01-07 by E.Holm (Included spectral ozone switch)
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NFPASS   ,NPROMA   ,
     &            LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,
     &            LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA
      USE YOMDYN   , ONLY : REPS2    ,RKROMA   ,REPSM2
      USE YOMCT0   , ONLY : LTWOTL   ,LNHDYN   ,LVSLWBC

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
      REAL PLT0(NPROMA,NFLEVG),PLT9(NPROMA,NFLEVG)
      REAL PIT0(NPROMA,NFLEVG),PIT9(NPROMA,NFLEVG)
      REAL PAT0(NPROMA,NFLEVG),PAT9(NPROMA,NFLEVG)
      REAL PSPD0(NPROMA,NFLEVG),PSPD9(NPROMA,NFLEVG)
      REAL PSVD0(NPROMA,NFLEVG),PSVD9(NPROMA,NFLEVG)
      REAL PSPD0L(NPROMA,NFLEVG),PSPD9L(NPROMA,NFLEVG)
      REAL PSVD0L(NPROMA,NFLEVG),PSVD9L(NPROMA,NFLEVG)
      REAL PSPD0M(NPROMA,NFLEVG),PSPD9M(NPROMA,NFLEVG)
      REAL PSVD0M(NPROMA,NFLEVG),PSVD9M(NPROMA,NFLEVG)
      REAL PVORT0(NPROMA,NFLEVG),PVORT9(NPROMA,NFLEVG)
      REAL PUT0L(NPROMA,NFLEVG),PUT9L(NPROMA,NFLEVG)
      REAL PVT0L(NPROMA,NFLEVG),PVT9L(NPROMA,NFLEVG)

!     ------------------------------------------------------------------

!*       1. PERFORM TIME FILTER (PART 2)
!           ----------------------------

!*        1.1   TWO TIME LEVEL

      IF (LTWOTL) THEN
        IF(LDFSTEP) THEN
          DO JLEV=1,NFLEVG
            DO JL=KSTART,KPROF
              PUT9(JL,JLEV)=PUT0(JL,JLEV)
              PVT9(JL,JLEV)=PVT0(JL,JLEV)
            ENDDO
          ENDDO
        ENDIF

      ELSE   

!*        1.2   THREE TIME LEVEL

        IF(LDFSTEP) THEN
          DO JK=1,NFLEVG
            DO JL=KSTART,KPROF
              PUT9(JL,JK)   = PUT0(JL,JK)
              PVT9(JL,JK)   = PVT0(JL,JK)
              PDIVT9(JL,JK) = PDIVT0(JL,JK)
              IF (LVSLWBC) THEN
                PVORT9(JL,JK) = PVORT0(JL,JK)
                PUT9L(JL,JK)  = PUT0L(JL,JK)
                PVT9L(JL,JK)  = PVT0L(JL,JK)
              ENDIF
              IF(NFTHER.GE.1) THEN
                PTT9(JL,JK)  = PTT0(JL,JK)
                PTT9L(JL,JK) = PTT0L(JL,JK)
                PTT9M(JL,JK) = PTT0M(JL,JK)
              ENDIF
              IF(LSPQ.OR.LGPQ) THEN
                PQT9(JL,JK)  = PQT0(JL,JK)
              ENDIF
              IF(LSPO3.OR.LGPO3) THEN
                PO3T9(JL,JK) = PO3T0(JL,JK)
              ENDIF
              IF(LSPL.OR.LGPL) THEN
                PLT9(JL,JK)  = PLT0(JL,JK)
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                PIT9(JL,JK)  = PIT0(JL,JK)
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                PAT9(JL,JK) = PAT0(JL,JK)
              ENDIF
              IF(LNHDYN) THEN
                PSPD9(JL,JK) = PSPD0(JL,JK)
                PSVD9(JL,JK) = PSVD0(JL,JK)
                PSPD9L(JL,JK) = PSPD0L(JL,JK)
                PSVD9L(JL,JK) = PSVD0L(JL,JK)
                PSPD9M(JL,JK) = PSPD0M(JL,JK)
                PSVD9M(JL,JK) = PSVD0M(JL,JK)
              ENDIF
            ENDDO
          ENDDO

          DO JVAR=1,NFPASS
            DO JK=1,NFLEVG
              DO JL=KSTART,KPROF
                PSVT9(JL,JK,JVAR) = PSVT0(JL,JK,JVAR)
              ENDDO
            ENDDO
          ENDDO

          DO JL=KSTART,KPROF
            PSPT9(JL)  = PSPT0(JL)
            PSPT9L(JL) = PSPT0L(JL)
            PSPT9M(JL) = PSPT0M(JL)
          ENDDO

        ELSE

          DO JK=1,NFLEVG
            DO JL=KSTART,KPROF
              PUT9(JL,JK)   = RKROMA*PUT9(JL,JK)  +REPS2*PUT0(JL,JK)
              PVT9(JL,JK)   = RKROMA*PVT9(JL,JK)  +REPS2*PVT0(JL,JK)
              PDIVT9(JL,JK) = RKROMA*PDIVT9(JL,JK)+REPS2*PDIVT0(JL,JK)
              IF (LVSLWBC) THEN
                PVORT9(JL,JK) = RKROMA*PVORT9(JL,JK)+REPS2*PVORT0(JL,JK)
                PUT9L(JL,JK) = RKROMA*PUT9L(JL,JK)+REPS2*PUT0L(JL,JK)
                PVT9L(JL,JK) = RKROMA*PVT9L(JL,JK)+REPS2*PVT0L(JL,JK)
              ENDIF
              IF(NFTHER.GE.1) THEN
                PTT9(JL,JK)  = RKROMA*PTT9(JL,JK)  +REPS2*PTT0(JL,JK)
                PTT9L(JL,JK) = RKROMA*PTT9L(JL,JK) +REPS2*PTT0L(JL,JK)
                PTT9M(JL,JK) = RKROMA*PTT9M(JL,JK) +REPS2*PTT0M(JL,JK)
              ENDIF
              IF(LSPQ.OR.LGPQ) THEN
                PQT9(JL,JK) = RKROMA*PQT9(JL,JK)+REPSM2*PQT0(JL,JK)
              ENDIF
              IF(LSPO3.OR.LGPO3) THEN
                PO3T9(JL,JK) = RKROMA*PO3T9(JL,JK)+REPSM2*PO3T0(JL,JK)
              ENDIF
              IF(LSPL.OR.LGPL) THEN
                PLT9(JL,JK) = RKROMA*PLT9(JL,JK)+REPSM2*PLT0(JL,JK)
              ENDIF
              IF(LSPI.OR.LGPI) THEN
                PIT9(JL,JK) = RKROMA*PIT9(JL,JK)+REPSM2*PIT0(JL,JK)
              ENDIF
              IF(LSPA.OR.LGPA) THEN
                PAT9(JL,JK) = RKROMA*PAT9(JL,JK)+REPSM2*PAT0(JL,JK)
              ENDIF
              IF(LNHDYN) THEN
                PSPD9(JL,JK) = RKROMA*PSPD9(JL,JK)+REPSM2*PSPD0(JL,JK)
                PSVD9(JL,JK) = RKROMA*PSVD9(JL,JK)+REPSM2*PSVD0(JL,JK)
                PSPD9L(JL,JK) = RKROMA*PSPD9L(JL,JK)+
     &                          REPSM2*PSPD0L(JL,JK)
                PSVD9L(JL,JK) = RKROMA*PSVD9L(JL,JK)+
     &                          REPSM2*PSVD0L(JL,JK)
                PSPD9M(JL,JK) = RKROMA*PSPD9M(JL,JK)+
     &                          REPSM2*PSPD0M(JL,JK)
                PSVD9M(JL,JK) = RKROMA*PSVD9M(JL,JK)+
     &                          REPSM2*PSVD0M(JL,JK)
              ENDIF
            ENDDO
          ENDDO

          DO JVAR=1,NFPASS
            DO JK=1,NFLEVG
              DO JL=KSTART,KPROF
                PSVT9(JL,JK,JVAR) = RKROMA*PSVT9(JL,JK,JVAR)
     &                             +REPS2*PSVT0(JL,JK,JVAR)
              ENDDO
            ENDDO
          ENDDO

          DO JL=KSTART,KPROF
            PSPT9(JL)  = RKROMA*PSPT9(JL) +REPS2*PSPT0(JL)
            PSPT9L(JL) = RKROMA*PSPT9L(JL)+REPS2*PSPT0L(JL)
            PSPT9M(JL) = RKROMA*PSPT9M(JL)+REPS2*PSPT0M(JL)
          ENDDO

        ENDIF

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPTF2
