      SUBROUTINE PPPSAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                  KSLCT,LDEXTLI,PZO,LDBELO,LDBELS,LDBLOW,LDBLES,
     &                  LDEXTR,POROG,
     &                  PGEOPH,PGEOPF,PRXZ,PRXZD,PRESH,PRESF,PT,
     &                  PPPP,
     &                  PGEOPH5,PGEOPF5,PRXZ5,PRXZD5,PRESH5,PRESF5,PT5)

!**** *PPPSAD* - POST-PROCESS Ps (ADJOINT)

!     PURPOSE.
!     --------

!           COMPUTES SURFACE PRESSURE AT A GIVEN HEIGHT.

!**   INTERFACE.
!     ----------

!        *CALL* *PPPSAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                     KSLCT,LDEXTLI,PZO,LDBELO,LDBELS,LDBLOW,LDBLES,
!                     LDEXTR,POROG,
!                     PGEOPH,PGEOPF,PRXZ,PRXZD,PRESH,PRESF,PT,
!                     PPPP,
!                     PGEOPH5,PGEOPF5,PRXZ5,PRXZD5,PRESH5,PRESF5,PT5)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.
!        KSTART                    - START OF WORK.
!        KPROF                     - DEPTH OF WORK.
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION
!        KLEVB                     - INPUT LEVEL BELOW PRES (PLNPRES)
!                                    (SEE PPFLEV)
!        KSLCT                     - INTERPOLATION SELECTION
!        LDEXTLI                   - LINEAR EXTRAPOLATION
!        PZO                       - POST-PROCESSING LEVEL HEIGHTS
!        LDBELO                    - .TRUE. IF PRESSURE IS UNDER
!                                     LOWEST (FULL) MODEL LEVEL
!        LDBELS                    - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE
!        LDBLOW                    - .TRUE. IF LDBELO(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.
!        LDEXTR                    - .TRUE. IF EXTRAPOLATION REQUESTED
!        POROG(KPROMA)             - MODEL OROGRAPHY.
!        PGEOPH                    - HALF LEVEL HEIGHTS
!        PGEOPF                    - FULL LEVEL HEIGHTS
!        PRXZ                      - HALF,FULL AND LN HALF,FULL LEVEL
!                                    HEIGHTS
!        PRXZD                     - 1./D(Z) AND 1./D(LN(Z))
!        PRESH                     - HALF LEVEL PRESSURE
!        PRESF                     - FULL LEVEL PRESSURE
!        PT                        - TEMPERATURE
!        PPPP                      - POST-PROCESSED PRESSURE
!        PGEOPH5                   - HALF LEVEL HEIGHTS
!        PGEOPF5                   - FULL LEVEL HEIGHTS
!        PRXZ5                     - HALF,FULL AND LN HALF,FULL LEVEL
!                                    HEIGHTS
!        PRXZD5                    - 1./D(Z) AND 1./D(LN(Z))
!        PRESH5                    - HALF LEVEL PRESSURE
!        PRESF5                    - FULL LEVEL PRESSURE
!        PT5                       - TEMPERATURE

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS
!     ---------

!        PPINTZAD - LINEAR INTERPOLATION (ADJOINT)
!        EXPBESUA - EXTRAPOLATION BELOW MODEL'S SURFACE (ADJOINT)

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC     *ECMWF*

!     MODIFICATIONS.
!     --------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMCST   , ONLY : R
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)
      INTEGER
     & KLEVB  (KPROMA,  KLEVP,NPPM)
      REAL
     & PZO    (KPROMA,  KLEVP     )
     & ,PRXZ   (KPROMA,0:KFLEV,NPPM),PRXZD  (KPROMA,0:KFLEV,NPPM)
     & ,PRXZ5  (KPROMA,0:KFLEV,NPPM),PRXZD5 (KPROMA,0:KFLEV,NPPM)
     & ,PGEOPH (KPROMA,0:NFLEVG    ),PGEOPF (KPROMA,  NFLEVG    )
     & ,PGEOPH5(KPROMA,0:NFLEVG    ),PGEOPF5(KPROMA,  NFLEVG    )
     & ,PRESH  (KPROMA,0:NFLEVG    ),PRESF  (KPROMA,  NFLEVG    )
     & ,PRESH5 (KPROMA,0:NFLEVG    ),PRESF5 (KPROMA,  NFLEVG    )
     & ,PT5    (KPROMA             )
     & ,PT     (KPROMA             )
     & ,POROG  (KPROMA             )
     & ,PPPP   (KPROMA,  KLEVP     )
      LOGICAL
     & LDBELS (KPROMA,  KLEVP     ),LDBELO (KPROMA,  KLEVP     )
     & ,LDBLES (         KLEVP     ),LDBLOW (         KLEVP     )
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS PRESSURE
!              ---------------------


!*       1.4   EXTRAPOLATE BELOW MODEL'S SURFACE

      IF(LDEXTR) THEN
        IF(KSLCT.EQ.1)                      THEN

!*       1.4.1 HALF LEVELS ARE IN USE

          IF(LDEXTLI)                            THEN

!*       1.4.1.1   LINEAR EXTRAPOLATION

            DO JLEVP=KLOLEV,KLEVP
              IF(LDBLES(JLEVP))                   THEN
                DO JL=KSTART,KPROF
                  IF(LDBELS(JL,JLEVP))                THEN
                    PRESH(JL,NFLEVG)=PRESH(JL,NFLEVG)+
     &               PPPP(JL,JLEVP)*
     &               (1.-
     &               PZO(JL,JLEVP)*PRXZD5(JL,NFLEVG-1,KSLCT)+
     &               PRXZ5(JL,NFLEVG,KSLCT)*PRXZD5(JL,NFLEVG-1,KSLCT))

                    PRESH(JL,NFLEVG-1)=PRESH(JL,NFLEVG-1)+
     &               PPPP(JL,JLEVP)*
     &               (PZO(JL,JLEVP)*PRXZD5(JL,NFLEVG-1,KSLCT)-
     &               PRXZ5(JL,NFLEVG,KSLCT)*PRXZD5(JL,NFLEVG-1,KSLCT))

                    PRXZ(JL,NFLEVG,KSLCT)=PRXZ(JL,NFLEVG,KSLCT)+
     &               PPPP(JL,JLEVP)*
     &               (PRESH5(JL,NFLEVG  )*PRXZD5(JL,NFLEVG-1,KSLCT)-
     &               PRESH5(JL,NFLEVG-1)*PRXZD5(JL,NFLEVG-1,KSLCT) )

                    PRXZD(JL,NFLEVG-1,KSLCT)=PRXZD(JL,NFLEVG-1,KSLCT) +
     &               PPPP(JL,JLEVP)*
     &               (PZO   (JL,JLEVP  )*PRESH5(JL,NFLEVG-1)-
     &               PRESH5(JL,NFLEVG-1)*PRXZ5 (JL,NFLEVG  ,KSLCT)-
     &               PZO   (JL,JLEVP  )*PRESH5(JL,NFLEVG  )+
     &               PRESH5(JL,NFLEVG  )*PRXZ5 (JL,NFLEVG,KSLCT)   )
                  ENDIF
                ENDDO
              ENDIF
            ENDDO
          ELSE

!*       1.4.1.2   PHYSICAL EXTRAPOLATION

            CALL EXPBESUA(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &       PZO,LDBELS,LDBLES,POROG,
     &       PRESH,PT,
     &       PPPP,
     &       PRESH5,PT5)
          ENDIF
        ELSEIF(KSLCT.EQ.2)                      THEN

!*       1.4.2 FULL LEVELS ARE IN USE

          CALL EXPBESUA(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &     PZO,LDBELS,LDBLES,POROG,
     &     PRESH,PT,
     &     PPPP,
     &     PRESH5,PT5)

!*       1.4.3 NOT KNOWEN

        ELSE
          WRITE(NULOUT,'('' *** ERROR IN PPPSAD'')')
          WRITE(NULOUT,'('' *** SELECTED OPTION='',I2)') KSLCT
        ENDIF
      ENDIF

!*       1.1   HALF LEVEL PRESSURE INTERPOLATION

      IF(KSLCT.EQ.1)       THEN
        ISTL = 0
        CALL PPINTZAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &   KSLCT,ISTL,LDBELS,LDBLES,PZO,
     &   PRXZ,PRXZD,PRESH,
     &   PPPP,
     &   PRXZ5,PRXZD5,PRESH5)

!*       1.2   FULL LEVEL PRESSURE:

      ELSEIF(KSLCT.EQ.2)       THEN

!*       1.2.1 INTERPOLATION

        ISTL = 1
        CALL PPINTZAD(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &   KSLCT,ISTL,LDBELO,LDBLOW,PZO,
     &   PRXZ,PRXZD,PRESF,
     &   PPPP,
     &   PRXZ5,PRXZD5,PRESF5)

!*       1.2.2 INTERPOLATION (L.L-SURFACE)

        DO JLEVP=KLOLEV,KLEVP
          IF(LDBLOW(JLEVP)) THEN
            DO JL=KSTART,KPROF
              IF(LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP)) THEN
                ZDL5=1./(PGEOPF5(JL,NFLEVG)-PGEOPH5(JL,NFLEVG))

                ZDL=0.


                PRESH(JL,KFLEV)=PRESH(JL,KFLEV) +
     &           PPPP(JL,JLEVP)*
     &           (1.-
     &           PZO(JL,JLEVP)*ZDL5+
     &           PRXZ5(JL,KFLEV,KSLCT-1)*ZDL5)

                PRESF(JL,KFLEV)=PRESF(JL,KFLEV) +
     &           PPPP(JL,JLEVP)*
     &           (PZO(JL,JLEVP)*ZDL5-
     &           PRXZ5(JL,KFLEV,KSLCT-1)*ZDL5)

                PRXZ(JL,KFLEV,KSLCT-1)=PRXZ(JL,KFLEV,KSLCT-1) +
     &           PPPP(JL,JLEVP)*
     &           (PRESH5(JL,KFLEV)*ZDL5-
     &           PRESF5(JL,KFLEV)*ZDL5)

                ZDL=ZDL +
     &           PPPP(JL,JLEVP)*
     &           (PZO(JL,JLEVP)*PRESF5(JL,KFLEV)-
     &           PRESF5(JL,KFLEV)*PRXZ5(JL,KFLEV,KSLCT-1)-
     &           PZO(JL,JLEVP)*PRESH5(JL,KFLEV)+
     &           PRESH5(JL,KFLEV)*PRXZ5(JL,KFLEV,KSLCT-1)  )

                PGEOPH(JL,KFLEV) = PGEOPH(JL,KFLEV) +
     &           ZDL*
     &           ( 1./(PGEOPF5(JL,KFLEV)-PGEOPH5(JL,KFLEV))**2)

                PGEOPF(JL,KFLEV) = PGEOPF(JL,KFLEV) +
     &           ZDL*
     &           (-1./(PGEOPF5(JL,KFLEV)-PGEOPH5(JL,KFLEV))**2)
              ENDIF
            ENDDO
          ENDIF
        ENDDO

!*       1.3   UNKNOWEN OPTION

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPPSAD'')')
        WRITE(NULOUT,'('' *** SELECTED OPTION='',I2)') KSLCT
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPPSAD

