      SUBROUTINE PPPSTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &                KSLCT,LDEXTLI,PZO,LDBELO,LDBELS,LDBLOW,LDBLES,
     &                LDEXTR,POROG,
     &                PGEOPH,PGEOPF,PRXZ,PRXZD,PRESH,PRESF,PT,
     &                PPPP,
     &                PGEOPH5,PGEOPF5,PRXZ5,PRXZD5,PRESH5,PRESF5,PT5)

!**** *PPPS* - POST-PROCESS Ps

!     PURPOSE.
!     --------

!        COMPUTES SURFACE PRESSURE AT A GIVEN HEIGHT.

!**   INTERFACE.
!     ----------

!        *CALL* *PPPS(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
!                     KSLCT,LDEXTLI,PZO,LDBELO,LDBELS,LDBLOW,LDBLES,
!                     LDEXTR,POROG,
!                     PGEOPH,PGEOPF,PRXP,PRXPD,PRESH,PRESF,
!                     PPPP)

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
!        POROG                     - MODEL OROGRAPHY.
!        PGEOPH                    - HALF LEVEL GEOP.
!        PGEOPF                    - FULL LEVEL GEOP.
!        PRXZ                      - HALF,FULL AND LN HALF,FULL LEVEL
!                                    GEOPS (SEE PPINITZ)
!        PRXZD                     - 1./D(P) AND 1./D(LN(P))
!        PRESH                     - HALF LEVEL PRESSURE
!        PRESF                     - FULL LEVEL PRESSURE
!        PT                        - TEMPERATURE
!        PPPP                      - POST-PROCESSED PRESSURE

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS
!     ---------

!        PPINTZ  - LINEAR INTERPOLATION
!        EXPBESU - EXTRAPOLATION BELOW MODEL'S SURFACE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC   *ECMWF*
!        (Tangent linear version: Mike Fisher *ECMWF*)

!     MODIFICATIONS.
!     --------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG   ,NPPM
      USE YOMCST   , ONLY : R
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL (L)
      INTEGER
     & KLEVB (KPROMA,  KLEVP,NPPM)
      REAL
     & PZO   (KPROMA,  KLEVP     )
     & ,PGEOPH(KPROMA,0:KFLEV     ),PGEOPF(KPROMA,  KFLEV     )
     & ,PRXZ  (KPROMA,0:KFLEV,NPPM),PRXZD (KPROMA,0:KFLEV,NPPM)
     & ,PRESH (KPROMA,0:KFLEV     ),PRESF (KPROMA,  KFLEV     )
     & ,POROG (KPROMA             )
     & ,PPPP  (KPROMA,  KLEVP     )
     & ,PT    (KPROMA             )
      REAL
     & PGEOPH5(KPROMA,0:KFLEV     ),PGEOPF5(KPROMA,  KFLEV     )
     & ,PRXZ5  (KPROMA,0:KFLEV,NPPM),PRXZD5 (KPROMA,0:KFLEV,NPPM)
     & ,PRESH5 (KPROMA,0:KFLEV     ),PRESF5 (KPROMA,  KFLEV     )
     & ,PT5    (KPROMA             )
      LOGICAL
     & LDBELS(KPROMA,  KLEVP     ),LDBELO(KPROMA,  KLEVP     )
     & ,LDBLES(         KLEVP     ),LDBLOW(         KLEVP     )

!     ------------------------------------------------------------------

!*       1.    POST-PROCESS PRESSURE
!              ---------------------

      IF(KSLCT.EQ.1)       THEN

!*       1.1   HALF LEVEL PRESSURE INTERPOLATION

        ISTL = 0
        CALL PPINTZTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &   KSLCT,ISTL,LDBELS,LDBLES,
     &   PZO,PRXZ,PRXZD,PRESH,
     &   PPPP,
     &   PRXZ5,PRXZD5,PRESH5)

!*       1.2   FULL LEVEL PRESSURE:
!              1. INTERPOLATION
!              2. EXTRAPOLATION BETWEEN LOWEST LEVEL AND SURFACE

      ELSEIF(KSLCT.EQ.2)       THEN

!*       1.2.1 INTERPOLATION

        ISTL = 1
        CALL PPINTZTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,KLEVB,
     &   KSLCT,ISTL,LDBELO,LDBLOW,PZO,
     &   PRXZ,PRXZD,PRESF,
     &   PPPP,
     &   PRXZ5,PRXZD5,PRESF5)

!*       1.2.2 INTERPOLATION (L.L-SURFACE)

        DO JLEVP=KLOLEV,KLEVP
          IF(LDBLOW(JLEVP)) THEN
            DO JL=KSTART,KPROF
              IF(LDBELO(JL,JLEVP).AND..NOT.LDBELS(JL,JLEVP)) THEN
                ZDL5          =1./(PGEOPF5(JL,NFLEVG)-PGEOPH5(JL,
     &           NFLEVG))
                ZDL           = (PGEOPH(JL,NFLEVG)-PGEOPF(JL,NFLEVG))
     &           *ZDL5*ZDL5

                PPPP(JL,JLEVP)=  PRESH(JL,NFLEVG)
     &           + (PRESF(JL,NFLEVG)-PRESH(JL,NFLEVG))
     &           *(PZO(JL,JLEVP)-PRXZ5(JL,NFLEVG,KSLCT-1))
     &           *ZDL5
     &           - (PRESF5(JL,NFLEVG)-PRESH5(JL,NFLEVG))
     &           *PRXZ(JL,NFLEVG,KSLCT-1)
     &           *ZDL5
     &           + (PRESF5(JL,NFLEVG)-PRESH5(JL,NFLEVG))
     &           *(PZO(JL,JLEVP)-PRXZ5(JL,NFLEVG,KSLCT-1))
     &           *ZDL
              ENDIF
            ENDDO
          ENDIF
        ENDDO

!*       1.3   UNKNOWN OPTION

      ELSE
        WRITE(NULOUT,'('' *** ERROR IN PPPS'')')
        WRITE(NULOUT,'('' *** SELECTED OPTION='',I2)') KSLCT
      ENDIF

!*       1.4   EXTRAPOLATE BELOW MODEL'S SURFACE

      IF(LDEXTR)                          THEN
        IF(KSLCT.EQ.1)                      THEN

!*       1.4.1 HALF LEVELS ARE IN USE

          IF(LDEXTLI)                            THEN

!*       1.4.1.1   LINEAR EXTRAPOLATION

            DO JLEVP=KLOLEV,KLEVP
              IF(LDBLES(JLEVP))                   THEN
                DO JL=KSTART,KPROF
                  IF(LDBELS(JL,JLEVP))                THEN
                    PPPP(JL,JLEVP) =
     &               PRESH(JL,NFLEVG)
     &               + (PRESH(JL,NFLEVG-1)-PRESH(JL,NFLEVG))
     &               *(PZO(JL,JLEVP)-PRXZ5(JL,NFLEVG,KSLCT))
     &               *PRXZD5(JL,NFLEVG-1,KSLCT)
     &               - (PRESH5(JL,NFLEVG-1)-PRESH5(JL,NFLEVG))
     &               *PRXZ(JL,NFLEVG,KSLCT)
     &               *PRXZD5(JL,NFLEVG-1,KSLCT)
     &               + (PRESH5(JL,NFLEVG-1)-PRESH5(JL,NFLEVG))
     &               *(PZO(JL,JLEVP)-PRXZ5(JL,NFLEVG,KSLCT))
     &               *PRXZD(JL,NFLEVG-1,KSLCT)
                  ENDIF
                ENDDO
              ENDIF
            ENDDO
          ELSE

!*       1.4.1.2   PHYSICAL EXTRAPOLATION

            CALL EXPBESUTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &       PZO,LDBELS,LDBLES,POROG,
     &       PRESH,PT,
     &       PPPP,
     &       PRESH5,PT5)
          ENDIF
        ELSEIF(KSLCT.EQ.2)                      THEN

!*       1.4.2 FULL LEVELS ARE IN USE

          CALL EXPBESUTL (KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &     PZO,LDBELS,LDBLES,POROG,
     &     PRESH,PT,
     &     PPPP,
     &     PRESH5,PT5)

!*       1.4.3 NOT KNOWN

        ELSE
          WRITE(NULOUT,'('' *** ERROR IN PPPS'')')
          WRITE(NULOUT,'('' *** SELECTED OPTION='',I2)') KSLCT
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPPSTL
