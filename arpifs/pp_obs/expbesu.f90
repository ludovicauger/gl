      SUBROUTINE EXPBESU(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
     &                   PZO,LDBELS,LDBLES,POROG,
     &                   PRESH,PT,
     &                   PPPP)

!**** *EXPBESU* - EXTRAPOLATE P BELOW SURFACE

!     PURPOSE.
!     --------

!        COMPUTES SURFACE PRESSURE BELOW MODEL'S SURFACE

!**   INTERFACE.
!     ----------

!        *CALL* *EXPBESU(KPROMA,KSTART,KPROF,KFLEV,KLEVP,KLOLEV,
!                        PZO,LDBELS,LDBLES,POROG,
!                        PRESH,PT,
!                        PPPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.
!        KSTART                    - START OF WORK.
!        KPROF                     - DEPTH OF WORK.
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS
!        KLEVP                     - NUMBER OF OUTPUT PRESSURE LEVELS
!        KLOLEV                    - BEGINING FOR THE INTERPOLATION
!        PZO                       - POST-PROCESSING LEVEL HEIGHTS
!        LDBELS                    - .TRUE. IF PRESSURE IS UNDER
!                                     MODEL SURFACE
!        LDBLES                    - .TRUE. IF LDBELS(J) IS CONTAINING
!                                    AT LEAST ONE .TRUE.
!        POROG                     - MODEL OROGRAPHY.
!        PRESH                     - HALF LEVEL PRESSURE
!        PT                        - TEMPERATURE
!        PPPP                      - POST-PROCESSED PRESSURE

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS
!     ---------

!        NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. VASILJEVIC   *ECMWF*

!     MODIFICATIONS.
!     --------------
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG


!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      REAL
     & PZO   (KPROMA,  KLEVP     )
     & ,PRESH (KPROMA,0:KFLEV     )
     & ,PT    (KPROMA             )
     & ,ZT    (KPROMA             )
     & ,ZALPHA(KPROMA             )
     & ,POROG (KPROMA             )
     & ,PPPP  (KPROMA,  KLEVP     )
      LOGICAL
     & LDBELS(KPROMA,  KLEVP     )
     & ,LDBLES(         KLEVP     )

!     ------------------------------------------------------------------

!*       1.    EXTRAPOLATE PRESSURE BELOW MODEL'S SURFACE
!              ------------------------------------------


!*       1.1   PRE-CALCULATION

      ZTX=290.5
      ZTY=255.0
      ZDTDZSG=-RDTDZ1/RG
      DO JL=KSTART,KPROF
        IF(PT    (JL).LT.ZTY) THEN
          ZT    (JL)=0.5*(ZTY+PT    (JL))
        ELSEIF(PT    (JL).LT.ZTX) THEN
          ZT    (JL)=PT    (JL)
        ELSE
          ZT    (JL)=0.5*(ZTX+PT    (JL))
        ENDIF

        ZT0=ZT    (JL)+ZDTDZSG*POROG(JL)
        IF(ZTX.GT.ZT    (JL) .AND. ZT0.GT.ZTX) THEN
          ZT0=ZTX
        ELSEIF(ZTX.LE.ZT    (JL) .AND. ZT0.GT.ZT    (JL)) THEN
          ZT0=ZT    (JL)+0.0001
        ENDIF

        ZOROG=SIGN(MAX(1.,ABS(POROG(JL))),POROG(JL))
        ZALPHA(JL)=RD*(ZT0-ZT    (JL))/ZOROG
      ENDDO

!*       1.2   EXTRAPOLATION

      DO JLEVP=KLOLEV,KLEVP
        IF(LDBLES(JLEVP)) THEN
          DO JL=KSTART,KPROF
            IF(LDBELS(JL,JLEVP)) THEN
              Z1            = (POROG(JL)-PZO(JL,JLEVP))*ZALPHA(JL)
              Z2            = Z1/(RD*ZT    (JL))
              Z3            = Z2 + 1.
              Z4            = LOG(Z3)/ZALPHA(JL) +
     &         LOG(PRESH(JL,NFLEVG))
              PPPP(JL,JLEVP)= EXP(Z4)
            ENDIF
          ENDDO
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXPBESU

