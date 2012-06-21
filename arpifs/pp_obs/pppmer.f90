      SUBROUTINE PPPMER(KPROMA,KSTART,KPROF,PRPRESS,POROG,PTSTAR,PT0,
     &                  PMSLPPP)

!**** *PPPMER* - POST-PROCESS MSL PRESSURE.

!     PURPOSE.
!     --------
!           COMPUTES MSL PRESSURE.

!**   INTERFACE.
!     ----------
!        *CALL* *PPPMER(KPROMA,KSTART,KPROF,PRPRESS,POROG,PTSTAR,PT0,
!    S                  PMSLPPP)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT)
!        KSTART                    - START OF WORK.                    (INPUT)
!        KPROF                     - DEPTH OF WORK.                    (INPUT)
!        PRPRESS(KPROMA)           - SURFACE PRESSURE                  (INPUT)
!        POROG(KPROMA)             - MODEL OROGRAPHY.                  (INPUT)
!        PTSTAR(KPROMA)            - SURFACE TEMPERATURE               (INPUT)
!        PT0(KPROMA)               - STANDARD SURFACE TEMPERATURE      (INPUT)

!        PMSLPPP(KPROMA)           - POST-PROCESSED MSL PRESSURE       (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,YOMGEM,YOMSTA.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.  NONE
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-01-26
!     E. A-son, J-F Geleyn 920409 Mod. T*, T0 and alpha below surface.
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD
      USE YOMSTA   , ONLY : RDTDZ1

      IMPLICIT LOGICAL (L)
      REAL PRPRESS(KPROMA)
      REAL POROG(KPROMA)
      REAL PTSTAR(KPROMA)
      REAL PT0(KPROMA)
      REAL PMSLPPP(KPROMA)

      REAL ZTSTAR(KPROMA)
      REAL ZALPHA(KPROMA)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS MSL PRESSURE.
!              --------------------------


!*       1.1   COMPUTATION OF MODIFIED ALPHA AND TSTAR.

      ZTX=290.5
      ZTY=255.0
      ZDTDZSG=-RDTDZ1/RG
      DO JL=KSTART,KPROF

        IF(PTSTAR(JL).LT.ZTY) THEN
          ZTSTAR(JL)=0.5*(ZTY+PTSTAR(JL))
        ELSEIF(PTSTAR(JL).LT.ZTX) THEN
          ZTSTAR(JL)=PTSTAR(JL)
        ELSE
          ZTSTAR(JL)=0.5*(ZTX+PTSTAR(JL))
        ENDIF

        ZT0=ZTSTAR(JL)+ZDTDZSG*POROG(JL)
        IF(ZTX.GT.ZTSTAR(JL) .AND. ZT0.GT.ZTX) THEN
          ZT0=ZTX
        ELSEIF(ZTX.LE.ZTSTAR(JL) .AND. ZT0.GT.ZTSTAR(JL)) THEN
          ZT0=ZTSTAR(JL)
        ELSE
          ZT0=PT0(JL)
        ENDIF

        ZOROG=SIGN(MAX(1.,ABS(POROG(JL))),POROG(JL))
        ZALPHA(JL)=RD*(ZT0-ZTSTAR(JL))/ZOROG
      ENDDO

!*       1.2   COMPUTATION OF MSL PRESSURE.

      DO JL=KSTART,KPROF
        IF (ABS(POROG(JL)).GE.0.001) THEN
          ZX=POROG(JL)/(RD*ZTSTAR(JL))
          ZY=ZALPHA(JL)*ZX
          ZY2=ZY*ZY
          PMSLPPP(JL)=PRPRESS(JL)*EXP(ZX*(1.-0.5*ZY+1./3.*ZY2))
        ELSE
          PMSLPPP(JL)=PRPRESS(JL)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPPMER
