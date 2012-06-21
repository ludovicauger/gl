      SUBROUTINE PPPMERTL(KPROMA,KSTART,KPROF,PRPRESS,POROG,PTSTAR,PT0
     &                                 ,PMSLPPP
     &                                 ,PRPRESS5,PTSTAR5,PT05)

!**** *PPPMERTL* - POST-PROCESS MSL PRESSURE.

!     PURPOSE.
!     --------
!           COMPUTES MSL PRESSURE.

!**   INTERFACE.
!     ----------
!        *CALL* *PPPMERTL(KPROMA,KSTART,KPROF,PRPRESS,POROG,PTSTAR,PT0
!                                      ,PMSLPPP
!                                      ,PRPRESS5,PTSTAR5,PT05)

!        EXPLICIT ARGUMENTS
!        --------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KSTART                    - START OF WORK.                    (INPUT)
!        KPROF                     - DEPTH OF WORK.                    (INPUT-C)
!        PRPRESS(KPROMA)           - SURFACE PRESSURE                  (INPUT)
!        POROG(KPROMA)             - MODEL OROGRAPHY.                  (INPUT-C)
!        PTSTAR(KPROMA)            - SURFACE TEMPERATURE               (INPUT)
!        PT0(KPROMA)               - STANDARD SURFACE TEMPERATURE      (INPUT)

!        PMSLPPP(KPROMA)           - POST-PROCESSED MSL PRESSURE       (OUTPUT)

!        PRPRESS5(KPROMA)            - SURFACE PRESSURE                 (INPUT-T)
!        PTSTAR5(KPROMA)            - SURFACE TEMPERATURE              (INPUT-T)
!        PT05(KPROMA)               - STANDARD SURFACE TEMPERATURE     (INPUT-T)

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
!        ERIK ANDERSSON, MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 91-10-08
!     E. A-son, J-F Geleyn 920409 Mod. T*, T0 and alpha below surface.
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RD

      IMPLICIT LOGICAL (L)
      REAL POROG(KPROMA)
      REAL PTSTAR(KPROMA),  PT0(KPROMA),  PRPRESS(KPROMA)
      REAL PTSTAR5(KPROMA), PT05(KPROMA), PRPRESS5(KPROMA)
      REAL PMSLPPP(KPROMA)

      REAL ZTSTAR(KPROMA),  ZALPHA(KPROMA)
      REAL ZTSTAR5(KPROMA), ZALPHA5(KPROMA)
!     ------------------------------------------------------------------

!*       1.    POST-PROCESS MSL PRESSURE.
!              --------------------------


!*       1.1   COMPUTATION OF MODIFIED ALPHA AND TSTAR.


      ZTX=290.5
      ZTY=255.0
      DO JL=KSTART,KPROF

        IF(PTSTAR5(JL).LT.ZTY) THEN
          ZTSTAR5(JL)=0.5*(ZTY+PTSTAR5(JL))
          ZTSTAR(JL)=0.5*PTSTAR(JL)
        ELSEIF(PTSTAR5(JL).LT.ZTX) THEN
          ZTSTAR5(JL)=PTSTAR5(JL)
          ZTSTAR(JL)=PTSTAR(JL)
        ELSE
          ZTSTAR5(JL)=0.5*(ZTX+PTSTAR5(JL))
          ZTSTAR(JL)=0.5*PTSTAR(JL)
        ENDIF

        IF(ZTX.GT.ZTSTAR5(JL) .AND. PT05(JL).GT.ZTX) THEN
          ZT05=ZTX
          ZT0=0.
        ELSEIF(ZTX.LE.ZTSTAR5(JL) .AND. PT05(JL).GT.ZTSTAR5(JL)) THEN
          ZT05=ZTSTAR5(JL)
          ZT0=ZTSTAR(JL)
        ELSE
          ZT05=PT05(JL)
          ZT0=PT0(JL)
        ENDIF

        ZOROG=SIGN(MAX(1.,ABS(POROG(JL))),POROG(JL))
        ZALPHA5(JL)=RD*(ZT05-ZTSTAR5(JL))/ZOROG
        ZALPHA(JL)=RD*(ZT0-ZTSTAR(JL))/ZOROG
      ENDDO

!*       1.2   COMPUTATION OF MSL PRESSURE.

      DO JL=KSTART,KPROF
        IF (ABS(POROG(JL)).GE.0.001) THEN
          ZX5=POROG(JL)/(RD*ZTSTAR5(JL))
          ZX=-POROG(JL)/(RD*ZTSTAR5(JL)*ZTSTAR5(JL))*ZTSTAR(JL)
          ZY5=ZALPHA5(JL)*ZX5
          ZY=ZALPHA5(JL)*ZX
     &     +ZX5*ZALPHA(JL)
          ZY25=ZY5*ZY5
          ZY2=2.*ZY5*ZY
          PMSLPPP(JL)=EXP(ZX5*(1.-0.5*ZY5+1./3.*ZY25))
     &     *(PRPRESS(JL)
     &     +PRPRESS5(JL)*((1.-0.5*ZY5+1./3.*ZY25)*ZX
     &     +(-0.5*ZX5)*ZY
     &     +(1./3.*ZX5)*ZY2 ))
        ELSE
          PMSLPPP(JL)=PRPRESS(JL)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PPPMERTL
