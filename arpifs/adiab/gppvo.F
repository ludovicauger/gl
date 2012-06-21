      SUBROUTINE GPPVO(KPROMA,KSTART,KPROF,KFLEV
     &                ,PRESF,PRDELP,PKAP,PRCORI
     &                ,PVOR,PU,PV,PT,PTM,PTL,PSP,PSPM,PSPL,PVO,PTETA)

!**** *GPPVO* - COMPUTES POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE.

!     PURPOSE.
!     --------
!           COMPUTES POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE

!**   INTERFACE.
!     ----------
!        *CALL* *GPPVO(KPROMA,KSTART,KPROF,KFLEV
!                     ,PRESF,PRDELP,PKAP,PRCORI
!                     ,PVOR,PU,PV,PT,PTM,PTL,PSP,PSPM,PSPL,PVO,PTETA)

!        EXPLICIT ARGUMENTS :
!        --------------------

!         KPROMA                - HORIZONTAL DIMENSIONING           (INPUT)
!         KSTART to KPROF       - DEPTH OF WORK                     (INPUT)
!         KFLEV                 - NUMBER OF LEVELS                  (INPUT)
!         PRESF(KPROMA,KFLEV)   - PRESSURE ON FULL LEVELS
!                                 PREVIOUSLY COMPUTED BY GPPRE      (INPUT)
!         PRDELP(KPROMA,KFLEV)  - 1./DELTA P ON FULL LEVELS,
!                                 PREVIOUSLY COMPUTED BY GPXYB      (INPUT)
!         PKAP(KPROMA,KFLEV)    - KAPPA, PREV. COMPUTED BY GPRCP    (INPUT)
!         PRCORI(KPROMA,KFLEV)  - CORIOLIS                          (INPUT)
!         PVOR(KPROMA,KFLEV)    - VORTICITY                         (INPUT)
!         PU(KPROMA,KFLEV)      - U COMPONENT OF THE WIND           (INPUT)
!         PV(KPROMA,KFLEV)      - V COMPONENT OF THE WIND           (INPUT)
!         PT(KPROMA,KFLEV)      - TEMPERATURE                       (INPUT)
!         PTM(KPROMA,KFLEV)     - N.S GRADIENT OF TEMPERATURE       (INPUT)
!         PTL(KPROMA,KFLEV)     - E.O GRADIENT OF TEMPERATURE       (INPUT)
!         PSP(KPROMA)           - SURFACE PRESSURE                  (INPUT)
!         PSPM(KPROMA)          - N.S GRADIENT OF SURFACE PRESSURE  (INPUT)
!         PSPL(KPROMA)          - E.O GRADIENT OF SURFACE PRESSURE  (INPUT)

!         PVO(KPROMA,KFLEV)     - POTENTIAL VORTICITY               (OUTPUT)
!         PTETA(KPROMA,KFLEV)   - POTENTIAL TEMPERATURE             (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,PARDIM,YOMDIM,YOMGEM.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       None.
!       Called by CPG.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!        Modified by K. YESSAD (METEO-FRANCE CNRM/GMAP) 03/03/92.
!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RATM
      USE YOMGEM   , ONLY : VBH

      IMPLICIT LOGICAL (L)
!     INPUT:
      REAL PRESF(KPROMA,KFLEV)
      REAL PRDELP(KPROMA,KFLEV)
      REAL PKAP(KPROMA,KFLEV)
      REAL PRCORI(KPROMA)
      REAL PVOR(KPROMA,KFLEV)
      REAL PU(KPROMA,KFLEV)
      REAL PV(KPROMA,KFLEV)
      REAL PT(KPROMA,KFLEV)
      REAL PTM(KPROMA,KFLEV)
      REAL PTL(KPROMA,KFLEV)
      REAL PSP(KPROMA)
      REAL PSPM(KPROMA)
      REAL PSPL(KPROMA)
!     OUTPUT:
      REAL PVO(KPROMA,KFLEV)
      REAL PTETA(KPROMA,KFLEV)
!     LOCAL:
      REAL ZTETAL(KPROMA,KFLEV),ZTETAM(KPROMA,KFLEV)
      REAL ZPRESL(KPROMA,KFLEV),ZPRESM(KPROMA,KFLEV)
      REAL ZUZ(KPROMA,KFLEV),ZVZ(KPROMA,KFLEV),ZTETAZ(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    COMPUTES PRESSURE W-E AND N-S DERIVATIVES.
!              ------------------------------------------

      DO JLEV=1,KFLEV
        ZVBF=(VBH(JLEV-1)+VBH(JLEV))*.5
        DO JROF=KSTART,KPROF
          ZPRESM(JROF,JLEV) = ZVBF*PSPM(JROF)
          ZPRESL(JROF,JLEV) = ZVBF*PSPL(JROF)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       2. COMPUTES POTENTIAL TEMPERATURE AND ITS W-E AND N-S DERIVATIVE.
!           --------------------------------------------------------------

      ZUSRATM=1./RATM
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZUSPT  = 1./PT(JROF,JLEV)
          ZKSPRES= PKAP(JROF,JLEV)/PRESF(JROF,JLEV)
          PTETA(JROF,JLEV)=
     &     +PT(JROF,JLEV)*(PRESF(JROF,JLEV)*ZUSRATM)**(-PKAP(JROF,JLEV))
          ZTETAM(JROF,JLEV)=PTETA(JROF,JLEV)*
     &     (PTM(JROF,JLEV)*ZUSPT-ZKSPRES*ZPRESM(JROF,JLEV))
          ZTETAL(JROF,JLEV)=PTETA(JROF,JLEV)*
     &     (PTL(JROF,JLEV)*ZUSPT-ZKSPRES*ZPRESL(JROF,JLEV))
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTES VERTICAL GRADIENTS.
!              ----------------------------

!     --- LEVELS 2 TO KFLEV-1 ----
      ZGS2 = RG*.5
      DO JLEV=2,KFLEV-1
        DO JROF=KSTART,KPROF
          ZGS2DP=ZGS2*PRDELP(JROF,JLEV)
          ZUZ   (JROF,JLEV)=(PU   (JROF,JLEV+1)-PU   (JROF,JLEV-1))*
     &     ZGS2DP
          ZVZ   (JROF,JLEV)=(PV   (JROF,JLEV+1)-PV   (JROF,JLEV-1))*
     &     ZGS2DP
          ZTETAZ(JROF,JLEV)=(PTETA(JROF,JLEV+1)-PTETA(JROF,JLEV-1))*
     &     ZGS2DP
        ENDDO
      ENDDO
!     --- LEVELS 1 AND KFLEV ----
      DO JROF=KSTART,KPROF
        ZGSDPT=RG*PRDELP(JROF,1)
        ZUZ   (JROF,1)=(PU   (JROF,2)-PU   (JROF,1))*ZGSDPT
        ZVZ   (JROF,1)=(PV   (JROF,2)-PV   (JROF,1))*ZGSDPT
        ZTETAZ(JROF,1)=(PTETA(JROF,2)-PTETA(JROF,1))*ZGSDPT
        ZGSDPB=RG*PRDELP(JROF,KFLEV)
        ZUZ   (JROF,KFLEV)=(PU   (JROF,KFLEV)-PU   (JROF,KFLEV-1))*
     &   ZGSDPB
        ZVZ   (JROF,KFLEV)=(PV   (JROF,KFLEV)-PV   (JROF,KFLEV-1))*
     &   ZGSDPB
        ZTETAZ(JROF,KFLEV)=(PTETA(JROF,KFLEV)-PTETA(JROF,KFLEV-1))*
     &   ZGSDPB
      ENDDO

!     ------------------------------------------------------------------

!*       4.    COMPUTES POTENTIAL VORTICITY.
!              -----------------------------

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVO(JROF,JLEV)=
     &     -(PVOR(JROF,JLEV)+PRCORI(JROF))*ZTETAZ(JROF,JLEV)
     &     +ZVZ(JROF,JLEV)*ZTETAL(JROF,JLEV)
     &     -ZUZ(JROF,JLEV)*ZTETAM(JROF,JLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPPVO
