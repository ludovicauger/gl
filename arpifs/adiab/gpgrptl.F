      SUBROUTINE GPGRPTL(KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH
     &                  ,PRT5  ,PRT5L  ,PRT5M ,PRE5L ,PRE5M
     &                  ,PRPRE5,PRPP5  ,PLNPR5,PALPH5
     &                  ,PRT   ,PRTL   ,PRTM  ,PREL  ,PREM
     &                  ,PRPRE ,PRPP   ,PLNPR ,PALPH
     &                  ,PSGRTL,PSGRTM
     &                  )


      USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRPTL* - Computation of the pressure force

!     Purpose.
!     --------
!               Computaion of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRPTL(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 :  horizontal dimension
!     KSTART                 :  start of the packet
!     KPROF                  :  working length
!     KFLEV                  :  number of levels
!     PVC            (KFLEV) :  VA(J)*VB(J-1)-VA(J-1)*VB(J)
!     PVBH         (0:KFLEV) :  VB
!     PRT   (KPROMA,  KFLEV) :  R(air)*temperature
!     PRTL  (KPROMA,  KFLEV) :  zonal component of GRAD(RT)
!     PRTM  (KPROMA,  KFLEV) :  meridional component of GRAD(RT)
!     PREL  (KPROMA)         :  zonal gradient of surface pressure
!     PREM  (KPROMA)         :  meridional gradient of surface pressure
!     PRPRE (KPROMA   KFLEV) :  1./ Pl
!     PRPP  (KPROMA   KFLEV) :  1./ Pl.Pl-1
!     PLNPR (KPROMA   KFLEV) :  Log of Pl/Pl-1
!     PALPH (KPROMA   KFLEV) :  alpha l
!     POROGL(KPROMA)         :  zonal gradient of orography
!     POROGM(KPROMA)         :  meridional gradient of orography
!     PSGRTL(KPROMA,  KFLEV) :  zonal comp. of pressure gradient force
!     PSGRTM(KPROMA,  KFLEV) :  meridional comp. of pressure gradient force

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------

!          ZGPHL(KFLEV)     : GRAD(PHI) zonal component
!          ZGPHM(KFLEV)     : GRAD(PHI) meridional component

!     Reference.
!     ----------
!        See  documentation Arpege ALGORITHME CHAPITRE 6 paragraphe 6

!     Author.
!     -------
!        Florence Rabier

!     Modifications.
!     --------------
!        Original : 91-11-01
!        Modification: 92-04-10 loop indexes
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PVC          (KFLEV), PVBH         (0:KFLEV)
      REAL PRT5  (KPROMA,KFLEV)
      REAL PRT5L (KPROMA,KFLEV), PRT5M (KPROMA,  KFLEV)
      REAL PRE5L (KPROMA)      , PRE5M (KPROMA)
      REAL PRPRE5(KPROMA,KFLEV), PRPP5 (KPROMA,  KFLEV)
      REAL PLNPR5(KPROMA,KFLEV), PALPH5(KPROMA,  KFLEV)
      REAL PRT   (KPROMA,KFLEV)
      REAL PRTL  (KPROMA,KFLEV), PRTM  (KPROMA,  KFLEV)
      REAL PREL  (KPROMA)      , PREM  (KPROMA)
      REAL PRPRE (KPROMA,KFLEV), PRPP  (KPROMA,  KFLEV)
      REAL PLNPR (KPROMA,KFLEV), PALPH (KPROMA,  KFLEV)

      REAL PSGRTL(KPROMA,KFLEV), PSGRTM(KPROMA,  KFLEV)

!     ------------------------------------------------------------------
      REAL ZGPHL(KPROMA,KFLEV), ZGPHM(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    SUM FOR GRAD(PHI)
!              -----------------

      DO JROF=KSTART,KPROF
        ZGPHL(JROF,KFLEV)=0.
        ZGPHM(JROF,KFLEV)=0.
      ENDDO

      IF(NDLNPR.EQ.0) THEN
        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
            ZGT = PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)
     &       +PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
            ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)
     &       +PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)
     &       -ZGT5*PREL (JROF)
     &       -ZGT *PRE5L(JROF)
            ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)
     &       +PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)
     &       -ZGT5*PREM (JROF)
     &       -ZGT *PRE5M(JROF)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*(1.+
     &       0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
            ZGT = (PRT5(JROF,JLEV)*PVC(JLEV)*PRPP (JROF,JLEV)
     &       +PRT (JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV))*(1.+
     &       0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))   +
     &       PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*
     &       (0.5*PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))
            ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*PRTL (JROF,JLEV)
     &       +PLNPR (JROF,JLEV)*PRT5L(JROF,JLEV)
     &       -ZGT5*PREL (JROF)
     &       -ZGT *PRE5L(JROF)
            ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*PRTM (JROF,JLEV)
     &       +PLNPR (JROF,JLEV)*PRT5M(JROF,JLEV)
     &       -ZGT5*PREM (JROF)
     &       -ZGT *PRE5M(JROF)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE GLOBAL TERM
!              ------------------------------

      IF(NDLNPR.EQ.0) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRT5= PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
            ZRT = PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE (JROF,JLEV)
     &       +PRT (JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
            PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)
     &       +PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)
     &       +ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)
            PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)
     &       +PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)
     &       +ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRDELP5 = SQRT(PRPP5(JROF,JLEV))/PLNPR5(JROF,JLEV)
            ZRDELP  = -PLNPR(JROF,JLEV)*SQRT(PRPP5(JROF,JLEV))
     &       /PLNPR5(JROF,JLEV)**2 +0.5*PRPP(JROF,JLEV)
     &       /(SQRT(PRPP5(JROF,JLEV))*PLNPR5(JROF,JLEV))
            ZRT5= PRT5(JROF,JLEV)*(PVBH(JLEV)+(0.5*PLNPR5(JROF,JLEV)
     &       -PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)*PRPRE5(JROF,JLEV)
            ZRT = (PRT5(JROF,JLEV)*PRPRE (JROF,JLEV)
     &       +PRT (JROF,JLEV)*PRPRE5(JROF,JLEV))*(PVBH(JLEV)+(0.5*
     &       PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)+
     &       PRT5(JROF,JLEV)*PRPRE5(JROF,JLEV)*((0.5*PLNPR(JROF,JLEV)-
     &       PALPH(JROF,JLEV))*PVC(JLEV)*ZRDELP5+(0.5*
     &       PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP)
            PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PRTL (JROF,JLEV)
     &       +PALPH (JROF,JLEV)*PRT5L(JROF,JLEV)
     &       +ZRT5*PREL (JROF) +ZRT*PRE5L(JROF)
            PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PRTM (JROF,JLEV)
     &       +PALPH (JROF,JLEV)*PRT5M(JROF,JLEV)
     &       +ZRT5*PREM (JROF) +ZRT*PRE5M(JROF)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPGRPTL
