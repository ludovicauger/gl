      SUBROUTINE GPGRPAD(KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH
     &                  ,PRT5  ,PRT5L  ,PRT5M ,PRE5L ,PRE5M
     &                  ,PRPRE5,PRPP5  ,PLNPR5,PALPH5
     &                  ,PRT   ,PRTL   ,PRTM  ,PREL  ,PREM
     &                  ,PRPRE ,PRPP   ,PLNPR ,PALPH
     &                  ,PSGRTL,PSGRTM
     &                  )


      USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRPAD* - Computation of the pressure force

!     Purpose.
!     --------
!               Computaion of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRPAD(...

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

!*       0.    INITIALISATION OF LOCAL ARRAYS
!              ------------------------------
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZGPHL(JROF,JLEV)=0.
          ZGPHM(JROF,JLEV)=0.
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE GLOBAL TERM
!              ------------------------------

      IF(NDLNPR.EQ.0) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRT5= PRT5(JROF,JLEV)*PVBH(JLEV)*PRPRE5(JROF,JLEV)
            ZGPHM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PSGRTM(JROF,JLEV)
            PRTM (JROF,JLEV)= PRTM (JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PSGRTM(JROF,JLEV)
            PREM (JROF     )= PREM (JROF     )
     &       +ZRT5 *PSGRTM(JROF,JLEV)
            PALPH(JROF,JLEV)= PALPH(JROF,JLEV)
     &       +PRT5M (JROF,JLEV)*PSGRTM(JROF,JLEV)
            ZRT= PRE5M(JROF)*PSGRTM(JROF,JLEV)
            PSGRTM(JROF,JLEV)= 0.
            ZGPHL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PSGRTL(JROF,JLEV)
            PRTL (JROF,JLEV)= PRTL (JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PSGRTL(JROF,JLEV)
            PREL (JROF     )= PREL (JROF     )
     &       +ZRT5 *PSGRTL(JROF,JLEV)
            PALPH(JROF,JLEV)= PALPH(JROF,JLEV)
     &       +PRT5L (JROF,JLEV)*PSGRTL(JROF,JLEV)
            ZRT= ZRT + PRE5L(JROF)*PSGRTL(JROF,JLEV)
            PSGRTL(JROF,JLEV)= 0.
            PRPRE(JROF,JLEV)= PRPRE(JROF,JLEV)
     &       +PRT5  (JROF,JLEV)*PVBH(JLEV)*ZRT
            PRT  (JROF,JLEV)= PRT  (JROF,JLEV)
     &       +PRPRE5(JROF,JLEV)*PVBH(JLEV)*ZRT
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRDELP5=SQRT(PRPP5(JROF,JLEV))/PLNPR5(JROF,JLEV)
            ZRT5= PRT5(JROF,JLEV)*(PVBH(JLEV)+(0.5*PLNPR5(JROF,JLEV)
     &       -PALPH5(JROF,JLEV))*PVC(JLEV)*ZRDELP5)*PRPRE5(JROF,JLEV)
            ZGPHM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PSGRTM(JROF,JLEV)
            PRTM (JROF,JLEV)= PRTM (JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PSGRTM(JROF,JLEV)
            PREM (JROF     )= PREM (JROF     )
     &       +ZRT5 *PSGRTM(JROF,JLEV)
            PALPH(JROF,JLEV)= PALPH(JROF,JLEV)
     &       +PRT5M (JROF,JLEV)*PSGRTM(JROF,JLEV)
            ZRT= PRE5M(JROF)*PSGRTM(JROF,JLEV)
            PSGRTM(JROF,JLEV)= 0.
            ZGPHL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PSGRTL(JROF,JLEV)
            PRTL (JROF,JLEV)= PRTL (JROF,JLEV)
     &       +PALPH5(JROF,JLEV)*PSGRTL(JROF,JLEV)
            PREL (JROF     )= PREL (JROF     )
     &       +ZRT5 *PSGRTL(JROF,JLEV)
            PALPH(JROF,JLEV)= PALPH(JROF,JLEV)
     &       +PRT5L (JROF,JLEV)*PSGRTL(JROF,JLEV)
            ZRT= ZRT + PRE5L(JROF)*PSGRTL(JROF,JLEV)
            PSGRTL(JROF,JLEV)= 0.
            PRPRE(JROF,JLEV)= PRPRE(JROF,JLEV)
     &       +PRT5  (JROF,JLEV)*ZRT*(PVBH(JLEV)+(0.5
     &       *PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
     &       *PVC(JLEV)*ZRDELP5)
            PRT  (JROF,JLEV)= PRT  (JROF,JLEV)
     &       +PRPRE5(JROF,JLEV)*ZRT*(PVBH(JLEV)+(0.5
     &       *PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
     &       *PVC(JLEV)*ZRDELP5)
            PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+ZRT*PRPRE5(JROF,JLEV)
     &       *PRT5(JROF,JLEV)*0.5*PVC(JLEV)*ZRDELP5
            PALPH(JROF,JLEV)=PALPH(JROF,JLEV)-ZRT*PRPRE5(JROF,JLEV)
     &       *PRT5(JROF,JLEV)*PVC(JLEV)*ZRDELP5
            ZRDELP=ZRT*PRPRE5(JROF,JLEV)*PRT5(JROF,JLEV)
     &       *(0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
     &       *PVC(JLEV)
            PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)-ZRDELP*SQRT(PRPP5(JROF,
     &       JLEV))
     &       /PLNPR5(JROF,JLEV)**2
            PRPP(JROF,JLEV)=PRPP(JROF,JLEV)+0.5*ZRDELP/(PLNPR5(JROF,
     &       JLEV)
     &       *SQRT(PRPP5(JROF,JLEV)))
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       1.    SUM FOR GRAD(PHI)
!              -----------------

      IF(NDLNPR.EQ.0) THEN

        DO JLEV=2,KFLEV
          DO JROF=KSTART,KPROF
            ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)
            ZGPHM (JROF,JLEV)= ZGPHM(JROF,JLEV) +ZGPHM(JROF,JLEV-1)
            PRTM  (JROF,JLEV)= PRTM  (JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*ZGPHM(JROF,JLEV-1)
            PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)
     &       +PRT5M (JROF,JLEV)*ZGPHM(JROF,JLEV-1)
            PREM  (JROF     )= PREM  (JROF     )
     &       -ZGT5*ZGPHM(JROF,JLEV-1)
            ZGT= - PRE5M(JROF)*ZGPHM(JROF,JLEV-1)
            ZGPHL (JROF,JLEV)= ZGPHL(JROF,JLEV) +ZGPHL(JROF,JLEV-1)
            PRTL  (JROF,JLEV)= PRTL  (JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*ZGPHL(JROF,JLEV-1)
            PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)
     &       +PRT5L (JROF,JLEV)*ZGPHL(JROF,JLEV-1)
            PREL  (JROF     )= PREL  (JROF     )
     &       -ZGT5*ZGPHL(JROF,JLEV-1)
            ZGT=ZGT- PRE5L(JROF)*ZGPHL(JROF,JLEV-1)
            PRPP  (JROF,JLEV)= PRPP  (JROF,JLEV)
     &       +PVC(JLEV)*PRT5(JROF,JLEV)*ZGT
            PRT   (JROF,JLEV)= PRT   (JROF,JLEV)
     &       +PVC(JLEV)*PRPP5(JROF,JLEV)*ZGT
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=2,KFLEV
          DO JROF=KSTART,KPROF
            ZGT5= PRT5(JROF,JLEV)*PVC(JLEV)*PRPP5(JROF,JLEV)*(1.
     &       +0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
            ZGPHM (JROF,JLEV)= ZGPHM(JROF,JLEV) +ZGPHM(JROF,JLEV-1)
            PRTM  (JROF,JLEV)= PRTM  (JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*ZGPHM(JROF,JLEV-1)
            PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)
     &       +PRT5M (JROF,JLEV)*ZGPHM(JROF,JLEV-1)
            PREM  (JROF     )= PREM  (JROF     )
     &       -ZGT5*ZGPHM(JROF,JLEV-1)
            ZGT= - PRE5M(JROF)*ZGPHM(JROF,JLEV-1)
            ZGPHL (JROF,JLEV)= ZGPHL(JROF,JLEV) +ZGPHL(JROF,JLEV-1)
            PRTL  (JROF,JLEV)= PRTL  (JROF,JLEV)
     &       +PLNPR5(JROF,JLEV)*ZGPHL(JROF,JLEV-1)
            PLNPR (JROF,JLEV)= PLNPR (JROF,JLEV)
     &       +PRT5L (JROF,JLEV)*ZGPHL(JROF,JLEV-1)
            PREL  (JROF     )= PREL  (JROF     )
     &       -ZGT5*ZGPHL(JROF,JLEV-1)
            ZGT=ZGT- PRE5L(JROF)*ZGPHL(JROF,JLEV-1)
            PRPP  (JROF,JLEV)= PRPP  (JROF,JLEV)
     &       +PVC(JLEV)*PRT5(JROF,JLEV)*ZGT
     &       *(1.+0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
            PRT   (JROF,JLEV)= PRT   (JROF,JLEV)
     &       +PVC(JLEV)*PRPP5(JROF,JLEV)*ZGT
     &       *(1.+0.5*PLNPR5(JROF,JLEV)-PALPH5(JROF,JLEV))
            PLNPR(JROF,JLEV)=PLNPR(JROF,JLEV)+0.5*ZGT*PVC(JLEV)
     &       *PRPP5(JROF,JLEV)*PRT5(JROF,JLEV)
            PALPH(JROF,JLEV)=PALPH(JROF,JLEV)-ZGT*PVC(JLEV)
     &       *PRPP5(JROF,JLEV)*PRT5(JROF,JLEV)
          ENDDO
        ENDDO

      ENDIF

      DO JROF=KSTART,KPROF
        ZGPHL(JROF,KFLEV)=0.
        ZGPHM(JROF,KFLEV)=0.
      ENDDO
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPGRPAD
