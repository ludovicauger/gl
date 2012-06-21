      SUBROUTINE GPGRP  (KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH
     &                  ,PRT   ,PRTL  ,PRTM  ,PREL ,PREM
     &                  ,PRPRE ,PRPP  ,PLNPR ,PALPH,POROGL,POROGM
     &                  ,PSGRTL,PSGRTM
     &                  )


      USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *GPGRP* - Computation of the pressure force

!     Purpose.
!     --------
!               Computaion of the pressure force

!**   Interface.
!     ----------
!        *CALL* *GPGRP(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 :  horizontal dimension
!     KSTART                 :  start of work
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
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PVC          (KFLEV), PVBH         (0:KFLEV)
      REAL PRT   (KPROMA,KFLEV)
      REAL PRTL  (KPROMA,KFLEV), PRTM  (KPROMA,  KFLEV)
      REAL PREL  (KPROMA)      , PREM  (KPROMA)
      REAL PRPRE (KPROMA,KFLEV), PRPP  (KPROMA,  KFLEV)
      REAL PLNPR (KPROMA,KFLEV), PALPH (KPROMA,  KFLEV)
      REAL POROGL(KPROMA)      , POROGM(KPROMA)

      REAL PSGRTL(KPROMA,KFLEV), PSGRTM(KPROMA,  KFLEV)

!     ------------------------------------------------------------------

      REAL ZGPHL(KPROMA,KFLEV), ZGPHM(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

      DO JROF=KSTART,KPROF
        ZGPHL(JROF,KFLEV)=POROGL(JROF)
        ZGPHM(JROF,KFLEV)=POROGM(JROF)
      ENDDO

      IF(NDLNPR.EQ.0) THEN

        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)
            ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)
     &       -ZGT*PREL(JROF)
            ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)
     &       -ZGT*PREM(JROF)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)*(1.+0.5*
     &       PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))
            ZGPHL(JROF,JLEV-1)= ZGPHL(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)
     &       -ZGT*PREL(JROF)
            ZGPHM(JROF,JLEV-1)= ZGPHM(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)
     &       -ZGT*PREM(JROF)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       2.    FINAL TERM COMPUTATION
!              ----------------------

      IF(NDLNPR.EQ.0) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRT=PRT(JROF,JLEV)*PVBH(JLEV)*PRPRE(JROF,JLEV)
            PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PALPH(JROF,JLEV)
     &       *PRTL(JROF,JLEV)+ZRT*PREL(JROF)
            PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PALPH(JROF,JLEV)
     &       *PRTM(JROF,JLEV)+ZRT*PREM(JROF)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            ZRDELP = SQRT(PRPP(JROF,JLEV))/PLNPR(JROF,JLEV)
            ZRT=PRT(JROF,JLEV)*(PVBH(JLEV)+(0.5*PLNPR(JROF,JLEV)-
     &       PALPH(JROF,JLEV))*PVC(JLEV)*ZRDELP)*PRPRE(JROF,JLEV)
            PSGRTL(JROF,JLEV)= ZGPHL(JROF,JLEV)+PALPH(JROF,JLEV)
     &       *PRTL(JROF,JLEV)+ZRT*PREL(JROF)
            PSGRTM(JROF,JLEV)= ZGPHM(JROF,JLEV)+PALPH(JROF,JLEV)
     &       *PRTM(JROF,JLEV)+ZRT*PREM(JROF)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPGRP
