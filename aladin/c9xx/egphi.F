      SUBROUTINE EGPHI  (KPROMA,KSTART,KPROF ,KFLEV,PVC   ,PVBH
     &                  ,PRT   ,PRTL  ,PRTM  ,PREL ,PREM
     &                  ,PRPRE ,PRPP  ,PLNPR ,PALPH,POROGL,POROGM
     &                  ,PGPHL ,PGPHM
     &                  )


      USE YOMDYN   , ONLY : NDLNPR

#ifdef DOC
!**** *EGPHI* - Computation of half-level gradient of geopotential

!     Purpose.
!     --------
!               Computaion of half-level gradient of geopotential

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
!     PGPHL (KPROMA,  KFLEV) :  zonal comp. of geop. gradient
!     PGPHM (KPROMA,  KFLEV) :  meridional comp. of geop. gradient

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Local variables :
!     -----------------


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


      REAL PVC          (KFLEV)  , PVBH         (0:KFLEV)
      REAL PRT   (KPROMA,KFLEV)
      REAL PRTL  (KPROMA,KFLEV)  , PRTM  (KPROMA,  KFLEV)
      REAL PREL  (KPROMA)        , PREM  (KPROMA)
      REAL PRPRE (KPROMA,KFLEV)  , PRPP  (KPROMA,  KFLEV)
      REAL PLNPR (KPROMA,KFLEV)  , PALPH (KPROMA,  KFLEV)
      REAL POROGL(KPROMA)        , POROGM(KPROMA)

      REAL PGPHL (KPROMA,0:KFLEV), PGPHM(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------

!*       1.    SUMMATION OF GRAD(PHI)
!              ----------------------

      DO JROF=KSTART,KPROF
        PGPHL(JROF,KFLEV)=POROGL(JROF)
        PGPHM(JROF,KFLEV)=POROGM(JROF)
      ENDDO

      IF(NDLNPR.EQ.0) THEN

        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)
            PGPHL(JROF,JLEV-1)= PGPHL(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)
     &       -ZGT*PREL(JROF)
            PGPHM(JROF,JLEV-1)= PGPHM(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)
     &       -ZGT*PREM(JROF)
          ENDDO
        ENDDO

      ELSEIF(NDLNPR.EQ.1) THEN

        DO JLEV=KFLEV,2,-1
          DO JROF=KSTART,KPROF
            ZGT=PRT(JROF,JLEV)*PVC(JLEV)*PRPP(JROF,JLEV)*(1.+0.5*
     &       PLNPR(JROF,JLEV)-PALPH(JROF,JLEV))
            PGPHL(JROF,JLEV-1)= PGPHL(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTL(JROF,JLEV)
     &       -ZGT*PREL(JROF)
            PGPHM(JROF,JLEV-1)= PGPHM(JROF,JLEV)
     &       +PLNPR(JROF,JLEV)*PRTM(JROF,JLEV)
     &       -ZGT*PREM(JROF)
          ENDDO
        ENDDO

      ENDIF

      DO JROF=KSTART,KPROF
        PGPHL(JROF,0)= PGPHL(JROF,1)
     &   +PLNPR(JROF,1)*PRTL(JROF,1)
        PGPHM(JROF,0)= PGPHM(JROF,1)
     &   +PLNPR(JROF,1)*PRTM(JROF,1)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EGPHI
