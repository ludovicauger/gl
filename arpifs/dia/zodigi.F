      SUBROUTINE ZODIGI(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF
     &                 ,PDELP,PGM,PGEMU,PGECLO,PGESLO
     &                 ,PHIF,PKE,PR,PT,PTETA,PCP,PU,PV,PVO)


      USE YOMDIM   , ONLY : LVOR
      USE YOMCST   , ONLY : ROMEGA   ,RA       ,RG
      USE YOMGEM   , ONLY : NLOEN
      USE YOMZDI   , ONLY : AZIMAS   ,AZIPNE   ,AZIKNE   ,AZIMC1   ,
     &            AZIMC2   ,AZIMC3   ,AZIENT   ,AZIPTE   ,AZIPVO

#ifdef DOC

!**** *ZODIGI* - ZONAL DIAGNOSTICS OF GLOBAL INVARIANTS

!     Purpose.
!     --------
!           ZONAL DIAGNOSTICS OF GLOBAL INVARIANTS

!**   Interface.
!     ----------
!        *CALL* *ZODIGI(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF
!                      ,PDELP,PGM,PGEMU,PGECLO,PGESLO
!                      ,PHIF,PKE,PR,PT,PTETA,PCP,PU,PV,PVO)

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KSTART,KPROF           - HORIZONTAL DIMENSION OF WORK         (INPUT)
!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL): FOR LATITUDE JGL       (INPUT)
!                                (JLON=0,JGL) <-> (JROF=KSTABUF(JGL)).
!       PGM(KPROMA)            - MAP FACTOR.                          (INPUT)
!       PGEMU (KPROMA)         - COS(LATITUDE)                        (INPUT)
!       PGECLO(KPROMA)         - COS(LONGITUDE)                       (INPUT)
!       PGESLO(KPROMA)         - SIN(LONGITUDE)                       (INPUT)
!       PDELP(KPROMA,KFLEV)    - PRESSURE DIFFERENCES ACROSS LAYERS   (INPUT)
!       PHIF (KPROMA,KFLEV)    - GEOPOTENTIEL ON FULL LEVELS          (INPUT)
!       PKE  (KPROMA,KFLEV)    - KINETIC ENERGY                       (INPUT)
!       PR   (KPROMA,KFLEV)    - R (AIR CONSTANT)                     (INPUT)
!       PT   (KPROMA,KFLEV)    - TEMPERATURE ON FULL LEVELS           (INPUT)
!       PTETA(KPROMA,KFLEV)    - POTENTIAL TEMPERATURE                (INPUT)
!       PCP  (KPROMA,KFLEV)    - CP                                   (INPUT)
!       PU   (KPROMA,KFLEV)    - U (WIND)                             (INPUT)
!       PV   (KPROMA,KFLEV)    - V (WIND)                             (INPUT)
!       PVO  (KPROMA,KFLEV)    - POTENTIAL VORTICITY                  (INPUT)

!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by CPG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified by K. YESSAD 03/03/1992.
!        Modified by C.Dreveton 92-05-25
!        Modified by K. YESSAD 30/12/1993: (adding map factor).
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGL1:KGL2)
      REAL PGM(KPROMA)
      REAL PGEMU (KPROMA)
      REAL PGESLO(KPROMA)
      REAL PGECLO(KPROMA)
      REAL PDELP(KPROMA,KFLEV)
      REAL PHIF (KPROMA,KFLEV)
      REAL PKE  (KPROMA,KFLEV)
      REAL PR   (KPROMA,KFLEV)
      REAL PT   (KPROMA,KFLEV)
      REAL PTETA(KPROMA,KFLEV)
      REAL PCP  (KPROMA,KFLEV)
      REAL PU   (KPROMA,KFLEV)
      REAL PV   (KPROMA,KFLEV)
      REAL PVO  (KPROMA,KFLEV)
!     LOCAL:
      REAL ZIMAS (KPROMA,KFLEV)
      REAL ZIPNE (KPROMA,KFLEV)
      REAL ZIKNE (KPROMA,KFLEV)
      REAL ZIMC1 (KPROMA,KFLEV)
      REAL ZIMC2 (KPROMA,KFLEV)
      REAL ZIMC3 (KPROMA,KFLEV)
      REAL ZIPTE (KPROMA,KFLEV)
      REAL ZIENT (KPROMA,KFLEV)
      REAL ZIPVO (KPROMA,KFLEV)

!     1. COMPUTES AUXILLARY ARRAYS:


      ZOMEGRA=ROMEGA*RA

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZDPSM2=PDELP(JROF,JLEV)/(PGM(JROF)**2)
          ZIMAS(JROF,JLEV)=ZDPSM2
          ZIPNE(JROF,JLEV)=ZDPSM2*( (PCP(JROF,JLEV)
     &     -PR(JROF,JLEV))*PT(JROF,JLEV)+PHIF(JROF,JLEV) )
          ZIKNE(JROF,JLEV)=ZDPSM2*PKE(JROF,JLEV)
          ZUU=RA*(PU(JROF,JLEV)
     &     +ZOMEGRA*SQRT(1.-PGEMU(JROF)*PGEMU(JROF)))
          ZVV=RA* PV(JROF,JLEV)
          ZIMC1(JROF,JLEV)=ZDPSM2*ZUU*SQRT(1.-PGEMU(JROF)*PGEMU(JROF))
          ZIMC2(JROF,JLEV)=ZDPSM2*(-ZUU*PGEMU(JROF)*PGESLO(JROF)
     &     -ZVV*PGECLO(JROF))
          ZIMC3(JROF,JLEV)=ZDPSM2*(-ZUU*PGEMU(JROF)*PGECLO(JROF)
     &     +ZVV*PGESLO(JROF))
          ZIPTE(JROF,JLEV)=ZDPSM2*PTETA(JROF,JLEV)
          ZIENT(JROF,JLEV)=ZDPSM2*PCP(JROF,JLEV)*LOG(PTETA(JROF,JLEV))
          IF (LVOR) ZIPVO(JROF,JLEV)=ZDPSM2*PVO(JROF,JLEV)
        ENDDO
      ENDDO

!     2: ZONAL DIAGNOSTICS:


      DO JLEV=1,KFLEV
        DO JGL=KGL1,KGL2
          IROFS=KSTABUF(JGL)+1
          AZIMAS(JLEV,JGL)=SSUM(NLOEN(JGL),ZIMAS(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIPNE(JLEV,JGL)=SSUM(NLOEN(JGL),ZIPNE(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIKNE(JLEV,JGL)=SSUM(NLOEN(JGL),ZIKNE(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIMC1(JLEV,JGL)=SSUM(NLOEN(JGL),ZIMC1(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIMC2(JLEV,JGL)=SSUM(NLOEN(JGL),ZIMC2(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIMC3(JLEV,JGL)=SSUM(NLOEN(JGL),ZIMC3(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIPTE(JLEV,JGL)=SSUM(NLOEN(JGL),ZIPTE(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))
          AZIENT(JLEV,JGL)=SSUM(NLOEN(JGL),ZIENT(IROFS,JLEV),1)
     &     /(RG*REAL(NLOEN(JGL)))

          IF (LVOR) THEN
            AZIPVO(JLEV,JGL)=SSUM(NLOEN(JGL),ZIPVO(IROFS,JLEV),1)
     &       /(RG*REAL(NLOEN(JGL)))
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ZODIGI
