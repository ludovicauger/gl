      SUBROUTINE ZODIFF(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF,PGM
     &                 ,PDIFCQ,PDIFCS,PDIFTQ,PDIFTS
     &                 ,PFPLCL,PFPLCN,PFPLSL,PFPLSN
     &                 ,PFHP,PFDIS
     &                 ,PFRSO ,PFRTH ,PSTRCU,PSTRCV
     &                 ,PSTRDU,PSTRDV,PSTRTU,PSTRTV
     &                 ,PFCQNG,PSTRMU,PSTRMV,PFRMH ,PFCHOZ)


      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NLOEN
      USE YOMZDI   , ONLY : AZDIFCQ  ,AZDIFCS  ,AZDIFTQ  ,AZDIFTS  ,
     &            AZFPLCL  ,AZFPLCN  ,AZFPLSL  ,AZFPLSN  ,AZFRSO   ,
     &            AZFRTH   ,AZSTRCU  ,AZSTRCV  ,AZSTRDU  ,AZSTRDV  ,
     &            AZSTRTU  ,AZSTRTV  ,AZFCQNG  ,AZFCHOZ  ,AZFHP    ,
     &            AZFDIS   ,AZSTRMU  ,AZSTRMV  ,AZFRMH

#ifdef DOC

!**** *ZODIFF* - ZONAL DIAGNOSTICS OF PHYSICAL FLUXES.

!     Purpose.
!     --------
!           ZONAL DIAGNOSTICS OF PHYSICAL FLUXES.

!**   Interface.
!     ----------
!        *CALL* *ZODIFF(KPROMA,KSTART,KPROF,KFLEV,KGL1,KGL2,KSTABUF,PGM
!                      ,PDIFCQ,PDIFCS,PDIFTQ,PDIFTS
!                      ,PFPLCL,PFPLCN,PFPLSL,PFPLSN
!                      ,PFHP,PFDIS
!                      ,PFRSO ,PFRTH ,PSTRCU,PSTRCV
!                      ,PSTRDU,PSTRDV,PSTRTU,PSTRTV
!                      ,PFCQNG,PSTRMU,PSTRMV,PFRMH ,PFCHOZ)

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KSTART to KPROF        - DEPTH OF WORK                        (INPUT)
!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       KSTABUF                - KSTABUF(JGL): FOR LATITUDE JGL       (INPUT)
!                                (JLON=0,JGL) <-> (JROF=KSTABUF(JGL)).
!       PGM(KPROMA)            - MAP FACTOR.                          (INPUT)
!       FLUXES COMING FROM THE PHYSICAL PARAMETERIZATIONS:
!       PDIFCQ(KPROMA,0:KFLEV) - CONVECTIVE FLUX OF HUMIDITY          (INPUT)
!                               (EXCEPT RAIN/SNOW).
!       PDIFCS(KPROMA,0:KFLEV) - CONVECTIVE FLUX OF ENTHALPY          (INPUT)
!                               (EXCEPT RAIN/SNOW).
!       PDIFTQ(KPROMA,0:KFLEV) - TURBULENT FLUX (AND Q<0)             (INPUT)
!                                OF HUMIDITY.
!       PDIFTS(KPROMA,0:KFLEV) - TURBULENT FLUX OF ENTHALPY           (INPUT)
!                                (OR DRY STATIC ENERGY).
!       PFPLCL(KPROMA,0:KFLEV) - LIQUID CONVECTIVE RAINFALL.          (INPUT)
!       PFPLCN(KPROMA,0:KFLEV) - SOLID  CONVECTIVE RAINFALL.          (INPUT)
!       PFPLSL(KPROMA,0:KFLEV) - LIQUID STRATIFORM RAINFALL.          (INPUT)
!       PFPLSN(KPROMA,0:KFLEV) - SOLID  STRATIFORM RAINFALL.          (INPUT)
!       PFHP  (KPROMA,0:KFLEV) - ENTHALPY FLUX OF TOTAL RAIN     .    (INPUT)
!       PFDIS (KPROMA,0:KFLEV) - ENTHALPY FLUX OF DISSIPATION KE      (INPUT)
!       PFRSO (KPROMA,0:KFLEV) - SOLAR RADIATION FLUX.                (INPUT)
!       PFRTH (KPROMA,0:KFLEV) - THERMIC RADIATION FLUX.              (INPUT)
!       PSTRCU(KPROMA,0:KFLEV) - CONVECTIVE FLUX OF U-MOMENT.         (INPUT)
!       PSTRCV(KPROMA,0:KFLEV) - CONVECTIVE FLUX OF V-MOMENT.         (INPUT)
!       PSTRDU(KPROMA,0:KFLEV) - "GRAVITY WAVE DRAG" FLUX "U".        (INPUT)
!       PSTRDV(KPROMA,0:KFLEV) - "GRAVITY WAVE DRAG" FLUX "V".        (INPUT)
!       PSTRTU(KPROMA,0:KFLEV) - TURBULENT FLUX OF U-MOMENT.          (INPUT)
!       PSTRTV(KPROMA,0:KFLEV) - TURBULENT FLUX OF V-MOMENT.          (INPUT)

!       PFCQNG(KPROMA,0:KFLEV) - FICTIVE FLUX OF WATER TO CORRECT     (INPUT)
!                                NEGATIVE HUMIDITY.
!       PSTRMU(KPROMA,0:KFLEV) - MESOSPHERIC FLUX OF "U".             (INPUT)
!       PSTRMV(KPROMA,0:KFLEV) - MESOSPHERIC FLUX OF "V".             (INPUT)
!       PFRMH (KPROMA,0:KFLEV) - MESOSPHERIC FLUX OF ENTHALPY.        (INPUT)
!       PFCHOZ(KPROMA,0:KFLEV) - PHOTO-CHEMICAL FLUX OF OZON.         (INPUT)


!        Implicit arguments :   The grid-point arrays of the model.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!       None.
!       Called by CPG.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (EERM/CRMD).

!     Modifications.
!     --------------
!        Original : 91-01-03
!        Modified 91-06-10 by A.Lasserre-Bigorry (middle atmosphere model)
!        Modified 91-06-25 by A.Lasserre-Bigorry (ozone chemistry)
!        Modified 91-11-26 by J.M.Piriou         (enthalpy flux computing)
!        Modified by K. YESSAD: 04/03/1992.
!        Modified by C.Dreveton 92-05-25
!        Modified by C.Dreveton 92-06-18
!        Modified by K. YESSAD  93-12-31 (adding map factor).
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)

!     INPUT:
      INTEGER KSTABUF(KGL1:KGL2)
      REAL PGM(KPROMA)
      REAL PDIFCQ(KPROMA,0:KFLEV)
      REAL PDIFCS(KPROMA,0:KFLEV)
      REAL PDIFTQ(KPROMA,0:KFLEV)
      REAL PDIFTS(KPROMA,0:KFLEV)
      REAL PFPLCL(KPROMA,0:KFLEV)
      REAL PFPLCN(KPROMA,0:KFLEV)
      REAL PFPLSL(KPROMA,0:KFLEV)
      REAL PFPLSN(KPROMA,0:KFLEV)
      REAL PFHP  (KPROMA,0:KFLEV)
      REAL PFDIS (KPROMA,0:KFLEV)
      REAL PFRSO (KPROMA,0:KFLEV)
      REAL PFRTH (KPROMA,0:KFLEV)
      REAL PSTRCU(KPROMA,0:KFLEV)
      REAL PSTRCV(KPROMA,0:KFLEV)
      REAL PSTRDU(KPROMA,0:KFLEV)
      REAL PSTRDV(KPROMA,0:KFLEV)
      REAL PSTRTU(KPROMA,0:KFLEV)
      REAL PSTRTV(KPROMA,0:KFLEV)
      REAL PFCQNG(KPROMA,0:KFLEV)
      REAL PSTRMU(KPROMA,0:KFLEV)
      REAL PSTRMV(KPROMA,0:KFLEV)
      REAL PFRMH (KPROMA,0:KFLEV)
      REAL PFCHOZ(KPROMA,0:KFLEV)
!     LOCAL:
      REAL ZIGM (KPROMA)


!     ZONAL DIAGNOSTICS:


      DO JROF=KSTART,KPROF
        ZIGM(JROF)=1./(PGM(JROF)**2)
      ENDDO

      DO JGL=KGL1,KGL2
        DO JLEV=0,KFLEV
          IROFS=KSTABUF(JGL)+1
          AZDIFCQ(JLEV,JGL)=AZDIFCQ(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PDIFCQ(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZDIFCS(JLEV,JGL)=AZDIFCS(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PDIFCS(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZDIFTQ(JLEV,JGL)=AZDIFTQ(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PDIFTQ(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZDIFTS(JLEV,JGL)=AZDIFTS(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PDIFTS(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFPLCL(JLEV,JGL)=AZFPLCL(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFPLCL(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFPLCN(JLEV,JGL)=AZFPLCN(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFPLCN(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFPLSL(JLEV,JGL)=AZFPLSL(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFPLSL(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFPLSN(JLEV,JGL)=AZFPLSN(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFPLSN(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFRSO (JLEV,JGL)=AZFRSO (JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFRSO (IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFRTH (JLEV,JGL)=AZFRTH (JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFRTH (IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRCU(JLEV,JGL)=AZSTRCU(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRCU(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRCV(JLEV,JGL)=AZSTRCV(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRCV(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRDU(JLEV,JGL)=AZSTRDU(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRDU(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRDV(JLEV,JGL)=AZSTRDV(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRDV(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRTU(JLEV,JGL)=AZSTRTU(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRTU(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRTV(JLEV,JGL)=AZSTRTV(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRTV(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFCQNG(JLEV,JGL)=AZFCQNG(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFCQNG(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRMU(JLEV,JGL)=AZSTRMU(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRMU(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZSTRMV(JLEV,JGL)=AZSTRMV(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PSTRMV(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFRMH (JLEV,JGL)=AZFRMH (JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFRMH (IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFCHOZ(JLEV,JGL)=AZFCHOZ(JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFCHOZ(IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFHP  (JLEV,JGL)=AZFHP  (JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFHP  (IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
          AZFDIS (JLEV,JGL)=AZFDIS (JLEV,JGL)
     &     +SDOT(NLOEN(JGL),PFDIS (IROFS,JLEV),1,ZIGM(IROFS),1)
     &     *TSTEP/REAL(NLOEN(JGL))
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ZODIFF
