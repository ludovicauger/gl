      SUBROUTINE CPANGM(KPROMA,KFLEV,KSTART,KEND
     &                 ,PU,PV,PGEMU,PGSQM2,PSINLO,PCOSLO
     &                 ,PRES,PDELP,PGAW)

!**** *CPANGM* - COMPUTE ANGULAR MOMENTUMS  

!     Purpose. COMPUTE THE EFFECTIVE ANGULAR MOMENTUM OF THE
!     -------- EARTH FOR EACH LATITUDE.

!**   Interface.
!     ----------
!        *CALL* *CPANGM(...)

!        Explicit arguments :
!        --------------------

!       KPROMA                 - HORIZONTAL DIMENSION                 (INPUT)
!       KFLEV                  - NUMBER OF MODEL LEVELS               (INPUT)
!       KGL1,KGL2              - KGL1 TO KGL2 LATITUDES OF WORK.      (INPUT)
!       PU                     - U-WIND                               (INPUT)
!       PV                     - V-WIND                               (INPUT)
!       PDELP(KPROMA,0:KFLEV+1)- PRESSURE DIFFERENCE ACROSS LAYERS.   (INPUT)

!        Implicit arguments :   NONE.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None.
!        Called by POSTPHY.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-08-15
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NPROMA
      USE YOMCT0   , ONLY : LMLTSK
      USE YOMCST   , ONLY : RPI
      USE YOMMUL   , ONLY : NVEROU
      USE YOMANGM  , ONLY : RXPS     ,RX3PS    ,RXUV     ,RX3UV    ,
     &            X1APNH   ,X2APNH   ,X3APNH   ,X1BPNH   ,X2BPNH   ,
     &            X3BPNH   ,X1APSH   ,X2APSH   ,X3APSH   ,X1BPSH   ,
     &            X2BPSH   ,X3BPSH   ,XSP

      IMPLICIT LOGICAL (L)

!     INPUT:
      REAL PSINLO(KPROMA)      
      REAL PCOSLO(KPROMA)
      REAL PGEMU (KPROMA)
      REAL PGSQM2(KPROMA)   
      REAL PU  (KPROMA,KFLEV)
      REAL PV  (KPROMA,KFLEV)
      REAL PDELP(KPROMA,0:KFLEV+1)
      REAL PRES(KPROMA,0:KFLEV)
      REAL PGAW(KPROMA)
      REAL ZX1APNHA(NPROMA)
      REAL ZX2APNHA(NPROMA)
      REAL ZX3APNHA(NPROMA)
      REAL ZX1APSHA(NPROMA)
      REAL ZX2APSHA(NPROMA)
      REAL ZX3APSHA(NPROMA)
      REAL ZXSPA   (NPROMA)
      REAL ZX1BPNHA(NPROMA)
      REAL ZX2BPNHA(NPROMA)
      REAL ZX3BPNHA(NPROMA)
      REAL ZX1BPSHA(NPROMA)
      REAL ZX2BPSHA(NPROMA)
      REAL ZX3BPSHA(NPROMA)

!     ------------------------------------------------------------------

!*      1.  COMPUTES ANGULAR MOMENTUMS.


!*       1.1   2-D PARTS OF ANGULAR MOMENTUM

      ZX1APNHA(:) = 0.0
      ZX2APNHA(:) = 0.0
      ZX3APNHA(:) = 0.0 
      ZX1APSHA(:) = 0.0
      ZX2APSHA(:) = 0.0
      ZX3APSHA(:) = 0.0

      DO JROF=KSTART,KEND
        IF(PGEMU(JROF).GE.0) THEN
          ZX1APNHA(JROF) = PCOSLO(JROF)*PRES(JROF,KFLEV)*
     &     PGEMU(JROF)*PGSQM2(JROF)*RXPS*2.*RPI*2.*PGAW(JROF)
          ZX2APNHA(JROF) = PSINLO(JROF)*PRES(JROF,KFLEV)*
     &     PGEMU(JROF)*PGSQM2(JROF)*RXPS*2.*RPI*2.*PGAW(JROF)
          ZX3APNHA(JROF) = PRES(JROF,KFLEV)*
     &     PGSQM2(JROF)**2*RX3PS*2.*RPI*2.*PGAW(JROF)
        ELSE
          ZX1APSHA(JROF) = PCOSLO(JROF)*PRES(JROF,KFLEV)*
     &     PGEMU(JROF)*PGSQM2(JROF)*RXPS*2.*RPI*2.*PGAW(JROF)
          ZX2APSHA(JROF) = PSINLO(JROF)*PRES(JROF,KFLEV)*
     &     PGEMU(JROF)*PGSQM2(JROF)*RXPS*2.*RPI*2.*PGAW(JROF)
          ZX3APSHA(JROF) = PRES(JROF,KFLEV)*
     &     PGSQM2(JROF)**2*RX3PS*2.*RPI*2.*PGAW(JROF)
        ENDIF
        ZXSPA(JROF) = PRES(JROF,KFLEV)*PGAW(JROF)
      ENDDO

      ZX1APNH = SUM(ZX1APNHA(KSTART:KEND))
      ZX2APNH = SUM(ZX2APNHA(KSTART:KEND))
      ZX3APNH = SUM(ZX3APNHA(KSTART:KEND))
      ZX1APSH = SUM(ZX1APSHA(KSTART:KEND))
      ZX2APSH = SUM(ZX2APSHA(KSTART:KEND))
      ZX3APSH = SUM(ZX3APSHA(KSTART:KEND))
      ZXSP    = SUM(ZXSPA   (KSTART:KEND))


!*       1.2   3-D PARTS OF ANGULAR MOMENTUM

      ZX1BPNHA(:) = 0.0
      ZX2BPNHA(:) = 0.0
      ZX3BPNHA(:) = 0.0 
      ZX1BPSHA(:) = 0.0
      ZX2BPSHA(:) = 0.0
      ZX3BPSHA(:) = 0.0

      DO JLEV=1,KFLEV
        DO JROF=KSTART,KEND
          IF(PGEMU(JROF).GE.0) THEN
            ZX1BPNHA(JROF) = ZX1BPNHA(JROF)+PDELP(JROF,JLEV)*
     &       (PU(JROF,JLEV)*PGEMU(JROF)*PCOSLO(JROF)-
     &       PV(JROF,JLEV)*PSINLO(JROF))*RXUV*2.*RPI*2.*PGAW(JROF)
            ZX2BPNHA(JROF) = ZX2BPNHA(JROF)+PDELP(JROF,JLEV)*
     &       (PU(JROF,JLEV)*PGEMU(JROF)*PSINLO(JROF)+
     &       PV(JROF,JLEV)*PCOSLO(JROF))*RXUV*2.*RPI*2.*PGAW(JROF)
            ZX3BPNHA(JROF) = ZX3BPNHA(JROF)+
     &       PDELP(JROF,JLEV)*PU(JROF,JLEV)*PGSQM2(JROF)*
     &       RX3UV*2.*RPI*2.0*PGAW(JROF)
          ELSE
            ZX1BPSHA(JROF) = ZX1BPSHA(JROF)+PDELP(JROF,JLEV)*
     &       (PU(JROF,JLEV)*PGEMU(JROF)*PCOSLO(JROF)-
     &       PV(JROF,JLEV)*PSINLO(JROF))*RXUV*2.*RPI*2.*PGAW(JROF)
            ZX2BPSHA(JROF) = ZX2BPSHA(JROF)+PDELP(JROF,JLEV)*
     &       (PU(JROF,JLEV)*PGEMU(JROF)*PSINLO(JROF)+
     &       PV(JROF,JLEV)*PCOSLO(JROF))*RXUV*2.*RPI*2.*PGAW(JROF)
            ZX3BPSHA(JROF) = ZX3BPSHA(JROF)+
     &       PDELP(JROF,JLEV)*PU(JROF,JLEV)*PGSQM2(JROF )*
     &       RX3UV*2.*RPI*2.0*PGAW(JROF)
          ENDIF
        ENDDO
      ENDDO

      ZX1BPNH = SUM(ZX1BPNHA(KSTART:KEND))
      ZX2BPNH = SUM(ZX2BPNHA(KSTART:KEND))
      ZX3BPNH = SUM(ZX3BPNHA(KSTART:KEND))
      ZX1BPSH = SUM(ZX1BPSHA(KSTART:KEND))
      ZX2BPSH = SUM(ZX2BPSHA(KSTART:KEND))
      ZX3BPSH = SUM(ZX3BPSHA(KSTART:KEND))

!*      1.3  UPDATE GLOBAL VALUES

      IF (LMLTSK) CALL LOCKON(NVEROU)
      X1APNH = X1APNH+ZX1APNH
      X2APNH = X2APNH+ZX2APNH
      X3APNH = X3APNH+ZX3APNH
      X1APSH = X1APSH+ZX1APSH
      X2APSH = X2APSH+ZX2APSH
      X3APSH = X3APSH+ZX3APSH
      XSP    = XSP+ZXSP
      X1BPNH = X1BPNH+ZX1BPNH
      X2BPNH = X2BPNH+ZX2BPNH
      X3BPNH = X3BPNH+ZX3BPNH
      X1BPSH = X1BPSH+ZX1BPSH
      X2BPSH = X2BPSH+ZX2BPSH
      X3BPSH = X3BPSH+ZX3BPSH
      IF (LMLTSK) CALL LOCKOFF(NVEROU)
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CPANGM
