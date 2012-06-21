#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFHGHT(KIDIA,KFDIA,KLON,KLEV,KHPBL,PTMST,
     &                   PUM1,PVM1,PTM1,PQM1,PAPHM1,PGEOM1,PAZ0M,
     &                   PRICLS,PCDN,PCFNC,PCFM,PCPTGZ,PLCORI)
!     ------------------------------------------------------------------

!**   *VDFHGHT* - ESTIMATES BOUNDARY LAYER HEIGHT


!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18-1-90

!     PURPOSE
!     -------

!     ESTIMATE BOUNDARY LAYER HEIGHT ABOVE WHICH DIFFUSION IS PUT TO 0.

!     INTERFACE
!     ---------

!     *VDFHGHT* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET


!     OUTPUT PARAMETERS (INTEGER):

!     *KHPBL*   INDEX FOR BOUNDARY LAYER HEIGHT


!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PAZ0M*        AERODYNAMIC ROUGHNESS LENGTH
!     *PRICLS*       BULK RICHARDSON N. BETWEEN SURFACE AND LOWEST LEVEL
!     *PCDN*         ((VK/LOG(Z/Z0+1) )**2
!     *PCFNC*        NEUTRAL PART OF PCFM(*,KLEV) AND PCFH(*,KLEV)
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCPTGZ*       DRY STATIC ENERGY
!     *PLCORI*       CORIOLIS PARAMETER


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RKAP     ,RVDIFTS  ,REPDU2
      USE YOMCST   , ONLY : RG       ,RD       ,RETV

      INTEGER   KHPBL(KLON)
      REAL      PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)   , PTM1(KLON,KLEV),
     &          PQM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &          PAZ0M(KLON)
      REAL      PRICLS(KLON)     ,PCDN(KLON)         ,PCFNC(KLON)      ,
     &          PCFM(KLON,KLEV)  ,PCPTGZ(KLON,KLEV)  ,PLCORI(KLON)

!*    LOCAL STORAGE
!     ----- -------

      REAL    ZHDYN(KLON)
      INTEGER IHPBLC(KLON), IHPBLD(KLON)
      LOGICAL LO2



!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ILEVM1=KLEV-1

      CEPZ0O=2.
      CEPCOR=5.E-5
      CCHNEU=0.5
      CB=5.
      CC=5.

      ZCONS8 =2.*CB
      ZCONS11=3.*CB*CC
      ZCONS12=RVDIFTS*PTMST*RG/RD

!     ------------------------------------------------------------------

!*         2.    COMPUTE BOUNDARY LAYER HEIGHT
!                ------- -------- ----- ------


!*         2.1   DYNAMICAL HEIGHT


      DO JL=KIDIA,KFDIA
        ZDU2=MAX(REPDU2,PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2)
        ZCOR=MAX(ABS(PLCORI(JL)),CEPCOR)
        LO2=PAZ0M(JL).GT.CEPZ0O
        IF (LO2) THEN
          ZCDN2M=(RKAP/LOG(1.+PGEOM1(JL,KLEV)/(RG*CEPZ0O)))**2
        ELSE
          ZCDN2M=PCDN(JL)
        ENDIF
        ZCDNR=ZCDN2M/PCDN(JL)
        ZUCFM2=1./(1.+ZCONS11*PCDN(JL)*SQRT(ABS(PRICLS(JL))*(1.
     &   +PGEOM1(JL,KLEV)/(RG*CEPZ0O))))
        IF (LO2.AND.PRICLS(JL).LT.0.) THEN
          ZCFM2M=PCFNC(JL)*ZCDNR*(1.-ZCONS8*PRICLS(JL)*ZUCFM2)
        ELSE
          ZCFM2M=PCFM(JL,KLEV)*ZCDNR
        ENDIF
        ZUSTAR=SQRT(ZCFM2M*SQRT(ZDU2)*PTM1(JL,KLEV)*
     &   (1.+RETV*PQM1(JL,KLEV))/(ZCONS12*PAPHM1(JL,KLEV+1)))
        ZHDYN(JL)=MIN(PGEOM1(JL,1)/RG,CCHNEU*ZUSTAR/ZCOR)
        IHPBLC(JL)=KLEV
        IHPBLD(JL)=KLEV
      ENDDO

!          2.2   DRY CONVECTIVE LEVEL


      DO JK=ILEVM1,1,-1
        DO JL=KIDIA,KFDIA
          IF (IHPBLC(JL) .EQ. KLEV) THEN
            ZDS=PCPTGZ(JL,JK)-PCPTGZ(JL,KLEV)
            IF (ZDS .GT. 0.) IHPBLC(JL)=JK
          ENDIF
          IF (IHPBLD(JL) .EQ. KLEV) THEN
            ZDZ=PGEOM1(JL,JK)/RG-ZHDYN(JL)
            IF (ZDZ .GE. 0.) IHPBLD(JL)=JK
          ENDIF
          KHPBL(JL)=MIN(IHPBLC(JL),IHPBLD(JL))
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE VDFHGHT
