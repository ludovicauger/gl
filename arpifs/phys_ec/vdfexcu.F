#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFEXCU(KIDIA,KFDIA,KLON,KLEV,PTMST,
     &                   KHPBL,PZ0MM,
     &                   PUM1,PVM1,PTM1,PQM1,PAPHM1,PGEOM1,PCPTGZ,
     &                   PKMFL,PKHFL,PKQFL,PCFM,PCFH)
!     ------------------------------------------------------------------

!**   *VDFEXCU* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                 UPPER MODEL LEVELS WITH STABILITY AS A FUNCTION OF
!                 OBUKHOV-L


!     A.C.M. BELJAARS       E.C.M.W.F.    26/03/90.

!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE UPPER MODEL LEVELS

!     INTERFACE
!     ---------

!     *VDFEXCU* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KHPBL*        TOP LEVEL OF THE P.B.L.                [#]



!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY
!     *PKMFL*        KINEMATIC MOMENTUM FLUX                [#]
!     *PKHFL*        KINEMATIC HEAT FLUX                    [#]
!     *PKQFL*        KINEMATIC MOISTURE FLUX                [#]


!     OUTPUT PARAMETERS (REAL):

!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    (ONLY PCFM(*,1:KLEV-1) AND
!                          PCFH(*,1:KLEV-1) ARE COMPUTED)


!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RLAM     ,RKAP     ,RVDIFTS  ,REPDU2   ,
     &            REPUST   ,RENTR    ,RPAR     ,RPAR1    ,RPARSRF  ,
     &            RPARZI
      USE YOEVDFS  , ONLY : JPRITBL  ,RITBL    ,ARITBL   ,RCHBA    ,
     &            RCHBB    ,RCHBD    ,RCHB23A  ,RCHBBCD  ,RCHBCD   ,
     &            RCHETA   ,RCHETB   ,RCDHALF  ,RCDHPI2  ,RIMAX    ,
     &            DRITBL   ,DRI26
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPCC    ,RLPMIXL  ,RLPBETA

      IMPLICIT LOGICAL (L)

      INTEGER   KHPBL(KLON)
      REAL      PZ0MM(KLON)
      REAL      PUM1(KLON,KLEV) ,PVM1(KLON,KLEV)   , PTM1(KLON,KLEV),
     &          PQM1(KLON,KLEV) ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &          PCPTGZ(KLON,KLEV)
      REAL      PKMFL(KLON)      ,PKHFL(KLON)        ,PKQFL(KLON)
      REAL      PCFM(KLON,KLEV)  ,PCFH(KLON,KLEV)

!*            LOCAL STORAGE
!             ----- -------

      LOGICAL LLDONE(KLON), LO
      INTEGER IHPBL(KLON)
      REAL    ZRI(KLON),ZDU2(KLON),ZMGEOM(KLON),ZUST(KLON),
     &        ZSVBOT(KLON),ZSVINC(KLON),ZKHVFL(KLON),ZHPBL(KLON),
     &        ZPR(KLON),ZDTV(KLON),ZWS(KLON),ZL(KLON),ZPHIM(KLON),
     &        ZPHIH(KLON)


#include "fcvdfs.h"


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZTPFAC1= RVDIFTS

      ZCONS2 = 0.5*RKAP/RG
      ZCONS3 = 1./RLAM
      ZCONS7 = ZTPFAC1*PTMST*RG**3/(0.5*RD)
      ZIPBL  = RPARZI
      ZCONS10= ZTPFAC1*PTMST*RG**2/(0.5*RD)
      ZCONS12= RETV-RVTMP2
      ZCONS13= 1./3.
      ZCONS14= RCPD*RPAR
      ZCONS15= RPAR1*RG
      ZCONS16= RKAP*RG
      ZCONS23= ZCONS2*ZCONS3
      ZEPS   = 1.E-10

      ZCON1  = RVTMP2-RETV
      ZCON2  = ZCON1*0.5

      ZCD=1.
      ZCB=5.
      ZCC=RLPCC
      ZCONSHG=2.*RG
      ZCONS4 = 1./(RLAM*SQRT(1.5*ZCD))
      ZCONS8=2.*ZCB
      ZCONS9=3.*ZCB
      ZCONS11=3.*ZCB*ZCC/SQRT(27.)
      ZUMBETA = 1. - RLPBETA
      ZCONS24= ZCONS2*ZCONS4
      ZHLM=ZCONSHG*RLPMIXL
      ZHLM2 = ZHLM*ZHLM

      ILEVM1 = KLEV-1
      
!*************************************************************************
      IF (.NOT.LPHYLIN) THEN
!*************************************************************************

!        1.1    PREPARE FOR MIXED LAYER DEPTH
!               ------- --- ----- ----- -----

        DO JL=KIDIA,KFDIA
          ZUST(JL)=MAX(SQRT(PKMFL(JL)),REPUST)
          ZKHVFL(JL)=PKHFL(JL)+RETV*PTM1(JL,KLEV)*PKQFL(JL)
          IHPBL(JL)=KLEV
          IF (ZKHVFL(JL) .LT. 0.) THEN
            ZWS(JL)=(ZUST(JL)**3-ZCONS15*ZKHVFL(JL)*ZIPBL/PTM1(JL,KLEV)
     &       )**ZCONS13
            ZSVBOT(JL)=PCPTGZ(JL,KLEV)*(1.+ZCONS12*PQM1(JL,KLEV))
            ZSVINC(JL)=-ZCONS14*ZKHVFL(JL)/ZWS(JL)
            LLDONE(JL)=.FALSE.
          ELSE
            LLDONE(JL)=.TRUE.
          ENDIF
        ENDDO

!        1.2    VERTICAL SCAN TO DETERMINE MIXED LAYER DEPTH
!               -------- ---- -- --------- ----- ----- -----

!***
        DO JK=ILEVM1,1,-1
!***
          DO JL=KIDIA,KFDIA
            IF (.NOT. LLDONE(JL)) THEN
              ZSV =PCPTGZ(JL,JK)*(1.+ZCONS12*PQM1(JL,JK))
              IF (ZSV .GT. ZSVBOT(JL)+ZSVINC(JL)) THEN
                IHPBL(JL)=JK
                LLDONE(JL)=.TRUE.
              ELSE
                IF (ZSV .LE. ZSVBOT(JL)) ZSVBOT(JL)=ZSV
              ENDIF
            ENDIF
          ENDDO
!***
        ENDDO
!***

!        1.3    PREPARE SCALING COEFFICIENTS FOR MIXED LAYER
!               ------- ------- ------------ --- ----- -----

        DO JL=KIDIA,KFDIA
          IF (ZKHVFL(JL) .LT. 0.) THEN
            ZL(JL) =ZUST(JL)**3*PTM1(JL,KLEV)
     &       /(ZCONS16*(ZKHVFL(JL)-ZEPS))
            IILEV  =IHPBL(JL)
            ZHPBL(JL)=(PGEOM1(JL,IILEV)+PGEOM1(JL,IILEV+1))/(2.*RG)
            ZWS(JL)=(ZUST(JL)**3-ZCONS15*ZKHVFL(JL)*ZHPBL(JL)
     &       /PTM1(JL,KLEV))**ZCONS13
            ZETA=RPARSRF*ZHPBL(JL)/ZL(JL)
            ZPR(JL)=PHIHU(ZETA)/PHIMU(ZETA)
            LLDONE(JL)=.FALSE.
          ELSE
            LLDONE(JL)=.TRUE.
          ENDIF
        ENDDO

!     ------------------------------------------------------------------

!        2. VERTICAL LOOP
!           -------- ----


!***
        DO JK=ILEVM1,1,-1
!***

          DO JL=KIDIA,KFDIA
            PCFM(JL,JK)=0.
            PCFH(JL,JK)=0.
          ENDDO

          DO JL=KIDIA,KFDIA

!*          COMPUTE RI-NUMBER

            ZDU2(JL)=MAX(REPDU2,(PUM1(JL,JK)-PUM1(JL,JK+1))**2+(PVM1(JL,
     &       JK)
     &       -PVM1(JL,JK+1))**2)
            ZDRORO= 2.*( PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))
     &       /( PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)
     &       -PGEOM1(JL,JK)-PGEOM1(JL,JK+1))
     &       -ZCON1*(PQM1(JL,JK)  -PQM1(JL,JK+1))
            ZDTV(JL)=(    ( PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))
     &       -ZCON2*(PQM1(JL,JK) - PQM1(JL,JK+1))
     &       *( PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)) )/RCPD
            ZMGEOM(JL)=PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
            ZRI(JL)=ZMGEOM(JL)*ZDRORO/ZDU2(JL)
          ENDDO


          DO JL=KIDIA,KFDIA

!*          COMPUTE STABILITY FUNCTIONS

            IF (ZRI(JL) .GT. 0.) THEN

!        INTERPLOLATE ETA WITH SPLINES FOR POSITIVE RICHARDSON
!        NUMBERS

              IRIB=INT(ZRI(JL)/DRITBL)+1
              IF (IRIB .GE. JPRITBL) THEN
!           LINEAR EXTENSION OF LOOK-UP TABLE
                ZETA = RITBL(JPRITBL)*(ZRI(JL)/RIMAX)
              ELSE
                ZX2  = IRIB*DRITBL
                ZA   = (ZX2-ZRI(JL))/DRITBL
                ZB   = 1.-ZA
                ZETA = ZA*RITBL(IRIB) + ZB*RITBL(IRIB+1)
     &           +( (ZA**3-ZA)*ARITBL(IRIB)
     &           +(ZB**3-ZB)*ARITBL(IRIB+1) )*DRI26
              ENDIF

!        STABLE PHI-FUNCTIONS

              ZPHIM(JL) = PHIMS(ZETA)
              ZPHIH(JL) = PHIHS(ZETA)
            ELSE

!        UNSTABLE SITUATIONS

              ZETA  = ZRI(JL)
              ZPHIM(JL) = PHIMU(ZETA)
              ZPHIH(JL) = PHIHU(ZETA)
            ENDIF
          ENDDO


          DO JL=KIDIA,KFDIA

!     COMMON FACTORS FOR STABLE AND UNSTABLE

            Z2GEOMF=PGEOM1(JL,JK)+PGEOM1(JL,JK+1)+ZCONSHG*PZ0MM(JL)
            ZALM2=(ZCONS2*Z2GEOMF/(1.+ZCONS23*Z2GEOMF))**2
            ZALH2=ZALM2
            ZCFNC1=ZCONS10*PAPHM1(JL,JK+1)
     &       /( ZMGEOM(JL)
     &       *( PTM1(JL,JK  )*(1.+RETV*PQM1(JL,JK  ))
     &       +PTM1(JL,JK+1)*(1.+RETV*PQM1(JL,JK+1))))
            ZCFNC=RG*ZCFNC1*SQRT(ZDU2(JL))/ZMGEOM(JL)

!     DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!     THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

            PCFM(JL,JK)=ZCFNC*ZALM2/(ZPHIM(JL)**2)
            PCFH(JL,JK)=ZCFNC*ZALM2/(ZPHIM(JL)*ZPHIH(JL))

!     Put old diffusion back in diagnosed PBL

            IF (JK .GE. KHPBL(JL) .AND. ZRI(JL) .GT. 0.) THEN
              ZSCF=SQRT(1.+ZCD*ZRI(JL))
              PCFM(JL,JK)=ZCFNC*ZALM2/(1.+ZCONS8*ZRI(JL)/ZSCF)
              PCFH(JL,JK)=ZCFNC*ZALH2/(1.+ZCONS8*ZRI(JL)*ZSCF)
            ENDIF

!     ADD MIXED LAYER PARAMETRIZATION (SURF. AND OUTER LAYER)

            IF (JK .GT. IHPBL(JL)) THEN
              ZZ=(PGEOM1(JL,JK)+PGEOM1(JL,JK+1))/(2.*RG)
              ZDH=ZZ/ZHPBL(JL)
              IF (ZDH .LT. RPARSRF) THEN
                ZETA=ZZ/ZL(JL)
                ZPHIM(JL)=PHIMU(ZETA)
                ZPHIH(JL)=PHIHU(ZETA)
                PCFM(JL,JK)=ZCFNC1*RKAP*ZZ*ZUST(JL)*(1.-ZDH)**2/
     &           ZPHIM(JL)
                PCFH(JL,JK)=ZCFNC1*RKAP*ZZ*ZUST(JL)*(1.-ZDH)**2/
     &           ZPHIH(JL)
              ELSE
                PCFM(JL,JK)=ZCFNC1*RKAP*ZZ*ZWS(JL)*(1.-ZDH)**2
                PCFH(JL,JK)=PCFM(JL,JK)/ZPR(JL)
              ENDIF
            ENDIF

!     ADD ENTRAINMENT

            IF (JK .EQ. IHPBL(JL)) THEN
              ZWTVENTR=-RENTR*ZKHVFL(JL)
              ZKH=ZWTVENTR*ZMGEOM(JL)/(RG*ZDTV(JL))
              ZCFHNEW=ZCFNC1*ZKH
              PCFH(JL,JK)=MAX(PCFH(JL,JK),ZCFHNEW)
              PCFM(JL,JK)=MAX(PCFM(JL,JK),ZCFHNEW)
            ENDIF

          ENDDO

!***
        ENDDO
!***

!*************************************************************************
      ELSE
!*************************************************************************

!        3. VERTICAL LOOP
!           -------- ----


!***
        DO JK=ILEVM1,1,-1
!***

          DO JL=KIDIA,KFDIA
            PCFM(JL,JK)=0.
            PCFH(JL,JK)=0.
          ENDDO

!*          COMPUTE RI-NUMBER

          DO JL=KIDIA,KFDIA
            ZDU2(JL)=MAX(REPDU2,(PUM1(JL,JK)-PUM1(JL,JK+1))**2+(PVM1(JL,
     &       JK)
     &       -PVM1(JL,JK+1))**2)
            ZDRORO= 2.*( PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))
     &       /( PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)
     &       -PGEOM1(JL,JK)-PGEOM1(JL,JK+1))
     &       -ZCON1*(PQM1(JL,JK)  -PQM1(JL,JK+1))
            ZMGEOM(JL)=PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
            ZRI(JL)=ZMGEOM(JL)*ZDRORO/ZDU2(JL)
          ENDDO

          DO JL=KIDIA,KFDIA

!          COMMON FACTORS FOR STABLE AND UNSTABLE

            Z2GEOMF=PGEOM1(JL,JK)+PGEOM1(JL,JK+1)+ZCONSHG*PZ0MM(JL)
            ZLIM=RLPBETA + ZUMBETA/(1.+Z2GEOMF*Z2GEOMF/ZHLM2)
            ZLIM2=ZLIM*ZLIM
            ZALM2=ZLIM2*(ZCONS2*Z2GEOMF/(1.+ZCONS23*Z2GEOMF))**2
            ZALH2=ZLIM2*(ZCONS2*Z2GEOMF/(1.+ZCONS24*Z2GEOMF))**2
            ZCFNC1=ZCONS10*PAPHM1(JL,JK+1)
     &       /( ZMGEOM(JL)
     &       *( PTM1(JL,JK  )*(1.+RETV*PQM1(JL,JK  ))
     &       +PTM1(JL,JK+1)*(1.+RETV*PQM1(JL,JK+1))))
            ZCFNC=RG*ZCFNC1*SQRT(ZDU2(JL))/ZMGEOM(JL)

!         DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!         THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

            IF (ZRI(JL) .GE. 0.) THEN
              ZSCF=SQRT(1.+ZCD*ZRI(JL))
              PCFM(JL,JK)=ZCFNC*ZALM2/(1.+ZCONS8*ZRI(JL)/ZSCF)
              PCFH(JL,JK)=ZCFNC*ZALH2/(1.+ZCONS9*ZRI(JL)*ZSCF)
            ELSE
              ZZI=ZCONSHG/Z2GEOMF
              ZZI2=ZZI*ZZI
              PCFM(JL,JK)=ZCFNC*ZALM2*
     &         (1.-ZCONS8*ZRI(JL)/
     &         (1.+ZCONS11*ZALM2*ZZI2*SQRT(ABS(ZRI(JL)))))
              PCFH(JL,JK)=ZCFNC*ZALH2*
     &         (1.-ZCONS9*ZRI(JL)/
     &         (1.+ZCONS11*ZALH2*ZZI2*SQRT(ABS(ZRI(JL)))))
            ENDIF

          ENDDO

!***
        ENDDO
!***

!*************************************************************************
      ENDIF
!*************************************************************************
      RETURN
      END SUBROUTINE VDFEXCU
