#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE GWSETUP
     &         ( KIDIA , KFDIA , KLON   , KTDIA, KLEV  ,LDGWD  
     &         , KKCRITH, KCRIT  
     &         , KKENVH, KKNU  , KKNU2
     &         , PAPHM1, PAPM1 , PUM1   , PVM1 , PTM1  , PGEOM1, PHSTD
     &         , PRHO  , PRI   , PSTAB  , PTAU , PVPH  , PPSI,   PZDEP
     &         , PULOW , PVLOW
     &         , PTHETA, PGAMMA,  PNU  ,  PD1  ,  PD2  , PDMOD         )

!**** *GWSETUP*

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!          FROM *GWDRAG*

!        EXPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===

!        *KIDIA*       START POINT
!        *KFDIA*       END POINT
!        *KTDIA*       START OF VERTICAL LOOP
!        *KLON*        NUMBER OF GRID POINTS PER PACKET
!        *KLEV*        NUMBER OF VERTICAL LEVELS
!        *LDGWD*       TRUE IF SSO ACTIVE
!        *PAPHM1*      PRESSURE AT HALF LEVELS AT T-1
!        *PAPM1*       PRESSURE AT FULL LEVELS AT T-1
!        *PUM1*        X-VELOCITY COMPONENT AT T-1
!        *PVM1*        Y-VELOCITY COMPONENT AT T-1
!        *PTM1*        TEMPERATURE AT T-1
!        *PGEOM1*      GEOPOTENTIAL AT T-1
!        *PHSTD*       STANDARD DEVIATION OF THE OROGRAPHY
!        *PTHETA*      GEOGRAPHICAL ORIENTATION OF THE OROGRAPHY
!        *PGAMMA*      ANISOTROPY OF THE OROGRAPHY

!     ==== OUTPUTS ===

!        *KKCRITH*     MAXIMUM LEVEL FOR WAVE BREAKING
!        *KCRIT*       CRITICAL LEVEL
!        *KKENVH*      BLOCKING LEVEL (TOP OF ENVELOPE LAYER)
!        *KKNU*        MODEL LEVEL AT 4*PHSTD HEIGHT 
!        *KKNU2*       MODEL LEVEL AT 3*PHSTD HEIGHT
!        *PRHO*        AIR DENSITY
!        *PRI*         MEAN FLOW RICHARDSON NUMBER
!        *PSTAB*       SQUARE OF THE BRUNT-VAISALA FREQUENCY
!        *PTAU*        STRESS PRODUCED BY GRAVITY WAVES
!        *PVPH*        WIND PROJECTION ALONG SURFACE STRESS AT HALF LEVELS
!        *PPSI*        ANGLE BETWEEN THE LOW-LEVEL WIND DIRECTION
!                      AND THE PRINCIPAL AXIS OF TOPOGRAPHY
!        *PZDEP*       VERTICAL LEAKINESS (LENGTH OF THE MOUNTAIN SEEN
!                      BY THE FLOW)
!        *PULOW*       LOW-LEVEL BLOCKED FLOW X-COMPONENT 
!        *PVLOW*       LOW-LEVEL BLOCKED FLOW Y-COMPONENT
!        *PNU*         NON-DIMENSIONAL HEIGHT 
!        *PD1*         X-DIRECTION OF THE SURFACE STRESS
!        *PD2*         Y-DIRECTION OF THE SURFACE STRESS
!        *PDMOD*       MODULUS OF THE SURFACE STRESS (PART)

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        SEE ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S."

!     AUTHOR.
!     -------
!     M.MILLER

!     MODIFICATIONS.
!     --------------
!     F.LOTT  FOR THE NEW-GWDRAG SCHEME NOVEMBER 1993

!-----------------------------------------------------------------------

      USE YOEGWD   , ONLY : NKTOPG   ,GFRCRIT  ,GRCRIT   ,GSSEC    ,
     &            GTSEC    ,GVSEC
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      INTEGER KKCRITH(KLON),KCRIT(KLON),KKENVH(KLON)
     &       ,KKNU(KLON)   ,KKNU2(KLON)
      LOGICAL LDGWD(KLON)


      REAL PAPHM1(KLON,KLEV+1),PAPM1(KLON,KLEV),PUM1(KLON,KLEV),
     &     PVM1(KLON,KLEV),PTM1(KLON,KLEV),PGEOM1(KLON,KLEV),
     &     PRHO(KLON,KLEV+1),PRI(KLON,KLEV+1),PSTAB(KLON,KLEV+1),
     &     PTAU(KLON,KLEV+1),PVPH(KLON,KLEV+1),PPSI(KLON,KLEV+1),
     &     PZDEP(KLON,KLEV)
      REAL PULOW(KLON),PVLOW(KLON),PTHETA(KLON),PGAMMA(KLON),PNU(KLON),
     & PD1(KLON),PD2(KLON),PDMOD(KLON),PHSTD(KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------


      LOGICAL LL1(KLON,KLEV+1)
      INTEGER IKNUB(KLON),IKNUL(KLON)

      REAL ZHCRIT(KLON,KLEV),ZVPF(KLON,KLEV),
     &     ZDP(KLON,KLEV),ZSQST(KLON,KLEV)
      REAL ZNORM(KLON),ZPSI(KLON),ZB(KLON),ZC(KLON),
     &     ZULOW(KLON),ZVLOW(KLON),ZNUP(KLON),ZNUM(KLON)

!     ------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


!     ------------------------------------------------------------------

!*         1.1   COMPUTATIONAL CONSTANTS
!                -----------------------


      ILEVH =KLEV/3

      ZCONS1=1./RD
      ZCONS2=RG**2/RCPD


!     ------------------------------------------------------------------

!*         2.
!                --------------


!     ------------------------------------------------------------------

!*         2.1     DEFINE LOW LEVEL WIND, PROJECT WINDS IN PLANE OF
!*                 LOW LEVEL WIND AND SET INDICATOR FOR CRITICAL LEVELS.


      DO JL=KIDIA,KFDIA
        KKNU(JL)      =KLEV
        KKNU2(JL)     =KLEV
        IKNUB(JL)     =KLEV
        IKNUL(JL)     =KLEV
        PGAMMA(JL)    =MAX(PGAMMA(JL),GTSEC)
        LL1(JL,KLEV+1)=.FALSE.
      ENDDO

!*      DEFINE VARIOUS LEVELS IN THE FLOW
!       ----------------------------
      DO JK=KLEV,ILEVH,-1
        DO JL=KIDIA,KFDIA
          ZHCRIT(JL,JK)=4.*PHSTD(JL)
          ZHGEO=PGEOM1(JL,JK)/RG
          LL1(JL,JK)=(ZHGEO.GT.ZHCRIT(JL,JK))
          IF(LL1(JL,JK).NEQV.LL1(JL,JK+1)) THEN
            KKNU(JL)=JK
          ENDIF
        ENDDO
      ENDDO
      DO JK=KLEV,ILEVH,-1
        DO JL=KIDIA,KFDIA
          ZHCRIT(JL,JK)=3.*PHSTD(JL)
          ZHGEO=PGEOM1(JL,JK)/RG
          LL1(JL,JK)=(ZHGEO.GT.ZHCRIT(JL,JK))
          IF(LL1(JL,JK).NEQV.LL1(JL,JK+1)) THEN
            KKNU2(JL)=JK
          ENDIF
        ENDDO
      ENDDO
      DO JK=KLEV,ILEVH,-1
        DO JL=KIDIA,KFDIA
          ZHCRIT(JL,JK)=2.*PHSTD(JL)
          ZHGEO=PGEOM1(JL,JK)/RG
          LL1(JL,JK)=(ZHGEO.GT.ZHCRIT(JL,JK))
          IF(LL1(JL,JK).NEQV.LL1(JL,JK+1)) THEN
            IKNUB(JL)=JK
          ENDIF
        ENDDO
      ENDDO
      DO JK=KLEV,ILEVH,-1
        DO JL=KIDIA,KFDIA
          ZHCRIT(JL,JK)=PHSTD(JL)
          ZHGEO=PGEOM1(JL,JK)/RG
          LL1(JL,JK)=(ZHGEO.GT.ZHCRIT(JL,JK))
          IF(LL1(JL,JK).NEQV.LL1(JL,JK+1)) THEN
            IKNUL(JL)=KLEV
          ENDIF
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        KKNU(JL) =MIN(KKNU(JL),NKTOPG)
        IKNUB(JL)=MIN(IKNUB(JL),NKTOPG)
        IF(IKNUB(JL).EQ.NKTOPG) IKNUL(JL)=KLEV
      ENDDO




!C*     INITIALIZE VARIOUS ARRAYS

      DO JL=KIDIA,KFDIA
        PTAU(JL,KLEV+1)  =0.0
        PRHO(JL,KLEV+1)  =0.0
        PSTAB(JL,KLEV+1) =0.0
        PSTAB(JL,1)      =0.0
        PRI(JL,KLEV+1)   =9999.0
        PPSI(JL,KLEV+1)  =0.0
        PRI(JL,1)        =0.0
        PVPH(JL,1)       =0.0
        PULOW(JL)        =0.0
        PVLOW(JL)        =0.0
        ZULOW(JL)        =0.0
        ZVLOW(JL)        =0.0
        KKCRITH(JL)      =KLEV
        KKENVH(JL)       =KLEV
        KCRIT(JL)        =1
        PNU (JL)         =0.0
        ZNUM(JL)         =0.0
        LL1(JL,KLEV+1)   =.FALSE.
      ENDDO

!*       DEFINE STATIC STABILITY AND AIR DENSITY
!*       ---------------------------------------

      DO JK=KLEV,2,-1
        DO JL=KIDIA,KFDIA
          IF(LDGWD(JL)) THEN
            ZDP(JL,JK)=PAPM1(JL,JK)-PAPM1(JL,JK-1)
            PRHO(JL,JK)=2.*PAPHM1(JL,JK)*ZCONS1/(PTM1(JL,JK)+PTM1(JL,JK-
     &       1))
            PSTAB(JL,JK)=2.*ZCONS2/(PTM1(JL,JK)+PTM1(JL,JK-1))*
     &       (1.-RCPD*PRHO(JL,JK)*(PTM1(JL,JK)-PTM1(JL,JK-1))/ZDP(JL,
     &  JK))
            PSTAB(JL,JK)=MAX(PSTAB(JL,JK),GSSEC)
            ZSQST(JL,JK)=SQRT(PSTAB(JL,JK))
          ENDIF
        ENDDO
      ENDDO

!*         2.2     MEAN BRUNT-VAISALA FREQUENCY 
!                  AND DENSITY FOR WAVE STRESS


      DO JK=ILEVH,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDGWD(JL)) THEN
            IF(JK.GE.(IKNUB(JL)+1).AND.JK.LE.IKNUL(JL)) THEN
              ZST=ZCONS2/PTM1(JL,JK)*(1.-RCPD*PRHO(JL,JK)*
     &         (PTM1(JL,JK)-PTM1(JL,JK-1))/ZDP(JL,JK))
              PSTAB(JL,KLEV+1)=PSTAB(JL,KLEV+1)+ZST*ZDP(JL,JK)
              PSTAB(JL,KLEV+1)=MAX(PSTAB(JL,KLEV+1),GSSEC)
              PRHO(JL,KLEV+1)=PRHO(JL,KLEV+1)+PAPHM1(JL,JK)*2.*ZDP(JL,
     &         JK)
     &         *ZCONS1/(PTM1(JL,JK)+PTM1(JL,JK-1))
            ENDIF
          ENDIF
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PSTAB(JL,KLEV+1)=PSTAB(JL,KLEV+1)/(PAPM1(JL,IKNUL(JL))
     &                                          -PAPM1(JL,IKNUB(JL)))
        PRHO(JL,KLEV+1)=PRHO(JL,KLEV+1)/(PAPM1(JL,IKNUL(JL))
     &                                          -PAPM1(JL,IKNUB(JL)))
      ENDDO

     

!********************************************************************

!*     DEFINE LOW LEVEL FLOW FOR WAVE STRESS
!      -------------------------------------

      DO JK=KLEV,ILEVH,-1
        DO JL=KIDIA,KFDIA
          IF(JK.GE.IKNUB(JL).AND.JK.LE.IKNUL(JL)) THEN
            PULOW(JL)=PULOW(JL)+PUM1(JL,JK)*(PAPHM1(JL,JK+1)-PAPHM1(JL,
     &       JK))
            PVLOW(JL)=PVLOW(JL)+PVM1(JL,JK)*(PAPHM1(JL,JK+1)-PAPHM1(JL,
     &       JK))
          ENDIF
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        PULOW(JL)=PULOW(JL)/(PAPHM1(JL,IKNUL(JL)+1)-PAPHM1(JL,
     &   IKNUB(JL)))
        PVLOW(JL)=PVLOW(JL)/(PAPHM1(JL,IKNUL(JL)+1)-PAPHM1(JL,
     &   IKNUB(JL)))
        ZNORM(JL)=MAX(SQRT(PULOW(JL)**2+PVLOW(JL)**2),GVSEC)
        PVPH(JL,KLEV+1)=ZNORM(JL)
      ENDDO

!*******  SETUP OROGRAPHY AXES AND DEFINE PLANE OF PROFILES  *******

      DO JL=KIDIA,KFDIA
        LLO=(PULOW(JL).LT.GVSEC).AND.(PULOW(JL).GE.-GVSEC)
        IF(LLO) THEN
          ZU=PULOW(JL)+2.*GVSEC
        ELSE
          ZU=PULOW(JL)
        ENDIF
        ZPHI=ATAN(PVLOW(JL)/ZU)
        PPSI(JL,KLEV+1)=PTHETA(JL)-ZPHI
        ZB(JL)=1.-0.18*PGAMMA(JL)-0.04*PGAMMA(JL)**2
        ZC(JL)=0.48*PGAMMA(JL)+0.3*PGAMMA(JL)**2
        PD1(JL)=ZB(JL)-(ZB(JL)-ZC(JL))*(SIN(PPSI(JL,KLEV+1))**2)
        PD2(JL)=(ZB(JL)-ZC(JL))*SIN(PPSI(JL,KLEV+1))*COS(PPSI(JL,KLEV+
     &   1))
        PDMOD(JL)=SQRT(PD1(JL)**2+PD2(JL)**2)
      ENDDO

!  ************ DEFINE FLOW IN PLANE OF LOWLEVEL STRESS *************

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDGWD(JL))  THEN
            ZVT1       =PULOW(JL)*PUM1(JL,JK)+PVLOW(JL)*PVM1(JL,JK)
            ZVT2       =-PVLOW(JL)*PUM1(JL,JK)+PULOW(JL)*PVM1(JL,JK)
            ZVPF(JL,JK)=(ZVT1*PD1(JL)+ZVT2*PD2(JL))/(ZNORM(JL)*
     &       PDMOD(JL))
          ENDIF

          PTAU(JL,JK)  =0.0
          PZDEP(JL,JK) =0.0
          PPSI(JL,JK)  =0.0
          LL1(JL,JK)   =.FALSE.
        ENDDO
      ENDDO

      DO JK=2,KLEV
!DIR$ novector
        DO JL=KIDIA,KFDIA
          IF(LDGWD(JL)) THEN
            ZDP(JL,JK)=PAPM1(JL,JK)-PAPM1(JL,JK-1)
            PVPH(JL,JK)=((PAPHM1(JL,JK)-PAPM1(JL,JK-1))*ZVPF(JL,JK)+
     &       (PAPM1(JL,JK)-PAPHM1(JL,JK))*ZVPF(JL,JK-1))
     &       /ZDP(JL,JK)
            IF(PVPH(JL,JK).LT.GVSEC) THEN
              PVPH(JL,JK)=GVSEC
              KCRIT(JL)=JK
            ENDIF
          ENDIF
        ENDDO
      ENDDO
!DIR$ vector


!*         2.3     MEAN FLOW RICHARDSON NUMBER.


      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDGWD(JL)) THEN
            ZDWIND=MAX(ABS(ZVPF(JL,JK)-ZVPF(JL,JK-1)),GVSEC)
            PRI(JL,JK)=PSTAB(JL,JK)*(ZDP(JL,JK)
     &       /(RG*PRHO(JL,JK)*ZDWIND))**2
            PRI(JL,JK)=MAX(PRI(JL,JK),GRCRIT)
          ENDIF
        ENDDO
      ENDDO

!*      DEFINE TOP OF BLOCKED LAYER
!       ----------------------------

      DO JK=2,KLEV-1
        DO JL=KIDIA,KFDIA

          IF(LDGWD(JL)) THEN

            IF (JK.GE.KKNU2(JL)) THEN

              ZNUM(JL)=PNU(JL)
              ZWIND=(PULOW(JL)*PUM1(JL,JK)+PVLOW(JL)*PVM1(JL,JK))/
     &         MAX(SQRT(PULOW(JL)**2+PVLOW(JL)**2),GVSEC)
              ZWIND=MAX(ABS(ZWIND),GVSEC)
              ZDELP=PAPHM1(JL,JK+1)-PAPHM1(JL,JK)
              ZSTABM=ZSQST(JL,JK)
              ZSTABP=ZSQST(JL,JK+1)
              ZRHOM=PRHO(JL,JK  )
              ZRHOP=PRHO(JL,JK+1)
              PNU(JL) = PNU(JL) + (ZDELP/RG)*
     &         ((ZSTABP/ZRHOP+ZSTABM/ZRHOM)/2.)/ZWIND
              IF((ZNUM(JL).LE.GFRCRIT).AND.(PNU(JL).GT.GFRCRIT)
     &         .AND.(KKENVH(JL).EQ.KLEV))
     &         KKENVH(JL)=JK

            ENDIF

          ENDIF
        ENDDO
      ENDDO

!  CALCULATION OF A DYNAMICAL MIXING HEIGHT FOR THE BREAKING
!  OF GRAVITY WAVES:


      DO JL=KIDIA,KFDIA
        ZNUP(JL)=0.0
        ZNUM(JL)=0.0
      ENDDO

      DO JK=KLEV-1,2,-1
        DO JL=KIDIA,KFDIA

          IF(LDGWD(JL)) THEN

            IF (JK.LT.KKENVH(JL)) THEN

              ZNUM(JL)=ZNUP(JL)
              ZWIND=(PULOW(JL)*PUM1(JL,JK)+PVLOW(JL)*PVM1(JL,JK))/
     &         MAX(SQRT(PULOW(JL)**2+PVLOW(JL)**2),GVSEC)
              ZWIND=MAX(ABS(ZWIND),GVSEC)
              ZDELP=PAPHM1(JL,JK+1)-PAPHM1(JL,JK)
              ZSTABM=ZSQST(JL,JK)
              ZSTABP=ZSQST(JL,JK+1)
              ZRHOM=PRHO(JL,JK  )
              ZRHOP=PRHO(JL,JK+1)
              ZNUP(JL) = ZNUP(JL) + (ZDELP/RG)*
     &         ((ZSTABP/ZRHOP+ZSTABM/ZRHOM)/2.)/ZWIND
              IF((ZNUM(JL).LE.1.5).AND.(ZNUP(JL).GT.1.5)
     &         .AND.(KKCRITH(JL).EQ.KLEV))
     &         KKCRITH(JL)=JK

            ENDIF

          ENDIF

        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        KKCRITH(JL)=MIN(KKCRITH(JL),KKNU(JL))
      ENDDO

!     DIRECTIONAL INFO FOR FLOW BLOCKING *************************

      DO JK=ILEVH,KLEV
        DO JL=KIDIA,KFDIA
          IF(JK.GE.KKENVH(JL)) THEN
            LLO=(PUM1(JL,JK).LT.GVSEC).AND.(PUM1(JL,JK).GE.-GVSEC)
            IF(LLO) THEN
              ZU=PUM1(JL,JK)+2.*GVSEC
            ELSE
              ZU=PUM1(JL,JK)
            ENDIF
            ZPHI=ATAN(PVM1(JL,JK)/ZU)
            PPSI(JL,JK)=PTHETA(JL)-ZPHI
          ENDIF
        ENDDO
      ENDDO
!      FORMS THE VERTICAL 'LEAKINESS' **************************

      DO JK=ILEVH,KLEV
        DO JL=KIDIA,KFDIA
          IF(JK.GE.KKENVH(JL)) THEN
            ZGGEENV=MAX(1.,
     &       (PGEOM1(JL,KKENVH(JL))+PGEOM1(JL,KKENVH(JL)-1))/2.)
            ZGGEOM1=MAX(PGEOM1(JL,JK),1.)
            ZGVAR  =MAX(PHSTD(JL)*RG,1.)
            PZDEP(JL,JK)=SQRT((ZGGEENV-ZGGEOM1)/(ZGGEOM1+ZGVAR))
          ENDIF
        ENDDO
      ENDDO


      RETURN
      END SUBROUTINE GWSETUP
