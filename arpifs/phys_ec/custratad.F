      SUBROUTINE CUSTRATAD
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  LDCUM,    PTSPHY
     &  ,  PAP5,     PAPH5,    PGEO5
     &  ,  PTEN5,    PQEN5,    PQSAT5,   PENTH5
     &  ,  PTENT5,   PTENQ5                             
     &  ,  PAP,      PAPH,     PGEO
     &  ,  PTEN,     PQEN,     PQSAT,    PENTH
     &  ,  PTENT,    PTENQ                              )

!**** *CUSTRATAD* - COMPUTES T,Q TENDENCIES FOR STRATOCUMULUS
!                   CONVECTION
!                   (Adjoint)

!     J.F. MAHFOUF   E.C.M.W.F.    04/03/97

!     Adapted from

!     M.TIEDTKE      E.C.M.W.F.    4/89 MODIF. 12/89


!     PURPOSE.
!     --------

!           THIS ROUTINE DOES THE PARAMETERIZATION OF BOUNDARY-LAYER
!     MIXING BY ENHANCED VERTICAL DIFFUSION OF SENSIBLE HEAT
!     AND MOISTURE FOR THE CASE OF STRATOCUMULUS CONVECTION.
!     THE SCHEME IS ONLY APPLIED IN THE BOUNDARY-LAYER AND ONLY
!     WHEN NEITHER PENETRATIVE NOR SHALLOW CONVECTION ARE ACTIVATED.

!**   INTERFACE.
!     ----------

!           THIS ROUTINE IS CALLED FROM *CUCALL*:
!     IT TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!     T,Q AT (T-1) AS WELL AS THE PROVISIONAL T,Q TENDENCIES AND
!     RETURNS ITS OUTPUT TO THE SAME SPACE:
!       MODIFIED TENDENCIES OF T AND Q

!     METHOD.
!     -------

!           ENHANCED VERTICAL DIFFUSION OF MOISTURE AND SENSIBLE
!     HEAT OCCURS, WHENEVER
!        1. LIFTED SURFACE AIR IS BUOYANT AND
!        2. CONDENSATION LEVEL EXISTS FOR FREE CONVECTION
!     THEN THE EXCHANGE COEFFICIENT IS AS FOLLOWS;
!         K=C1 IN CLOUD LAYER
!         K=C1*F(RH) AT CLOUD TOP (TOP ENTRAINMENT)

!     THE MATRIX INVERSION IS PERFORMED ANALOGOUSLY TO ROUTINE *VDIFF*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!C     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                   
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS         (Trajectory) 
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory) 
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory) 
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory) 
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)(Trajectory) 
!    *PQSAT5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1) (Trajectory) 
!    *PENTH5*       INCREMENT OF DRY STATIC ENERGY              (Trajectory) 

!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS            PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PQSAT*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S)

!    UPDATED PARAMETERS (REAL):

!    *PTENT5*       TEMPERATURE TENDENCY                        (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                           (Trajectory)

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)

!     EXTERNALS.
!     ----------

!          *CUADJTQ* ADJUST T AND Q DUE TO CONDENSATION IN ASCENT


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RVDIFTS

      IMPLICIT LOGICAL (L)



      REAL     PTEN5(KLON,KLEV),       PQEN5(KLON,KLEV),
     &         PTENT5(KLON,KLEV),      PTENQ5(KLON,KLEV),
     &         PQSAT5(KLON,KLEV),      PGEO5(KLON,KLEV),
     &         PAP5(KLON,KLEV),        PAPH5(KLON,KLEV+1)
     &  ,      PENTH5(KLON,KLEV)

      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PQSAT(KLON,KLEV),       PGEO(KLON,KLEV),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1)
     &  ,      PENTH(KLON,KLEV)

      REAL     ZTC5(KLON,KLEV),        ZQC5(KLON,KLEV),
     &         ZCF5(KLON,KLEV),        ZCPTGZ5(KLON,KLEV),
     &         ZTDIF5(KLON,KLEV),      ZQDIF5(KLON,KLEV),
     &         ZCPTS5(KLON),           ZQS5(KLON),
     &         ZEBS5(KLON,KLEV),       ZTCOE5(KLON),
     &         ZAP5(KLON,KLEV+1),      ZQOLD5(KLON)
      REAL     ZPP5(KLON)

      REAL     ZTC(KLON,KLEV),         ZQC(KLON,KLEV),
     &         ZCF(KLON,KLEV),         ZCPTGZ(KLON,KLEV),
     &         ZTDIF(KLON,KLEV),       ZQDIF(KLON,KLEV),
     &         ZCPTS(KLON),            ZQS(KLON),
     &         ZEBS(KLON,KLEV),        ZTCOE(KLON),
     &         ZAP(KLON,KLEV+1),       ZQOLD(KLON)
      REAL     ZPP(KLON)

      INTEGER  ILAB(KLON,KLEV)
      LOGICAL  LLFLAG(KLON),           LLO2(KLON),
     &         LDCUM(KLON),            LLBL(KLON)
      LOGICAL  LLO1

!-----------------------------------------------------------------------

!*          -----  EXTRA STORAGE FOR TRAJECTORY ------

!-----------------------------------------------------------------------

      REAL ZDISC55(KLON,KLEV), ZFAC55(KLON,KLEV)

!-----------------------------------------------------------------------

!                 ----- TRAJECTORY COMPUTATIONS ------

!-----------------------------------------------------------------------  

!     2.           PHYSICAL CONSTANTS AND PARAMETERS.
!                  ---------------------------------


      ZTPFAC1=RVDIFTS
      ZTPFAC2=1./ZTPFAC1
      ZKDIFF1=10.
      ZKDIFF2=2.5
      ZTMST=PTSPHY
      ZCONS1=ZTPFAC1*ZTMST*RG**2/(0.5*RD)
      ZCONS2=1./ZTMST
      ZCONS3=ZTMST*RCPD
      ZCONS4=ZCONS3*RVTMP2
      ILEVH=KLEV/2

!----------------------------------------------------------------------

!*    3.           PRELIMINARY COMPUTATIONS.
!                  ------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZCPTGZ5(JL,JK)=PGEO5(JL,JK)+PTEN5(JL,JK)*RCPD
          ZCF5(JL,JK)=0.
          ILAB(JL,JK)=0
        ENDDO
      ENDDO


!-----------------------------------------------------------------

!     4.           DETERMINE EXCHANGE COEFFICIENTS THEREFORE
!                  (A) LIFT SURFACE AIR, CHECK FOR BUOYANCY AND SET FLAG
!                  (B) THEN DEFINE DIFFUSION COEFFICIENTS,I.E.
!                       K=C1 FOR CLOUD LAYER
!                       K=C1*F(RH) FOR CLOUD TOP (TOP ENTRAINMENT)
!                   ----------------------------------------------------


      DO JL=KIDIA,KFDIA
        ZTC5(JL,KLEV)=PTEN5(JL,KLEV)+0.25
        ZQC5(JL,KLEV)=PQEN5(JL,KLEV)
        IF(.NOT.LDCUM(JL)) THEN
          ILAB(JL,KLEV)=1
        ELSE
          ILAB(JL,KLEV)=0
        ENDIF
        LLO2(JL)=.FALSE.
        LLBL(JL)=.TRUE.
      ENDDO

      DO JK=KLEV-1,ILEVH,-1

        IS=0
        DO JL=KIDIA,KFDIA
          IF(PAP5(JL,JK).LT.0.9*PAPH5(JL,KLEV+1)) LLBL(JL)=.FALSE. 
          IF(ILAB(JL,JK+1).GT.0) THEN
            IS=IS+1
          ENDIF
        ENDDO
        IF(IS.EQ.0) CYCLE

        DO JL=KIDIA,KFDIA
          IF(LLBL(JL)) THEN
            ZTC5(JL,JK)=(ZTC5(JL,JK+1)*RCPD+PGEO5(JL,JK+1)-
     &       PGEO5(JL,JK))/RCPD
            ZQC5(JL,JK)=ZQC5(JL,JK+1)
            IF(ILAB(JL,JK+1).GT.0) THEN
              LLFLAG(JL)=.TRUE.
            ELSE
              LLFLAG(JL)=.FALSE.
            ENDIF
            ZAP5(JL,JK)=PAP5(JL,JK)
            ZPP5(JL)=PAP5(JL,JK)
            ZQOLD5(JL)=ZQC5(JL,JK)
          ENDIF
        ENDDO

        DO JL=KIDIA,KFDIA
          IF(.NOT.LLBL(JL)) LLFLAG(JL)=.FALSE.
        ENDDO

        IK=JK
        ICALL=1

        CALL CUADJTQ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPP5,     ZTC5,     ZQC5,     LLFLAG,   ICALL)

        DO JL=KIDIA,KFDIA
          IF(LLBL(JL)) THEN
            IF(ZQC5(JL,JK).NE.ZQOLD5(JL)) THEN
              ILAB(JL,JK)=2
            ENDIF
          ENDIF
        ENDDO

!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLBL(JL)) THEN
            ZBUO5=ZTC5(JL,JK)*(1.+RETV  *ZQC5(JL,JK))-
     &       PTEN5(JL,JK)*(1.+RETV  *PQEN5(JL,JK))
            IF(ZBUO5.LT.0.) ILAB(JL,JK)=0
            IF(ZBUO5.GT.0..AND.ILAB(JL,JK).EQ.0.AND.ILAB(JL,JK+1).EQ.1)
     &       ILAB(JL,JK)=1
            IF(ILAB(JL,JK).EQ.2) LLO2(JL)=.TRUE.
          ENDIF
        ENDDO

      ENDDO

      IS=0
      DO JL=KIDIA,KFDIA
        LLBL(JL)=.TRUE.
        IF(LLO2(JL)) THEN
          IS=IS+1
        ENDIF
      ENDDO
      IF(IS.EQ.0) GO TO 7005

      ITOP=KLEV
      DO JK=KLEV-1,ILEVH,-1

        DO JL=KIDIA,KFDIA
          IF(PAP5(JL,JK).LT.0.9*PAPH5(JL,KLEV+1)) LLBL(JL)=.FALSE. 
        ENDDO

        DO JL=KIDIA,KFDIA
          IF(LLBL(JL)) THEN
            IF(ILAB(JL,JK).EQ.2) THEN
              ZCF5(JL,JK)=ZKDIFF1
              IF(ILAB(JL,KLEV-2).EQ.0) THEN
                ZCF5(JL,JK)=ZKDIFF2
              ENDIF
            ELSE
              ZCF5(JL,JK)=0.
            ENDIF
            IF(ZCF5(JL,JK+1).GT.0..AND.ILAB(JL,JK).EQ.0) THEN
!jfm            ZCF5(JL,JK)=ZCF5(JL,JK+1)*5.*
!jfm     1        MAX(PQEN5(JL,JK+1)/PQSAT5(JL,JK+1)-0.8,0.0)*
!jfm     1        MAX(PQEN5(JL,JK+1)/PQSAT5(JL,JK+1)-PQEN5(JL,JK)/
!jfm     1        PQSAT5(JL,JK),0.)
              Z1S5  = PQEN5(JL,JK)/PQSAT5(JL,JK)
              Z1SP5 = PQEN5(JL,JK+1)/PQSAT5(JL,JK+1)
              IF ((Z1SP5-0.8).GT.0.) THEN
                Z2S5 = Z1SP5-0.8
              ELSE
                Z2S5 = 0.0
              ENDIF
              IF ((Z1SP5-Z1S5).GT.0.) THEN
                Z3S5 = Z1SP5-Z1S5
              ELSE
                Z3S5 = 0.0
              ENDIF
              ZCF5(JL,JK)=ZCF5(JL,JK+1)*5.*Z2S5*Z3S5     
            ENDIF
          ENDIF
        ENDDO

        ZSUM5=0.
        DO JL=KIDIA,KFDIA
          ZSUM5=ZSUM5+ZCF5(JL,JK)
        ENDDO
        IF(ZSUM5.GT.0.) ITOP=JK

      ENDDO

      IF(ITOP.EQ.KLEV) GO TO 7005

!*    4.7          EXCHANGE COEFFICIENTS.


      DO JK=ITOP,KLEV-1
        DO JL=KIDIA,KFDIA
          ZCF5(JL,JK)=ZCF5(JL,JK)*ZCONS1*PAPH5(JL,JK+1)/
     &     ((PGEO5(JL,JK)-PGEO5(JL,JK+1))*
     &     (PTEN5(JL,JK)+PTEN5(JL,JK+1)))
        ENDDO
      ENDDO

!*    4.8          DUMMY SURFACE VALUES OF T AND Q AT SURFACE

      DO JL=KIDIA,KFDIA
        ZCPTS5(JL)=ZTPFAC2*ZCPTGZ5(JL,KLEV)
        ZQS5(JL)=ZTPFAC2*PQEN5(JL,KLEV)
      ENDDO


!----------------------------------------------------------------------

!     5.           SOLUTION OF THE VERTICAL DIFFUSION EQUATION.
!                  --------------------------------------------


      ITOPP1=ITOP+1

!*    5.1          SETTING OF RIGHT HAND SIDES.


      DO JK=ITOP,KLEV
        DO JL=KIDIA,KFDIA
          ZTDIF5(JL,JK)=ZTPFAC2*ZCPTGZ5(JL,JK)
          ZQDIF5(JL,JK)=ZTPFAC2*PQEN5(JL,JK)
        ENDDO
      ENDDO

!*    5.2          TOP LAYER ELIMINATION.


      DO JL=KIDIA,KFDIA
        ZTCOE5(JL)=ZCF5(JL,ITOP)
        ZQDP5=1./(PAPH5(JL,ITOPP1)-PAPH5(JL,ITOP))
        ZDISC5=1./(1.+ZCF5(JL,ITOP)*ZQDP5)
        ZDISC55(JL,ITOP)=ZDISC5
        ZEBS5(JL,ITOP)=ZDISC5*(ZCF5(JL,ITOP)*ZQDP5)
        ZQDIF5(JL,ITOP)=ZDISC5*ZQDIF5(JL,ITOP)
        ZTDIF5(JL,ITOP)=ZDISC5*ZTDIF5(JL,ITOP)
      ENDDO

!*    5.3          ELIMINATION FOR LAYERS BELOW



      DO JK=ITOPP1,KLEV
        DO JL=KIDIA,KFDIA
          ZQDP5=1./(PAPH5(JL,JK+1)-PAPH5(JL,JK))
          ZFAC5=ZTCOE5(JL)*ZQDP5
          ZFAC55(JL,JK)=ZFAC5
          ZTCOE5(JL)=ZCF5(JL,JK)
          ZDISC5=1./(1.+ZFAC5*(1.-ZEBS5(JL,JK-1))+ZCF5(JL,JK)*ZQDP5)
          ZDISC55(JL,JK)=ZDISC5
          ZEBS5(JL,JK)=ZDISC5*(ZCF5(JL,JK)*ZQDP5)
          ZQDIF5(JL,JK)=ZDISC5*(ZQDIF5(JL,JK)+ZFAC5*ZQDIF5(JL,JK-1))
          ZTDIF5(JL,JK)=ZDISC5*(ZTDIF5(JL,JK)+ZFAC5*ZTDIF5(JL,JK-1))
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZQDIF5(JL,KLEV)=ZQDIF5(JL,KLEV)+(ZEBS5(JL,KLEV)*ZQS5(JL))
        ZTDIF5(JL,KLEV)=ZTDIF5(JL,KLEV)+(ZEBS5(JL,KLEV)*ZCPTS5(JL))
      ENDDO

!*    5.5          BACK-SUBSTITUTION.


      DO JK=KLEV-1,ITOP,-1
        DO JL=KIDIA,KFDIA
          ZQDIF5(JL,JK)=ZQDIF5(JL,JK)+(ZEBS5(JL,JK)*ZQDIF5(JL,JK+1))
          ZTDIF5(JL,JK)=ZTDIF5(JL,JK)+(ZEBS5(JL,JK)*ZTDIF5(JL,JK+1))
        ENDDO
      ENDDO


!---------------------------------------------------------------------

!*    6.           INCREMENTATION OF T AND Q TENDENCIES.
!                  -------------------------------------


      DO JK=ITOP,KLEV
        DO JL=KIDIA,KFDIA
          ZDQDT5=(ZQDIF5(JL,JK)-ZTPFAC2*PQEN5(JL,JK))*ZCONS2
          PTENQ5(JL,JK)=PTENQ5(JL,JK)+ZDQDT5
          ZDTDT5=(ZTDIF5(JL,JK)-ZTPFAC2*ZCPTGZ5(JL,JK))/
     &     (ZCONS3+ZCONS4*PQEN5(JL,JK))
          PTENT5(JL,JK)=PTENT5(JL,JK)+ZDTDT5
          PENTH5(JL,JK)=(ZTDIF5(JL,JK)-ZTPFAC2*ZCPTGZ5(JL,JK))*ZCONS2
        ENDDO
      ENDDO


!-----------------------------------------------------------------------

!                 ----- ADJOINT COMPUTATIONS ------

!-----------------------------------------------------------------------  

!*                        INITIALISATIONS
!                         ---------------

      ZTC(:,:)    = 0.         
      ZQC(:,:)    = 0.
      ZCF(:,:)    = 0.         
      ZCPTGZ(:,:) = 0.
      ZTDIF(:,:)  = 0.       
      ZQDIF(:,:)  = 0.
      ZCPTS(:)    = 0.           
      ZQS(:)      = 0.
      ZEBS(:,:)   = 0.        
      ZTCOE(:)    = 0.
      ZAP(:,:)    = 0.       
      ZQOLD(:)    = 0.
      ZPP(:)      = 0.

!---------------------------------------------------------------------

!*    6.           INCREMENTATION OF T AND Q TENDENCIES.
!                  -------------------------------------


      DO JK=KLEV,ITOP,-1
        DO JL=KIDIA,KFDIA
          ZDTDT = 0.
          ZDQDT = 0.

          ZDTDT = ZDTDT + PTENT (JL,JK)
          ZTDIF (JL,JK) = ZTDIF (JL,JK) + ZDTDT/
     &     (ZCONS3+ZCONS4*PQEN5(JL,JK))
          ZCPTGZ (JL,JK) = ZCPTGZ (JL,JK) - ZTPFAC2*ZDTDT/
     &     (ZCONS3+ZCONS4*PQEN5(JL,JK))
          ZDQDT = ZDQDT + PTENQ (JL,JK)
          ZQDIF (JL,JK) = ZQDIF (JL,JK) + ZCONS2*ZDQDT
          PQEN (JL,JK) = PQEN (JL,JK) - ZTPFAC2*ZCONS2*ZDQDT
        ENDDO
      ENDDO

!----------------------------------------------------------------------

!     5.           SOLUTION OF THE VERTICAL DIFFUSION EQUATION.
!                  --------------------------------------------


!*    5.5          BACK-SUBSTITUTION.


      DO JK=ITOP,KLEV-1
        DO JL=KIDIA,KFDIA
          ZTDIF (JL,JK+1) = ZTDIF (JL,JK+1) + ZEBS5(JL,JK)*ZTDIF (JL,JK)
          ZQDIF (JL,JK+1) = ZQDIF (JL,JK+1) + ZEBS5(JL,JK)*ZQDIF (JL,JK)
        ENDDO
      ENDDO

!*    5.3          ELIMINATION FOR LAYERS BELOW


      DO JL=KIDIA,KFDIA
        ZCPTS (JL) = ZCPTS (JL) + ZEBS5(JL,KLEV)*ZTDIF (JL,KLEV)
        ZQS (JL) = ZQS (JL) + ZEBS5(JL,KLEV)*ZQDIF (JL,KLEV)
      ENDDO

      DO JK=KLEV,ITOPP1,-1
        DO JL=KIDIA,KFDIA
          ZTDIF (JL,JK-1)=ZTDIF (JL,JK-1) + ZDISC55(JL,JK)*
     &     ZFAC55(JL,JK)*ZTDIF (JL,JK)
          ZTDIF (JL,JK)=ZDISC55(JL,JK)*ZTDIF (JL,JK)
          ZQDIF (JL,JK-1)=ZQDIF (JL,JK-1) + ZDISC55(JL,JK)*
     &     ZFAC55(JL,JK)*ZQDIF (JL,JK)
          ZQDIF (JL,JK)=ZDISC55(JL,JK)*ZQDIF (JL,JK)
        ENDDO
      ENDDO


!*    5.2          TOP LAYER ELIMINATION.


      DO JL=KIDIA,KFDIA
        ZTDIF (JL,ITOP)=ZDISC55(JL,ITOP)*ZTDIF (JL,ITOP)
        ZQDIF (JL,ITOP)=ZDISC55(JL,ITOP)*ZQDIF (JL,ITOP)
      ENDDO

!*    5.1          SETTING OF RIGHT HAND SIDES.


      DO JK=KLEV,ITOP,-1
        DO JL=KIDIA,KFDIA
          PQEN (JL,JK)=PQEN (JL,JK) + ZTPFAC2*ZQDIF (JL,JK)
          ZQDIF (JL,JK)=0.
          ZCPTGZ (JL,JK)=ZCPTGZ (JL,JK) + ZTPFAC2*ZTDIF (JL,JK)
          ZTDIF (JL,JK)=0.
        ENDDO
      ENDDO

!*    4.8          DUMMY SURFACE VALUES OF T AND Q AT SURFACE

      DO JL=KIDIA,KFDIA
        ZCPTGZ (JL,KLEV)=ZCPTGZ (JL,KLEV) + ZTPFAC2*ZCPTS (JL)
        ZCPTS (JL)=0.
        PQEN (JL,KLEV)=PQEN (JL,KLEV) + ZTPFAC2*ZQS (JL)
        ZQS (JL)=0. 
      ENDDO

!----------------------------------------------------------------------

!*    3.           PRELIMINARY COMPUTATIONS.
!                  ------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PTEN (JL,JK) = PTEN (JL,JK) + RCPD*ZCPTGZ (JL,JK)
          PGEO (JL,JK) = PGEO (JL,JK) + ZCPTGZ (JL,JK)
          ZCPTGZ (JL,JK)=0.
        ENDDO
      ENDDO

 7005 CONTINUE

      RETURN
      END SUBROUTINE CUSTRATAD
