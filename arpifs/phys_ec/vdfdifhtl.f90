      SUBROUTINE VDFDIFHTL (KIDIA, KFDIA, KLON, KLEV, KTOP,
     &                      LDLAND  ,PTMST  , 
     &                      PSSRFL5 ,PSLRFL5,PEMIS   ,
     &                      PCPTGZ5 ,PTM15  ,PQM15   , 
     &                      PAPHM15 ,PCFH5  ,PCFQ5   , 
     &                      PTDIF5  ,PQDIF5 ,PCPTS5  , PQS5, 
     &                      PCAIR5  ,PCSAT5 ,PDQS5   ,
     &                      PTSKM1M5,PTSK5  ,PTSM1M5 , 
     &                      PCVS5   ,PQSP15 ,PCPTSP15, 
     &                      PTE5    ,PQE5   ,
     &                      PSSRFL  ,PSLRFL , 
     &                      PCPTGZ  ,PTM1   ,PQM1    , 
     &                      PAPHM1  ,PCFH   ,PCFQ    , 
     &                      PTDIF   ,PQDIF  ,PCPTS   , PQS, 
     &                      PCAIR   ,PCSAT  ,PDQS    , 
     &                      PTSKM1M ,PTSK   ,PTSM1M  ,
     &                      PCVS    ,PQSP1  ,PCPTSP1 , 
     &                      PTE     ,PQE)
!     ------------------------------------------------------------------

!**   *VDFDIFHTL* - DOES THE IMPLICIT CALCULATION FOR DIFFUSION OF S. L.
!                   (Tangent linear)

!     J.F. MAHFOUF          E.C.M.W.F.    02/10/95

!     MODIFIED BY

!     P.VITERBO          E.C.M.W.F.    29/11/96 (INTRODUCTION OF VDFTSK)

!     adapted from

!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    10-11-89

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE
!     -------

!     SOLVE TRIDIAGONAL MATRICES FOR DIFFUSION OF DRY STATIC ENERGY
!     AND MOISTURE; IN SO DOING, IT ALSO SOLVES THE SKIN TEMPERATURE
!     EQUATION.

!     INTERFACE
!     ---------

!     *VDFDIFHTL* IS CALLED BY *VDFMAINTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTOP*         INDEX FOR BOUNDARY LAYER TOP
!     *LDLAND*       (LOGICAL) LAND-SEA MASK


!     INPUT PARAMETERS (REAL):

!     *PCPTGZ5*      DRY STATIC ENERGY    AT T-1             (Trajectory)
!     *PTM15*        TEMPERATURE AT T-1                      (Trajectory)
!     *PQM15*        SPECIFIC HUMIDITY    AT T-1             (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                         (Trajectory)
!     *PCFH5*        PROP. TO EXCH. COEFF. FOR HEAT (C,K-STAR IN DOC.)
!                                                            (Trajectory)
!     *PCFQ5*        IDEM FOR MOISTURE (SURFACE LAYER ONLY)  (Trajectory)
!     *PCPTS5*       DRY STATIC ENRGY AT SURFACE             (Trajectory)
!     *PQS5*         SATURATION Q AT SURFACE(Trajectory)
!     *PCAIR5*       MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                                                            (Trajectory)
!                    FOR SURFACE FLUX COMPUTATION            (Trajectory)
!     *PCSAT5*       MULTIPLICATION FACTOR FOR QS AT SURFACE (Trajectory)
!                    FOR SURFACE FLUX COMPUTATION            (Trajectory)
!     *PDQS5*        D/DT (PQS)                              (Trajectory)
!     *PTSKM1M5      SKIN TEMPERATURE AT T-1                 (Trajectory)
!     *PSSRFL5*      NET SOLAR RADIATION AT THE SURFACE      (Trajectory)
!     *PSLRFL5*      NET THERMAL RADIATION AT THE SURFACE    (Trajectory)
!     *PTSM1M5*      TOP SOIL LAYER TEMPERATURE              (Trajectory)
!     *PCVS5*        SNOW COVER FRACTION                     (Trajectory)
!     *PTE5*         TEMPERATURE TENDENCY                    (Trajectory)
!     *PQE5*         MOISTURE TENDENCY                       (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PCPTGZ*       DRY STATIC ENERGY    AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMIDITY    AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT (C,K-STAR IN DOC.)
!     *PCFQ*         IDEM FOR MOISTURE (SURFACE LAYER ONLY)
!     *PCPTS*        DRY STATIC ENRGY AT SURFACE
!     *PQS*          SATURATION Q AT SURFACE
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PDQS*         D/DT (PQS)
!     *PTSKM1M*      SKIN TEMPERATURE AT T-1
!     *PSSRFL*       NET SOLAR RADIATION AT THE SURFACE
!     *PSLRFL*       NET THERMAL RADIATION AT THE SURFACE
!     *PTSM1M*       TOP SOIL LAYER TEMPERATURE
!     *PEMIS*        MODEL SURFACE LONGWAVE EMISSIVITY
!     *PCVS*         SNOW COVER FRACTION
!     *PTE*          TEMPERATURE TENDENCY
!     *PQE*          MOISTURE TENDENCY


!     OUTPUT PARAMETERS (REAL):

!     *PTDIF5*       S-DOUBLE-TILDE DEVIDED BY ALFA       (Trajectory)
!     *PQDIF5*       Q-DOUBLE-TILDE DEVIDED BY ALFA       (Trajectory)
!     *PTSK5*        SKIN TEMPERATURE AT T+1              (Trajectory)
!     *PCPTSP15*     DRY STATIC ENERGY AT SURFACE AT T+1  (Trajectory)

!     *PTDIF*        S-DOUBLE-TILDE DEVIDED BY ALFA
!     *PQDIF*        Q-DOUBLE-TILDE DEVIDED BY ALFA
!     *PTSK*         SKIN TEMPERATURE AT T+1
!     *PCPTSP1*      DRY STATIC ENERGY AT SURFACE AT T+1


!     METHOD
!     ------

!     *LU*-DECOMPOSITION AND BACK SUBSTITUTION IN ONE DOWNWARD SCAN
!     AND ONE UPWARD SCAN.

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS
      USE YOMCST   , ONLY : RCPD
      USE YOETHF   , ONLY : RVTMP2

      IMPLICIT LOGICAL (L)

      LOGICAL   LDLAND(KLON)
      REAL  PCPTGZ5(KLON,KLEV),
     &      PTM15 (KLON,KLEV) ,PQM15(KLON,KLEV)  ,PAPHM15(KLON,KLEV+1),
     &      PCFH5  (KLON,KLEV),PCFQ5(KLON)       ,PTDIF5(KLON,KLEV)   ,
     &      PQDIF5 (KLON,KLEV),PCPTS5 (KLON)     ,PQS5  (KLON)        ,
     &      PCAIR5 (KLON)     ,PCSAT5 (KLON)     ,PDQS5(KLON)         ,
     &      PTSKM1M5(KLON)    ,PTSK5(KLON)       ,
     &      PTSM1M5(KLON)     ,PCVS5(KLON)       ,PQSP15(KLON)        ,
     &      PCPTSP15(KLON)    ,PTE5(KLON,KLEV)   ,PQE5(KLON,KLEV)     ,
     &      PSSRFL5(KLON)     ,PSLRFL5(KLON)     ,PEMIS(KLON)

      REAL  PCPTGZ(KLON,KLEV),
     &      PTM1 (KLON,KLEV) ,PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),
     &      PCFH  (KLON,KLEV),PCFQ(KLON)       ,PTDIF(KLON,KLEV)   ,
     &      PQDIF (KLON,KLEV),PCPTS (KLON)     ,PQS  (KLON)        ,
     &      PCAIR (KLON)     ,PCSAT (KLON)     ,PDQS(KLON)         ,
     &      PTSKM1M(KLON)    ,PTSK(KLON)       ,
     &      PTSM1M(KLON)     ,PCVS(KLON)       ,PQSP1(KLON)        ,
     &      PCPTSP1(KLON)    ,PTE(KLON,KLEV)   ,PQE(KLON,KLEV)     ,
     &      PSSRFL(KLON)     ,PSLRFL(KLON)

!*    LOCAL STORAGE
!     ----- -------

      REAL ZTCOE5(KLON), ZEBSH5(KLON,KLEV)
      REAL ZAQ5(KLON),ZBQ5(KLON),ZAS5(KLON),ZBS5(KLON)

      REAL ZTCOE (KLON), ZEBSH (KLON,KLEV)
      REAL ZAQ (KLON),ZBQ (KLON),ZAS (KLON),ZBS (KLON)


      ZTPFAC2 = 1./RVDIFTS
      ZTPFAC3 = 1-ZTPFAC2
      ILEVM1  = -1+KLEV
      ITOPP1  = 1+KTOP

!*         1.1     SETTING OF RIGHT HAND SIDES.

      DO JK = KTOP, KLEV
        DO JL = KIDIA, KFDIA
          Z1S  = RVTMP2*PTM1 (JL,JK)
          Z1S5 = RVTMP2*PTM15(JL,JK)
          Z2S  = RCPD*PTMST
          PTDIF (JL,JK) = ZTPFAC2*PCPTGZ (JL,JK)+ 
     &                    Z2S*(RVTMP2*PQM1(JL,JK)*PTE5(JL,JK)+
     &                    (1.+RVTMP2*PQM15(JL,JK))*PTE (JL,JK)+  
     &                    Z1S5*PQE(JL,JK) + Z1S*PQE5(JL,JK))   
          PTDIF5(JL,JK) = ZTPFAC2*PCPTGZ5(JL,JK)+
     &                    Z2S*((1.+RVTMP2*PQM15(JL,JK))*
     &                    PTE5(JL,JK)+Z1S5*PQE5(JL,JK))
          PQDIF (JL,JK) = ZTPFAC2*PQM1 (JL,JK)+PTMST*PQE (JL,JK)
          PQDIF5(JL,JK) = ZTPFAC2*PQM15(JL,JK)+PTMST*PQE5(JL,JK)
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.

      DO JL = KIDIA, KFDIA
        ZTCOE (JL) = PCFH (JL,KTOP)
        ZTCOE5(JL) = PCFH5(JL,KTOP)
        ZQDP  = -(PAPHM1 (JL,ITOPP1)-PAPHM1 (JL,KTOP))/
     &           (PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))**2
        ZQDP5 = 1./(PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))
        ZDISC  = -(ZQDP*PCFH5(JL,KTOP)+ZQDP5*PCFH(JL,KTOP))/
     &            (1.+PCFH5(JL,KTOP)*ZQDP5)**2
        ZDISC5 = 1./(1.+PCFH5(JL,KTOP)*ZQDP5)
        ZEBSH (JL,KTOP) = (ZQDP*PCFH5(JL,KTOP)+ZQDP5*PCFH(JL,KTOP))*
     &                     ZDISC5+(PCFH5(JL,KTOP)*ZQDP5)*ZDISC
        ZEBSH5(JL,KTOP) =  ZDISC5*(PCFH5(JL,KTOP)*ZQDP5)
        PTDIF (JL,KTOP) = PTDIF(JL,KTOP)*ZDISC5+PTDIF5(JL,KTOP)*ZDISC
        PTDIF5(JL,KTOP) = ZDISC5*PTDIF5(JL,KTOP)
        PQDIF (JL,KTOP) = PQDIF(JL,KTOP)*ZDISC5+PQDIF5(JL,KTOP)*ZDISC
        PQDIF5(JL,KTOP) = ZDISC5*PQDIF5(JL,KTOP)
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.

      DO JK = ITOPP1, ILEVM1
        DO JL = KIDIA, KFDIA
          ZQDP  = -(PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))/
     &             (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
          ZQDP5 = 1./(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))
          ZFAC  = ZQDP*ZTCOE5(JL)+ZQDP5*ZTCOE(JL)
          ZFAC5 = ZTCOE5(JL)*ZQDP5
          ZTCOE (JL) = PCFH (JL,JK)
          ZTCOE5(JL) = PCFH5(JL,JK)
          ZDISC = -   (  -ZEBSH (JL,JK-1)*ZFAC5 +
     &                (1.-ZEBSH5(JL,JK-1))*ZFAC +
     &                 ZQDP*PCFH5(JL,JK)+ZQDP5*PCFH(JL,JK))/
     &                (1.+ZFAC5*(1.-ZEBSH5(JL,JK-1))+
     &                 PCFH5(JL,JK)*ZQDP5)**2
          ZDISC5 = 1./(1.+ZFAC5*(1.-ZEBSH5(JL,JK-1))+
     &                 PCFH5(JL,JK)*ZQDP5)
          ZEBSH (JL,JK) =(ZQDP*PCFH5(JL,JK)+ZQDP5*PCFH(JL,JK))*
     &                    ZDISC5+
     &                   (PCFH5(JL,JK)*ZQDP5)*ZDISC
          ZEBSH5(JL,JK) = ZDISC5*(PCFH5(JL,JK)*ZQDP5)
          PTDIF (JL,JK) = (PTDIF(JL,JK)+(PTDIF(JL,JK-1)*ZFAC5+
     &                     PTDIF5(JL,JK-1)*ZFAC))*ZDISC5+
     &                     (PTDIF5(JL,JK)+ZFAC5*PTDIF5(JL,JK-1))*ZDISC
          PTDIF5(JL,JK) = ZDISC5*(PTDIF5(JL,JK)+ZFAC5*PTDIF5(JL,JK-1))
          PQDIF (JL,JK) = (PQDIF(JL,JK)+(PQDIF(JL,JK-1)*ZFAC5+
     &                     PQDIF5(JL,JK-1)*ZFAC))*ZDISC5+
     &                    (PQDIF5(JL,JK)+ZFAC5*PQDIF5(JL,JK-1))*ZDISC
          PQDIF5(JL,JK) = ZDISC5*(PQDIF5(JL,JK)+ZFAC5*PQDIF5(JL,JK-1))
        ENDDO
      ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.

      DO JL = KIDIA, KFDIA
        ZQDP  = -(PAPHM1 (JL,KLEV+1)-PAPHM1 (JL,KLEV))/
     &           (PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))**2
        ZQDP5 = 1./(PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))
        ZFAC  = ZQDP*ZTCOE5(JL)+ZQDP5*ZTCOE(JL)
        ZFAC5 = ZTCOE5(JL)*ZQDP5
        ZDISC = -   (  -ZEBSH (JL,ILEVM1)*ZFAC5+
     &              (1.-ZEBSH5(JL,ILEVM1))*ZFAC+
     &               ZQDP*PCFH5(JL,KLEV)+ZQDP5*PCFH(JL,KLEV))/
     &              (1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+
     &               PCFH5(JL,KLEV)*ZQDP5)**2
        ZDISC5 = 1./(1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+
     &               PCFH5(JL,KLEV)*ZQDP5)
        Z1S  = PCFQ(JL)*PCAIR5(JL)+PCFQ5(JL)*PCAIR(JL)
        Z1S5 = PCAIR5(JL)*PCFQ5(JL)
        ZDISQ  = - (  -ZEBSH (JL,ILEVM1)*ZFAC5+
     &             (1.-ZEBSH5(JL,ILEVM1))*ZFAC+
     &              ZQDP*Z1S5+ZQDP5*Z1S)/
     &             (1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+
     &              Z1S5*ZQDP5)**2
        ZDISQ5 = 1./(1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+
     &              Z1S5*ZQDP5)
        Z1S  = ZQDP*ZDISC5+ZQDP5*ZDISC
        Z1S5 = ZDISC5*ZQDP5
        ZAS (JL) = PCFH(JL,KLEV)*Z1S5+PCFH5(JL,KLEV)*Z1S
        ZAS5(JL) = Z1S5*PCFH5(JL,KLEV)
        Z1S  = ZQDP*ZDISQ5+ZQDP5*ZDISQ
        Z1S5 = ZDISQ5*ZQDP5
        Z2S  = PCSAT(JL)*Z1S5+PCSAT5(JL)*Z1S
        Z2S5 = Z1S5*PCSAT5(JL)
        ZAQ (JL) = PCFQ(JL)*Z2S5+PCFQ5(JL)*Z2S
        ZAQ5(JL) = Z2S5*PCFQ5(JL)
        Z1S  = RVDIFTS*ZDISC
        Z1S5 = RVDIFTS*ZDISC5
        ZBS (JL) =  Z1S *(PTDIF5(JL,KLEV)+ZFAC5*PTDIF5(JL,ILEVM1))+
     &              Z1S5*(PTDIF (JL,KLEV)+ZFAC *PTDIF5(JL,ILEVM1) +
     &                                    ZFAC5*PTDIF (JL,ILEVM1))
        ZBS5(JL) =  Z1S5*(PTDIF5(JL,KLEV)+ZFAC5*PTDIF5(JL,ILEVM1))
        Z1S  = RVDIFTS*ZDISQ
        Z1S5 = RVDIFTS*ZDISQ5
        ZBQ (JL) =  Z1S *(PQDIF5(JL,KLEV)+ZFAC5*PQDIF5(JL,ILEVM1))+
     &              Z1S5*(PQDIF (JL,KLEV)+ZFAC *PQDIF5(JL,ILEVM1) +
     &                                    ZFAC5*PQDIF (JL,ILEVM1))
        ZBQ5(JL) =  Z1S5*(PQDIF5(JL,KLEV)+ZFAC5*PQDIF5(JL,ILEVM1))
      ENDDO

!*         1.5     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                  BALANCE OVER LAND

      CALL VDFTSKTL(KIDIA,KFDIA,KLON
     &           ,LDLAND ,PTMST
     &           ,PCVS5  ,PSSRFL5,PSLRFL5,PEMIS  ,PTSKM1M5,PCFH5(1,KLEV)
     &           ,PCSAT5 ,PQS5   ,PCAIR5 ,PQM15(1,KLEV),PCFQ5  ,PDQS5
     &           ,PTSM1M5,PCPTS5
     &           ,ZAS5   ,ZAQ5   ,ZBS5   ,ZBQ5
     &           ,PTDIF5(1,KLEV),PQDIF5(1,KLEV),PTSK5  ,PQSP15 ,PCPTSP15
     &           ,PCVS   ,PSSRFL ,PSLRFL ,        PTSKM1M,PCFH(1,KLEV)
     &           ,PCSAT  ,PQS    ,PCAIR  ,PQM1(1,KLEV),PCFQ   ,PDQS
     &           ,PTSM1M ,PCPTS
     &           ,ZAS    ,ZAQ    ,ZBS    ,ZBQ
     &           ,PTDIF(1,KLEV),PQDIF(1,KLEV),PTSK   ,PQSP1  ,PCPTSP1)

!*         1.6     BACK-SUBSTITUTION.

      DO JK = ILEVM1, KTOP, -1
        DO JL = KIDIA, KFDIA
          PTDIF (JL,JK) = PTDIF (JL,JK)+
     &                   (PTDIF (JL,JK+1)*ZEBSH5(JL,JK)+
     &                    PTDIF5(JL,JK+1)*ZEBSH (JL,JK))
          PTDIF5(JL,JK) = PTDIF5(JL,JK)+ZEBSH5(JL,JK)*PTDIF5(JL,JK+1)
          PQDIF (JL,JK) = PQDIF (JL,JK)+
     &                   (PQDIF (JL,JK+1)*ZEBSH5(JL,JK)+
     &                    PQDIF5(JL,JK+1)*ZEBSH (JL,JK))
          PQDIF5(JL,JK) = PQDIF5(JL,JK)+ZEBSH5(JL,JK)*PQDIF5(JL,JK+1)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE VDFDIFHTL
