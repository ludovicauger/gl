      SUBROUTINE VDFDIFHAD (KIDIA, KFDIA, KLON, KLEV, KTOP,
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

!**   *VDFDIFHAD* - DOES THE IMPLICIT CALCULATION FOR DIFFUSION OF S. L.
!                   (Adjoint)

!     J.F. MAHFOUF          E.C.M.W.F.    12/02/96

!     MODIFIED BY

!     P.VITERBO          E.C.M.W.F.    29/11/96 (INTRODUCTION OF VDFTSK)

!     adapted from

!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    10-11-89

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE
!     -------

!     SOLVE TRIDIAGONAL MATRICES FOR DIFFUSION OF DRY STATIC ENERGY
!     AND MOISTURE.

!     INTERFACE
!     ---------

!     *VDFDIFHAD* IS CALLED BY *VDFMAINAD*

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
!     *PCPTS*        DRY STATIC ENERGY AT SURFACE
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
!C
!     *PTDIF*        S-DOUBLE-TILDE DEVIDED BY ALFA
!     *PQDIF*        Q-DOUBLE-TILDE DEVIDED BY ALFA
!     *PTSK*         SKIN TEMPERATURE AT T+1
!     *PCPTSP1*      DRY STATIC ENERGY AT SURFACE AT T+1  
!C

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

!*    EXTRA LOCAL STORAGE FOR TRAJECTORY
!     ----- ----- ------- --- ----------

      REAL ZTCOE55   (KLON,KLEV), ZQDP55 (KLON,KLEV), 
     &     ZDISC55   (KLON,KLEV), ZFAC55 (KLON,KLEV),
     &     ZDISQ55   (KLON,KLEV),
     &     ZTDIF55A  (KLON,KLEV), ZQDIF55A (KLON,KLEV),
     &     ZTDIF55B  (KLON,KLEV), ZQDIF55B (KLON,KLEV),
     &     ZTDIF55C  (KLON,KLEV), ZQDIF55C (KLON,KLEV)


      ZTPFAC2 = 1./RVDIFTS
      ZTPFAC3 = 1-ZTPFAC2
      ILEVM1 = KLEV -1
      ITOPP1 = 1+KTOP
!--------------------------------------------------------------------------

!*              -------  TRAJECTORY COMPUTATIONS --------

!--------------------------------------------------------------------------      

!*         1.1     SETTING OF RIGHT HAND SIDES.

      DO JK = KTOP, KLEV
        DO JL = KIDIA, KFDIA
          PTDIF5(JL,JK) =
     &     ZTPFAC2*PCPTGZ5(JL,JK)+RCPD*PTMST*
     &     ((1.+RVTMP2*PQM15(JL,JK))*PTE5(JL,JK)+
     &     RVTMP2*PTM15(JL,JK)*PQE5(JL,JK))
          PQDIF5(JL,JK) = ZTPFAC2*PQM15(JL,JK)+PTMST*PQE5(JL,JK)
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA
        ZTCOE5(JL) = PCFH5(JL,KTOP)
        ZTCOE55 (JL,KTOP) = ZTCOE5(JL)
        ZQDP5 = 1./(PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))
        ZQDP55 (JL,KTOP) = ZQDP5
        ZDISC5 = 1./(1.+PCFH5(JL,KTOP)*ZQDP5)
        ZDISC55 (JL,KTOP) = ZDISC5
        ZEBSH5(JL,KTOP) = ZDISC5*PCFH5(JL,KTOP)*ZQDP5
        ZTDIF55A(JL,KTOP) = PTDIF5(JL,KTOP)
        PTDIF5(JL,KTOP) = ZDISC5*PTDIF5(JL,KTOP)
        ZQDIF55A(JL,KTOP) = PQDIF5(JL,KTOP)
        PQDIF5(JL,KTOP) = ZDISC5*PQDIF5(JL,KTOP)
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.


      DO JK = ITOPP1, ILEVM1
        DO JL = KIDIA, KFDIA
          ZQDP5 = 1./(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))
          ZQDP55 (JL,JK) = ZQDP5
          ZTCOE55(JL,JK) = ZTCOE5(JL)
          ZFAC5 = ZTCOE5(JL)*ZQDP5
          ZFAC55 (JL,JK) = ZFAC5
          ZTCOE5(JL) = PCFH5(JL,JK)
          ZDISC5 =
     &     1./(1.+ZFAC5*(1.-ZEBSH5(JL,JK-1))+PCFH5(JL,JK)*ZQDP5)
          ZDISC55 (JL,JK) = ZDISC5
          ZEBSH5(JL,JK) = ZDISC5*(PCFH5(JL,JK)*ZQDP5)
          ZTDIF55A(JL,JK) = PTDIF5(JL,JK)
          ZTDIF55B(JL,JK-1) = PTDIF5(JL,JK-1)
          PTDIF5(JL,JK) =
     &     ZDISC5*(PTDIF5(JL,JK)+ZFAC5*PTDIF5(JL,JK-1))
          ZQDIF55A(JL,JK) = PQDIF5(JL,JK)
          ZQDIF55B(JL,JK-1) = PQDIF5(JL,JK-1)     
          PQDIF5(JL,JK) =
     &     ZDISC5*(PQDIF5(JL,JK)+ZFAC5*PQDIF5(JL,JK-1))
        ENDDO
      ENDDO

!*         1.4     BOTTOM LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA
        ZQDP5 = 1./(PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))
        ZQDP55 (JL,KLEV) = ZQDP5
        ZTCOE55 (JL,KLEV) = ZTCOE5(JL)
        ZFAC5 = ZTCOE5(JL)*ZQDP5
        ZFAC55 (JL,KLEV) = ZFAC5
        ZDISC5 =
     &   1./(1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+PCFH5(JL,KLEV)*ZQDP5)
        ZDISC55 (JL,KLEV) = ZDISC5
        ZDISQ5 = 1./(1.+ZFAC5*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP5)
        ZDISQ55 (JL,KLEV) = ZDISQ5
        ZAS5(JL) = ZDISC5*ZQDP5*PCFH5(JL,KLEV)
        ZAQ5(JL) = ZDISQ5*ZQDP5*PCSAT5(JL)*PCFQ5(JL)
        ZTDIF55A(JL,KLEV) = PTDIF5(JL,KLEV)
        ZTDIF55B(JL,ILEVM1) = PTDIF5(JL,ILEVM1)
        ZBS5(JL) = RVDIFTS*ZDISC5*
     &   (PTDIF5(JL,KLEV)+ZFAC5*PTDIF5(JL,ILEVM1))
        ZQDIF55A(JL,KLEV) = PQDIF5(JL,KLEV)
        ZQDIF55B(JL,ILEVM1) = PQDIF5(JL,ILEVM1)
        ZBQ5(JL) = RVDIFTS*ZDISQ5*
     &   (PQDIF5(JL,KLEV)+ZFAC5*PQDIF5(JL,ILEVM1))

      ENDDO

!*         1.5     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                  BALANCE OVER LAND

      CALL VDFTSK(KIDIA  ,KFDIA  ,KLON
     &           ,LDLAND ,PTMST
     &           ,PCVS5  ,PSSRFL5,PSLRFL5,PEMIS ,PTSKM1M5,PCFH5(1,KLEV)
     &           ,PCSAT5 ,PQS5   ,PCAIR5 ,PQM15(1,KLEV)  ,PCFQ5  ,PDQS5
     &           ,PTSM1M5,PCPTS5
     &           ,ZAS5   ,ZAQ5   ,ZBS5   ,ZBQ5
     &           ,PTDIF5(1,KLEV),PQDIF5(1,KLEV),PTSK5,PQSP15,PCPTSP15)

!*         1.6     BACK-SUBSTITUTION.


      DO JK = ILEVM1, KTOP, -1
        DO JL = KIDIA, KFDIA
          ZTDIF55C(JL,JK+1) = PTDIF5(JL,JK+1)
          PTDIF5(JL,JK) = PTDIF5(JL,JK)+ZEBSH5(JL,JK)*PTDIF5(JL,JK+1)
          ZQDIF55C(JL,JK+1) = PQDIF5(JL,JK+1)
          PQDIF5(JL,JK) = PQDIF5(JL,JK)+ZEBSH5(JL,JK)*PQDIF5(JL,JK+1)
        ENDDO
      ENDDO

!---------------------------------------------------------------------------

!*                  ------- ADJOINT COMPUTATIONS -------

!---------------------------------------------------------------------------

!*         1.7     INITIALISATIONS


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZEBSH (JL,JK) = 0.
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA           
        ZAQ   (JL) = 0.
        ZBQ   (JL) = 0.
        ZAS   (JL) = 0.
        ZBS   (JL) = 0.
        ZTCOE (JL) = 0.
      ENDDO   

!*         1.6     BACK-SUBSTITUTION.


      DO JK = KTOP, ILEVM1
        DO JL = KIDIA, KFDIA
          PQDIF(JL,JK+1) = PQDIF(JL,JK+1) + ZEBSH5(JL,JK)*PQDIF(JL,JK)
          ZEBSH(JL,JK) = ZEBSH(JL,JK) + ZQDIF55C(JL,JK+1)*PQDIF(JL,JK)
          PTDIF(JL,JK+1) = PTDIF(JL,JK+1) + ZEBSH5(JL,JK)*PTDIF(JL,JK)
          ZEBSH(JL,JK) = ZEBSH(JL,JK) + ZTDIF55C(JL,JK+1)*PTDIF(JL,JK)
        ENDDO
      ENDDO

!*         1.5     COMPUTE SKIN TEMPERATURE FROM SURFACE ENERGY
!                  BALANCE OVER LAND

      CALL VDFTSKAD(KIDIA,KFDIA,KLON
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

!*         1.4     BOTTOM LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA

        ZDISQ   = 0.
        ZFAC    = 0.
        ZQDP    = 0.
        ZDISC   = 0.

        ZDISQ = ZDISQ + RVDIFTS* ZBQ(JL)*
     &   (ZQDIF55A(JL,KLEV)+ZFAC55(JL,KLEV)*ZQDIF55B(JL,ILEVM1))   
        PQDIF(JL,KLEV) = PQDIF(JL,KLEV) + 
     &   RVDIFTS* ZBQ(JL)*ZDISQ55(JL,KLEV)
        ZFAC = ZFAC +  RVDIFTS*ZBQ(JL)*
     &   ZDISQ55(JL,KLEV)*ZQDIF55B(JL,ILEVM1)
        PQDIF(JL,ILEVM1) = PQDIF(JL,ILEVM1) + RVDIFTS*ZBQ(JL)*
     &   ZDISQ55(JL,KLEV)*ZFAC55(JL,KLEV) 
        ZBQ(JL) = 0.
        ZDISC = ZDISC + RVDIFTS* ZBS(JL)*
     &   (ZTDIF55A(JL,KLEV)+ZFAC55(JL,KLEV)*ZTDIF55B(JL,ILEVM1))   
        PTDIF(JL,KLEV) = PTDIF(JL,KLEV) + 
     &   RVDIFTS* ZBS(JL)*ZDISC55(JL,KLEV)
        ZFAC = ZFAC +  RVDIFTS*ZBS(JL)*
     &   ZDISC55(JL,KLEV)*ZTDIF55B(JL,ILEVM1)
        PTDIF(JL,ILEVM1) = PTDIF(JL,ILEVM1) + RVDIFTS*ZBS(JL)*
     &   ZDISC55(JL,KLEV)*ZFAC55(JL,KLEV) 
        ZBS(JL) = 0.
        ZDISQ = ZDISQ + ZAQ(JL)*ZQDP55(JL,KLEV)*PCSAT5(JL)*
     &   PCFQ5(JL)         
        ZQDP = ZQDP + ZAQ(JL)*ZDISQ55(JL,KLEV)*PCSAT5(JL)*PCFQ5(JL)
        PCSAT(JL) = PCSAT(JL) + ZAQ(JL)*
     &   ZDISQ55(JL,KLEV)*ZQDP55(JL,KLEV)*PCFQ5(JL)
        PCFQ(JL)  = PCFQ(JL)  + ZAQ(JL)*
     &   ZDISQ55(JL,KLEV)*ZQDP55(JL,KLEV)*PCSAT5(JL)
        ZAQ (JL) = 0.
        ZDISC = ZDISC + ZAS(JL)*ZQDP55(JL,KLEV)*PCFH5(JL,KLEV)         
        ZQDP = ZQDP + ZAS(JL)*ZDISC55(JL,KLEV)*PCFH5(JL,KLEV)
        PCFH(JL,KLEV) = PCFH(JL,KLEV) + ZAS(JL)*
     &   ZDISC55(JL,KLEV)*ZQDP55(JL,KLEV)
        ZAS (JL) = 0.
        ZFAC     = ZFAC - ZDISQ*(1.-ZEBSH5(JL,ILEVM1))/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP55(JL,KLEV))**2  
        ZEBSH(JL,ILEVM1) = ZEBSH(JL,ILEVM1) + ZDISQ*ZFAC55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP55(JL,KLEV))**2          
        PCAIR(JL) = PCAIR(JL) - ZDISQ*PCFQ5(JL)*ZQDP55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP55(JL,KLEV))**2 
        PCFQ(JL) = PCFQ(JL) - ZDISQ*PCAIR5(JL)*ZQDP55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP55(JL,KLEV))**2
        ZQDP     = ZQDP -  ZDISQ*PCAIR5(JL)*PCFQ5(JL)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCAIR5(JL)*PCFQ5(JL)*ZQDP55(JL,KLEV))**2
        ZFAC     = ZFAC - ZDISC*(1.-ZEBSH5(JL,ILEVM1))/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCFH5(JL,KLEV)*ZQDP55(JL,KLEV))**2  
        ZEBSH(JL,ILEVM1) = ZEBSH(JL,ILEVM1) + ZDISC*ZFAC55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCFH5(JL,KLEV)*ZQDP55(JL,KLEV))**2          
        PCFH(JL,KLEV) = PCFH(JL,KLEV) - ZDISC*ZQDP55(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCFH5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZQDP     = ZQDP -  ZDISC*PCFH5(JL,KLEV)/
     &   (1.+ZFAC55(JL,KLEV)*(1.-ZEBSH5(JL,ILEVM1))+
     &   PCFH5(JL,KLEV)*ZQDP55(JL,KLEV))**2
        ZTCOE(JL) = ZTCOE(JL) + ZFAC*ZQDP55(JL,KLEV)
        ZQDP      = ZQDP      + ZFAC*ZTCOE55(JL,KLEV)
        PAPHM1(JL,KLEV+1) = PAPHM1(JL,KLEV+1) - ZQDP/
     &   (PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))**2    
        PAPHM1(JL,KLEV  ) = PAPHM1(JL,KLEV  ) + ZQDP/
     &   (PAPHM15(JL,KLEV+1)-PAPHM15(JL,KLEV))**2         
      ENDDO

!*         1.3     ELIMINATION FOR MIDDLE LAYERS.


      DO JK = ILEVM1, ITOPP1, -1
        DO JL = KIDIA, KFDIA

          ZFAC    = 0.
          ZQDP    = 0.
          ZDISC   = 0.

          ZDISC =  ZDISC + PQDIF(JL,JK)*
     &     (ZQDIF55A(JL,JK)+ZFAC55(JL,JK)*ZQDIF55B(JL,JK-1))
          PQDIF(JL,JK-1) = PQDIF(JL,JK-1) + PQDIF(JL,JK)*
     &     ZDISC55(JL,JK)*ZFAC55(JL,JK)
          ZFAC = ZFAC + PQDIF(JL,JK)*ZDISC55(JL,JK)*ZQDIF55B(JL,JK-1)
          PQDIF(JL,JK) = ZDISC55(JL,JK)*PQDIF(JL,JK)
          ZDISC =  ZDISC + PTDIF(JL,JK)*
     &     (ZTDIF55A(JL,JK)+ZFAC55(JL,JK)*ZTDIF55B(JL,JK-1))
          PTDIF(JL,JK-1) = PTDIF(JL,JK-1) + PTDIF(JL,JK)*
     &     ZDISC55(JL,JK)*ZFAC55(JL,JK)
          ZFAC = ZFAC + PTDIF(JL,JK)*ZDISC55(JL,JK)*ZTDIF55B(JL,JK-1)
          PTDIF(JL,JK) = ZDISC55(JL,JK)*PTDIF(JL,JK)
          ZDISC = ZDISC + ZEBSH(JL,JK)*PCFH5(JL,JK)*ZQDP55(JL,JK)
          PCFH(JL,JK) = PCFH(JL,JK) + ZEBSH(JL,JK)*ZDISC55(JL,JK)*
     &     ZQDP55(JL,JK)
          ZQDP = ZQDP + ZEBSH(JL,JK)*ZDISC55(JL,JK)*PCFH5(JL,JK)
          ZEBSH(JL,JK) = 0.
          ZFAC = ZFAC - ZDISC*(1.-ZEBSH5(JL,JK-1))/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSH5(JL,JK-1))+
     &     PCFH5(JL,JK)*ZQDP55(JL,JK))**2
          ZEBSH(JL,JK-1) = ZEBSH(JL,JK-1) + ZDISC*ZFAC55(JL,JK)/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSH5(JL,JK-1))+
     &     PCFH5(JL,JK)*ZQDP55(JL,JK))**2
          PCFH(JL,JK) = PCFH(JL,JK) - ZDISC*ZQDP55(JL,JK)/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSH5(JL,JK-1))+
     &     PCFH5(JL,JK)*ZQDP55(JL,JK))**2
          ZQDP = ZQDP - ZDISC*PCFH5(JL,JK)/
     &     (1.+ZFAC55(JL,JK)*(1.-ZEBSH5(JL,JK-1))+
     &     PCFH5(JL,JK)*ZQDP55(JL,JK))**2
          PCFH(JL,JK) = PCFH(JL,JK) +  ZTCOE(JL)        
          ZTCOE(JL) = 0.
          ZTCOE(JL) = ZTCOE(JL) + ZFAC*ZQDP55(JL,JK)
          ZQDP = ZQDP + ZFAC*ZTCOE55(JL,JK)
          PAPHM1(JL,JK+1) = PAPHM1(JL,JK+1) - ZQDP/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
          PAPHM1(JL,JK  ) = PAPHM1(JL,JK  ) + ZQDP/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
        ENDDO
      ENDDO

!*         1.2     TOP LAYER ELIMINATION.


      DO JL = KIDIA, KFDIA

        ZQDP    = 0.
        ZDISC   = 0.

        ZDISC = ZDISC + PQDIF(JL,KTOP)*ZQDIF55A(JL,KTOP)
        PQDIF(JL,KTOP) = ZDISC55(JL,KTOP)*PQDIF(JL,KTOP)
        ZDISC = ZDISC + PTDIF(JL,KTOP)*ZTDIF55A(JL,KTOP)
        PTDIF(JL,KTOP) = ZDISC55(JL,KTOP)*PTDIF(JL,KTOP)
        ZDISC = ZDISC + ZEBSH(JL,KTOP)*PCFH5(JL,KTOP)*ZQDP55(JL,KTOP)
        PCFH(JL,KTOP) = PCFH(JL,KTOP) + ZEBSH(JL,KTOP)*
     &                ZDISC55(JL,KTOP)*ZQDP55(JL,KTOP)
        ZQDP = ZQDP + ZEBSH(JL,KTOP)*ZDISC55(JL,KTOP)*PCFH5(JL,KTOP)
        ZEBSH(JL,KTOP) = 0.
        PCFH(JL,KTOP) = PCFH(JL,KTOP) - ZDISC*ZQDP55(JL,KTOP)/
     &                 (1.+PCFH5(JL,KTOP)*ZQDP55(JL,KTOP))**2
        ZQDP = ZQDP -  ZDISC*PCFH5(JL,KTOP)/          
     &                 (1.+PCFH5(JL,KTOP)*ZQDP55(JL,KTOP))**2
        PAPHM1(JL,ITOPP1) = PAPHM1(JL,ITOPP1) - ZQDP/
     &                     (PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))**2
        PAPHM1(JL,KTOP) = PAPHM1(JL,KTOP) + ZQDP/
     &                   (PAPHM15(JL,ITOPP1)-PAPHM15(JL,KTOP))**2
        PCFH(JL,KTOP) =  PCFH(JL,KTOP) + ZTCOE(JL)
        ZTCOE(JL) = 0.
      ENDDO

!*         1.1     SETTING OF RIGHT HAND SIDES.


      DO JK = KTOP, KLEV
        DO JL = KIDIA, KFDIA
          PQM1(JL,JK) = PQM1(JL,JK) + PQDIF(JL,JK)*ZTPFAC2
          PQE (JL,JK) = PQE (JL,JK) + PQDIF(JL,JK)*PTMST
          PQDIF(JL,JK) = 0.
          PCPTGZ(JL,JK) = PCPTGZ(JL,JK) + PTDIF(JL,JK)*ZTPFAC2
          PTM1(JL,JK) = PTM1(JL,JK) + PTDIF(JL,JK)*RCPD*
     &     PTMST*RVTMP2*PQE5(JL,JK)
          PQE(JL,JK) = PQE(JL,JK) + PTDIF(JL,JK)*RCPD*
     &     PTMST*RVTMP2*PTM15(JL,JK)
          PQM1(JL,JK) = PQM1(JL,JK) + PTDIF(JL,JK)*RCPD*
     &     PTMST*RVTMP2*PTE5(JL,JK)
          PTE(JL,JK) = PTE(JL,JK) + PTDIF(JL,JK)*RCPD*
     &     PTMST*(1.+RVTMP2*PQM15(JL,JK))
          PTDIF(JL,JK) = 0.          
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE VDFDIFHAD
