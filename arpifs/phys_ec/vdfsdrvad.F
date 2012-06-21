      SUBROUTINE VDFSDRVAD (KIDIA,KFDIA,KLON,KLEV      ,
     &                      LDLAND  ,LDSICE  ,PTMST    , 
     &                      PQM15   ,PCFH5   ,PCFQ5    , 
     &                      PTDIF5  ,PQDIF5  ,PTSKM1M5 ,
     &                      PQS5    ,PCPTS5  ,PCPTGZ5  , 
     &                      PCAIR5  ,PCSAT5  ,PQSP15   ,
     &                      PCPTSP15,PAHFS5  ,PEVAP5   ,
     &                      PQM1    ,PCFH    ,PCFQ     , 
     &                      PTDIF   ,PQDIF   ,PTSKM1M  ,
     &                      PQS     ,PCPTS   ,PCPTGZ   , 
     &                      PCAIR   ,PCSAT   ,PQSP1    ,
     &                      PCPTSP1 ,PAHFS   ,PEVAP    ) 
!     ------------------------------------------------------------------

!**   *VDFSDRVAD* - COMPUTES DERIVATIVES FOR *SURF* AND STORES SURFACE FL.
!                   (Adjoint)

!     J.F. MAHFOUF          E.C.M.W.F.    07/05/96


!     PURPOSE
!     -------

!     SURFACE FLUXES OF HEAT AND MOISTURE ARE COMPUTED AND ALSO
!     THEIR DERIVATIVES AGAINST SURFACE VARIABLES FOR LATER USE IN
!     AT THE SURFACE, RELATIVE HUMIDITY OVER BARE LAND AND THE STOMATAL

!     INTERFACE
!     ---------

!     *VDFSDRVAD* IS CALLED BY *VDFMAINAD*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KLEVS*        NUMBER OF SOIL LAYERS


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND
!     *LDSICE*       TRUE OVER SEA ICE


!     INPUT PARAMETERS (REAL):

!     *PQM15*        SPECIFIC HUMIDITY AT T-1                 (Trajectory)
!     *PCFH5*        PROP. TO EXCH. COEFF. FOR HEAT (C,K-STAR IN DOC.)
!                                                             (Trajectory)
!     *PCFQ5*        IDEM FOR MOISTURE (SURFACE LAYER ONLY)   (Trajectory)
!     *PTDIF5*       S AT T+1                                 (Trajectory)
!     *PQDIF5*       Q AT T+1                                 (Trajectory)
!     *PTSKM1M5*     SKIN TEMPERATURE                         (Trajectory)
!     *PQS5*         SATURATION Q AT SURFACE                  (Trajectory)
!     *PCPTS5*       DRY STATIC ENERGY AT SURFACE             (Trajectory)
!     *PCPTGZ5*
!     *PCAIR5*       MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                                                             (Trajectory)
!                    FOR SURFACE FLUX COMPUTATION             (Trajectory)
!     *PCSAT5*       MULTIPLICATION FACTOR FOR QS AT SURFACE  (Trajectory)
!                    FOR SURFACE FLUX COMPUTATION             (Trajectory)
!     *PQSP15*       SATURATION Q AT SURFACE AT T+1           (Trajectory)
!     *PCPTSP15*     DRY STATIC ENERGY AT SURFACE AT T+1      (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PQM1*         SPECIFIC HUMIDITY AT T-1
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT (C,K-STAR IN DOC.)
!     *PCFQ*         IDEM FOR MOISTURE (SURFACE LAYER ONLY)
!     *PTDIF*        S AT T+1
!     *PQDIF         Q AT T+1
!     *PTSKM1M*      SKIN TEMPERATURE
!     *PQS*          SATURATION Q AT SURFACE
!     *PCPTS*        DRY STATIC ENERGY AT SURFACE
!     *PCPTGZ*
!     *PCAIR*        MULTIPLICATION FACTOR FOR Q AT LOWEST MODEL LEVEL
!                    FOR SURFACE FLUX COMPUTATION
!     *PCSAT*        MULTIPLICATION FACTOR FOR QS AT SURFACE
!                    FOR SURFACE FLUX COMPUTATION
!     *PQSP1*        SATURATION Q AT SURFACE AT T+1
!     *PCPTSP1*      DRY STATIC ENERGY AT SURFACE AT T+1



!     OUTPUT PARAMETERS (REAL):

!     *PAHFS5*       SENSIBLE HEAT FLUX                        (Trajectory)  
!     *PEVAP5*       EVAPORATION                               (Trajectory)  

!     *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!     *PEVAP*        EVAPORATION                             KG/(M**2*S)

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RVDIFTS
      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOETHF   , ONLY : RVTMP2

      LOGICAL LDLAND(KLON),LDSICE(KLON)
      REAL    PQM15(KLON,KLEV) ,
     &        PCFH5(KLON,KLEV) ,PTDIF5(KLON,KLEV),PQDIF5(KLON,KLEV)
      REAL    PCFQ5(KLON)      ,PTSKM1M5(KLON)   ,PQS5(KLON)       ,
     &        PCPTS5(KLON)     ,PCPTGZ5(KLON,KLEV),
     &        PCAIR5(KLON)     ,PCSAT5(KLON)     ,
     &        PQSP15(KLON)     ,PCPTSP15(KLON)   ,PAHFS5(KLON)      ,
     &        PEVAP5(KLON)     

      REAL    PQM1(KLON,KLEV)  ,
     &        PCFH(KLON,KLEV)  ,PTDIF(KLON,KLEV) ,PQDIF(KLON,KLEV)
      REAL    PCFQ(KLON)       ,PTSKM1M(KLON)    ,PQS(KLON)        ,
     &        PCPTS(KLON)      ,PCPTGZ(KLON,KLEV),
     &        PCAIR(KLON)      ,PCSAT(KLON)      ,
     &        PQSP1(KLON)      ,PCPTSP1(KLON)    ,PAHFS(KLON)      ,
     &        PEVAP(KLON)      

!*    LOCAL STORAGE
!     ----- -------

      REAL    ZCOEFQ5(KLON),ZQNLEV5(KLON),ZZQS5(KLON),
     &        ZCOEFH5(KLON)

      REAL    ZCOEFQ(KLON),ZQNLEV(KLON),ZZQS(KLON),
     &        ZCOEFH(KLON)



!     ------------------------------------------------------------------

!*       1.   INITIALIZE CONSTANTS
!             ---------- ----------



      ZCONS15 = 1./(RG*PTMST)
      ZCONS16 = RCPD*RVTMP2

      ZTPFAC2 = 1./RVDIFTS
      ZTPFAC3 = 1.-ZTPFAC2



!     ------------------------------------------------------------------

!        2.   STORAGE OF SURFACE QUANTITIES FOR LATER USE IN CONV
!             ------- -- ------- ---------- --- ----- --- -- ----


!        2.1  STORAGE OF THE SURFACE HEAT (S.+L.) AND MOISTURE
!             FLUXES AND THEIR DERIVATIVES AGAINST SURFACE VARIABLES


      DO JL = KIDIA, KFDIA

!--------------------------------------------------------------------------

!*                 -------- TRAJECTORY COMPUTATIONS --------

!--------------------------------------------------------------------------

        ZCOEFH5(JL) = ZCONS15*PCFH5(JL,KLEV)
        ZCOEFQ5(JL) = ZCONS15*PCFQ5(JL)

!        2.1A TRANSFORM TO (Q DOUBLE TILDE)/ALFA AND QS/ALFA
!             COMPUTE RO*QT (MOISTURE FLUX IN KG/M2)

        ZQNLEV5(JL) = PQDIF5(JL,KLEV)-ZTPFAC3*PQM15(JL,KLEV)
        ZZQS5(JL) = PQSP15(JL)-ZTPFAC3*PQS5(JL)
        ZROWQ5 =
     &   ZCOEFQ5(JL)*(PCAIR5(JL)*ZQNLEV5(JL)-PCSAT5(JL)*ZZQS5(JL))

!        2.1C TRANSFORM TO (S DOUBLE TILDE)/ALFA AND SS/ALFA
!             COMPUTE RO*CP*WT (SENSIBLE HEAT FLUX IN W/M2)

        ZTNLEV5 = PTDIF5(JL,KLEV)-ZTPFAC3*PCPTGZ5(JL,KLEV)
        ZZCPTS5 = PCPTSP15(JL)-ZTPFAC3*PCPTS5(JL)
        ZROWS5 = ZCOEFH5(JL)*(ZTNLEV5-ZZCPTS5)

        ZROCPWT5 = ZROWS5-PTSKM1M5(JL)*ZCONS16*ZROWQ5

!        2.1D SENSIBLE HEAT FLUX (W/M2)
!             MOISTURE FLUX (M/M2)
!             BUOYANCY FLUX

        PAHFS5(JL) = ZROCPWT5
        PEVAP5(JL) = ZROWQ5


!---------------------------------------------------------------------------

!*                  -------- ADJOINT COMPUTATIONS --------

!---------------------------------------------------------------------------  

!*      2.2 INITIALISATIONS

        ZCOEFH(JL) = 0.
        ZCOEFQ(JL) = 0.
        ZQNLEV(JL) = 0.
        ZZQS(JL)   = 0.
        ZROWQ      = 0. 
        ZROCPWT    = 0.
        ZTNLEV     = 0.
        ZZCPTS     = 0.
        ZROWS      = 0.

!        2.1D SENSIBLE HEAT FLUX (W/M2)
!             MOISTURE FLUX (M/M2)
!             BUOYANCY FLUX

        ZROWQ = ZROWQ + PEVAP (JL)
        PEVAP (JL) = 0.
        ZROCPWT = ZROCPWT + PAHFS (JL)
        PAHFS (JL) = 0.

!        2.1C TRANSFORM TO (S DOUBLE TILDE)/ALFA AND SS/ALFA
!             COMPUTE RO*CP*WT (SENSIBLE HEAT FLUX IN W/M2)

        ZROWS = ZROWS + ZROCPWT
        ZROWQ = ZROWQ - ZROCPWT*ZCONS16*PTSKM1M5(JL)
        PTSKM1M(JL) = PTSKM1M(JL) - ZROCPWT*ZCONS16*ZROWQ5
        ZROCPWT = 0.

        ZCOEFH(JL) = ZCOEFH(JL) + ZROWS*(ZTNLEV5-ZZCPTS5)
        ZTNLEV = ZTNLEV + ZROWS*ZCOEFH5(JL)
        ZZCPTS = ZZCPTS - ZROWS*ZCOEFH5(JL)
        ZROWS = 0.

        PCPTSP1 (JL) = PCPTSP1 (JL) + ZZCPTS
        PCPTS (JL) = PCPTS (JL) - ZTPFAC3*ZZCPTS
        ZZCPTS = 0.
        PTDIF (JL,KLEV) = PTDIF (JL,KLEV) + ZTNLEV
        PCPTGZ (JL,KLEV) = PCPTGZ (JL,KLEV) - ZTPFAC3*ZTNLEV
        ZTNLEV = 0.      

!        2.1A TRANSFORM TO (Q DOUBLE TILDE)/ALFA AND QS/ALFA
!             COMPUTE RO*QT (MOISTURE FLUX IN KG/M2)

        ZCOEFQ(JL) = ZCOEFQ(JL) + ZROWQ* 
     &   (PCAIR5(JL)*ZQNLEV5(JL)-PCSAT5(JL)*ZZQS5(JL)) 
        ZQNLEV(JL) = ZQNLEV(JL) + ZROWQ*PCAIR5(JL)*ZCOEFQ5(JL)
        PCAIR(JL) = PCAIR(JL) + ZROWQ*ZQNLEV5(JL)*ZCOEFQ5(JL)
        PCSAT(JL) = PCSAT(JL) - ZROWQ*ZZQS5(JL)*ZCOEFQ5(JL)
        ZZQS(JL) = ZZQS(JL) - ZROWQ*PCSAT5(JL)*ZCOEFQ5(JL)
        ZROWQ = 0.
        PQSP1 (JL) = PQSP1 (JL) + ZZQS (JL)
        PQS (JL) = PQS (JL) - ZTPFAC3*ZZQS (JL)
        ZZQS(JL) = 0.
        PQDIF (JL,KLEV) = PQDIF (JL,KLEV) + ZQNLEV (JL)
        PQM1 (JL,KLEV) = PQM1 (JL,KLEV) - ZTPFAC3*ZQNLEV (JL)
        ZQNLEV (JL) = 0.

        PCFQ (JL) = PCFQ (JL) + ZCONS15*ZCOEFQ (JL)
        ZCOEFQ (JL) = 0.
        PCFH (JL,KLEV) = PCFH (JL,KLEV) + ZCONS15*ZCOEFH (JL)
        ZCOEFH (JL) = 0.

      ENDDO

      RETURN
      END SUBROUTINE VDFSDRVAD
