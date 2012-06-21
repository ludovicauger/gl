      SUBROUTINE VDFINCRTL (KIDIA,KFDIA,KLON,KLEV,KTOP,PTMST,
     &                      PUM15    ,PVM15 ,PTM15  ,PQM15  , PAPHM15, 
     &                      PGEOM15  ,PCFM5 ,PCPTGZ5,
     &                      PUDIF5   ,PVDIF5,PTDIF5 ,PQDIF5 , 
     &                      PVOM5    ,PVOL5 ,PTE5   ,PQE5   ,
     &                      PTEWODIS5,PVDIS5,PSTRTU5,PSTRTV5, 
     &                      PUM1     ,PVM1  ,PTM1   ,PQM1   ,PAPHM1, 
     &                      PGEOM1   ,PCFM  ,PCPTGZ ,
     &                      PUDIF    ,PVDIF ,PTDIF  ,PQDIF  , 
     &                      PVOM     ,PVOL  ,PTE    ,PQE    , 
     &                      PTEWODIS ,PVDIS ,PSTRTU ,PSTRTV)
!     ------------------------------------------------------------------

!**   *VDFINCRTL* - INCREMENTS U,V,T AND Q-TENDENCIES; COMPUTE MULTILEVEL
!                   FLUXES AND DISSIPATION.
!                   (Tangent linear)

!     J.F. MAHFOUF          E.C.M.W.F.    02/10/95

!     Adapted from

!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18-1-90

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE
!     -------

!     INCREMENT U,V,T AND Q; COMPUTE MULTILEVEL FLUXES AND DISSIPATION

!     INTERFACE
!     ---------

!     *VDFINCRTL* IS CALLED BY *VDFMAINTL*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET


!     OUTPUT PARAMETER (INTEGER):

!     *KTOP*         FIRST LEVEL INDEX WITHOUT ZERO-DIFFUSION

!     INPUT PARAMETERS (REAL):

!     *PUM15*        X-VELOCITY COMPONENT AT T-1     (Trajectory)
!     *PVM15*        Y-VELOCITY COMPONENT AT T-1     (Trajectory)
!     *PTM15*        TEMPERATURE AT T-1              (Trajectory)
!     *PQM15*        SPECIFIC HUMUDITY AT T-1        (Trajectory)
!     *PAPHM15*      PRESSURE AT T-1                 (Trajectory)
!     *PGEOM15*      GEOPOTENTIAL AT T-1             (Trajectory)
!     *PCFM5*        PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!                                                    (Trajectory)
!                                                    (Trajectory)
!     *PCPTGZ5*      DRY STATIC ENERGY               (Trajectory)
!     *PUDIF5*       U-DOUBLE TILDE DEVIDED BY ALFA  (Trajectory)
!     *PVDIF5*       V-DOUBLE TILDE DEVIDED BY ALFA  (Trajectory)

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCPTGZ*       DRY STATIC ENERGY
!     *PUDIF*        U-DOUBLE TILDE DEVIDED BY ALFA
!     *PVDIF*        V-DOUBLE TILDE DEVIDED BY ALFA


!     UPDATED PARAMETERS (REAL):

!     *PTDIF5*       S-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY) (Trajectory)
!                    S-SINGLE TILDE                 (ON EXIT)  (Trajectory)
!     *PQDIF5*       Q-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY) (Trajectory)
!                    Q-SINGLE TILDE                 (ON EXIT)  (Trajectory)
!     *PVOM5*        U-TENDENCY
!     *PVOL5*        V-TENDENCY
!     *PTE5*         T-TENDENCY
!     *PQE5*         Q-TENDENCY

!     *PTDIF*        S-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY)
!                    S-SINGLE TILDE                 (ON EXIT)
!     *PQDIF*        Q-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY)
!                    Q-SINGLE TILDE                 (ON EXIT)
!     *PVOM*         U-TENDENCY
!     *PVOL*         V-TENDENCY
!     *PTE*          T-TENDENCY
!     *PQE*          Q-TENDENCY


!     OUTPUT PARAMETERS (REAL):

!     *PVDIS5*       DISSIPATION                      (Trajectory)
!     *PSTRTU5*      TURBULENT FLUX OF U-MOMEMTUM     (Trajectory)
!     *PSTRTV5*      TURBULENT FLUX OF V-MOMEMTUM     (Trajectory)
!     *PTEWODIS5     T-TENDENCY MINUS DISSIPATION     (Trajectory)


!     *PVDIS*        DISSIPATION
!     *PSTRTU*       TURBULENT FLUX OF U-MOMEMTUM         KG*(M/S)/(M2*S)
!     *PSTRTV*       TURBULENT FLUX OF V-MOMEMTUM         KG*(M/S)/(M2*S)
!     *PTEWODIS*     T-TENDENCY MINUS DISSIPATION


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RVDIFTS

      REAL  PUM15(KLON,KLEV)  ,PVM15(KLON,KLEV)    ,PTM15(KLON,KLEV)  ,
     &      PQM15(KLON,KLEV)  ,PAPHM15(KLON,KLEV+1),PGEOM15(KLON,KLEV),
     &      PCFM5(KLON,KLEV)  ,
     &      PCPTGZ5(KLON,KLEV),PUDIF5(KLON,KLEV)   ,PVDIF5(KLON,KLEV) ,
     &      PTDIF5(KLON,KLEV) ,PQDIF5(KLON,KLEV)   ,PVOM5(KLON,KLEV)  ,
     &      PVOL5(KLON,KLEV)  ,PTE5(KLON,KLEV)     ,PQE5(KLON,KLEV)   ,
     &      PVDIS5(KLON)      ,PTEWODIS5(KLON,KLEV)
      REAL  PSTRTU5(KLON,KLEV+1) , PSTRTV5(KLON,KLEV+1)

      REAL  PUM1(KLON,KLEV)  ,PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &      PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &      PCFM(KLON,KLEV)  ,
     &      PCPTGZ(KLON,KLEV),PUDIF(KLON,KLEV)   ,PVDIF(KLON,KLEV) ,
     &      PTDIF(KLON,KLEV) ,PQDIF(KLON,KLEV)   ,PVOM(KLON,KLEV)  ,
     &      PVOL(KLON,KLEV)  ,PTE(KLON,KLEV)     ,PQE(KLON,KLEV)   ,
     &      PVDIS(KLON)      ,PTEWODIS(KLON,KLEV)
      REAL  PSTRTU(KLON,KLEV+1) , PSTRTV(KLON,KLEV+1)

!*    LOCAL STORAGE
!     ----- -------

      LOGICAL LO
      REAL    ZVIDIS(KLON)
      REAL    ZVIDIS5(KLON)



!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------



      ZTPFAC2 = 1./RVDIFTS
      ZTPFAC3 = 1.-ZTPFAC2
      ZTPFAC4 = 1.+ZTPFAC3

      ZCONS13 = 1./PTMST
      ZCONS15 = 1./(RG*PTMST)

!     ------------------------------------------------------------------

!*       2.    COMPUTE TENDENCIES AND BUDGETS
!              ------- ---------- --- -------


      DO JL = KIDIA, KFDIA
        ZVIDIS (JL) = 0.
        ZVIDIS5(JL) = 0.
      ENDDO

!***  
      DO JK = KTOP, KLEV
!***      
        DO JL = KIDIA, KFDIA
          ZDUDT  = ZCONS13*(PUDIF (JL,JK)-ZTPFAC2*PUM1 (JL,JK))
          ZDUDT5 = ZCONS13*(PUDIF5(JL,JK)-ZTPFAC2*PUM15(JL,JK))
          ZDVDT  = ZCONS13*(PVDIF (JL,JK)-ZTPFAC2*PVM1 (JL,JK))
          ZDVDT5 = ZCONS13*(PVDIF5(JL,JK)-ZTPFAC2*PVM15(JL,JK))
          ZLODIS  = 0.5*(((ZTPFAC4*PUM1(JL,JK)+PUDIF(JL,JK))*
     &     (ZTPFAC2*PUM15(JL,JK)-PUDIF5(JL,JK)+
     &     PTMST*PVOM5(JL,JK))+(ZTPFAC4*PUM15(JL,JK)+
     &     PUDIF5(JL,JK))*(ZTPFAC2*PUM1(JL,JK)-
     &     PUDIF(JL,JK)+PTMST*PVOM(JL,JK)))+
     &     ((ZTPFAC4*PVM1(JL,JK)+PVDIF(JL,JK))*
     &     (ZTPFAC2*PVM15(JL,JK)-PVDIF5(JL,JK)+
     &     PTMST*PVOL5(JL,JK))+(ZTPFAC4*PVM15(JL,JK)+
     &     PVDIF5(JL,JK))*(ZTPFAC2*PVM1(JL,JK)-
     &     PVDIF(JL,JK)+PTMST*PVOL(JL,JK))))
          ZLODIS5 = 0.5*((ZTPFAC2*PUM15(JL,JK)-PUDIF5(JL,JK)+
     &     PTMST*PVOM5(JL,JK))*(ZTPFAC4*PUM15(JL,JK)+
     &     PUDIF5(JL,JK))+(ZTPFAC2*PVM15(JL,JK)-
     &     PVDIF5(JL,JK)+PTMST*PVOL5(JL,JK))*
     &     (ZTPFAC4*PVM15(JL,JK)+PVDIF5(JL,JK)))
          PVOM (JL,JK) = ZDUDT
          PVOM5(JL,JK) = ZDUDT5
          PVOL (JL,JK) = ZDVDT
          PVOL5(JL,JK) = ZDVDT5
          ZVIDIS (JL) =  ZVIDIS (JL)+
     &     (PAPHM1 (JL,JK+1)-PAPHM1 (JL,JK))*ZLODIS5+
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))*ZLODIS
          ZVIDIS5(JL) =  ZVIDIS5(JL)+ZLODIS5*
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))

          PQDIF (JL,JK) = PQDIF (JL,JK)+ZTPFAC3*PQM1 (JL,JK)
          PQDIF5(JL,JK) = PQDIF5(JL,JK)+ZTPFAC3*PQM15(JL,JK)
          ZDQDT  = ZCONS13*(PQDIF (JL,JK)-PQM1 (JL,JK))
          ZDQDT5 = ZCONS13*(PQDIF5(JL,JK)-PQM15(JL,JK))
          PQE (JL,JK) = ZDQDT
          PQE5(JL,JK) = ZDQDT5

          PTDIF (JL,JK) = PTDIF (JL,JK)+ZTPFAC3*PCPTGZ (JL,JK)
          PTDIF5(JL,JK) = PTDIF5(JL,JK)+ZTPFAC3*PCPTGZ5(JL,JK)
          ZDTDT  = ZCONS13*(((PTDIF(JL,JK)+ZLODIS-
     &     PGEOM1(JL,JK))*(RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))-
     &     (PTDIF5(JL,JK)+ZLODIS5-PGEOM15(JL,JK))*
     &     (RCPD*(RVTMP2*PQDIF(JL,JK))))/
     &     (RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))**2-PTM1(JL,JK))
          ZDTDT5 = ZCONS13*((PTDIF5(JL,JK)+ZLODIS5-
     &     PGEOM15(JL,JK))/(RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))-
     &     PTM15(JL,JK))
          PTE (JL,JK) = ZDTDT
          PTE5(JL,JK) = ZDTDT5
          ZDTWODIS  = ZCONS13*(((PTDIF(JL,JK)-PGEOM1(JL,JK))*
     &     (RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))-
     &     (PTDIF5(JL,JK)-PGEOM15(JL,JK))*
     &     (RCPD*(RVTMP2*PQDIF(JL,JK))))/
     &     (RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))**2-
     &     PTM1(JL,JK))
          ZDTWODIS5 = ZCONS13*((PTDIF5(JL,JK)-PGEOM15(JL,JK))/
     &     (RCPD*(1.+RVTMP2*PQDIF5(JL,JK)))-PTM15(JL,JK))
          PTEWODIS (JL,JK) = ZDTWODIS
          PTEWODIS5(JL,JK) = ZDTWODIS5

        ENDDO

!***
      ENDDO
!***  

!*         2.2     COMPUTE SURFACE STRESSES AND COPY DISSIPATION


      DO JL = KIDIA, KFDIA
        Z1S  = ZCONS15*PCFM (JL,KLEV)
        Z1S5 = ZCONS15*PCFM5(JL,KLEV)
        PSTRTU (JL,KLEV+1) = PUDIF(JL,KLEV)*Z1S5+PUDIF5(JL,KLEV)*Z1S
        PSTRTU5(JL,KLEV+1) = Z1S5*PUDIF5(JL,KLEV)
        PSTRTV (JL,KLEV+1) = PVDIF(JL,KLEV)*Z1S5+PVDIF5(JL,KLEV)*Z1S
        PSTRTV5(JL,KLEV+1) = Z1S5*PVDIF5(JL,KLEV)
        PVDIS (JL) = ZCONS15*ZVIDIS (JL)
        PVDIS5(JL) = ZCONS15*ZVIDIS5(JL)
      ENDDO

      RETURN
      END SUBROUTINE VDFINCRTL



