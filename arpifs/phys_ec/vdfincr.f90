      SUBROUTINE VDFINCR(KIDIA,KFDIA,KLON,KLEV,KTOP,PTMST,
     &                   PUM1,PVM1,PTM1,PQM1,PAPHM1,PGEOM1,
     &                   PCFM,PCFH,PCPTGZ,PUDIF,PVDIF,PTDIF,PQDIF,
     &                   PVOM,PVOL,PTE,PQE,PTEWODIS,
     &                   PVDIS,PDIFTS,PDIFTQ,PSTRTU,PSTRTV)
!     ------------------------------------------------------------------

!**   *VDFINCR* - INCREMENTS U,V,T AND Q-TENDENCIES; COMPUTE MULTILEVEL
!                 FLUXES AND DISSIPATION.


!     DERIVED FROM VDIFF (CY34) BY
!     A.C.M. BELJAARS       E.C.M.W.F.    18-1-90

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE
!     -------

!     INCREMENT U,V,T AND Q; COMPUTE MULTILEVEL FLUXES AND DISSIPATION

!     INTERFACE
!     ---------

!     *VDFINCR* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET


!     OUTPUT PARAMETER (INTEGER):

!     *KTOP*         FIRST LEVEL INDEX WITHOUT ZERO-DIFFUSION



!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT AND MOISTURE
!                                                      (C-STAR IN DOC.)
!     *PCPTGZ*       DRY STATIC ENERGY
!     *PUDIF*        U-DOUBLE TILDE DEVIDED BY ALFA
!     *PVDIF*        V-DOUBLE TILDE DEVIDED BY ALFA


!     UPDATED PARAMETERS (REAL):

!     *PTDIF*        S-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY)
!                    S-SINGLE TILDE                 (ON EXIT)
!     *PQDIF*        Q-DOUBLE TILDE DEVIDED BY ALFA (ON ENTRY)
!                    Q-SINGLE TILDE                 (ON EXIT)
!     *PVOM*         U-TENDENCY
!     *PVOL*         V-TENDENCY
!     *PTE*          T-TENDENCY
!     *PQE*          Q-TENDENCY


!     OUTPUT PARAMETERS (REAL):

!     *PVDIS*        DISSIPATION
!     *PSTRTU*       TURBULENT FLUX OF U-MOMEMTUM         KG*(M/S)/(M2*S)
!     *PSTRTV*       TURBULENT FLUX OF V-MOMEMTUM         KG*(M/S)/(M2*S)
!     *PDIFTS*       TURBULENT FLUX OF HEAT                      J/(M2*S)
!     *PDIFTQ*       TRUBULENT FLUX OF SPECIFIC HUMIDITY        KG/(M2*S)
!     *PTEWODIS*     T-TENDENCY MINUS DISSIPATION


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RVDIFTS

      REAL      PUM1(KLON,KLEV)  ,PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &          PQM1(KLON,KLEV)  ,PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &          PCFM(KLON,KLEV)  ,PCFH(KLON,KLEV)    ,
     &          PCPTGZ(KLON,KLEV),PUDIF(KLON,KLEV)   ,PVDIF(KLON,KLEV) ,
     &          PTDIF(KLON,KLEV) ,PQDIF(KLON,KLEV)   ,PVOM(KLON,KLEV)  ,
     &          PVOL(KLON,KLEV)  ,PTE(KLON,KLEV)     ,PQE(KLON,KLEV)   ,
     &          PVDIS(KLON)      ,PTEWODIS(KLON,KLEV)
      REAL    PDIFTQ(KLON,KLEV+1) , PDIFTS(KLON,KLEV+1)
     &  ,     PSTRTU(KLON,KLEV+1) , PSTRTV(KLON,KLEV+1)

!*    LOCAL STORAGE
!     ----- -------

      LOGICAL LO
      REAL    ZVIDIS(KLON)



!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZTPFAC2=1./RVDIFTS
      ZTPFAC3=1.-ZTPFAC2
      ZTPFAC4=1.+ZTPFAC3

      ZCONS13=1./PTMST
      ZCONS15=1./(RG*PTMST)

!     ------------------------------------------------------------------

!*       2.    COMPUTE TENDENCIES AND BUDGETS
!              ------- ---------- --- -------


      DO JL=KIDIA,KFDIA
        ZVIDIS(JL)=0.
      ENDDO

!        2.1   VERTICAL LOOP

!***
      DO JK=KTOP,KLEV
!***
        DO JL=KIDIA,KFDIA
          ZDUDT      =(PUDIF(JL,JK)-ZTPFAC2*PUM1(JL,JK))*ZCONS13
          ZDVDT      =(PVDIF(JL,JK)-ZTPFAC2*PVM1(JL,JK))*ZCONS13
          ZLODIS     =0.5*(
     &     (ZTPFAC2*PUM1(JL,JK)-PUDIF(JL,JK)+PTMST*PVOM(JL,JK))
     &     *(ZTPFAC4*PUM1(JL,JK)+PUDIF(JL,JK))
     &     +(ZTPFAC2*PVM1(JL,JK)-PVDIF(JL,JK)+PTMST*PVOL(JL,JK))
     &     *(ZTPFAC4*PVM1(JL,JK)+PVDIF(JL,JK)))
          PVOM(JL,JK)=ZDUDT
          PVOL(JL,JK)=ZDVDT
          ZVIDIS(JL) =ZVIDIS(JL)+ZLODIS*(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))

          PQDIF(JL,JK)=PQDIF(JL,JK)+ZTPFAC3*PQM1(JL,JK)
          ZDQDT       =(PQDIF(JL,JK)-PQM1(JL,JK))*ZCONS13
          PQE(JL,JK)  =ZDQDT

          PTDIF(JL,JK)=PTDIF(JL,JK)+ZTPFAC3*PCPTGZ(JL,JK)
          ZDTDT       =((PTDIF(JL,JK)+ZLODIS-PGEOM1(JL,JK))
     &     /(RCPD*(1.+RVTMP2*PQDIF(JL,JK)))-PTM1(JL,JK))*ZCONS13
          PTE(JL,JK)  =ZDTDT
          ZDTWODIS    =((PTDIF(JL,JK)       -PGEOM1(JL,JK))
     &     /(RCPD*(1.+RVTMP2*PQDIF(JL,JK)))-PTM1(JL,JK))*ZCONS13
          PTEWODIS(JL,JK)  =ZDTWODIS

        ENDDO

!***
      ENDDO
!***

!*         2.2     COMPUTE SURFACE STRESSES AND COPY DISSIPATION


      DO JL=KIDIA,KFDIA
        PSTRTU(JL,KLEV+1)=ZCONS15*PCFM(JL,KLEV)*PUDIF(JL,KLEV)
        PSTRTV(JL,KLEV+1)=ZCONS15*PCFM(JL,KLEV)*PVDIF(JL,KLEV)
        PVDIS(JL)=ZCONS15*ZVIDIS(JL)
      ENDDO

!*         2.3     COMPUTE MULTILEVEL FLUXES
!                   (NB: THE SURFACE SENSIBLE HEAT FLUX AND EVAPORATION
!                        ARE DEFINED LATER IN VDFSDRV)


!FLX  DO 232 JL=KIDIA,KFDIA
!FLX  PSTRTU(JL,1)=0.
!FLX  PSTRTV(JL,1)=0.
!FLX  PDIFTS(JL,1)=0.
!FLX  PDIFTQ(JL,1)=0.
!FLX 232  CONTINUE

!FLX  DO 234 JK=2,KLEV
!FLX  DO 234 JL=KIDIA,KFDIA
!FLX  PSTRTU(JL,JK)=ZCONS15*PCFM(JL,JK-1)*
!FLX R              (PUDIF(JL,JK-1)-PUDIF(JL,JK))
!FLX  PSTRTV(JL,JK)=ZCONS15*PCFM(JL,JK-1)*
!FLX R              (PVDIF(JL,JK-1)-PVDIF(JL,JK))
!FLX  PDIFTQ(JL,JK)=ZCONS15*PCFH(JL,JK-1)*
!FLX R              (PQDIF(JL,JK-1)-PQDIF(JL,JK))
!FLX  PDIFTS(JL,JK)=ZCONS15*PCFH(JL,JK-1)*
!FLX R              (PTDIF(JL,JK-1)-PTDIF(JL,JK)
!FLX R              -RCPD*RVTMP2*0.5*(PTM1(JL,JK-1)+PTM1(JL,JK))*
!FLX R              (PQDIF(JL,JK-1)-PQDIF(JL,JK)))
!FLX 234  CONTINUE

      RETURN
      END SUBROUTINE VDFINCR
