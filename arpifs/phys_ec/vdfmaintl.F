#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFMAINTL (KIDIA,KFDIA,KLON,KLEV,KLEVS,KSTEP,
     &     LDLAND,LDSICE,LDZERO,
     &     PTSPHY,
     &     PUM15  ,PVM15  ,PTM15  ,PQM15  ,PAPHM15  ,PGEOM15,
     &     PTSKM1M5,PTSM1M5,PWSAM1M5, 
     &     PVGRAT,PSSRFL5,PSLRFL5 ,PEMIS ,
     &     PCVS5,PCVW5,PWLMX, 
     &     PUSTR5 ,PVSTR5 ,PAHFS5 ,PEVAP5,
! OUTPUT (TRAJECTORY)           
     &     PZ0M5   ,PZ0H5  ,PQSA5  , 
! OUTPUT TENDENCIES (TRAJECTORY)           
     &     PTE5   ,PQE5   ,PVOM5  ,PVOL5 ,PTSKE15,
! OUTPUT FLUXES (TRAJECTORY)           
     &     PDIFTS5,PDIFTQ5,PSTRTU5,PSTRTV5, 
! ========         
     &     PUM1   ,PVM1   ,PTM1   ,PQM1  ,PAPHM1   ,PGEOM1, 
     &     PTSKM1M,PTSM1M,PWSAM1M, 
     &     PSSRFL,PSLRFL, 
     &     PCVS   ,PCVW   ,PUSTR  ,PVSTR ,PAHFS    ,PEVAP, 
! OUTPUT           
     &     PZ0M   ,PZ0H   ,PQSA   , 
! OUTPUT TENDENIES           
     &     PTE    ,PQE    ,PVOM   ,PVOL  ,PTSKE1, 
! OUTPUT FLUXES
     &     PDIFTS ,PDIFTQ ,PSTRTU ,PSTRTV)
!-----------------------------------------------------------------------     

!***

!**   *VDFMAINTL* - DOES THE VERTICAL EXCHANGE OF U,V,T,Q BY TURBULENCE.
!                   (Tangent linear)

!     J.F. MAHFOUF     E.C.M.W.F.         05/10/95

!     adapted from

!     J.F.GELEYN       E.C.M.W.F.         20/04/82.
!     MODIFIED BY
!     C.A.BLONDIN      E.C.M.W.F.         18/12/86.
!     IFS-VERSION (TECHNICAL REVISION OF *CY34*) BY
!     A.C.M. BELJAARS  E.C.M.W.F.         20/10/89.

!     OBUKHOV-L UPDATE      ACMB          26/03/90.

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE FOUR
!     PROGNOSTIC VARIABLES U,V,T AND Q DUE TO THE VERTICAL EXCHANGE BY
!     TURBULENT (= NON-MOIST CONVECTIVE) PROCESSES. THESE TENDENCIES ARE
!     OBTAINED AS THE DIFFERENCE BETWEEN THE RESULT OF AN IMPLICIT
!     TIME-STEP STARTING FROM VALUES AT T-1 AND THESE T-1 VALUES. ALL
!     THE DIAGNOSTIC COMPUTATIONS (EXCHANGE COEFFICIENTS, ...) ARE DONE
!      FROM THE T-1 VALUES. AS A BY-PRODUCT THE ROUGHNESS LENGTH OVER SEA
!     IS UPDATED ACCORDINGLY TO THE *CHARNOCK FORMULA. HEAT AND MOISTURE
!     SURFACE FLUXES AND THEIR DERIVATIVES AGAINST TS, WS AND WL
!     (THE LATTER WILL BE LATER WEIGHTED WITH THE SNOW FACTOR IN
!     *VDIFF*), LATER TO BE USED FOR SOIL PROCESSES TREATMENT, ARE ALSO
!     COMPUTED AS WELL AS A STABILITY VALUE TO BE USED AS A DIAGNOSTIC
!     OF THE DEPTH OF THE WELL MIXED LAYER IN CONVECTIVE COMPUTATIONS.

!     INTERFACE.
!     ----------
!          *VDIFF* TAKES THE MODEL VARIABLES AT T-1 AND RETURNS THE VALUES
!     FOR THE PROGNOSTIC TIME T+1 DUE TO VERTICAL DIFFUSION.
!     THE MODEL VARIABLES, THE MODEL DIMENSIONS AND THE DIAGNOSTICS DATA
!     ARE PASSED AS SUBROUTINE ARGUMENTS. CONSTANTS THAT DO NOT CHANGE
!     DURING A MODEL RUN (E.G. PHYSICAL CONSTANTS, SWITCHES ETC.) ARE
!     STORED IN A SINGLE COMMON BLOCK *YOMVDF*, WHICH IS INITIALIZED
!     BY SET-UP ROUTINE *SUVDF*.


!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLEV*         NUMBER OF LEVELS
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*         NUMBER OF SOIL LAYERS
!    *KSTEP*        CURRENT TIME STEP INDEX

!     INPUT PARAMETERS (LOGICAL)

!    *LDZERO*       TRUE IF NO UPDATING OF TENDENCIES

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS


!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):


!    *PUM15*        X-VELOCITY COMPONENT                       (Trajectory)
!    *PVM15*        Y-VELOCITY COMPONENT                       (Trajectory)
!    *PTM15*        TEMPERATURE                                (Trajectory) 
!    *PQM15*        SPECIFIC HUMIDITY                          (Trajectory)
!    *PAPHM15*      PRESSURE                                   (Trajectory)
!    *PGEOM15*      GEOPOTENTIAL                               (Trajectory)
!    *PTSKM1M5*     SKIN TEMPERATURE                           (Trajectory)
!    *PTSM1M5*      SURFACE TEMPERATURE                        (Trajectory)
!    *PWSAM1M5*     SOIL MOISTURE ALL LAYERS                   (Trajectory)
!    *PSSRFL5*      NET SHORTWAVE RADIATION FLUX AT SURFACE    (Trajectory)
!    *PSLRFL5*      NET LONGWAVE RADIATION FLUX AT SURFACE     (Trajectory)
!    *PCVS5*        SNOW COVER (GRID BOX FRACTION)             (Trajectory)
!    *PCVW5*        SKIN RESERVOIR COVER (GRID BOX FRACTION)   (Trajectory)
!    *PUSTR5*       SURFACE U-STRESS                           (Trajectory)
!    *PVSTR5*       SURFACE V-STRESS                           (Trajectory)
!    *PAHFS5*       SURFACE SENSIBLE HEAT FLUX                 (Trajectory)
!    *PEVAP5*       SURFACE MOISTURE FLUX                      (Trajectory)

!    *PUM1*         X-VELOCITY COMPONENT                          M/S
!    *PVM1*         Y-VELOCITY COMPONENT                          M/S
!    *PTM1*         TEMPERATURE                                   K
!    *PQM1*         SPECIFIC HUMIDITY                             KG/KG
!    *PAPHM1*       PRESSURE                                      PA
!    *PGEOM1*       GEOPOTENTIAL                                  M2/S2
!    *PTSKM1M*      SKIN TEMPERATURE                              K
!    *PTSM1M*       SURFACE TEMPERATURE                           K
!    *PWSAM1M*      SOIL MOISTURE ALL LAYERS                   SCALED M
!    *PVGRAT*       VEGETATION RATIO
!    *PSSRFL*       NET SHORTWAVE RADIATION FLUX AT SURFACE      W/M2
!    *PSLRFL*       NET LONGWAVE RADIATION FLUX AT SURFACE       W/M2
!    *PEMIS*        MODEL SURFACE LONGWAVE EMISSIVITY
!    *PCVS*         SNOW COVER (GRID BOX FRACTION)
!    *PCVW*         SKIN RESERVOIR COVER (GRID BOX FRACTION)
!    *PWLMX*        MAXIMUM SKIN RESERVOIR CAPACITY
!    *PUSTR*        SURFACE U-STRESS
!    *PVSTR*        SURFACE V-STRESS
!    *PAHFS*        SURFACE SENSIBLE HEAT FLUX
!    *PEVAP*        SURFACE MOISTURE FLUX

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDSICE*       SEA ICE MASK (.TRUE. OVER SEA ICE)


!    UPDATED PARAMETERS (REAL):

!    *PTE5*         TEMPERATURE TENDENCY                     (Trajectory)
!    *PQE5*         MOISTURE TENDENCY                        (Trajectory)
!    *PVOM5*        MERIODINAL VELOCITY TENDENCY (DU/DT)     (Trajectory)
!    *PVOL5*        LATITUDE TENDENCY            (DV/DT)     (Trajectory)
!    *PTSKE15*      SKIN TEMPERATURE TENDENCY                (Trajectory)
!    *PZ0M5*        AERODYNAMIC ROUGHNESS LENGTH             (Trajectory)
!    *PZ0H5*        ROUGHNESS LENGTH FOR HEAT                (Trajectory)
!    *PQSA5*        APPARENT SURFACE HUMIDITY                (Trajectory)

!    *PTE*          TEMPERATURE TENDENCY                          K/S
!    *PQE*          MOISTURE TENDENCY                        KG/(KG S)
!    *PVOM*         MERIODINAL VELOCITY TENDENCY (DU/DT)          M/S2
!    *PVOL*         LATITUDE TENDENCY            (DV/DT)          M/S2
!    *PTSKE1*       SKIN TEMPERATURE TENDENCY                     K/S
!    *PZ0M*         AERODYNAMIC ROUGHNESS LENGTH                   M
!    *PZ0H*         ROUGHNESS LENGTH FOR HEAT                      M
!    *PQSA*         APPARENT SURFACE HUMIDITY                     KG/KG

!    OUTPUT PARAMETERS (REAL):

!    *PSTRTU5*       TURBULENT FLUX OF U-MOMEMTUM            (Trajectory)        
!    *PSTRTV5*       TURBULENT FLUX OF V-MOMEMTUM            (Trajectory)       
!    *PDIFTS5*       TURBULENT FLUX OF HEAT                  (Trajectory)        
!    *PDIFTQ5*       TRUBULENT FLUX OF SPECIFIC HUMIDITY     (Trajectory)       

!    *PSTRTU*       TURBULENT FLUX OF U-MOMEMTUM         KG*(M/S)/(M2*S)
!    *PSTRTV*       TURBULENT FLUX OF V-MOMEMTUM         KG*(M/S)/(M2*S)
!    *PDIFTS*       TURBULENT FLUX OF HEAT                      J/(M2*S)
!    *PDIFTQ*       TURBULENT FLUX OF SPECIFIC HUMIDITY        KG/(M2*S)



!     METHOD.
!     -------

!     SEE VDFMAIN

!     --------------------------------------------------------
!     THIS TANGENT LINEAR VERSION IS ONLY COMPATIBLE WITH THE
!     OPTION LPHYLIN=.TRUE. IN VDFMAIN
!     --------------------------------------------------------

!     EXTERNALS.
!     ----------

!     *VDFMAINTL* CALLS SUCESSIVELY:
!         *VDFUPDZ0TL*
!         *VDFSURFTL*
!         *VDFEXCSTL*
!         *VDFEVAPTL*
!         *VDFEXCUTL*
!         *VDFDIFMTL*
!         *VDFDIFHTL*
!         *VDFINCRTL*
!         *VDFSDRVTL*


!     REFERENCE.
!     ----------

!          SEE VERTICAL DIFFUSION'S PART OF THE MODEL'S DOCUMENTATION
!     FOR DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RKAP     ,REPDU2
      USE YOMCST   , ONLY : RG       ,R        ,RD       ,RCPD     ,RETV
      USE YOETHF   , ONLY : RVTMP2

      LOGICAL LDZERO
      REAL    PUM15(KLON,KLEV) ,PVM15(KLON,KLEV) ,PTM15(KLON,KLEV) ,
     &        PQM15(KLON,KLEV)
      REAL    PAPHM15(KLON,KLEV+1)
      REAL    PGEOM15(KLON,KLEV)
      REAL    PZ0M5(KLON)       ,
     &        PTSKM1M5(KLON)    ,PZ0H5(KLON)       ,
     &        PQSA5(KLON)       ,
     &        PTSM1M5(KLON)     ,
     &        PWSAM1M5(KLON,KLEVS),
     &        PSSRFL5(KLON)     ,PSLRFL5(KLON)    
      REAL    PUSTR5(KLON)      ,PVSTR5(KLON)      ,PAHFS5(KLON)     ,
     &        PEVAP5(KLON)
      REAL    PTE5(KLON,KLEV)   ,PQE5(KLON,KLEV)
      REAL    PCVS5(KLON)       ,
     &        PCVW5(KLON)             
      REAL    PVOM5(KLON,KLEV) ,PVOL5(KLON,KLEV)
      REAL    PDIFTQ5(KLON,KLEV+1) , PDIFTS5(KLON,KLEV+1)
     &  ,     PSTRTU5(KLON,KLEV+1) , PSTRTV5(KLON,KLEV+1)
      REAL    PTSKE15(KLON)

      REAL    PUM1(KLON,KLEV) ,PVM1(KLON,KLEV) ,PTM1(KLON,KLEV) ,
     &        PQM1(KLON,KLEV)
      REAL    PAPHM1(KLON,KLEV+1)
      REAL    PGEOM1(KLON,KLEV)
      REAL    PZ0M(KLON)       ,
     &        PTSKM1M(KLON)    ,PZ0H(KLON)       ,
     &        PQSA(KLON)       ,
     &        PTSM1M(KLON)     ,
     &        PWSAM1M(KLON,KLEVS),
     &        PVGRAT(KLON)     ,PSSRFL(KLON)     ,PSLRFL(KLON)    ,
     &        PEMIS(KLON)   
      REAL    PUSTR(KLON)      ,PVSTR(KLON)      ,PAHFS(KLON)     ,
     &        PEVAP(KLON)
      LOGICAL LDLAND(KLON),LDSICE(KLON)
      REAL    PTE(KLON,KLEV)   ,PQE(KLON,KLEV)
      REAL    PCVS(KLON)       ,
     &        PCVW(KLON)       ,PWLMX(KLON)      
      REAL    PVOM(KLON,KLEV) ,PVOL(KLON,KLEV)
      REAL    PDIFTQ(KLON,KLEV+1) , PDIFTS(KLON,KLEV+1)
     &  ,     PSTRTU(KLON,KLEV+1) , PSTRTV(KLON,KLEV+1)
      REAL    PTSKE1(KLON)

!*         0.     LOCAL VARIABLES.
!                 ----- ----------

      LOGICAL LLINIT, LLOUIS
      REAL    ZVDIS(KLON), ZVDIS5(KLON)
      REAL    ZCPTGZ5(KLON,KLEV), ZCFM5(KLON,KLEV) , ZCFH5(KLON,KLEV),
     &        ZUDIF5(KLON,KLEV) , ZVDIF5(KLON,KLEV) ,
     &        ZTDIF5(KLON,KLEV) , ZQDIF5(KLON,KLEV) 
      REAL    ZWET5(KLON)  , ZQS5(KLON)   , ZDQS5(KLON)  ,
     &        ZCPTS5(KLON) , ZCFNC5(KLON) , ZTSK5(KLON)  ,
     &        ZCDN5(KLON)  , ZRS5(KLON)   , ZHUM5(KLON)  ,
     &        ZCSAT5(KLON) , ZCAIR5(KLON) , 
     &        ZRICLS5(KLON), ZZDL5(KLON)  ,
     &        ZCFQ5(KLON)  , ZZ0Q5(KLON)  ,
     &        ZBUOM5(KLON) , ZQSP15(KLON) , ZCPTSP15(KLON),
     &        ZKMFL5(KLON) , ZKHFL5(KLON) , ZKQFL5(KLON)
      REAL    ZQEA5(KLON,KLEV), ZTEA5(KLON,KLEV), ZTEWODIS5(KLON,KLEV),
     &        ZUEA5(KLON,KLEV), ZVEA5(KLON,KLEV)
      REAL    ZUP15(KLON,KLEV) ,ZVP15(KLON,KLEV) ,ZTP15(KLON,KLEV) ,
     &        ZQP15(KLON,KLEV) ,ZCPTGZP15(KLON,KLEV)

      REAL    ZCPTGZ(KLON,KLEV), ZCFM(KLON,KLEV)  , ZCFH(KLON,KLEV)  ,
     &        ZUDIF(KLON,KLEV) , ZVDIF(KLON,KLEV) ,
     &        ZTDIF(KLON,KLEV) , ZQDIF(KLON,KLEV)  
      REAL    ZWET(KLON)  , ZQS(KLON)   , ZDQS(KLON)  ,
     &        ZCPTS(KLON) , ZCFNC(KLON) , ZTSK(KLON)  ,
     &        ZCDN(KLON)  , ZRS0(KLON)  , ZHUM(KLON)  ,
     &        ZCSAT(KLON) , ZCAIR(KLON) , ZWLMXI(KLON),
     &        ZRICLS(KLON), ZZDL(KLON)  ,
     &        ZCFQ(KLON)  , ZZ0Q(KLON)  ,
     &        ZBUOM(KLON) , ZQSP1(KLON) , ZCPTSP1(KLON),
     &        ZKMFL(KLON) , ZKHFL(KLON) , ZKQFL(KLON)
      REAL    ZQEA(KLON,KLEV), ZTEA(KLON,KLEV), ZTEWODIS(KLON,KLEV),
     &        ZUEA(KLON,KLEV), ZVEA(KLON,KLEV)
      REAL    ZUP1(KLON,KLEV) ,ZVP1(KLON,KLEV) ,ZTP1(KLON,KLEV) ,
     &        ZQP1(KLON,KLEV) ,ZCPTGZP1(KLON,KLEV)



!     ------------------------------------------------------------------

!*         1.     INITIALIZE CONSTANTS
!                 ---------- ---------



      ZTMST=PTSPHY


!          1.1  GET PROVISONAL T+DT WINDS

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZUP1 (JL,JK)=PUM1 (JL,JK)
          ZUP15(JL,JK)=PUM15(JL,JK)
          ZVP1 (JL,JK)=PVM1 (JL,JK)
          ZVP15(JL,JK)=PVM15(JL,JK)
          ZTP1 (JL,JK)=PTM1 (JL,JK)+PTSPHY*PTE  (JL,JK)
          ZTP15(JL,JK)=PTM15(JL,JK)+PTSPHY*PTE5 (JL,JK)
          ZQP1 (JL,JK)=PQM1 (JL,JK)+PTSPHY*PQE  (JL,JK)
          ZQP15(JL,JK)=PQM15(JL,JK)+PTSPHY*PQE5 (JL,JK)
          ZQEA (JL,JK)=PQE (JL,JK)
          ZQEA5(JL,JK)=PQE5(JL,JK)
          ZTEA (JL,JK)=PTE (JL,JK)
          ZTEA5(JL,JK)=PTE5(JL,JK)
          ZUEA (JL,JK)=PVOM (JL,JK)
          ZUEA5(JL,JK)=PVOM5(JL,JK)
          ZVEA (JL,JK)=PVOL (JL,JK)
          ZVEA5(JL,JK)=PVOL5(JL,JK)
        ENDDO
      ENDDO


!          1.2 ESTIMATE SURF.FL. FOR STEP 0
!              (ASSUME NEUTRAL STRATIFICATION)


      IF (KSTEP.EQ.0) THEN
        DO JL = KIDIA, KFDIA
          Z1S =2.*(PUM1(JL,KLEV)*PUM15(JL,KLEV)+
     &     PVM1(JL,KLEV)*PVM15(JL,KLEV))
          Z1S5=PUM15(JL,KLEV)**2+PVM15(JL,KLEV)**2
          IF (Z1S5.LT.REPDU2) THEN
            ZDUA  = 0. 
            ZDUA5 = SQRT(REPDU2)
          ELSE
            ZDUA  = Z1S/(2.*SQRT(Z1S5))
            ZDUA5 = SQRT(Z1S5)
          ENDIF
          ZRHO =PAPHM1 (JL,KLEV+1)/
     &     (RD*PTM15(JL,KLEV)   *(1.+RETV*PQM15(JL,KLEV))   ) -
     &     PAPHM15(JL,KLEV+1)*PTM1(JL,KLEV)/
     &     (RD*PTM15(JL,KLEV)**2*(1.+RETV*PQM15(JL,KLEV))   ) -
     &     PAPHM15(JL,KLEV+1)*RETV*PQM1(JL,KLEV)/
     &     (RD*PTM15(JL,KLEV)   *(1.+RETV*PQM15(JL,KLEV))**2)
          ZRHO5=PAPHM15(JL,KLEV+1)
     &     /( RD*PTM15(JL,KLEV)*(1.+RETV*PQM15(JL,KLEV)) )
          Z2S =(PGEOM1(JL,KLEV)*PZ0M5(JL)-PGEOM15(JL,KLEV)*PZ0M(JL))/
     &     (RG*PZ0M5(JL)**2)
          Z2S5=1.+PGEOM15(JL,KLEV)/(RG*PZ0M5(JL))
          ZZCDN =-2.*RKAP**2*Z2S/(Z2S5*LOG(Z2S5)**3)
          ZZCDN5=(RKAP/LOG(Z2S5))**2
          PUSTR (JL)=ZRHO *PUM15(JL,KLEV)*ZDUA5*ZZCDN5 +
     &     ZRHO5*PUM1 (JL,KLEV)*ZDUA5*ZZCDN5 +
     &     ZRHO5*PUM15(JL,KLEV)*ZDUA *ZZCDN5 +
     &     ZRHO5*PUM15(JL,KLEV)*ZDUA5*ZZCDN
          PUSTR5(JL)=ZRHO5*PUM15(JL,KLEV)*ZDUA5*ZZCDN5
          PVSTR (JL)=ZRHO *PVM15(JL,KLEV)*ZDUA5*ZZCDN5 +
     &     ZRHO5*PVM1 (JL,KLEV)*ZDUA5*ZZCDN5 +
     &     ZRHO5*PVM15(JL,KLEV)*ZDUA *ZZCDN5 +
     &     ZRHO5*PVM15(JL,KLEV)*ZDUA5*ZZCDN
          PVSTR5(JL)=ZRHO5*PVM15(JL,KLEV)*ZDUA5*ZZCDN5
          PAHFS (JL)=0.
          PAHFS5(JL)=0.
          PEVAP (JL)=0.
          PEVAP5(JL)=0.
        ENDDO
      ENDIF

!          1.2  UPDATE Z0

      CALL VDFUPDZ0TL (KIDIA  , KFDIA  , KLON  ,  KLEV, 
     &                 LDLAND , LDSICE ,
     &                 PUM15  , PVM15  , PTM15  , PQM15,
     &                 PAPHM15, PGEOM15, PUSTR5 , PVSTR5,
     &                 PAHFS5 , PEVAP5 , PTSM1M5, PZ0M5,
     &                 PZ0H5  , ZZ0Q5  , ZBUOM5 , ZZDL5,
     &                 PUM1   , PVM1   , PTM1   , PQM1, 
     &                 PAPHM1 , PGEOM1 , PUSTR  , PVSTR, 
     &                 PAHFS  , PEVAP  , PTSM1M , PZ0M , 
     &                 PZ0H   , ZZ0Q   , ZBUOM  , ZZDL)


!*         2.     NEW THERMODYNAMIC VARIABLE AND BOUNDARY CONDITIONS.
!                 --- ------------- -------- --- -------- -----------


!*         2.1     REPLACE T BY CP(Q)*T+GZ IN THE ATMOSPHERE.


      DO JK = 1, KLEV
        DO JL = KIDIA, KFDIA
          ZCPTGZ(JL,JK)=
     &     PGEOM1 (JL,JK)+PTM1 (JL,JK)*RCPD*(1.+RVTMP2*PQM15(JL,JK)) +
     &     PTM15(JL,JK)*RCPD*    RVTMP2*PQM1 (JL,JK)
          ZCPTGZ5(JL,JK)=
     &     PGEOM15(JL,JK)+PTM15(JL,JK)*RCPD*(1.+RVTMP2*PQM15(JL,JK))
          ZCPTGZP1(JL,JK)=
     &     PGEOM1 (JL,JK)+ZTP1 (JL,JK)*RCPD*(1.+RVTMP2*ZQP15(JL,JK)) +
     &     ZTP15(JL,JK)*RCPD*    RVTMP2*ZQP1 (JL,JK)
          ZCPTGZP15(JL,JK)=
     &     PGEOM15(JL,JK)+ZTP15(JL,JK)*RCPD*(1.+RVTMP2*ZQP15(JL,JK))
        ENDDO
      ENDDO

!          2.2    PREPARE SURFACE BOUNDARY CONDITIONS FOR T AND Q


      CALL VDFSURFTL (KIDIA, KFDIA, KLON, KLEV, KLEVS,
     &                LDLAND  , PQM15   ,
     &                PAPHM15 , PTSKM1M5, PWSAM1M5, 
     &                PSSRFL5 , PWLMX   , ZQS5    , ZWLMXI, 
     &                ZDQS5   , ZHUM5   , PQSA5   , ZCPTS5, 
     &                ZWET5   , ZRS5    , 
     &                PAPHM1  , PTSKM1M , PWSAM1M ,
     &                PSSRFL  , ZQS     , 
     &                ZDQS    , ZHUM    , PQSA    , ZCPTS, 
     &                ZWET    , ZRS0)

!     ------------------------------------------------------------------

!*         3.     EXCHANGE COEFFICIENTS.
!                 -------- -------------


!          3.1    SURFACE EXCHANGE COEFFICIENTS

      CALL VDFEXCSTL (KIDIA,KFDIA,KLON,KLEV,ZTMST,
     &                ZUP15  ,ZVP15  , ZTP15  ,ZQP15, 
     &                PAPHM15,PGEOM15, ZCPTGZP15(1,KLEV)  ,ZCPTS5, 
     &                PQSA5  ,PZ0M5  , PZ0H5  ,ZZ0Q5    , 
     &                ZBUOM5 ,ZRICLS5, 
     &                ZCDN5  ,ZCFM5(1,KLEV), ZCFH5(1,KLEV), ZCFQ5, 
     &                ZUP1   ,ZVP1   , ZTP1   ,ZQP1     , 
     &                PAPHM1 ,PGEOM1 , ZCPTGZP1(1,KLEV)   ,ZCPTS, 
     &                PQSA   ,PZ0M   , PZ0H   ,ZZ0Q, 
     &                ZBUOM  ,ZRICLS , 
     &                ZCDN   ,ZCFM(1,KLEV), ZCFH(1,KLEV), ZCFQ)

!*         3.2     EQUIVALENT EVAPOTRANSPIRATION EFFICIENCY COEFFICIENT


      CALL VDFEVAPTL (KIDIA,KFDIA,KLON,KLEV,
     &                LDLAND, ZTMST ,
     &                PTM15 , PQM15 , PAPHM15, PTSKM1M5,
     &                PVGRAT, PCVS5 , PCVW5  , ZQS5,
     &                ZCFQ5 , ZHUM5 , ZWET5  , ZCPTS5, 
     &                ZCSAT5, ZCAIR5, 
     &                PTM1  , PQM1  , PAPHM1 , PTSKM1M, 
     &                PCVS  , PCVW  , ZQS, 
     &                ZCFQ  , ZHUM  , ZWET   , ZCPTS,
     &                ZCSAT , ZCAIR)

!*         3.3     EXCHANGE COEFFICIENTS ABOVE THE SURFACE LAYER


      CALL VDFEXCUTL (KIDIA, KFDIA, KLON, KLEV, ZTMST,
     &                PZ0M5  ,
     &                ZUP15  ,ZVP15  ,ZTP15    ,ZQP15 , 
     &                PAPHM15,PGEOM15,ZCPTGZP15,ZCFM5 ,ZCFH5, 
     &                PZ0M   , 
     &                ZUP1   ,ZVP1   ,ZTP1    ,ZQP1 , 
     &                PAPHM1 ,PGEOM1 ,ZCPTGZP1,ZCFM ,ZCFH)

!     ------------------------------------------------------------------

!*         4.     SOLVE DIFFUSION EQUATION.
!                 ----- --------- ---------


!          4.1    MOMENTUM


      ITOP=1
      CALL VDFDIFMTL (KIDIA, KFDIA, KLON, KLEV, ITOP,
     &                ZTMST ,PUM15 ,PVM15  ,PAPHM15 , ZCFM5, 
     &                PVOM5 ,PVOL5 ,ZUDIF5 ,ZVDIF5  ,
     &                PUM1  ,PVM1  ,PAPHM1 ,ZCFM    , 
     &                PVOM  ,PVOL  ,ZUDIF  ,ZVDIF)

!          4.2    DRY STATIC ENERGY AND MOISTURE

      CALL VDFDIFHTL (KIDIA, KFDIA, KLON, KLEV, ITOP,
     &                LDLAND  ,ZTMST  , 
     &                PSSRFL5 ,PSLRFL5,PEMIS   , 
     &                ZCPTGZ5 ,PTM15  ,PQM15   , 
     &                PAPHM15 ,ZCFH5  ,ZCFQ5   , 
     &                ZTDIF5  ,ZQDIF5 ,ZCPTS5  , ZQS5, 
     &                ZCAIR5  ,ZCSAT5 ,ZDQS5   ,
     &                PTSKM1M5,ZTSK5  ,PTSM1M5 , 
     &                PCVS5   ,ZQSP15 ,ZCPTSP15, 
     &                PTE5    ,PQE5   ,
     &                PSSRFL  ,PSLRFL , 
     &                ZCPTGZ  ,PTM1   ,PQM1    , 
     &                PAPHM1  ,ZCFH   ,ZCFQ    , 
     &                ZTDIF   ,ZQDIF  ,ZCPTS   , ZQS, 
     &                ZCAIR   ,ZCSAT  ,ZDQS    , 
     &                PTSKM1M ,ZTSK   ,PTSM1M  ,
     &                PCVS    ,ZQSP1  ,ZCPTSP1 , 
     &                PTE     ,PQE)

!          4.3     INCREMENTATION OF U AND V TENDENCIES, STORAGE OF
!                  THE DISSIPATION, COMPUTATION OF MULTILEVEL FLUXES.

      CALL VDFINCRTL (KIDIA,KFDIA,KLON,KLEV,ITOP,ZTMST,
     &                PUM15    ,PVM15 ,PTM15  ,PQM15  , PAPHM15, 
     &                PGEOM15  ,ZCFM5 ,ZCPTGZ5,
     &                ZUDIF5   ,ZVDIF5,ZTDIF5 ,ZQDIF5 , 
     &                PVOM5    ,PVOL5 ,PTE5   ,PQE5   ,
     &                ZTEWODIS5,ZVDIS5,PSTRTU5,PSTRTV5, 
     &                PUM1     ,PVM1  ,PTM1   ,PQM1   ,PAPHM1, 
     &                PGEOM1   ,ZCFM  ,ZCPTGZ ,
     &                ZUDIF    ,ZVDIF ,ZTDIF  ,ZQDIF  , 
     &                PVOM     ,PVOL  ,PTE    ,PQE    , 
     &                ZTEWODIS ,ZVDIS ,PSTRTU ,PSTRTV)

!     ------------------------------------------------------------------

!*         5.      STORAGE OF THE SURFACE HEAT (S.+L.) AND MOISTURE
!*                 FLUXES AND THEIR DERIVATIVES
!*                 AGAINST SURFACE VARIABLES

      CALL VDFSDRVTL (KIDIA,KFDIA,KLON,KLEV,
     &                LDLAND  ,LDSICE  ,ZTMST, 
     &                PQM15   ,ZCFH5   ,ZCFQ5, 
     &                ZTDIF5  ,ZQDIF5  ,PTSKM1M5,
     &                ZQS5    ,ZCPTS5  ,ZCPTGZ5 , 
     &                ZCAIR5  ,ZCSAT5  ,ZQSP15  ,
     &                ZCPTSP15,PDIFTS5(1,KLEV+1),PDIFTQ5(1,KLEV+1) ,
     &                PQM1    ,ZCFH    ,ZCFQ, 
     &                ZTDIF   ,ZQDIF   ,PTSKM1M ,
     &                ZQS     ,ZCPTS   ,ZCPTGZ  , 
     &                ZCAIR   ,ZCSAT   ,ZQSP1   ,
     &                ZCPTSP1 ,PDIFTS(1,KLEV+1) ,PDIFTQ(1,KLEV+1) ) 

!     -----------------------------------------------------------------

!*       6.    APP. SURF. HUMIDITY
!              ---  ----  --------


!*       6.1  UPDATE APP.SURF. HUMIDITY

      DO JL = KIDIA, KFDIA
        PQSA (JL)=PQM1 (JL,KLEV)*(1.-ZCAIR5(JL)) -
     &   PQM15(JL,KLEV)*    ZCAIR (JL)  +
     &   ZCSAT5(JL)*ZQS (JL)            +
     &   ZCSAT (JL)*ZQS5(JL)
        PQSA5(JL)=PQM15(JL,KLEV)*(1.-ZCAIR5(JL))+ZCSAT5(JL)*ZQS5(JL)
        IF (PQSA5(JL).LT.1.0E-12) THEN
          PQSA (JL) = 0.
          PQSA5(JL) = 1.0E-12
        ENDIF
      ENDDO

!        6.2   CALL "POST-PROCESSING" (VERT. INTERPOLATION) ROUTINE


!*       6.3  UNPACK, UPDATE AND REPACK, T2MIN AND T2MAX


!     ------------------------------------------------------------------

!*         7.     FLUX COMPUTATIONS AND SKIN TEMP. TENDENCY
!                 ----------------- --- ---- ----  --------

      DO JL = KIDIA, KFDIA
        PDIFTQ (JL,1) = 0.
        PDIFTQ5(JL,1) = 0.
        PDIFTS (JL,1) = 0.
        PDIFTS5(JL,1) = 0.
        PSTRTU (JL,1) = 0.
        PSTRTU5(JL,1) = 0.
        PSTRTV (JL,1) = 0.
        PSTRTV5(JL,1) = 0.
      ENDDO

      DO JK = KLEV, 2, -1
        DO JL = KIDIA, KFDIA
          ZGDPH = RG*(PAPHM1 (JL,JK)-PAPHM1 (JL,JK+1))/
     &     (PAPHM15(JL,JK)-PAPHM15(JL,JK+1))**2
          ZGDPH5=-RG/(PAPHM15(JL,JK)-PAPHM15(JL,JK+1))
!...change of dry static energy is converted to flux of d.s.e.
          ZCP =RCPD*RVTMP2*PQM1(JL,JK) 
          ZCP5=RCPD*(1.+RVTMP2*PQM15(JL,JK))
          PDIFTS (JL,JK)=ZCP *(ZTEWODIS5(JL,JK)-ZTEA5(JL,JK))/
     &     ZGDPH5+
     &     ZCP5*(ZTEWODIS (JL,JK)-ZTEA (JL,JK))/
     &     ZGDPH5- 
     &     ZCP5*(ZTEWODIS5(JL,JK)-ZTEA5(JL,JK))*
     &     ZGDPH/
     &     ZGDPH5**2+
     &     PDIFTS (JL,JK+1)
          PDIFTS5(JL,JK)=ZCP5*(ZTEWODIS5(JL,JK)-ZTEA5(JL,JK))/
     &     ZGDPH5+PDIFTS5(JL,JK+1)
!...changes in Q,U,V tendencies are converted to fluxes
          PDIFTQ (JL,JK)=(PQE (JL,JK)-ZQEA (JL,JK))/
     &     ZGDPH5-
     &     (PQE5(JL,JK)-ZQEA5(JL,JK))*
     &     ZGDPH/
     &     ZGDPH5**2+
     &     PDIFTQ (JL,JK+1)
          PDIFTQ5(JL,JK)=(PQE5 (JL,JK)-ZQEA5(JL,JK))/
     &     ZGDPH5+PDIFTQ5(JL,JK+1)
          PSTRTU (JL,JK)=(PVOM (JL,JK)-ZUEA (JL,JK))/
     &     ZGDPH5-
     &     (PVOM5(JL,JK)-ZUEA5(JL,JK))*
     &     ZGDPH/
     &     ZGDPH5**2+
     &     PSTRTU (JL,JK+1)
          PSTRTU5(JL,JK)=(PVOM5(JL,JK)-ZUEA5(JL,JK))/ZGDPH5+
     &     PSTRTU5(JL,JK+1)
          PSTRTV (JL,JK)=(PVOL (JL,JK)-ZVEA (JL,JK))/
     &     ZGDPH5-
     &     (PVOL5(JL,JK)-ZVEA5(JL,JK))*
     &     ZGDPH/
     &     ZGDPH5**2+
     &     PSTRTV (JL,JK+1)
          PSTRTV5(JL,JK)=(PVOL5(JL,JK)-ZVEA5(JL,JK))/
     &     ZGDPH5+PSTRTV5(JL,JK+1)
        ENDDO
      ENDDO

      DO JL = KIDIA, KFDIA
        PTSKE1 (JL)=PTSKE1 (JL)+(ZTSK (JL)-PTSKM1M (JL))/ZTMST
        PTSKE15(JL)=PTSKE15(JL)+(ZTSK5(JL)-PTSKM1M5(JL))/ZTMST
      ENDDO

      IF (LDZERO) THEN
        DO JK = 1, KLEV
          DO JL = KIDIA, KFDIA
            PQE  (JL,JK) = ZQEA (JL,JK)
            PQE5 (JL,JK) = ZQEA5(JL,JK)
            PTE  (JL,JK) = ZTEA (JL,JK)
            PTE5 (JL,JK) = ZTEA5(JL,JK)
            PVOM (JL,JK) = ZUEA (JL,JK) 
            PVOM5(JL,JK) = ZUEA5(JL,JK)
            PVOL (JL,JK) = ZVEA (JL,JK)
            PVOL5(JL,JK) = ZVEA5(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE VDFMAINTL



