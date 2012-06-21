#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE VDFUPDZ0(KIDIA,KFDIA,KLON,KLEV,LDLAND,LDSICE,
     &                   PUM1,PVM1,
     &                   PTM1,PQM1,PAPHM1,PGEOM1,PUSTR,PVSTR,PAHFS,
     &                   PEVAP,PTSM1M,PCHAR,PZ0M,PZ0H,PZ0Q,PBUO,PZDL)
!     ------------------------------------------------------------------

!**   *VDFUPDZ0* - COMPUTES Z0M,Z0H,Z0Q OVER SEA; SETS Z0H,Z0Q OVER LAND


!     A.C.M. BELJAARS       E.C.M.W.F.    26/03/90.

!     PURPOSE
!     -------

!     DERIVE Z0M,Z0H AND Z0Q FROM SURFACE FLUXES OVER SEA, SET Z0H AND
!     Z0Q OVER LAND AND DERIVE THE BUOYANCY FLUX.
!     (THE T-1 VALUES ARE UPDATED WITH FLUXES FROM THE PREVIOUS TIME
!      STEP)

!     INTERFACE
!     ---------

!     *VDFUPDZ0* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START OF LOOPS
!     *KFDIA*        END OF LOOPS
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF POINTS IN PACKET


!     INPUT PARAMETER (LOGICAL):

!     *LDLAND*       TRUE OVER LAND
!     *LDSICE*       TRUE OVER SEA ICE


!     INPUT PARAMETERS (REAL):

!     *PUM1*         WIND X-COMPONENT AT T-1
!     *PVM1*         WIND Y-COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT T-1
!     *PGEOM1*       GEOPOTENTIAL T-1
!     *PUSTR*        X-STRESS
!     *PVSTR*        Y-STRESS
!     *PAHFS*        SENSIBLE HEAT FLUX
!     *EVAP*         MOISTURE FLUX
!     *PTSM1M*       SURFACE TEMPERATURE
!     *PCHAR*        "EQUIVALENT" CHARNOCK PARAMETER


!     OUTPUT PARAMETERS (REAL):

!     *PZ0M*         NEW AERODYNAMIC ROUGHNESS LENGTH
!     *PZ0H*         NEW ROUGHNESS LENGTH FOR HEAT
!     *PZ0Q*         NEW ROUGHNESS LENGTH FOR MOISTURE
!     *PBUO*         BUOYANCY FLUX
!     *PZDL*         Z/L AT LOWEST MODEL LEVEL


!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

      USE YOEVDF   , ONLY : RKAP     ,RVDIFTS  ,RZ0ICE   ,REPDU2   ,
     &            REPUST   ,RNUM     ,RNUH     ,RNUQ     ,RPARZI
      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV

      LOGICAL   LDLAND(KLON),LDSICE(KLON)
      REAL PUM1(KLON,KLEV),PVM1(KLON,KLEV)    ,PTM1(KLON,KLEV)  ,
     &     PQM1(KLON,KLEV),PAPHM1(KLON,KLEV+1),PGEOM1(KLON,KLEV),
     &     PUSTR(KLON)    ,PVSTR(KLON)        ,PAHFS(KLON)      ,
     &     PEVAP(KLON)    ,PTSM1M(KLON)       ,PZ0M(KLON)       ,
     &     PZ0H(KLON)     ,PZ0Q(KLON)         ,PBUO(KLON)       ,
     &     PZDL(KLON)     ,PCHAR(KLON)

!*    LOCAL STORAGE
!     ----- -------

      LOGICAL LO


!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


      ZTPFAC2=1./RVDIFTS
      ZTPFAC3=1.-ZTPFAC2
      ZTPFAC4=1.+ZTPFAC3

      ZCON2  =2./3.

!     PBL HEIGHT FOR W* - EFFECT

      ZIPBL=RPARZI

!     ------------------------------------------------------------------


!*         2.      STABILITY PARAMETERS AND UPDATING OF SEA SURFACE
!                  ROUGHNESS LENGTHS


      DO JL=KIDIA,KFDIA
        ZRO=PAPHM1(JL,KLEV+1)/
     &   ( RD*(PTM1(JL,KLEV)*(1.+RETV*PQM1(JL,KLEV))) )
        ZROWQ=PEVAP(JL)
        ZROWT=PAHFS(JL)/RCPD
        PBUO(JL)=RG*(-RETV*ZROWQ-ZROWT/PTSM1M(JL))/ZRO
        ZUST4=PUSTR(JL)**2+PVSTR(JL)**2

!     APPLY W* CORRECTION

        IF (PBUO(JL) .GT. 0.) THEN
          ZWST2=(PBUO(JL)*ZIPBL)**ZCON2
          ZDU2=MAX(REPDU2,PUM1(JL,KLEV)**2+PVM1(JL,KLEV)**2)
          ZUST4=ZUST4*((ZDU2+ZWST2)/ZDU2)**2
        ENDIF

        ZUST2= SQRT(ZUST4)/ZRO
        ZUST=MAX(SQRT(ZUST2),REPUST)
        PZDL(JL)=-PGEOM1(JL,KLEV)*RKAP*PBUO(JL)/(RG*ZUST**3)

        IF (LDLAND(JL)) THEN

!        PZ0M RETAINS ITS LAND VALUE
!        PZ0H RETAINS ITS LAND VALUE

          PZ0Q(JL)=PZ0H(JL)
        ELSE
          IF (LDSICE(JL)) THEN
            PZ0M(JL)=RZ0ICE
            PZ0H(JL)=RZ0ICE
            PZ0Q(JL)=RZ0ICE
          ELSE


!        A :  - VERTICAL DIFFUSION AT ALL MODEL LEVELS
!             - Z0M, Z0H, Z0Q WITH NU/U* SCALING AT LOW WIND SPEEDS
!               AND 0.018(U*)**2/G FOR LARGE WIND SPEEDS

!           PZ0M(JL)=RNUM/ZUST + (PCHAR(JL)/RG)*ZUST2
!           PZ0H(JL)=RNUH/ZUST + (PCHAR(JL)/RG)*ZUST2
!           PZ0Q(JL)=RNUQ/ZUST + (PCHAR(JL)/RG)*ZUST2

!        B :  - VERTICAL DIFFUSION AT ALL MODEL LEVELS
!             - Z0M, Z0H, Z0Q WITH NU/U* SCALING AT LOW WIND SPEEDS
!               AND Z0M=0.018(U*)**2/G AND Z0H, Z0Q CONSTANT ACCORDING
!               TO SMITH FOR LARGE WIND SPEEDS

!           PZ0M(JL)=RNUM/ZUST + (PCHAR(JL)/RG)*ZUST2
!           PZ0H(JL)=RNUH/ZUST + RSEZ0H
!           PZ0Q(JL)=RNUQ/ZUST + RSEZ0Q

!        C :  - VERTICAL DIFFUSION AT ALL MODEL LEVELS
!             - Z0M, Z0H, Z0Q WITH NU/U* SCALING AT LOW WIND SPEEDS
!               AND Z0M=0.018(U*)**2/G AT HIGH WIND SPEED

            PZ0M(JL)=RNUM/ZUST + (PCHAR(JL)/RG)*ZUST2
            PZ0H(JL)=RNUH/ZUST
            PZ0Q(JL)=RNUQ/ZUST

          ENDIF
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE VDFUPDZ0
