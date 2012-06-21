#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE GWDRAGAD( KIDIA,KFDIA,KLON,KTDIA,KLEV 
     &                   , LDZERO
     &                   , PTSPHY, KSTEP, KSTART
     &                   , PAPHM15,PAPM15,PGEOM15,PTM15,PUM15
     &                   , PVM15, PHSTD  , PGAMMA, PTHETA, PSIG
     &                   , PAPHM1 ,PAPM1 ,PGEOM1 ,PTM1 ,PUM1
     &                   , PVM1 
! OUTPUTS
     &                   , PUSTRGW5,PVSTRGW5,PVDISGW5,PVOL5,PVOM5,PTE5
     &                   , PUSTRGW ,PVSTRGW ,PVDISGW ,PVOL ,PVOM ,PTE
!  FLUX OUTPUTS
     &                   , PSTRDU5,PSTRDV5      
     &                   , PSTRDU ,PSTRDV                             )


!**** *GWDRAGAD* - DOES THE GRAVITY WAVE PARAMETRIZATION.
!                  (Adjoint)


!     J.-F. MAHFOUF           E.C.M.W.F.               07/05/96


!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES U,V  AND T DUE TO  VERTICAL TRANSPORTS BY
!     SUBGRIDSCALE OROGRAPHICALLY EXCITED GRAVITY WAVES

!**   INTERFACE.
!     ----------
!          CALLED FROM *CALLPARAD*.

!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!          U,V,T AND P AT T-1.

!        EXPLICIT ARGUMENTS :
!        --------------------

!     ==== INPUTS ===

!        *KIDIA*       START POINT
!        *KFDIA*       END POINT
!        *KLON*        NUMBER OF GRID POINTS PER PACKET
!        *KTDIA*       START OF VERTICAL LOOP
!        *KLEV*        NUMBER OF VERTICAL LEVELS
!        *KGL1*        ROW NUMBER FOR PRINTINGS (UNUSED)
!        *LDZERO*      TRUE IF NO UPDATING OF TENDENCIES
!        *KSTEP*       CURRENT TIME STEP INDEX
!        *KSTART*      FIRST STEP OF THE MODEL
!        *PTSPHY*      TIME STEP OF THE PHYSICS
!        *PAPHM15*     PRESSURE AT HALF LEVELS AT T-1   (Trajectory)
!        *PAPM15*      PRESSURE AT FULL LEVELS AT T-1   (Trajectory)
!        *PGEOM15*     GEOPOTENTIAL AT T-1              (Trajectory)
!        *PTM15*       TEMPERATURE AT T-1               (Trajectory)
!        *PUM15*       X-VELOCITY COMPONENT AT T-1      (Trajectory)
!        *PVM15*       Y-VELOCITY COMPONENT AT T-1      (Trajectory)
!        *PHSTD*       STANDARD DEVIATION OF THE SUBGRID SCALE OROGRAPHY
!        *PTHETA*      GEOGRAPHICAL ORIENTATION 
!                      OF THE SUBGRID SCALE  OROGRAPHY
!        *PGAMMA*      ANISOTROPY OF THE SUBGRID SCALE OROGRAPHY
!        *PSIG*        SLOPE OF THE SUBGRID SCALE OROGRAPHY
!        *PAPHM1*      PRESSURE AT HALF LEVELS AT T-1
!        *PAPM1*       PRESSURE AT FULL LEVELS AT T-1
!        *PGEOM1*      GEOPOTENTIAL AT T-1
!        *PTM1*        TEMPERATURE AT T-1
!        *PUM1*        X-VELOCITY COMPONENT AT T-1
!        *PVM1*        Y-VELOCITY COMPONENT AT T-1

!     ==== OUTPUTS ===

!        *PUSTRGW5*    SURFACE FLUX OF U-MOMENTUM       (Trajectory)
!        *PVSTRGW5*    SURFACE FLUX OF V-MOMENTUM       (Trajectory)
!        *PVDISGW5*    DISSIPATION OF KINTIC ENERGY     (Trajectory) 
!        *PVOM5*       TENDENCY OF U-COMP. OF WIND      (Trajectory)
!        *PVOL5*       TENDENCY OF V-COMP. OF WIND      (Trajectory) 
!        *PTE5*        TEMPERATURE TENDENCY             (Trajectory)
!        *PUSTRGW*     SURFACE FLUX OF U-MOMENTUM
!        *PVSTRGW*     SURFACE FLUX OF V-MOMENTUM
!        *PVDISGW*     DISSIPATION OF KINETIC ENERGY 
!        *PVOM*        TENDENCY OF U-COMP. OF WIND 
!        *PVOL*        TENDENCY OF V-COMP. OF WIND
!        *PTE*         TEMPERATURE TENDENCY    
!        *PSTRDU5*     FLUX OF U-MOMENTUM               (Trajectory)
!        *PSTRDV5*     FLUX OF V-MOMENTUM               (Trajectory)
!        *PSTRDU*      FLUX OF U-MOMENTUM
!        *PSTRDV*      FLUX OF V-MOMENTUM

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!          THE SCHEME CONSISTS OF THREE PARTS,THE CALCULATION OF LOWLEVEL
!         DRAG DUE TO WAKE EFFECTS OF THE SUBGRID OROGRAPHY,THE GRAVITY 
!         WAVE STRESS AND THE STRESS PROFILE IN THE VERTICAL.
!         THE STRESS IS COMPUTED USING A LOW-LEVEL WIND,STATIC STABILITY
!         AND  SUBGRID OROGRAPHIC PARAMETERS.THESE ARE THE STANDARD 
!         DEVIATION OF THE HEIGHT,THE ANGLE RELATIVE TO EAST, THE
!         ANISOTROPY,AND THE SLOPE.
!         A WAVE RICHARDSON NUMBER IS COMPUTED AT EACH LEVEL AND BY
!         REQUIRING THAT ITS VALUE IS NEVER LESS THAN A CRITICAL ONE
!         A VALUE OF STRESS IS DETERMINED AT EACH MODEL LEVEL.
!         THE CRITICAL FROUDE NUMBER OF THE FLOW DETERMINES THE DEPTH OF
!         THE LOWLEVEL DRAG.  

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------
!         SEE MODEL DOCUMENTATION

!        SEE ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S."

!     AUTHOR.
!     -------
!     M.MILLER + B.RITTER   E.C.M.W.F.     15/06/86.

!     MODIFICATIONS.
!     --------------
!     REVISED BY MARTIN MILLER   E.C.M.W.F.   22/03/89.

!     NEW VERSION MARTIN MILLER  E.C.M.W.F.   1993

!     CODED FOR IFS BY F.LOTT    E.C.M.W.F.   22/11/93
!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : RG       ,R        ,RCPD
      USE YOEGWD   , ONLY : GKDRAG   ,GKWAKE
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPDRAG

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------


      REAL  PTE5(KLON,KLEV),
     &      PVOL5(KLON,KLEV),
     &      PVOM5(KLON,KLEV)
      REAL  PUM15(KLON,KLEV),
     &      PVM15(KLON,KLEV),
     &      PTM15(KLON,KLEV),
     &      PUSTRGW5(KLON),
     &      PVSTRGW5(KLON),
     &      PVDISGW5(KLON),
     &      PHSTD(KLON),
     &      PGAMMA(KLON),
     &      PTHETA(KLON),
     &      PSIG(KLON),
     &      PGEOM15(KLON,KLEV),
     &      PAPM15(KLON,KLEV),
     &      PAPHM15(KLON,KLEV+1)

      REAL  PSTRDU5(KLON,KLEV+1) , PSTRDV5(KLON,KLEV+1)

      REAL  PTE(KLON,KLEV),
     &      PVOL(KLON,KLEV),
     &      PVOM(KLON,KLEV)
      REAL  PUM1(KLON,KLEV),
     &      PVM1(KLON,KLEV),
     &      PTM1(KLON,KLEV),
     &      PUSTRGW(KLON),
     &      PVSTRGW(KLON),
     &      PVDISGW(KLON),
     &      PGEOM1(KLON,KLEV),
     &      PAPM1(KLON,KLEV),
     &      PAPHM1(KLON,KLEV+1)

      REAL  PSTRDU(KLON,KLEV+1) , PSTRDV(KLON,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
      INTEGER  ISECT(KLON),
     &         ICRIT(KLON),
     &         IKCRITH(KLON),
     &         IKENVH(KLON),
     &         IKNU(KLON),
     &         IKNU2(KLON),
     &         IKHLIM(KLON)

      INTEGER IDX(KLON)

      LOGICAL LLGWD(KLON)

      REAL   ZTAU5(KLON,KLEV+1),
     &       ZSTAB5(KLON,KLEV+1),
     &       ZDZ25(KLON,KLEV),
     &       ZVPH5(KLON,KLEV+1),
     &       ZRHO5(KLON,KLEV+1),
     &       ZRI5(KLON,KLEV+1),
     &       ZPSI5(KLON,KLEV+1),
     &       ZVPF5(KLON,KLEV),
     &       ZHCRIT5(KLON,KLEV),
     &       ZNCRIT5(KLON,KLEV),
     &       ZZDEP5(KLON,KLEV),
     &       ZDP5(KLON,KLEV)
      REAL   ZDUDT5(KLON),
     &       ZDVDT5(KLON),
     &       ZDTDT5(KLON),
     &       ZDEDT5(KLON),
     &       ZVIDIS5(KLON),
     &       ZULOW5(KLON),
     &       ZVLOW5(KLON),
     &       ZNORM5(KLON),
     &       ZNU5(KLON),
     &       ZD15(KLON),
     &       ZD25(KLON),
     &       ZDMOD5(KLON)

      REAL ZTEA5(KLON,KLEV),ZUEA5(KLON,KLEV),ZVEA5(KLON,KLEV)

      REAL ZDUT5(KLEV+1),ZDVT5(KLEV+1),ZDTT5(KLEV+1)

      REAL   ZTAU(KLON,KLEV+1),
     &       ZSTAB(KLON,KLEV+1),
     &       ZDZ2(KLON,KLEV),
     &       ZVPH(KLON,KLEV+1),
     &       ZRHO(KLON,KLEV+1),
     &       ZRI(KLON,KLEV+1),
     &       ZPSI(KLON,KLEV+1),
     &       ZVPF(KLON,KLEV),
     &       ZHCRIT(KLON,KLEV),
     &       ZNCRIT(KLON,KLEV),
     &       ZZDEP(KLON,KLEV),
     &       ZDP(KLON,KLEV)
      REAL   ZDUDT(KLON),
     &       ZDVDT(KLON),
     &       ZDTDT(KLON),
     &       ZDEDT(KLON),
     &       ZVIDIS(KLON),
     &       ZULOW(KLON),
     &       ZVLOW(KLON),
     &       ZNORM(KLON),
     &       ZD1(KLON),
     &       ZD2(KLON),
     &       ZDMOD(KLON)

      REAL ZTEA(KLON,KLEV),ZUEA(KLON,KLEV),ZVEA(KLON,KLEV)

      REAL ZDUT(KLEV+1),ZDVT(KLEV+1),ZDTT(KLEV+1)

!-----------------------------------------------------------------------

!*          -----  EXTRA STORAGE FOR TRAJECTORY ------

!-----------------------------------------------------------------------

      REAL ZDIS55   (KLON,KLEV), ZUST55 (KLON,KLEV), 
     &     ZVST55   (KLON,KLEV),
     &     ZDVDT55  (KLON,KLEV), ZDUDT55(KLON,KLEV),
     &     ZBET55   (KLON,KLEV), ZZD155 (KLON,KLEV), 
     &     ZABSV55  (KLON,KLEV), ZS255  (KLON,KLEV),
     &     ZRATIO55 (KLON,KLEV), ZS155  (KLON,KLEV),
     &     ZTEMP55  (KLON,KLEV)    

!*************************************************************

!     ------------------------------------------------------------------

!*         1.    INITIALIZATION
!                --------------


      ILONS=KFDIA-KIDIA+1
!     ------------------------------------------------------------------

!*         1.1   COMPUTATIONAL CONSTANTS
!                -----------------------


      ZTMST=PTSPHY
      ZRTMST=1./ZTMST
      IF(KSTEP.EQ.KSTART) THEN
        ZDIAGT=ZTMST
      ELSE
        ZDIAGT=0.5*ZTMST
      ENDIF
      ZCONS1=1./(RG*ZTMST)

      ZBLOCK=0.0      

!       SELECT POINTS FOR SCHEME TO OPERATE(SGS OROG >50METRES)  ****

      DO JL=KIDIA,KFDIA
        IF (PHSTD(JL).GT.50.) THEN
          LLGWD(JL)=.TRUE.
        ELSE
          LLGWD(JL)=.FALSE.
        ENDIF
      ENDDO


!       Constant for surface stress

      IF (LPHYLIN) THEN
        ZKDRAG=RLPDRAG
      ELSE
        ZKDRAG=GKDRAG
      ENDIF

!     ------------------------------------------------------------------


!-----------------------------------------------------------------------

!                 ----- TRAJECTORY COMPUTATIONS ------

!-----------------------------------------------------------------------       

!*         1.4   SAVING PROGNOSTIC VARIABLES
!                ---------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTEA5(JL,JK)=PTE5 (JL,JK)
          ZUEA5(JL,JK)=PVOM5(JL,JK)
          ZVEA5(JL,JK)=PVOL5(JL,JK)
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!*         2.     PRECOMPUTE BASIC STATE VARIABLES.
!*                ---------- ----- ----- ----------



      CALL GWSETUP
     &     ( KIDIA , KFDIA , KLON  , KTDIA , KLEV , LLGWD 
     &     , IKCRITH, ICRIT 
     &     , IKENVH,IKNU,IKNU2
     &     , PAPHM15, PAPM15 , PUM15   , PVM15 , PTM15 , PGEOM15, PHSTD
     &     , ZRHO5  , ZRI5   , ZSTAB5  , ZTAU5 , ZVPH5 , ZPSI5 , ZZDEP5
     &     , ZULOW5 , ZVLOW5 
     &     , PTHETA , PGAMMA,ZNU5  ,ZD15 , ZD25, ZDMOD5 )



!***********************************************************


!*         3.      COMPUTE THE SURFACE GRAVITY WAVE STRESS


      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          ZSTD=PHSTD(JL)
          ZEFF=MAX(0.,2.*ZSTD-ZBLOCK)
          ZTAU5(JL,KLEV+1)=ZKDRAG*ZRHO5(JL,KLEV+1)*PSIG(JL)*ZEFF**2
     &     /4./ZSTD*ZVPH5(JL,KLEV+1)*ZDMOD5(JL)*SQRT(ZSTAB5(JL,KLEV+1))
        ELSE
          ZTAU5(JL,KLEV+1)=0.0
        ENDIF

      ENDDO


!*         4.      COMPUTE STRESS PROFILE.
!*                 ------- ------ --------



      CALL GWPROFIL
     &       ( KIDIA , KFDIA , KLON , KTDIA , KLEV
     &       , LLGWD
     &       , IKCRITH, ICRIT , IKENVH, IKNU
     &       , IKNU2 , PAPHM15, ZRHO5  , ZSTAB5 , ZVPH5
     &       , ZRI5 , ZTAU5 , ZDMOD5 , PSIG ,PHSTD)


!*         5.      COMPUTE TENDENCIES.
!*                 -------------------



      DO JL=KIDIA,KFDIA
        ZVIDIS5(JL)=0.0
        ZDUDT5 (JL)=0.0
        ZDVDT5 (JL)=0.0
        ZDTDT5 (JL)=0.0
      ENDDO

      ILEVP1=KLEV+1

!     COMPUTES AND ADDS THE LOWLEVEL DRAG TENDENCIES TO THE GWD ONES 
!     LOWLEVEL CALCULATION IN PARTLY IMPLICIT FORM

      DO JK=1,KLEV



!OCL  VCT(CEX)
        DO JL=KIDIA,KFDIA
          IF(LLGWD(JL)) THEN
            ZDELP5=PAPHM15(JL,JK+1)-PAPHM15(JL,JK)
            ZTEMP5 =-RG*(ZTAU5(JL,JK+1)-ZTAU5(JL,JK))/
     &       (ZVPH5(JL,ILEVP1)*ZDELP5) 
            ZTEMP55(JL,JK)=ZTEMP5
            ZS15=ZTEMP5/ZDMOD5(JL)
            ZS155(JL,JK)=ZS15
            ZDUDT5(JL)=(ZULOW5(JL)*ZD15(JL)-ZVLOW5(JL)*ZD25(JL))*ZS15
            ZDVDT5(JL)=(ZVLOW5(JL)*ZD15(JL)+ZULOW5(JL)*ZD25(JL))*ZS15

            IF(JK.GE.IKENVH(JL)) THEN
              ZB    =1.0-0.18*PGAMMA(JL)-0.04*PGAMMA(JL)**2
              ZC    =0.48*PGAMMA(JL)+0.3*PGAMMA(JL)**2
              ZCS5  =COS(ZPSI5(JL,JK))**2
              ZSS5  =1.0-ZCS5 
              ZCONB =ZTMST*GKWAKE*PSIG(JL)/(2.*PHSTD(JL))
              ZABSV5=0.5* SQRT(PUM15(JL,JK)**2+PVM15(JL,JK)**2)
              ZABSV55(JL,JK)=ZABSV5
              ZZD15 =ZB*ZCS5+ZC*ZSS5
              ZZD155(JL,JK)=ZZD15
              ZRATIO5=(ZCS5+PGAMMA(JL)*ZSS5) /(PGAMMA(JL)*ZCS5+ZSS5)
              ZRATIO55(JL,JK)=ZRATIO5
              ZS25=2.-1./ZRATIO5
              IF (ZS25.LT.0.) THEN
                ZS25=0.
              ENDIF
              ZS255(JL,JK)=ZS25
              ZBET5  =ZCONB*ZS25*ZZDEP5(JL,JK)*ZZD15*ZABSV5
              ZBET55(JL,JK)=ZBET5
              ZDUDT5(JL)=-PUM15(JL,JK)/ZTMST
              ZDUDT55(JL,JK)=ZDUDT5(JL)
              ZDVDT5(JL)=-PVM15(JL,JK)/ZTMST
              ZDVDT55(JL,JK)=ZDVDT5(JL)
              ZDUDT5(JL)=ZDUDT5(JL)*(ZBET5/(1.+ZBET5))
              ZDVDT5(JL)=ZDVDT5(JL)*(ZBET5/(1.+ZBET5))
            ENDIF

            PVOM5(JL,JK)=PVOM5(JL,JK)+ZDUDT5(JL)
            PVOL5(JL,JK)=PVOL5(JL,JK)+ZDVDT5(JL)
            ZUST5=PUM15(JL,JK)+ZTMST*ZDUDT5(JL)
            ZUST55(JL,JK)=ZUST5
            ZVST5=PVM15(JL,JK)+ZTMST*ZDVDT5(JL)
            ZVST55(JL,JK)=ZVST5
            ZDIS5=0.5*(PUM15(JL,JK)**2+PVM15(JL,JK)**2-ZUST5**2-ZVST5**
     &       2)
            ZDIS55(JL,JK)=ZDIS5
            ZDEDT5(JL) =ZDIS5/ZTMST
            ZVIDIS5(JL)=ZVIDIS5(JL)+ZDIS5*ZDELP5 
            ZDTDT5(JL) =ZDEDT5(JL)/RCPD
            PTE5(JL,JK)=PTE5(JL,JK)+ZDTDT5(JL)
          ENDIF
        ENDDO

      ENDDO
!**
!**     5.3     UPDATE STRESS COMPONENTS AND DISSIPATION
!**
      DO JL=KIDIA,KFDIA
        PUSTRGW5(JL)=0.
        PVSTRGW5(JL)=0.
        PVDISGW5(JL)=0.
      ENDDO

      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          PVDISGW5(JL)=ZCONS1*ZVIDIS5(JL)
        ENDIF   
      ENDDO



!*******************************************************************


!     ------------------------------------------------------------------

!*         5.5    FLUX COMPUTATIONS
!                 --------- -------


      DO JL=KIDIA,KFDIA
        PSTRDU5(JL,1)=0.
        PSTRDV5(JL,1)=0.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGDPH5=-RG  /(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))
          PSTRDU5(JL,JK+1)=(PVOM5(JL,JK)-ZUEA5(JL,JK))/ZGDPH5 +
     &     PSTRDU5(JL,JK)
          PSTRDV5(JL,JK+1)=(PVOL5(JL,JK)-ZVEA5(JL,JK))/ZGDPH5 + 
     &     PSTRDV5(JL,JK)
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PUSTRGW5(JL)=PSTRDU5(JL,KLEV+1)
        PVSTRGW5(JL)=PSTRDV5(JL,KLEV+1)
      ENDDO

      IF(LDZERO) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PTE5(JL,JK) =ZTEA5(JL,JK)
            PVOM5(JL,JK)=ZUEA5(JL,JK)
            PVOL5(JL,JK)=ZVEA5(JL,JK)
          ENDDO
        ENDDO
      ENDIF


!-----------------------------------------------------------------------

!                 ----- ADJOINT COMPUTATIONS ------

!-----------------------------------------------------------------------  

!*                        INITIALIZATIONS
!                         ---------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZVEA  (JL,JK) = 0.
          ZUEA  (JL,JK) = 0.
          ZTEA  (JL,JK) = 0.
          ZZDEP (JL,JK) = 0.
        ENDDO
      ENDDO   

      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          ZPSI  (JL,JK) = 0.
          ZRHO  (JL,JK) = 0.
          ZSTAB (JL,JK) = 0.
          ZVPH  (JL,JK) = 0.
          ZTAU  (JL,JK) = 0.
          ZRI   (JL,JK) = 0.
        ENDDO
      ENDDO    

      DO JL=KIDIA,KFDIA
        ZVIDIS (JL) = 0.
        ZDTDT  (JL) = 0.
        ZDEDT  (JL) = 0.
        ZDUDT  (JL) = 0.
        ZDVDT  (JL) = 0.
        ZDMOD  (JL) = 0.
        ZD1    (JL) = 0.
        ZD2    (JL) = 0.
        ZULOW  (JL) = 0.
        ZVLOW  (JL) = 0.
      ENDDO

!    -------------------------------------------------------------------

      IF(LDZERO) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZVEA (JL,JK) = ZVEA (JL,JK) + PVOL (JL,JK)
            PVOL (JL,JK) = 0.
            ZUEA (JL,JK) = ZUEA (JL,JK) + PVOM (JL,JK)
            PVOM (JL,JK) = 0.
            ZTEA (JL,JK) = ZTEA (JL,JK) + PTE (JL,JK)
            PTE (JL,JK) = 0.
          ENDDO
        ENDDO
      ENDIF

      DO JL=KIDIA,KFDIA
        PSTRDV (JL,KLEV+1) = PSTRDV (JL,KLEV+1) + PVSTRGW (JL)
        PVSTRGW (JL) = 0.
        PSTRDU (JL,KLEV+1) = PSTRDU (JL,KLEV+1) + PUSTRGW (JL)
        PUSTRGW (JL) = 0.
      ENDDO
!     ------------------------------------------------------------------

!*         5.5    FLUX COMPUTATIONS
!                 --------- -------


      DO JK=KLEV,1,-1
        DO JL=KIDIA,KFDIA

          ZGDPH  = 0.

          ZGDPH5=-RG  /(PAPHM15(JL,JK+1)-PAPHM15(JL,JK))
          PVOL (JL,JK) = PVOL (JL,JK) + PSTRDV(JL,JK+1)/ZGDPH5
          ZVEA (JL,JK) = ZVEA (JL,JK) - PSTRDV(JL,JK+1)/ZGDPH5
          ZGDPH = ZGDPH - PSTRDV(JL,JK+1)*(PVOL5(JL,JK)-ZVEA5(JL,JK))/
     &     ZGDPH5**2 
          PSTRDV (JL,JK) = PSTRDV (JL,JK) + PSTRDV(JL,JK+1)
          PSTRDV(JL,JK+1) = 0.
          PVOM (JL,JK) = PVOM (JL,JK) + PSTRDU(JL,JK+1)/ZGDPH5
          ZUEA (JL,JK) = ZUEA (JL,JK) - PSTRDU(JL,JK+1)/ZGDPH5
          ZGDPH = ZGDPH - PSTRDU(JL,JK+1)*(PVOM5(JL,JK)-ZUEA5(JL,JK))/
     &     ZGDPH5**2
          PSTRDU (JL,JK) = PSTRDU (JL,JK) + PSTRDU(JL,JK+1)
          PSTRDU(JL,JK+1) = 0.
          PAPHM1 (JL,JK+1) = PAPHM1 (JL,JK+1) + RG*ZGDPH/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
          PAPHM1 (JL,JK  ) = PAPHM1 (JL,JK  ) - RG*ZGDPH/
     &     (PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PSTRDU (JL,1)=0.
        PSTRDV (JL,1)=0.
      ENDDO
!**
!**     5.3     UPDATE STRESS COMPONENTS AND DISSIPATION
!**
      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          ZVIDIS (JL) = ZVIDIS (JL) + ZCONS1*PVDISGW (JL)
          PVDISGW (JL) = 0.
        ENDIF   
      ENDDO

      DO JL=KIDIA,KFDIA
        PUSTRGW (JL)=0.
        PVSTRGW (JL)=0.
        PVDISGW (JL)=0.
      ENDDO

!*         5.      COMPUTE TENDENCIES.
!*                 -------------------


      ILEVP1=KLEV+1

!     COMPUTES AND ADDS THE LOWLEVEL DRAG TENDENCIES TO THE GWD ONES 
!     LOWLEVEL CALCULATION IN PARTLY IMPLICIT FORM

      DO JK=KLEV,1,-1


!OCL  VCT(CEX)
        DO JL=KIDIA,KFDIA
          IF(LLGWD(JL)) THEN

            ZDIS   = 0.
            ZDELP  = 0.
            ZUST   = 0.
            ZVST   = 0.
            ZBET   = 0.
            ZS2    = 0.
            ZZD1   = 0.
            ZABSV  = 0.
            ZRATIO = 0.
            ZCS    = 0.
            ZSS    = 0.
            ZS1    = 0.
            ZTEMP  = 0.

            ZDELP5=PAPHM15(JL,JK+1)-PAPHM15(JL,JK)

            ZDTDT (JL) = ZDTDT (JL) + PTE (JL,JK)
            ZDEDT (JL) = ZDEDT (JL) + ZDTDT (JL)/RCPD
            ZDTDT (JL) = 0.
            ZDIS = ZDIS + ZVIDIS (JL)*ZDELP5
            ZDELP = ZDELP + ZVIDIS (JL)*ZDIS55(JL,JK)
            ZDIS = ZDIS + ZDEDT (JL)/ZTMST
            ZDEDT (JL) = 0.
            PUM1(JL,JK) = PUM1(JL,JK) + ZDIS*PUM15(JL,JK)
            PVM1(JL,JK) = PVM1(JL,JK) + ZDIS*PVM15(JL,JK)
            ZUST = ZUST  - ZDIS*ZUST55(JL,JK)
            ZVST = ZVST  - ZDIS*ZVST55(JL,JK)
            PVM1 (JL,JK) = PVM1 (JL,JK) + ZVST
            ZDVDT (JL) = ZDVDT (JL) + ZVST*ZTMST
            PUM1 (JL,JK) = PUM1 (JL,JK) + ZUST
            ZDUDT (JL) = ZDUDT (JL) + ZUST*ZTMST
            ZDVDT (JL) = ZDVDT (JL) + PVOL (JL,JK)
            ZDUDT (JL) = ZDUDT (JL) + PVOM (JL,JK)

            IF(JK.GE.IKENVH(JL)) THEN
              ZB    =1.0-0.18*PGAMMA(JL)-0.04*PGAMMA(JL)**2
              ZC    =0.48*PGAMMA(JL)+0.3*PGAMMA(JL)**2
              ZCONB =ZTMST*GKWAKE*PSIG(JL)/(2.*PHSTD(JL))
              ZCS5  =COS(ZPSI5(JL,JK))**2
              ZSS5  =1.0-ZCS5 

              ZBET = ZBET + ZDVDT (JL)*ZDVDT55(JL,JK)/(1.+ZBET55(JL,
     &         JK))**2
              ZDVDT(JL) = ZDVDT(JL)*(ZBET55(JL,JK)/(1.+ZBET55(JL,JK)))
              ZBET = ZBET + ZDUDT (JL)*ZDUDT55(JL,JK)/(1.+ZBET55(JL,
     &         JK))**2
              ZDUDT(JL)=ZDUDT(JL)*(ZBET55(JL,JK)/(1.+ZBET55(JL,JK)))
              PVM1 (JL,JK) = PVM1 (JL,JK) - ZDVDT (JL)/ZTMST
              ZDVDT (JL) = 0.
              PUM1 (JL,JK) = PUM1 (JL,JK) - ZDUDT (JL)/ZTMST
              ZDUDT (JL) = 0.
              ZS2 = ZS2 + ZCONB*ZBET*ZZDEP5(JL,JK)*ZZD155(JL,JK)*
     &         ZABSV55(JL,JK)
              ZZDEP (JL,JK) = ZZDEP (JL,JK) + 
     &         ZCONB*ZBET*ZZD155(JL,JK)*
     &         ZABSV55(JL,JK)*ZS255(JL,JK)
              ZZD1 = ZZD1 + ZCONB*ZBET*ZS255(JL,JK)*ZZDEP5(JL,JK)*
     &         ZABSV55(JL,JK)
              ZABSV = ZABSV + ZCONB*ZBET*ZS255(JL,JK)*ZZDEP5(JL,JK)*
     &         ZZD155(JL,JK)
              IF (ZS255(JL,JK).LE.0.) THEN
                ZS2=0.
              ENDIF
              ZRATIO = ZRATIO + ZS2/ZRATIO55(JL,JK)**2
              ZCS = ZCS + ZRATIO*ZSS5*(1.-PGAMMA(JL)**2)/
     &         (PGAMMA(JL)*ZCS5+ZSS5)**2
              ZSS = ZSS - ZRATIO*ZCS5*(1.-PGAMMA(JL)**2)/
     &         (PGAMMA(JL)*ZCS5+ZSS5)**2
              ZCS = ZCS + ZZD1*ZB
              ZSS = ZSS + ZZD1*ZC
              PUM1(JL,JK) = PUM1(JL,JK) + 0.5*ZABSV*PUM15(JL,JK)/
     &         SQRT(PUM15(JL,JK)**2+PVM15(JL,JK)**2)
              PVM1(JL,JK) = PVM1(JL,JK) + 0.5*ZABSV*PVM15(JL,JK)/
     &         SQRT(PUM15(JL,JK)**2+PVM15(JL,JK)**2)
              ZCS = ZCS - ZSS
              ZPSI(JL,JK) = ZPSI(JL,JK) -2.*ZCS*
     &         SIN(ZPSI5(JL,JK))*COS(ZPSI5(JL,JK))   
            ENDIF  
            ZS1 = ZS1 + ZDVDT (JL)*
     &       (ZVLOW5(JL)*ZD15(JL)+ZULOW5(JL)*ZD25(JL)) 
            ZD1 (JL) = ZD1 (JL) + ZDVDT (JL)*ZVLOW5(JL)*ZS155(JL,JK)
            ZVLOW (JL) = ZVLOW (JL) + ZDVDT (JL)*ZD15(JL)*ZS155(JL,JK)
            ZD2 (JL) = ZD2 (JL) + ZDVDT (JL)*ZULOW5(JL)*ZS155(JL,JK)
            ZULOW (JL) = ZULOW (JL) + ZDVDT (JL)*ZD25(JL)*ZS155(JL,JK)
            ZDVDT (JL) = 0.
            ZS1 = ZS1 + ZDUDT (JL)*
     &       (ZULOW5(JL)*ZD15(JL)-ZVLOW5(JL)*ZD25(JL)) 
            ZD1 (JL) = ZD1 (JL) + ZDUDT (JL)*ZULOW5(JL)*ZS155(JL,JK)
            ZULOW (JL) = ZULOW (JL) + ZDUDT (JL)*ZD15(JL)*ZS155(JL,JK)
            ZD2 (JL) = ZD2 (JL) - ZDUDT (JL)*ZVLOW5(JL)*ZS155(JL,JK)
            ZVLOW (JL) = ZVLOW (JL) - ZDUDT (JL)*ZD25(JL)*ZS155(JL,JK)
            ZDUDT (JL) = 0.
            ZTEMP = ZTEMP + ZS1/ZDMOD5(JL)
            ZDMOD(JL) = ZDMOD(JL) - ZS1*ZTEMP55(JL,JK)/ZDMOD5(JL)**2
            ZTAU(JL,JK+1) = ZTAU(JL,JK+1) - RG*ZTEMP/
     &       (ZVPH5(JL,ILEVP1)*ZDELP5)
            ZTAU(JL,JK  ) = ZTAU(JL,JK  ) + RG*ZTEMP/
     &       (ZVPH5(JL,ILEVP1)*ZDELP5)
            ZDELP = ZDELP + RG*(ZTAU5(JL,JK+1)-ZTAU5(JL,JK))*ZTEMP/
     &       (ZVPH5(JL,ILEVP1)*ZDELP5**2)
            ZVPH(JL,ILEVP1) = ZVPH(JL,ILEVP1) + RG*ZTEMP*
     &       (ZTAU5(JL,JK+1)-ZTAU5(JL,JK))/
     &       (ZVPH5(JL,ILEVP1)**2*ZDELP5)
            PAPHM1 (JL,JK+1) = PAPHM1 (JL,JK+1) + ZDELP
            PAPHM1 (JL,JK  ) = PAPHM1 (JL,JK  ) - ZDELP
          ENDIF
        ENDDO

      ENDDO

      DO JL=KIDIA,KFDIA
        ZVIDIS (JL)=0.0
        ZDUDT  (JL)=0.0
        ZDVDT  (JL)=0.0
        ZDTDT  (JL)=0.0
      ENDDO

!*         4.      COMPUTE STRESS PROFILE.
!*                 ------- ------ --------


!*    The initialisation to zero of the stress profile 
!*    for the trajectory [ZTAU5] is not necessary 

      CALL GWPROFILAD
     &       ( KIDIA , KFDIA  , KLON   , KTDIA  , KLEV
     &       , LLGWD
     &       , IKCRITH, ICRIT , IKENVH, IKNU
     &       , IKNU2 , PAPHM15, ZRHO5  , ZSTAB5 , ZVPH5
     &       , ZRI5  , ZTAU5  , ZDMOD5 , PSIG   ,PHSTD
     &       , PAPHM1, ZRHO   , ZSTAB  , ZVPH
     &       , ZRI   , ZTAU   , ZDMOD )

!***********************************************************


!*         3.      COMPUTE THE SURFACE GRAVITY WAVE STRESS


      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          ZSTD=PHSTD(JL)
          ZEFF=MAX(0.,2.*ZSTD-ZBLOCK)
          ZCST=0.25*ZKDRAG*ZEFF**2*PSIG(JL)/ZSTD
          ZRHO(JL,KLEV+1) = ZRHO(JL,KLEV+1) + ZCST*ZTAU (JL,KLEV+1)*
     &     ZVPH5(JL,KLEV+1)*ZDMOD5(JL)*
     &     SQRT(ZSTAB5(JL,KLEV+1))
          ZVPH(JL,KLEV+1) = ZVPH(JL,KLEV+1) + ZCST*ZTAU (JL,KLEV+1)*
     &     ZRHO5(JL,KLEV+1)*ZDMOD5(JL)*
     &     SQRT(ZSTAB5(JL,KLEV+1))
          ZDMOD(JL) = ZDMOD(JL) + ZCST*ZTAU (JL,KLEV+1)*
     &     ZRHO5(JL,KLEV+1)*ZVPH5(JL,KLEV+1)*                  
     &     SQRT(ZSTAB5(JL,KLEV+1))
          ZSTAB(JL,KLEV+1) = ZSTAB(JL,KLEV+1) +ZCST*ZTAU (JL,KLEV+1)*
     &     ZRHO5(JL,KLEV+1)*ZVPH5(JL,KLEV+1)*
     &     ZDMOD5(JL)/(2.*SQRT(ZSTAB5(JL,KLEV+1)))
         
          ZTAU (JL,KLEV+1) = 0.
        ELSE
          ZTAU (JL,KLEV+1)=0.0
        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*         2.     PRECOMPUTE BASIC STATE VARIABLES.
!*                ---------- ----- ----- ----------




      CALL GWSETUPAD
     &     ( KIDIA , KFDIA   , KLON    , KTDIA , KLEV  , LLGWD 
     &     , IKCRITH , ICRIT  
     &     , IKENVH, IKNU    , IKNU2
     &     , PAPHM15, PAPM15 , PUM15   , PVM15 , PTM15 , PGEOM15, PHSTD
     &     , ZRHO5  , ZRI5   , ZSTAB5  , ZTAU5 , ZVPH5 , ZPSI5  , ZZDEP5
     &     , ZULOW5 , ZVLOW5 
     &     , PTHETA , PGAMMA , ZNU5    , ZD15  , ZD25  , ZDMOD5 
     &     , PAPHM1 , PAPM1  , PUM1    , PVM1  , PTM1  , PGEOM1
     &     , ZRHO   , ZRI    , ZSTAB   , ZTAU  , ZVPH  , ZPSI   , ZZDEP 
     &     , ZULOW  , ZVLOW 
     &     , ZD1    , ZD2    , ZDMOD  )


!     ------------------------------------------------------------------

!*         1.4   SAVING PROGNOSTIC VARIABLES
!                ---------------------------


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PVOL (JL,JK) = PVOL (JL,JK) + ZVEA (JL,JK)
          ZTEA (JL,JK) = 0.
          PVOM (JL,JK) = PVOM (JL,JK) + ZUEA (JL,JK)
          ZUEA (JL,JK) = 0.
          PTE  (JL,JK) = PTE  (JL,JK) + ZTEA (JL,JK)
          ZTEA (JL,JK) = 0.
        ENDDO
      ENDDO

!     Possible problem: dT/dt does not appear anymore in the GWD code,
!       but is accounted for in new CPTEND, CPUTQY

      RETURN
      END SUBROUTINE GWDRAGAD
