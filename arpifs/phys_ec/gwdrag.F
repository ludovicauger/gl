#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE GWDRAG( KIDIA,KFDIA,KLON,KTDIA,KLEV 
     &                 , LDZERO
     &                 , PTSPHY, KSTEP, KSTART
     &                 , PAPHM1,PAPM1,PGEOM1,PTM1,PUM1
     &                 , PVM1, PHSTD  , PGAMMA, PTHETA, PSIG
! OUTPUTS
     &                 , PUSTRGW,PVSTRGW,PVDISGW,PVOL,PVOM,PTE
!  FLUX OUTPUTS
     &                 , PSTRDU,PSTRDV                              )


!**** *GWDRAG* - DOES THE GRAVITY WAVE PARAMETRIZATION.

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES U,V  AND T DUE TO  VERTICAL TRANSPORTS BY
!     SUBGRIDSCALE OROGRAPHICALLY EXCITED GRAVITY WAVES

!**   INTERFACE.
!     ----------
!          CALLED FROM *CALLPAR*.

!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!          U,V,T AND P AT T-1.

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===

!        *KIDIA*       START POINT
!        *KFDIA*       END POINT
!        *KTDIA*       START OF VERTICAL LOOP
!        *KLON*        NUMBER OF GRID POINTS PER PACKET
!        *KLEV*        NUMBER OF VERTICAL LEVELS
!        *KGL1*        ROW NUMBER FOR PRINTINGS  (UNSUED)
!        *LDZERO*      TRUE IF NO UPDATING OF TENDENCIES
!        *KSTEP*       CURRENT TIME STEP INDEX
!        *KSTART*      FIRST STEP OF THE MODEL
!        *PTSPHY*      TIME STEP OF THE PHYSICS
!        *PHSTD*       STANDARD DEVIATION OF THE SUBGRID SCALE OROGRAPHY
!        *PTHETA*      GEOGRAPHICAL ORIENTATION 
!                      OF THE SUBGRID SCALE OROGRAPHY
!        *PGAMMA*      ANISOTROPY OF THE SUBGRID SCALE OROGRAPHY
!        *PSIG*        MEAN SLOPE OF THE SUBGRID SCALE OROGRAPHY
!        *PAPHM1*      PRESSURE AT HALF LEVELS AT T-1
!        *PAPM1*       PRESSURE AT FULL LEVELS AT T-1
!        *PGEOM1*      GEOPOTENTIAL AT T-1
!        *PTM1*        TEMPERATURE AT T-1
!        *PUM1*        X-VELOCITY COMPONENT AT T-1
!        *PVM1*        Y-VELOCITY COMPONENT AT T-1

!     ==== OUTPUTS ===

!        *PUSTRGW*     SURFACE FLUX OF U-MOMENTUM
!        *PVSTRGW*     SURFACE FLUX OF V-MOMENTUM
!        *PVDISGW*     DISSIPATION OF KINETIC ENERGY 
!        *PVOM*        TENDENCY OF U-COMP. OF WIND 
!        *PVOL*        TENDENCY OF V-COMP. OF WIND
!        *PTE*         TEMPERATURE TENDENCY    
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


      REAL  PTE(KLON,KLEV),
     &      PVOL(KLON,KLEV),
     &      PVOM(KLON,KLEV)
      REAL  PUM1(KLON,KLEV),
     &      PVM1(KLON,KLEV),
     &      PTM1(KLON,KLEV),
     &      PUSTRGW(KLON),
     &      PVSTRGW(KLON),
     &      PVDISGW(KLON),
     &      PHSTD(KLON),
     &      PGAMMA(KLON),
     &      PTHETA(KLON),
     &      PSIG(KLON),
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
     &       ZNU(KLON),
     &       ZD1(KLON),
     &       ZD2(KLON),
     &       ZDMOD(KLON)

      REAL ZTEA(KLON,KLEV),ZUEA(KLON,KLEV),ZVEA(KLON,KLEV)

      REAL ZDUT(KLEV+1),ZDVT(KLEV+1),ZDTT(KLEV+1)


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


!     ------------------------------------------------------------------

!*         1.4   SAVING PROGNOSTIC VARIABLES
!                ---------------------------

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZTEA(JL,JK)=PTE(JL,JK)
          ZUEA(JL,JK)=PVOM(JL,JK)
          ZVEA(JL,JK)=PVOL(JL,JK)
        ENDDO
      ENDDO


!     ------------------------------------------------------------------

!*         2.     PRECOMPUTE BASIC STATE VARIABLES.
!*                ---------- ----- ----- ----------




      CALL GWSETUP
     &     ( KIDIA , KFDIA , KLON   , KTDIA, KLEV , LLGWD 
     &     , IKCRITH, ICRIT 
     &     , IKENVH,IKNU,IKNU2
     &     , PAPHM1, PAPM1 , PUM1   , PVM1 , PTM1 , PGEOM1, PHSTD
     &     , ZRHO  , ZRI   , ZSTAB  , ZTAU , ZVPH , ZPSI , ZZDEP
     &     , ZULOW , ZVLOW 
     &     , PTHETA , PGAMMA,ZNU  ,ZD1  , ZD2, ZDMOD )



!***********************************************************


!*         3.      COMPUTE THE SURFACE GRAVITY WAVE STRESS


      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          ZSTD=PHSTD(JL)
          ZEFF=MAX(0.,2.*ZSTD-ZBLOCK)
          ZTAU(JL,KLEV+1)=ZKDRAG*ZRHO(JL,KLEV+1)*PSIG(JL)*ZEFF**2
     &     /4./ZSTD*ZVPH(JL,KLEV+1)*ZDMOD(JL)*SQRT(ZSTAB(JL,KLEV+1))
        ELSE
          ZTAU(JL,KLEV+1)=0.0
        ENDIF

      ENDDO


!*         4.      COMPUTE STRESS PROFILE.
!*                 ------- ------ --------



      CALL GWPROFIL
     &       ( KIDIA ,  KFDIA , KLON  , KTDIA , KLEV
     &       , LLGWD
     &       , IKCRITH, ICRIT , IKENVH, IKNU
     &       , IKNU2  , PAPHM1, ZRHO  , ZSTAB , ZVPH
     &       , ZRI    , ZTAU  , ZDMOD , PSIG  , PHSTD)


!*         5.      COMPUTE TENDENCIES.
!*                 -------------------



      DO JL=KIDIA,KFDIA
        ZVIDIS(JL)=0.0
        ZDUDT(JL)=0.0
        ZDVDT(JL)=0.0
        ZDTDT(JL)=0.0
      ENDDO

      ILEVP1=KLEV+1

!     COMPUTES AND ADDS THE LOWLEVEL DRAG TENDENCIES TO THE GWD ONES 
!     LOWLEVEL CALCULATION IN PARTLY IMPLICIT FORM

      DO JK=1,KLEV



!OCL  VCT(CEX)
        DO JL=KIDIA,KFDIA
          IF(LLGWD(JL)) THEN
            ZDELP=PAPHM1(JL,JK+1)-PAPHM1(JL,JK)
            ZTEMP  =-RG*(ZTAU(JL,JK+1)-ZTAU(JL,JK))/(ZVPH(JL,ILEVP1)*
     &       ZDELP)
            ZDUDT(JL)=(ZULOW(JL)*ZD1(JL)-ZVLOW(JL)*ZD2(JL))*ZTEMP/
     &       ZDMOD(JL)
            ZDVDT(JL)=(ZVLOW(JL)*ZD1(JL)+ZULOW(JL)*ZD2(JL))*ZTEMP/
     &       ZDMOD(JL)

            IF(JK.GE.IKENVH(JL)) THEN
              ZB    =1.0-0.18*PGAMMA(JL)-0.04*PGAMMA(JL)**2
              ZC    =0.48*PGAMMA(JL)+0.3*PGAMMA(JL)**2
              ZCS   =COS(ZPSI(JL,JK))**2
              ZSS   =1.0-ZCS
              ZCONB =ZTMST*GKWAKE*PSIG(JL)/(2.*PHSTD(JL))
              ZABSV =0.5*SQRT(PUM1(JL,JK)**2+PVM1(JL,JK)**2)
              ZZD1  =ZB*ZCS+ZC*ZSS
              ZRATIO=(ZCS+PGAMMA(JL)*ZSS)/(PGAMMA(JL)*ZCS+ZSS)
              ZBET  =MAX(0.,2.-1./ZRATIO)*ZCONB*ZZDEP(JL,JK)*ZZD1*ZABSV
              ZDUDT(JL)=-PUM1(JL,JK)/ZTMST
              ZDVDT(JL)=-PVM1(JL,JK)/ZTMST
              ZDUDT(JL)=ZDUDT(JL)*(ZBET/(1.+ZBET))
              ZDVDT(JL)=ZDVDT(JL)*(ZBET/(1.+ZBET))
            ENDIF

            PVOM(JL,JK)=PVOM(JL,JK)+ZDUDT(JL)
            PVOL(JL,JK)=PVOL(JL,JK)+ZDVDT(JL)
            ZUST=PUM1(JL,JK)+ZTMST*ZDUDT(JL)
            ZVST=PVM1(JL,JK)+ZTMST*ZDVDT(JL)
            ZDIS=0.5*(PUM1(JL,JK)**2+PVM1(JL,JK)**2-ZUST**2-ZVST**2)
            ZDEDT(JL) =ZDIS/ZTMST
            ZVIDIS(JL)=ZVIDIS(JL)+ZDIS*ZDELP
            ZDTDT(JL) =ZDEDT(JL)/RCPD
            PTE(JL,JK)=PTE(JL,JK)+ZDTDT(JL)
          ENDIF
        ENDDO

      ENDDO
!**
!**     5.3     UPDATE STRESS COMPONENTS AND DISSIPATION
!**
      DO JL=KIDIA,KFDIA
        PUSTRGW(JL)=0.
        PVSTRGW(JL)=0.
        PVDISGW(JL)=0.
      ENDDO

      DO JL=KIDIA,KFDIA
        IF(LLGWD(JL)) THEN
          PVDISGW(JL)=ZCONS1*ZVIDIS(JL)
        ENDIF   
      ENDDO



!*******************************************************************


!     ------------------------------------------------------------------

!*         5.5    FLUX COMPUTATIONS
!                 --------- -------


      DO JL=KIDIA,KFDIA
        PSTRDU(JL,1)=0.
        PSTRDV(JL,1)=0.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGDPH=-RG  /(PAPHM1(JL,JK+1)-PAPHM1(JL,JK))
          PSTRDU(JL,JK+1)=(PVOM(JL,JK)-ZUEA(JL,JK))/ZGDPH + PSTRDU(JL,
     &     JK)
          PSTRDV(JL,JK+1)=(PVOL(JL,JK)-ZVEA(JL,JK))/ZGDPH + PSTRDV(JL,
     &     JK)
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PUSTRGW(JL)=PSTRDU(JL,KLEV+1)
        PVSTRGW(JL)=PSTRDV(JL,KLEV+1)
      ENDDO

      IF(LDZERO) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PTE(JL,JK) =ZTEA(JL,JK)
            PVOM(JL,JK)=ZUEA(JL,JK)
            PVOL(JL,JK)=ZVEA(JL,JK)
          ENDDO
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!     Possible problem: dT/dt does not appear anymore in the GWD code,
!       but is accounted for in new CPTEND, CPUTQY

      RETURN
      END SUBROUTINE GWDRAG
