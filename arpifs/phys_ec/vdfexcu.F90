SUBROUTINE VDFEXCU(KIDIA  , KFDIA  , KLON   , KLEV   , PTMST  , PZ0MM  , &
                  &PHRLW  , PHRSW  , PUM1   , PVM1   , PTM1   , PQM1   , &
                  &PAPHM1 , PAPM1  , PGEOM1 , PGEOH  , PCPTGZ , &
                  &PKMFL  , PKHFL  , PKQFL  , PCFM   , PCFH   , &
                  &PZINV  , KHPBL  , PKH    , PZCLDBASE       , KPBLTYPE)
!     ------------------------------------------------------------------

!**   *VDFEXCU* - DETERMINES THE EXCHANGE COEFFICIENTS BETWEEN THE
!                 UPPER MODEL LEVELS WITH STABILITY AS A FUNCTION OF
!                 OBUKHOV-L

!     A.C.M. BELJAARS  26/03/90.  Original
!     A.C.M. BELJAARS  26/03/99   Tiling of the land surface.
!     J.HAGUE          13/01/2003 MASS Vector Functions
!     M. Ko"hler        3/12/2004 Moist Advection-Diffusion incl.
!                                 K,cloud and cloud top entrainment

!     PURPOSE
!     -------

!     DETERMINE EXCHANGE COEFFICIENTS BETWEEN THE UPPER MODEL LEVELS

!     INTERFACE
!     ---------

!     *VDFEXCU* IS CALLED BY *VDFMAIN*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLEV*         NUMBER OF LEVELS
!     *KLON*         NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!     *PTMST*        DOUBLE TIME STEP (SINGLE AT 1TH STEP)
!     *PUM1*         X-VELOCITY COMPONENT AT T-1
!     *PVM1*         Y-VELOCITY COMPONENT AT T-1
!     *PTM1*         TEMPERATURE AT T-1
!     *PQM1*         SPECIFIC HUMUDITY AT T-1
!     *PAPHM1*       PRESSURE AT HALF LEVELS AT T-1
!     *PAPM1*        PRESSURE AT FULL LEVELS AT T-1
!     *PGEOM1*       GEOPOTENTIAL AT T-1
!     *PCPTGZ*       DRY STATIC ENERGY
!     *PKMFL*        KINEMATIC MOMENTUM FLUX                [#]
!     *PKHFL*        KINEMATIC HEAT FLUX                    [#]
!     *PKQFL*        KINEMATIC MOISTURE FLUX                [#]
!     *PZINV*        INVERSION HEIGHT              	    [M]
!     *PKH*          TURB. DIFF. COEFF. FOR HEAT ABOVE SURF. LAY.  (M2/S)

!     OUTPUT PARAMETERS (REAL):

!     *PCFM*         PROP. TO EXCH. COEFF. FOR MOMENTUM (C-STAR IN DOC.)
!     *PCFH*         PROP. TO EXCH. COEFF. FOR HEAT     (C-STAR IN DOC.)
!                    (ONLY PCFM(*,1:KLEV-1) AND
!                          PCFH(*,1:KLEV-1) ARE COMPUTED)

!     REMARK: [#] UNUSED PARAMETERS IN TANGENT LINEAR AND ADJOINT VERSIONS
!     ------

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
USE YOETHF   , ONLY : RVTMP2
USE YOEVDF   , ONLY : RLAM     ,RKAP     ,RVDIFTS  ,REPDU2   ,REPUST      
USE YOEVDFS  , ONLY : JPRITBL  ,RITBL    ,ARITBL   ,RCHBA    ,&
                    & RCHBB    ,RCHBD    ,RCHB23A  ,RCHBBCD  ,RCHBCD   ,&
                    & RCHETA   ,RCHETB   ,RCDHALF  ,RCDHPI2  ,RIMAX    ,&
                    & DRITBL   ,DRI26  
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPCC    ,RLPMIXL  ,RLPBETA
USE YOMJFH   , ONLY : N_VMASS

IMPLICIT NONE


!*         0.1    GLOBAL VARIABLES

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTMST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ0MM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHRLW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHRSW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON,0:KLEV) 
REAL(KIND=JPRB)                  :: PAPM1(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCPTGZ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKMFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKHFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKQFL(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCFM(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCFH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZINV(KLON) 
INTEGER(KIND=JPIM)               :: KHPBL(KLON) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PKH(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZCLDBASE(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPBLTYPE(KLON) 

!*         0.2    LOCAL VARIABLES

REAL(KIND=JPRB) ::    ZRI(KLON),ZMGEOM(KLON),ZUST(KLON),&
                    & ZDTV(KLON),ZKHVFL(KLON),ZL(KLON),ZPHIM(KLON),&
                    & ZPHIH(KLON)  
REAL(KIND=JPRB) ::    ZDU2(KLON+N_VMASS)

INTEGER(KIND=JPIM) :: IRIB, JK, JL, JLEN
REAL(KIND=JPRB) ::    ZENTRSFC, ZENTRRAD, &
                    & Z2GEOMF, ZA, ZALH2, ZALM2, ZB, ZCB, &
                    & ZCD, ZCFNC, ZCFNC1, &
                    & ZCONS13, ZCONS1, ZRG, &
                    & ZDH, ZDL, ZDRORO, ZEPS, ZETA, ZHLM2, &
                    & ZLIM, ZLIM2, ZPHIKH, ZPHIKM, ZSCF, &
                    & ZX2, ZZ, ZZI, ZZI2, ZWTVENTR, ZKH, ZCFHNEW, &
                    & ZCLDDEPTH, ZML, ZBASE, ZVSC, ZKCLD, ZDRADFLX(KLON)  

REAL(KIND=JPRB) ::    ZTMP1(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) ::    ZTMP2(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) ::    ZTMP3(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) ::    ZTMP4(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) ::    ZTMP5(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) ::    ZHOOK_HANDLE

#include "fcvdfs.h"


!     ------------------------------------------------------------------

!*         1.     INITIALIZE CONSTANTS
!                 --------------------

IF (LHOOK) CALL DR_HOOK('VDFEXCU',0,ZHOOK_HANDLE)

ZENTRSFC  = 0.2_JPRB       ! factor for surface based top entrainment 
ZENTRRAD  = 0.2_JPRB       ! factor for radiative based top entrainment 
ZCD       = 1.0_JPRB
ZCB       = 5.0_JPRB
ZEPS      = 1.E-10_JPRB

! optimization
ZRG       = 1.0_JPRB/RG
ZCONS13   = 1.0_JPRB/3._JPRB
ZCONS1    = 0.5_JPRB*RKAP*ZRG/RLAM
ZHLM2     = 1.0_JPRB / ((2.0_JPRB*RG*RLPMIXL)**2)

IF(N_VMASS > 0) THEN
  JLEN=KFDIA-KIDIA+N_VMASS-MOD(KFDIA-KIDIA,N_VMASS)
ENDIF


!*************************************************************************
IF (.NOT.LPHYLIN) THEN
!*************************************************************************


!     ------------------------------------------------------------------

!*         2.     PREPARE SCALING COEFFICIENTS FOR MIXED LAYER
!                 --------------------------------------------

  DO JL=KIDIA,KFDIA
    ZUST  (JL)=MAX(SQRT(PKMFL(JL)),REPUST)
    ZKHVFL(JL)=PKHFL(JL)+RETV*PTM1(JL,KLEV)*PKQFL(JL)
    IF (ZKHVFL(JL)  <  0.0_JPRB) THEN
      ZL(JL)  = ZUST (JL)**3*PTM1(JL,KLEV)/(RKAP*RG*(ZKHVFL(JL)-ZEPS))
    ENDIF
  ENDDO

!          Calculate PBL cloud top radiative flux jump [Km/s] (cooling)
!          for top-driven K and entrainment velocity formulations.

  ZDRADFLX(:) = 0.0_JPRB
  DO JK=KLEV-1,1,-1
    DO JL=KIDIA,KFDIA
      IF ( KPBLTYPE(JL) == 2 ) THEN
        IF ( PGEOH(JL,JK)*ZRG <= PZINV(JL) .AND. PZINV(JL) < PGEOH(JL,JK-1)*ZRG ) THEN
!         ZDRADFLX(JL) = -  PHRLW(JL,JK+1)                 * (PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZRG
          ZDRADFLX(JL) = - (PHRLW(JL,JK+1)+PHRSW(JL,JK+1)) * (PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZRG
!         ... add solar heating 2nd cld level
          IF ( PZCLDBASE(JL)*ZRG < PGEOH(JL,JK+1) .AND. JK < KLEV-1 ) THEN 
            ZDRADFLX(JL) = ZDRADFLX(JL) - PHRSW(JL,JK+2)   * (PGEOH(JL,JK+1)-PGEOH(JL,JK+2))*ZRG
          ENDIF
          ZDRADFLX(JL) = MAX( ZDRADFLX(JL), 0.0_JPRB )    !safety against rad. heating cases
        ENDIF
      ENDIF
    ENDDO
  ENDDO


!     ------------------------------------------------------------------

!*         3.     VERTICAL LOOP - non-linear physics
!                 ----------------------------------

  IF(N_VMASS > 0) THEN
    IF(KFDIA-KIDIA+1 /= JLEN) THEN
      ZTMP1(KFDIA-KIDIA+2:JLEN)=1.0_JPRB 
      ZTMP2(KFDIA-KIDIA+2:JLEN)=1.0_JPRB 
      ZTMP3(KFDIA-KIDIA+2:JLEN)=1.0_JPRB 
      ZDU2(KFDIA+1:KIDIA+JLEN-1)=1.0_JPRB 
    ENDIF
  ENDIF

!***
  DO JK=KLEV-1,1,-1
!***

    DO JL=KIDIA,KFDIA
      PCFM(JL,JK)=0.0_JPRB
      PCFH(JL,JK)=0.0_JPRB
      PKH(JL,JK) =0.0_JPRB
    ENDDO

    IF(N_VMASS <= 0) THEN   ! efficiency of exponentials

!          COMPUTE RI-NUMBER

      DO JL=KIDIA,KFDIA
        ZDU2(JL)=MAX(REPDU2,(PUM1(JL,JK)-PUM1(JL,JK+1))**2&
                         & +(PVM1(JL,JK)-PVM1(JL,JK+1))**2)  
        ZDRORO= 2.0_JPRB * (PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))&
         & / ( PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)&
         &   - PGEOM1(JL,JK)-PGEOM1(JL,JK+1))&
         & - (RVTMP2-RETV)*(PQM1(JL,JK)-PQM1(JL,JK+1))
        ZDTV(JL)=( (PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))&
         & - (RVTMP2-RETV)*0.5_JPRB * (PQM1(JL,JK)-PQM1(JL,JK+1))&
         & * (PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)) ) * (1.0_JPRB/RCPD)  
        ZMGEOM(JL)=PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
        ZRI(JL)=ZMGEOM(JL)*ZDRORO/ZDU2(JL)
      ENDDO

    ELSE

      DO JL=KIDIA,KFDIA
        ZDU2(JL)=MAX(REPDU2,(PUM1(JL,JK)-PUM1(JL,JK+1))**2&
                         & +(PVM1(JL,JK)-PVM1(JL,JK+1))**2)
        ZTMP2(JL-KIDIA+1)= PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)&
                        & -PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
        ZDTV(JL)=( (PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))&
         & -(RVTMP2-RETV)*0.5_JPRB* (PQM1(JL,JK)-PQM1(JL,JK+1))&
         & *(PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)) ) * (1.0_JPRB/RCPD)
        ZMGEOM(JL)=PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
      ENDDO

      CALL VREC(ZTMP4,ZDU2(KIDIA),JLEN)
      CALL VREC(ZTMP5,ZTMP2,JLEN)

      DO JL=KIDIA,KFDIA
        ZDRORO= 2.0_JPRB * (PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))&
         & *ZTMP5(JL-KIDIA+1)&
         & - (RVTMP2-RETV)*(PQM1(JL,JK)-PQM1(JL,JK+1))  
        ZRI(JL)=ZMGEOM(JL)*ZDRORO*ZTMP4(JL-KIDIA+1)
      ENDDO

    ENDIF

    DO JL=KIDIA,KFDIA

!          COMPUTE STABILITY FUNCTIONS

      IF (ZRI(JL)  >  0.0_JPRB) THEN

!        INTERPLOLATE ETA WITH SPLINES FOR POSITIVE RICHARDSON
!        NUMBERS

        IRIB=INT(ZRI(JL)*(1.0_JPRB/DRITBL))+1
        IF (IRIB  >=  JPRITBL) THEN
!           LINEAR EXTENSION OF LOOK-UP TABLE
          ZETA = RITBL(JPRITBL)*(ZRI(JL)*(1.0_JPRB/RIMAX))
        ELSE
          ZX2  = IRIB*DRITBL
          ZA   = (ZX2-ZRI(JL))*(1.0_JPRB/DRITBL)
          ZB   = 1.0_JPRB-ZA
          ZETA = ZA*RITBL(IRIB) + ZB*RITBL(IRIB+1)&
           & +( (ZA**3-ZA)*ARITBL(IRIB)&
           & +(  ZB**3-ZB)*ARITBL(IRIB+1) )*DRI26  
        ENDIF

!        STABLE PHI-FUNCTIONS

        ZPHIM(JL) = PHIMS(ZETA)
        ZPHIH(JL) = PHIHS(ZETA)
      ELSE

!        UNSTABLE SITUATIONS

        ZETA  = ZRI(JL)
        ZPHIM(JL) = PHIMU(ZETA)
        ZPHIH(JL) = PHIHU(ZETA)
      ENDIF
    ENDDO

!   IF(N_VMASS <= 0) THEN ! Vector MASS taken out because completely changed code

    DO JL=KIDIA,KFDIA

!          COMMON FACTORS FOR STABLE AND UNSTABLE

      Z2GEOMF=PGEOM1(JL,JK)+PGEOM1(JL,JK+1)+2.0_JPRB*RG*PZ0MM(JL)
      ZLIM=RLPBETA + (1.0_JPRB-RLPBETA)/(1.0_JPRB+Z2GEOMF*Z2GEOMF*ZHLM2)
      ZLIM2=ZLIM*ZLIM
      ZALM2=ZLIM2*(0.5_JPRB*RKAP*ZRG*Z2GEOMF/(1.0_JPRB+ZCONS1*Z2GEOMF))**2
      ZALH2=ZALM2
      ZCFNC1=RVDIFTS*PTMST*RG**2 * PAPHM1(JL,JK)&
       & /( 0.5_JPRB*RD * ZMGEOM(JL)&
       & *( PTM1(JL,JK  )*(1.0_JPRB+RETV*PQM1(JL,JK  ))&
       & +  PTM1(JL,JK+1)*(1.0_JPRB+RETV*PQM1(JL,JK+1))))  
      ZCFNC=RG*ZCFNC1*SQRT(ZDU2(JL))/ZMGEOM(JL)

!          DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!          THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

      IF (ZRI(JL)  >  0.0_JPRB) THEN
        ZSCF=SQRT(1.0_JPRB+ZCD*ZRI(JL))
        PCFM(JL,JK)=ZCFNC*ZALM2/(1.0_JPRB+2.0_JPRB*ZCB*ZRI(JL)/ZSCF)
        PCFH(JL,JK)=ZCFNC*ZALH2/(1.0_JPRB+2.0_JPRB*ZCB*ZRI(JL)*ZSCF)
      ELSE
        PCFM(JL,JK)=ZCFNC*ZALM2/(ZPHIM(JL)**2)
        PCFH(JL,JK)=ZCFNC*ZALM2/(ZPHIM(JL)*ZPHIH(JL))
      ENDIF

!          ADD MIXED LAYER PARAMETRIZATION (SURF. AND OUTER LAYER)

!     IF (PGEOH(JL,JK)*ZRG < PZINV(JL) ) THEN     ! up to entrainment level
      IF (PGEOH(JL,JK-1)*ZRG <= PZINV(JL) ) THEN  ! up to level below entr. level

        ZZ     = PGEOH(JL,JK)*ZRG
        ZDH    = ZZ/PZINV(JL)
        ZDL    = ZZ/ZL(JL)
        ZETA   = ZZ/ZL(JL)
        ZPHIKH = (1-39._JPRB*ZDL)**(-ZCONS13)
        ZPHIKM = (1-15._JPRB*ZDL)**(-ZCONS13)

!          K,surface

        PCFH(JL,JK)  = ZCFNC1 * RKAP / ZPHIKH * ZUST(JL) * ZZ * (1.0_JPRB-ZDH)**2
        PCFM(JL,JK)  = ZCFNC1 * RKAP / ZPHIKM * ZUST(JL) * ZZ * (1.0_JPRB-ZDH)**2

!          add cloud-top driven K (Lock et al. 2000, MWR p3187f, equ. 5)
!          (using simplified radiative velocity scale as in Lock, 1998, equ. 12
!          and ignore buoyancy reversal velocity scale)

!          apply K-cloud up to 0.2*dz,cloud below cloud base
!       ZCLDDEPTH = PZINV(JL) - PZCLDBASE(JL)           ! cloud depth
!       ZML   = MIN( ZCLDDEPTH * 1.2_JPRB , PZINV(JL) ) ! mixing depth
!       ZBASE = PZINV(JL) - ZML                         ! mixing base

!          apply K-cloud throughout full PBL (only for stratocumulus)
        ZML   = PZINV(JL)                               ! mixing depth
        ZBASE = 0.0_JPRB                                ! mixing base

        IF ( KPBLTYPE(JL) == 2  .AND.  ZZ >= ZBASE  .AND.  ZZ <= PZINV(JL) ) THEN  
          ZVSC  = ( RG / PTM1(JL,JK) * ZML * ZDRADFLX(JL) ) ** ZCONS13 
          ZKCLD = 0.85_JPRB * RKAP * ZVSC &
              & * (ZZ-ZBASE) ** 2 / ZML &
              & * ( 1 - (ZZ-ZBASE) / ZML ) ** 0.5_JPRB  
          PCFH(JL,JK)  = PCFH(JL,JK) + ZCFNC1 * ZKCLD
          PCFM(JL,JK)  = PCFM(JL,JK) + ZCFNC1 * ZKCLD * 0.75_JPRB

        ENDIF

      ENDIF

!          ADD ENTRAINMENT
!          entrainment velocity * T,v jump due to lw-radiative cooling & sfc flux
!          (Lock & MacVean, 1999, equ. 11)

      IF ( PGEOH(JL,JK)*ZRG <= PZINV(JL)  .AND.  PZINV(JL) < PGEOH(JL,JK-1)*ZRG ) THEN
        IF ( KPBLTYPE(JL) == 3 ) THEN                     !no entrainment below cumulus
          ZWTVENTR = 0.0_JPRB
        ELSE
          ZWTVENTR = - ZENTRSFC * ZKHVFL(JL)              !sfc flux (little impact)
          IF ( KPBLTYPE(JL) == 2 ) THEN
            ZWTVENTR = ZWTVENTR + ZENTRRAD * ZDRADFLX(JL) !radiation flux jump
          ENDIF
        ENDIF
        ZWTVENTR = MAX(0.0_JPRB,ZWTVENTR)

        ZKH     = ZWTVENTR * ZMGEOM(JL) / ( RG * ZDTV(JL) )
        ZKH     = MAX(0.0_JPRB,ZKH)
        ZCFHNEW = ZCFNC1 * ZKH

        PCFH(JL,JK)  = MAX(PCFH(JL,JK),ZCFHNEW)           !protection against K=0
        PCFM(JL,JK)  = MAX(PCFM(JL,JK),ZCFHNEW * 0.75_JPRB)

      ENDIF

!          DIFFUSION COEFFICIENT FOR HEAT FOR POSTPROCESSING ONLY IN (M2/S)

      PKH(JL,JK) = PCFH(JL,JK) / ZCFNC1

    ENDDO

!***
  ENDDO
!***


!*************************************************************************
ELSE
!*************************************************************************


!     ------------------------------------------------------------------

!*         4.     VERTICAL LOOP - linear physics
!                 ------------------------------

!***
  DO JK=KLEV-1,1,-1
!***

    DO JL=KIDIA,KFDIA
      PCFM(JL,JK)=0.0_JPRB
      PCFH(JL,JK)=0.0_JPRB
      PKH(JL,JK) =0.0_JPRB
    ENDDO

!          COMPUTE RI-NUMBER

    DO JL=KIDIA,KFDIA
      ZDU2(JL)=MAX(REPDU2,(PUM1(JL,JK)-PUM1(JL,JK+1))**2+(PVM1(JL,&
       & JK)&
       & -PVM1(JL,JK+1))**2)  
      ZDRORO= 2.0_JPRB * (PCPTGZ(JL,JK)-PCPTGZ(JL,JK+1))&
       & / (PCPTGZ(JL,JK)+PCPTGZ(JL,JK+1)&
       &   -PGEOM1(JL,JK)-PGEOM1(JL,JK+1))&
       & -(RVTMP2-RETV)*(PQM1(JL,JK)  -PQM1(JL,JK+1))  
      ZMGEOM(JL)=PGEOM1(JL,JK)-PGEOM1(JL,JK+1)
      ZRI(JL)=ZMGEOM(JL)*ZDRORO/ZDU2(JL)
    ENDDO

    DO JL=KIDIA,KFDIA

!          COMMON FACTORS FOR STABLE AND UNSTABLE

      Z2GEOMF=PGEOM1(JL,JK)+PGEOM1(JL,JK+1)+2.0_JPRB*RG*PZ0MM(JL)
      ZLIM=RLPBETA + (1.0_JPRB-RLPBETA)/(1.0_JPRB+Z2GEOMF*Z2GEOMF*ZHLM2)
      ZLIM2=ZLIM*ZLIM
      ZALM2=ZLIM2*(0.5_JPRB*RKAP*ZRG*Z2GEOMF/(1.0_JPRB+ZCONS1*Z2GEOMF))**2
      ZALH2=ZALM2
      ZCFNC1=RVDIFTS*PTMST*RG**2 * PAPHM1(JL,JK)&
       & /( 0.5_JPRB*RD * ZMGEOM(JL)&
       & *( PTM1(JL,JK  )*(1.0_JPRB+RETV*PQM1(JL,JK  ))&
       & +  PTM1(JL,JK+1)*(1.0_JPRB+RETV*PQM1(JL,JK+1)))) 
      ZCFNC=RG*ZCFNC1*SQRT(ZDU2(JL))/ZMGEOM(JL)

!          DIMENSIONLESS COEFFICIENTS MULTIPLIED BY PRESSURE
!          THICKNESSES FOR MOMENTUM AND HEAT EXCHANGE.

      IF (ZRI(JL)  >=  0.0_JPRB) THEN
        ZSCF=SQRT(1.0_JPRB+ZCD*ZRI(JL))
        PCFM(JL,JK)=ZCFNC*ZALM2/(1.0_JPRB+2.0_JPRB*ZCB*ZRI(JL)/ZSCF)
        PCFH(JL,JK)=ZCFNC*ZALH2/(1.0_JPRB+3.0_JPRB*ZCB*ZRI(JL)*ZSCF)
      ELSE
        ZZI=2.0_JPRB*RG/Z2GEOMF
        ZZI2=ZZI*ZZI
        PCFM(JL,JK)=ZCFNC*ZALM2*&
         & (1.0_JPRB-2.0_JPRB*ZCB*ZRI(JL)/&
         & (1.0_JPRB+3.0_JPRB*ZCB*RLPCC/SQRT(27._JPRB)*ZALM2*ZZI2*SQRT(ABS(ZRI(JL)))))  
        PCFH(JL,JK)=ZCFNC*ZALH2*&
         & (1.0_JPRB-3.0_JPRB*ZCB*ZRI(JL)/&
         & (1.0_JPRB+3.0_JPRB*ZCB*RLPCC/SQRT(27._JPRB)*ZALH2*ZZI2*SQRT(ABS(ZRI(JL)))))  
      ENDIF

    ENDDO

!***
  ENDDO
!***


!*************************************************************************
ENDIF
!*************************************************************************


IF (LHOOK) CALL DR_HOOK('VDFEXCU',1,ZHOOK_HANDLE)
END SUBROUTINE VDFEXCU
