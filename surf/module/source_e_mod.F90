MODULE SOURCE_E_MOD

CONTAINS
SUBROUTINE SOURCE_E(IJS,IJL,Z,T,ALPHA,Z0,USTAR,&	
 &                  WSTAR,XKS,DUDZ,SDS,DTDZ,FST,STOT,DSDE,D_M,&
 &                  D_H,D_E,Q)
!
!***  DETERMINES TKE SOURCE FUNCTION AND DIFFUSION COEFFICIENTS
!
!
!
!
!     TREATMENT OF BUOYANCY EFFECT BY FOLLOWING A
!     FORMULATION  FROM NOH AND KIM (1999) AND SUKORIANSKY ET AL (2005). 
!     THIS IS BASED ON THE TURBULENT RICHARDSON NUMBER RIT=N^2/Q^2, 
!     WITH N THE BRUNT-VAISALA FREQUENCY AND Q THE TURBULENT VELOCITY
!
!
!     AUTHOR: PETER A.E.M. JANSSEN, FEBRUARY 2010
!     ------
!
!
!     PURPOSE.
!     --------
!
!         THE TURBULENT KINETIC ENERGY EQUATION IS SOLVED WITH AN IMPLICIT
!         INTEGRATION IN TIME IN SUB OC_MLM. HERE THE SOURCE FUNCTION 
!         IS DETERMINED, WHERE THE BALANCE INVOLVES TURBULENT DISSIPATION, 
!         SHEAR PRODUCTION, BUOYANCY, LANGMUIR TURBULENT PRODUCTION AND 
!         WAVE BREAKING.   
!
!**   INTERFACE.
!     ----------
!
!         CALL SOURCE_E(IJS,IJL,Z,T,ALPHA,Z0,USTAR,
!    V                  WSTAR,XKS,DUDZ,SDS,DTDZ,FST,STOT,DSDE,D_M,
!    V                  D_H,D_E,Q)
!         
!         INPUT:
!         -----
!
!         *IJS*      REAL          FIRST INDEX
!         *IJL*      REAL          LAST INDEX
!         *Z*        REAL          DEPTH
!         *T*        REAL          TEMPERATURE AT DEPTH Z
!         *ALPHA*    REAL          DIMENSIONLESS ENERGY FLUX DUE TO OCEAN 
!                                  WAVE DISSIPATION
!         *Z0*       REAL          ROUGHNESS LENGTH
!         *USTAR*    REAL          AIR FRICTION VELOCITY
!         *WSTAR*    REAL          WATER FRICTION VELOCITY
!         *XKS*      REAL          PEAK WAVE NUMBER
!         *DUDZ*     REAL          GRADIENT IN CURRENT
!         *SDS*      REAL          DUDZ . U_STOKES  
!         *DTDZ*     REAL          GRADIENT IN TEMPERATURE
!         
!         OUTPUT:
!         ------
!
!         *FST*      REAL          STOKES-DEPTH PROFILE  
!         *STOT*     REAL          TOTAL SOURCE FUNCTION
!         *DSDE*     REAL          DERIVATIVE OF SOURCE FUNCTION
!         *D_M*      REAL          MOMENTUM DIFFUSION COEFFICIENT
!         *D_H*      REAL          HEAT DIFFUSION COEFFICIENT
!         *D_E*      REAL          TKE DIFFUSION COEFFICIENT
!         *Q*        REAL          VALUE OF TURBULENT VELOCITY
!
!     METHOD.
!     -------
!
!
!     EXTERNALS.
!     ----------
!
!         NO EXTERNALS.
!
!     REFERENCE.
!     ----------
!      
!         OCEAN WAVE EFFECTS ON THE DAILY CYCLE IN SST  BY P.A.E.M. 
!         JANSSEN, 12 OCTOBER 2010.
!
!
!     HEALTH WARNING
!     --------------
!
!         CODE IS WRITTEN ASSUMING DEPTH Z IS POSITIVE (Z => -Z)		
!
!----------------------------------------------------------------------
!
!
USE PARKIND1 ,ONLY : JPIM     ,JPRB

USE YOS_MLM  ,ONLY: G,PI,ZPI,SQ,SM,B,XKAPPA,RHO,CP,ZS,ZR1,&
 &ZR2,ZR3,R1,R2,R3,DML,R,F

IMPLICIT NONE

INTEGER(KIND=JPIM) IJS,IJL,IJ,NOBS

REAL(KIND=JPRB), DIMENSION(IJS:IJL) :: T,ALPHA,Z0,USTAR,WSTAR,XKS,&
 & DUDZ,SDS,DTDZ,FST,STOT,DSDE,D_M,D_H,D_E,Q,XL_OBU,SPR,SBR,SLA,&
 & SBUOY,SDISS

REAL(KIND=JPRB) EPS,XNUW,A_M,A_H,B_M,B_H,A_U,TAU_L,WSTAR2,WSTAR3,ALPHA_W,&
 & XN2,XS,XL,RIG,XNSTAR2,DUSDZ,ZN,FB,DFBDZ,RI,XL_M,XL_H,&
 & XLM,XLH,BUOY,AA,BB,CC,ZFAC,Z,PR_1,ZERO,ONE,TWO,THREE,TEN 
!
!***  1. DETERMINE PARAMETERS.
!     -----------------------
!

ZERO   = 0._JPRB
ONE    = 1._JPRB
TWO    = 2._JPRB
THREE  = 3._JPRB
TEN    = 10._JPRB

EPS  = 0.00001_JPRB
XNUW = 0.8_JPRB*10.**(-6)
A_M  = 100._JPRB
A_H  = 80._JPRB 
B_M  = 0.20_JPRB
B_H  = 0.0_JPRB
A_U  = 20._JPRB
PR_1 = 1.2_JPRB
TAU_L = 300._JPRB

DO IJ=IJS,IJL

  WSTAR2 = WSTAR(IJ)**2
  WSTAR3 = WSTAR(IJ)**3

  ALPHA_W = (T(IJ)-273._JPRB)*TEN**(-5) 
  XN2     = -G*ALPHA_W*DTDZ(IJ)
  XS      = MAX(ABS(DUDZ(IJ)),EPS)
!
!***  2. DETERMINE SOURCES.
!     --------------------
! 
  IF (XN2.GE.ZERO) THEN
     XL = XKAPPA*MIN(TAU_L*WSTAR(IJ),(Z+EPS))
  ELSE
     XL = XKAPPA*(Z+EPS)
  ENDIF
           
  FST(IJ) = EXP(-TWO*XKS(IJ)*Z)
  DUSDZ   = -TWO*XKS(IJ)*FST(IJ)

  ZN    = Z/Z0(IJ)
  FB    = EXP(-ZN)
  DFBDZ = -ONE/Z0(IJ)*FB
!
!*    2.1 DETERMINE BUOYANCY PART OF MIXING (NOH & KIM + SUKORIANSKY).
!     ----------------------------------------------------------------
! 
  RI = XN2*XL**2/Q(IJ)**2
  IF (XN2.GE.0.) THEN
     XL_M = B_M+(ONE-B_M)/SQRT(ONE+A_M*RI)
     XL_H = PR_1*(B_H+(1.-B_H)/SQRT(ONE+A_H*RI))
  ELSE
     XL_M = ONE-A_U*RI/(1.-A_U*RI)
     XL_H = PR_1*XL_M
  ENDIF
!
!*    2.2 DETERMINE MIXING LENGTH FOR HEAT AND MOMENTUM.
!     -------------------------------------------------
! 
  XLM = XL*XL_M 
  XLH = XL*XL_H 
!
!
!***  2.3. DETERMINE DIFFUSION COEFFICIENTS.
!     -----------------------------------
!
  D_M(IJ)  = XLM*Q(IJ)*SM+XNUW
  D_H(IJ)  = XLH*Q(IJ)*SM+XNUW
  D_E(IJ)  = XLM*Q(IJ)*SQ+XNUW

  IF (XN2.NE.ZERO) THEN
     XL_OBU(IJ) = WSTAR3/(XKAPPA*D_H(IJ)*XN2)
  ELSE
     XL_OBU(IJ) = 1000._JPRB
  ENDIF
!
!*    2.4 DETERMINE LANGMUIR PRODUCTION AND D<PW>/DZ TERM DUE TO BREAKING.
!     -------------------------------------------------------------------
! 
  ZFAC    = SDS(IJ)*DUSDZ
  SLA(IJ) = D_M(IJ)*ZFAC
  CC      = XLM*ZFAC
  SBR(IJ) = -WSTAR3*ALPHA(IJ)*DFBDZ
             
!
!*    2.5 DETERMINE SHEAR PRODUCTION AND BUOYANCY TERM.
!     ------------------------------------------------
!
  BUOY = -XLH*XN2
  AA   = SM*(XLM*XS**2+BUOY)

  SPR(IJ)   = AA*Q(IJ)
  SDISS(IJ) = -Q(IJ)**3/(B*XLM)
!
!*    2.6 DETERMINE TOTAL SOURCE FUNCTION AND DERIVATIVE.
!     --------------------------------------------------
!
  STOT(IJ) = SPR(IJ)+SBR(IJ)+SLA(IJ)+SDISS(IJ)
  DSDE(IJ) = (AA+CC)/Q(IJ)-THREE*Q(IJ)/(B*XLM)

ENDDO

END SUBROUTINE SOURCE_E

END MODULE SOURCE_E_MOD
