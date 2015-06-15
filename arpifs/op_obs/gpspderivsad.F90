SUBROUTINE GPSPDERIVSAD(KLEV,   & ! no.of observations
                      & khoriz, & ! no. of horizontal layers  ODD
                      & kk, &
                      & pdsep, &
                      & ptheta_min, & 
                      & ptheta_max, & 
                      & ptheta_tan, & 
                      & prtan, &
                      & prtan_hat, &
                      & pamult, &
                      & prefrac, &
                      & prefrac_hat, &
                      & pradius, &
                      & pradius_hat,&
                      & py, &
                      & py_hat, &
                      & pdydh_hat)
                   
!**** *gpspderivsad* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2005/08/01
!     Based on a GRAS-SAF routine.   

!     PURPOSE
!     -------
!     It evaluates the derivs for the Runge-Kutta routines

!**   INTERFACE
!     ---------

!     CALL gpspderivstl(....)    

!     WHERE klev   =  number of vertical levels
!           khoriz =  number of horizontal locations
!           kk      = in the kkth box in the horizontal
!           pdsep  =  angular spacing
!           ptheta_min = minium theta 
!           ptheta_max = maximum theta 
!           ptheta_tan = theta at tangent point & 
!           prtan = radius of tangent point
!           pamult = 
!           prefrac = refractivity
!           prefrac_hat
!           pradius = radius value
!           pradius_hat
!           py = current location
!           py_hat
!           pdydh = derivs used in the RK calculation
!           pdydh_hat

!     gpspderivsad is called from gpscalc_alpharkad

!**   METHOD
!     ------
    
!     1) calculate the derivs. used in the Runge-Kutta 
    

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2005/08/01 : Original
!     -------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
                   
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEV           ! no. of refractivity levels
INTEGER(KIND=JPIM), INTENT(IN)  :: KHORIZ         ! no. of horizontal locations
INTEGER(KIND=JPIM), INTENT(IN)  :: KK 
REAL(KIND=JPRB),    INTENT(IN)  :: PDSEP           ! angular spacing of grid
REAL(KIND=JPRB),    INTENT(IN)  :: PTHETA_MIN
REAL(KIND=JPRB),    INTENT(IN)  :: PTHETA_MAX
REAL(KIND=JPRB),    INTENT(IN)  :: PTHETA_TAN
REAL(KIND=JPRB),    INTENT(IN)  :: PRTAN
REAL(KIND=JPRB),    INTENT(INOUT) :: PRTAN_HAT    
REAL(KIND=JPRB),    INTENT(IN)    :: PAMULT          !
REAL(KIND=JPRB),    INTENT(IN)    :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(INOUT) :: PREFRAC_HAT(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)    :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(INOUT) :: PRADIUS_HAT(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)    :: PY(4)   !  current location
REAL(KIND=JPRB),    INTENT(INOUT) :: PY_HAT(4)   !  current location
REAL(KIND=JPRB),    INTENT(INOUT) :: PDYDH_HAT(4)

! local

INTEGER(KIND=JPIM) :: IK,IKP1
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZHWT1_HAT,ZHWT2_HAT
REAL(KIND=JPRB) :: ZREF_UP,ZREF_LOW
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW
REAL(KIND=JPRB) :: ZREF_UP_HAT,ZREF_LOW_HAT
REAL(KIND=JPRB) :: ZRAD_UP_HAT,ZRAD_LOW_HAT

REAL(KIND=JPRB) :: ZKVAL,ZDNDR,ZDNDR2
REAL(KIND=JPRB) :: ZKVAL_HAT,ZDNDR_HAT,ZDNDR2_HAT
REAL(KIND=JPRB) :: ZDYDH(4)
REAL(KIND=JPRB) :: ZED,ZED_HAT,ZED_DUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSPDERIVSAD',0,ZHOOK_HANDLE)


! local adjoint variables

ZREF_UP_HAT = 0.0_JPRB
ZREF_LOW_HAT = 0.0_JPRB
ZRAD_UP_HAT = 0.0_JPRB
ZRAD_LOW_HAT = 0.0_JPRB
ZHWT1_HAT = 0.0_JPRB
ZHWT2_HAT = 0.0_JPRB
ZKVAL_HAT = 0.0_JPRB
ZDNDR_HAT = 0.0_JPRB
ZDNDR2_HAT = 0.0_JPRB
ZED_HAT = 0.0_JPRB

! the easy bits

IF (COS(PY(3)) < 1.0E-10_JPRB) THEN

   ZDYDH(1) = 1.0E-10_JPRB

ELSE

   ZDYDH(1) = COS(PY(3))

ENDIF 

ZDYDH(2) = PAMULT*SIN(PY(3))/(PY(1)+PRTAN)

IF ( PY(2) >= PTHETA_MIN .AND. PY(2) <= PTHETA_MAX) THEN

   IK = INT((PY(2) + PTHETA_TAN)/PDSEP)+1
   IK = MIN(MAX(1,IK),KHORIZ)
   IKP1 = MIN(KHORIZ,IK+1)        

! horizontal weighting factor               
               
   ZHWT1 = (REAL(IK)*PDSEP - (PY(2)+PTHETA_TAN))/PDSEP       
   ZHWT2 = 1.0_JPRB - ZHWT1
   
ELSEIF (PY(2) < PTHETA_MIN ) THEN

   IK = 1
   IKP1 = 2
   ZHWT1 = 1.0_JPRB
   ZHWT2 = 0.0_JPRB
   
ELSEIF  (PY(2) > PTHETA_MAX) THEN

   IK = KHORIZ -1 
   IKP1 = KHORIZ
   ZHWT1 = 0.0_JPRB
   ZHWT2 = 1.0_JPRB
   
ENDIF    

ZREF_UP  = ZHWT1*PREFRAC(KK+1,IK)+ZHWT2*PREFRAC(KK+1,IKP1)

ZREF_LOW = ZHWT1*PREFRAC(KK,IK) + ZHWT2*PREFRAC(KK,IKP1)

ZRAD_UP = ZHWT1*PRADIUS(KK+1,IK)+ZHWT2*PRADIUS(KK+1,IKP1)

ZRAD_LOW = ZHWT1*PRADIUS(KK,IK) + ZHWT2*PRADIUS(KK,IKP1)

! radial gradient of refractivity

ZKVAL = LOG(ZREF_LOW/ZREF_UP)/(ZRAD_UP-ZRAD_LOW)

ZED = MAX(0.0_JPRB,(PY(1)+PRTAN-ZRAD_LOW))
ZED_DUM = PY(1)+PRTAN-ZRAD_LOW

!!!zdndr = - 1.0E-6_JPRB*zkval*zref_low*EXP(-zkval*(py(1)+prtan-zrad_low))

ZDNDR = - 1.0E-6_JPRB*ZKVAL*ZREF_LOW*EXP(-ZKVAL*ZED)

ZDNDR2 = MAX(-1.5E-7_JPRB,ZDNDR)

ZDYDH(3) = -SIN(PY(3))*(1.0_JPRB/(PY(1)+PRTAN) + ZDNDR2)

ZDYDH(4) = - SIN(PY(3))*ZDNDR


PY_HAT(3) = PY_HAT(3) - COS(PY(3))*ZDNDR*PDYDH_HAT(4)
ZDNDR_HAT = ZDNDR_HAT - SIN(PY(3))*PDYDH_HAT(4)
PDYDH_HAT(4) = 0.0_JPRB


PY_HAT(3) = PY_HAT(3) - COS(PY(3))*(1.0_JPRB/(PY(1)+PRTAN) + ZDNDR2)*PDYDH_HAT(3)
ZDNDR2_HAT = ZDNDR2_HAT - SIN(PY(3))*PDYDH_HAT(3)
PY_HAT(1) = PY_HAT(1) + SIN(PY(3))/(PY(1)+PRTAN)**2*PDYDH_HAT(3)
PRTAN_HAT = PRTAN_HAT + SIN(PY(3))/(PY(1)+PRTAN)**2*PDYDH_HAT(3)
PDYDH_HAT(3) = 0.0_JPRB

IF (ZDNDR > -1.5E-7_JPRB) THEN

   ZDNDR_HAT = ZDNDR_HAT + ZDNDR2_HAT
   ZDNDR2_HAT = 0.0_JPRB

ELSE

   ZDNDR2_HAT = 0.0_JPRB

ENDIF


ZKVAL_HAT = ZKVAL_HAT + ZDNDR*(1.0_JPRB/ZKVAL - ZED)*ZDNDR_HAT
ZREF_LOW_HAT = ZREF_LOW_HAT + ZDNDR/ZREF_LOW*ZDNDR_HAT
ZED_HAT = ZED_HAT - ZDNDR*ZKVAL*ZDNDR_HAT 
ZDNDR_HAT = 0.0_JPRB

IF (ZED_DUM < 0.0_JPRB) THEN

   ZED_HAT = 0.0_JPRB
   
ELSE

   PY_HAT(1) = PY_HAT(1) + ZED_HAT
   PRTAN_HAT = PRTAN_HAT + ZED_HAT
   ZRAD_LOW_HAT = ZRAD_LOW_HAT - ZED_HAT
   ZED_HAT = 0.0_JPRB    

ENDIF


ZREF_LOW_HAT = ZREF_LOW_HAT + ZKVAL_HAT/(ZREF_LOW*(ZRAD_UP-ZRAD_LOW))
ZREF_UP_HAT = ZREF_UP_HAT - ZKVAL_HAT/(ZREF_UP*(ZRAD_UP-ZRAD_LOW))
ZRAD_LOW_HAT = ZRAD_LOW_HAT + ZKVAL/(ZRAD_UP-ZRAD_LOW)*ZKVAL_HAT
ZRAD_UP_HAT = ZRAD_UP_HAT - ZKVAL/(ZRAD_UP-ZRAD_LOW)*ZKVAL_HAT
ZKVAL_HAT = 0.0_JPRB

PRADIUS_HAT(KK,IK) = PRADIUS_HAT(KK,IK) + ZHWT1*ZRAD_LOW_HAT
ZHWT1_HAT = ZHWT1_HAT + PRADIUS(KK,IK)*ZRAD_LOW_HAT
PRADIUS_HAT(KK,IKP1) = PRADIUS_HAT(KK,IKP1) + ZHWT2*ZRAD_LOW_HAT
ZHWT2_HAT = ZHWT2_HAT + PRADIUS(KK,IKP1)*ZRAD_LOW_HAT
ZRAD_LOW_HAT = 0.0_JPRB

PRADIUS_HAT(KK+1,IK) = PRADIUS_HAT(KK+1,IK) + ZHWT1*ZRAD_UP_HAT
ZHWT1_HAT = ZHWT1_HAT + PRADIUS(KK+1,IK)*ZRAD_UP_HAT
PRADIUS_HAT(KK+1,IKP1) = PRADIUS_HAT(KK+1,IKP1) + ZHWT2*ZRAD_UP_HAT
ZHWT2_HAT = ZHWT2_HAT + PRADIUS(KK+1,IKP1)*ZRAD_UP_HAT
ZRAD_UP_HAT = 0.0_JPRB


PREFRAC_HAT(KK,IK) = PREFRAC_HAT(KK,IK) + ZHWT1*ZREF_LOW_HAT
ZHWT1_HAT = ZHWT1_HAT + PREFRAC(KK,IK)*ZREF_LOW_HAT
PREFRAC_HAT(KK,IKP1) = PREFRAC_HAT(KK,IKP1) + ZHWT2*ZREF_LOW_HAT
ZHWT2_HAT = ZHWT2_HAT + PREFRAC(KK,IKP1)*ZREF_LOW_HAT 
ZREF_LOW_HAT = 0.0_JPRB
 
PREFRAC_HAT(KK+1,IK) = PREFRAC_HAT(KK+1,IK) + ZHWT1*ZREF_UP_HAT
ZHWT1_HAT = ZHWT1_HAT + PREFRAC(KK+1,IK)*ZREF_UP_HAT
PREFRAC_HAT(KK+1,IKP1) = PREFRAC_HAT(KK+1,IKP1) + ZHWT2*ZREF_UP_HAT
ZHWT2_HAT = ZHWT2_HAT + PREFRAC(KK+1,IKP1)*ZREF_UP_HAT 
ZREF_UP_HAT = 0.0_JPRB


IF ( PY(2) >= PTHETA_MIN .AND. PY(2) <= PTHETA_MAX) THEN

   ZHWT1_HAT = ZHWT1_HAT - ZHWT2_HAT
   ZHWT2_HAT = 0.0_JPRB
   
   PY_HAT(2) = PY_HAT(2) - ZHWT1_HAT/PDSEP
   ZHWT1_HAT = 0.0_JPRB  
   
ELSEIF (PY(2) < PTHETA_MIN ) THEN

   ZHWT1_HAT = 0.0_JPRB
   ZHWT2_HAT = 0.0_JPRB
   
ELSEIF (PY(2) > PTHETA_MAX) THEN

   ZHWT1_HAT = 0.0_JPRB
   ZHWT2_HAT = 0.0_JPRB
   
ENDIF    

PY_HAT(3) = PY_HAT(3) + (PAMULT*COS(PY(3)))/(PY(1)+PRTAN)*PDYDH_HAT(2)
PY_HAT(1) = PY_HAT(1) - ZDYDH(2)/(PY(1)+PRTAN)*PDYDH_HAT(2)
PRTAN_HAT = PRTAN_HAT - ZDYDH(2)/(PY(1)+PRTAN)*PDYDH_HAT(2)
PDYDH_HAT(2) = 0.0_JPRB


IF (COS(PY(3)) < 1.0E-10_JPRB) THEN

   PDYDH_HAT(1) = 0.0_JPRB

ELSE

   PY_HAT(3) = PY_HAT(3) - SIN(PY(3))*PDYDH_HAT(1)
   PDYDH_HAT(1) = 0.0_JPRB

ENDIF 

IF (LHOOK) CALL DR_HOOK('GPSPDERIVSAD',1,ZHOOK_HANDLE)

END SUBROUTINE GPSPDERIVSAD
