SUBROUTINE GPSPDERIVSTL(KLEV,   & ! no.of observations
                      & khoriz, & ! no. of horizontal layers  ODD
                      & kk, &
                      & pdsep, &
                      & ptheta_min, & 
                      & ptheta_max, & 
                      & ptheta_tan, & 
                      & prtan, &
                      & prtan_prime, &
                      & pamult, &
                      & prefrac, &
                      & prefrac_prime, &
                      & pradius, &
                      & pradius_prime,&
                      & py, &
                      & py_prime, &
                      & pdydh, &
                      & pdydh_prime)

!**** *gpspderivstl* - part of the GPSRO observation operator.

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
!            ptheta_min = minium theta 
!           ptheta_max = maximum theta 
!            ptheta_tan = theta at tangent point & 
!            prtan = radius of tangent point
!           pamult = 
!           prefrac = refractivity
!           prefrac_prime
!           pradius = radius value
!           pradius_prime
!           py = current location
!           py_prime
!           pdydh = derivs used in the RK calculation
!           pdydh_prime

!     gpspderivstl is called from gpscalc_alpharktl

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
REAL(KIND=JPRB),    INTENT(IN)  :: PRTAN_PRIME    
REAL(KIND=JPRB),    INTENT(IN)  :: PAMULT          !
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC_PRIME(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS_PRIME(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PY(4)   !  current location
REAL(KIND=JPRB),    INTENT(IN)  :: PY_PRIME(4)   !  current location
REAL(KIND=JPRB),    INTENT(OUT) :: PDYDH(4)
REAL(KIND=JPRB),    INTENT(OUT) :: PDYDH_PRIME(4)

! local

INTEGER(KIND=JPIM) :: IK,IKP1
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZHWT1_PRIME,ZHWT2_PRIME
REAL(KIND=JPRB) :: ZREF_UP,ZREF_LOW
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW
REAL(KIND=JPRB) :: ZREF_UP_PRIME,ZREF_LOW_PRIME
REAL(KIND=JPRB) :: ZRAD_UP_PRIME,ZRAD_LOW_PRIME

REAL(KIND=JPRB) :: ZKVAL,ZDNDR,ZDNDR2
REAL(KIND=JPRB) :: ZKVAL_PRIME,ZDNDR_PRIME,ZDNDR2_PRIME
REAL(KIND=JPRB) :: ZED,ZED_PRIME
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSPDERIVSTL',0,ZHOOK_HANDLE)


! the easy bits


IF (COS(PY(3)) < 1.0E-10_JPRB) THEN

   PDYDH(1) = 1.0E-10_JPRB
   PDYDH_PRIME(1) = 0.0_JPRB

ELSE

   PDYDH(1) = COS(PY(3))
   PDYDH_PRIME(1) = - SIN(PY(3))*PY_PRIME(3)


ENDIF 


PDYDH(2) = PAMULT*SIN(PY(3))/(PY(1)+PRTAN)
PDYDH_PRIME(2) = (PAMULT*COS(PY(3))*PY_PRIME(3)-PDYDH(2)* &
& (PY_PRIME(1) + PRTAN_PRIME))/(PY(1)+PRTAN)

IF ( PY(2) >= PTHETA_MIN .AND. PY(2) <= PTHETA_MAX) THEN

   IK = INT((PY(2) + PTHETA_TAN)/PDSEP)+1
   IK = MIN(MAX(1,IK),KHORIZ)
   IKP1 = MIN(KHORIZ,IK+1)        

! horizontal weighting factor               
               
   ZHWT1 = (REAL(IK)*PDSEP - (PY(2)+PTHETA_TAN))/PDSEP 
   ZHWT1_PRIME = - PY_PRIME(2)/PDSEP
      
   ZHWT2 = 1.0_JPRB - ZHWT1
   ZHWT2_PRIME = - ZHWT1_PRIME
   
   
ELSEIF (PY(2) < PTHETA_MIN ) THEN

   IK = 1
   IKP1 = 2
   ZHWT1 = 1.0_JPRB
   ZHWT1_PRIME = 0.0_JPRB
   ZHWT2 = 0.0_JPRB
   ZHWT2_PRIME = 0.0_JPRB
   
ELSEIF  (PY(2) > PTHETA_MAX) THEN

   IK = KHORIZ -1 
   IKP1 = KHORIZ
   ZHWT1 = 0.0_JPRB
   ZHWT1_PRIME = 0.0_JPRB
   ZHWT2 = 1.0_JPRB
   ZHWT2_PRIME = 0.0_JPRB
   
ENDIF    


ZREF_UP  = ZHWT1*PREFRAC(KK+1,IK)+ZHWT2*PREFRAC(KK+1,IKP1)

ZREF_UP_PRIME = ZHWT1*PREFRAC_PRIME(KK+1,IK) + &
              & PREFRAC(KK+1,IK)*ZHWT1_PRIME + &
              & ZHWT2*PREFRAC_PRIME(KK+1,IKP1) + &
              & PREFRAC(KK+1,IKP1)*ZHWT2_PRIME 


ZREF_LOW = ZHWT1*PREFRAC(KK,IK) + ZHWT2*PREFRAC(KK,IKP1)

ZREF_LOW_PRIME = ZHWT1*PREFRAC_PRIME(KK,IK) + &
               & PREFRAC(KK,IK)*ZHWT1_PRIME + &
               & ZHWT2*PREFRAC_PRIME(KK,IKP1) + &
               & PREFRAC(KK,IKP1)*ZHWT2_PRIME 


ZRAD_UP = ZHWT1*PRADIUS(KK+1,IK)+ZHWT2*PRADIUS(KK+1,IKP1)

ZRAD_UP_PRIME = ZHWT1*PRADIUS_PRIME(KK+1,IK) + &
              & PRADIUS(KK+1,IK)*ZHWT1_PRIME + &
              & ZHWT2*PRADIUS_PRIME(KK+1,IKP1) + &
              & PRADIUS(KK+1,IKP1)*ZHWT2_PRIME 

ZRAD_LOW = ZHWT1*PRADIUS(KK,IK) + ZHWT2*PRADIUS(KK,IKP1)

ZRAD_LOW_PRIME = ZHWT1*PRADIUS_PRIME(KK,IK) + &
               & PRADIUS(KK,IK)*ZHWT1_PRIME + &
               & ZHWT2*PRADIUS_PRIME(KK,IKP1) + &
               & PRADIUS(KK,IKP1)*ZHWT2_PRIME 


! radial gradient of refractivity

ZKVAL = LOG(ZREF_LOW/ZREF_UP)/(ZRAD_UP-ZRAD_LOW)


ZKVAL_PRIME = (ZREF_LOW_PRIME/ZREF_LOW - ZREF_UP_PRIME/ZREF_UP + &
            &  ZKVAL*(ZRAD_LOW_PRIME - ZRAD_UP_PRIME))/(ZRAD_UP-ZRAD_LOW)


ZED = MAX((PY(1)+PRTAN-ZRAD_LOW),0.0_JPRB)

IF ((PY(1)+PRTAN-ZRAD_LOW) >  0.0_JPRB) THEN

   ZED_PRIME = PY_PRIME(1) + PRTAN_PRIME - ZRAD_LOW_PRIME
   
ELSE   

   ZED_PRIME = 0.0_JPRB

ENDIF 

!!zdndr = - 1.0E-6_JPRB*zkval*zref_low*EXP(-zkval*(py(1)+prtan-zrad_low))

ZDNDR = - 1.0E-6_JPRB*ZKVAL*ZREF_LOW*EXP(-ZKVAL*ZED)

ZDNDR_PRIME = ZDNDR*((1.0_JPRB/ZKVAL - ZED)*ZKVAL_PRIME + &
            &        ZREF_LOW_PRIME/ZREF_LOW - &
            &        ZKVAL*ZED_PRIME)

ZDNDR2 = MAX(-1.5E-7_JPRB,ZDNDR)

IF (ZDNDR > -1.5E-7_JPRB) THEN

   ZDNDR2_PRIME = ZDNDR_PRIME

ELSE

   ZDNDR2_PRIME = 0.0_JPRB

ENDIF


PDYDH(3) = -SIN(PY(3))*(1.0_JPRB/(PY(1)+PRTAN) + ZDNDR2)
   
PDYDH_PRIME(3)  = - COS(PY(3))*(1.0_JPRB/(PY(1)+PRTAN) + ZDNDR2)*PY_PRIME(3) - &
                &   SIN(PY(3))*(ZDNDR2_PRIME - 1.0_JPRB/(PY(1)+PRTAN)**2* &
                &   (PY_PRIME(1) + PRTAN_PRIME))


PDYDH(4) = - SIN(PY(3))*ZDNDR

PDYDH_PRIME(4)  = - COS(PY(3))*ZDNDR*PY_PRIME(3) - SIN(PY(3))*ZDNDR_PRIME


IF (LHOOK) CALL DR_HOOK('GPSPDERIVSTL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSPDERIVSTL
