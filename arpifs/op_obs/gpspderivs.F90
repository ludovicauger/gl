SUBROUTINE GPSPDERIVS(KLEV,   & ! no.of observations
                    & khoriz, & ! no. of horizontal layers  ODD
                    & kk, &
                    & pdsep, &
                    & ptheta_min, & 
                    & ptheta_max, & 
                    & ptheta_tan, & 
                    & prtan, &
                    & pamult, &
                    & prefrac, &
                    & pradius, &
                    & py, &
                    & pdydh)



!**** *gpspderivs* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2005/08/01
!     Based on a GRAS-SAF routine.   

!     PURPOSE
!     -------
!     It evaluates the derivs for the Runge-Kutta routines

!**   INTERFACE
!     ---------

!     CALL gpspderivs(....)    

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
!           pradius = radius value
!           py = current location
!           pdydh = derivs used in the RK calculation

!     gpspderivs is called from gpscalc_alphark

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
REAL(KIND=JPRB),    INTENT(IN)  :: PAMULT          !
REAL(KIND=JPRB),    INTENT(IN)  :: PREFRAC(KLEV,KHORIZ)   ! refractivity values on levels
REAL(KIND=JPRB),    INTENT(IN)  :: PRADIUS(KLEV,KHORIZ)   ! radius values
REAL(KIND=JPRB),    INTENT(IN)  :: PY(4)   !  current location
REAL(KIND=JPRB),    INTENT(OUT) :: PDYDH(4)

! local

INTEGER(KIND=JPIM) :: IK,IKP1
REAL(KIND=JPRB) :: ZHWT1,ZHWT2
REAL(KIND=JPRB) :: ZREF_UP,ZREF_LOW
REAL(KIND=JPRB) :: ZRAD_UP,ZRAD_LOW
REAL(KIND=JPRB) :: ZKVAL,ZDNDR,ZDNDR2
REAL(KIND=JPRB) :: ZED
REAL(KIND=JPRB) :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('GPSPDERIVS',0,ZHOOK_HANDLE)


! the easy bits


PDYDH(1) = MAX(1.0E-10_JPRB,COS(PY(3)))

PDYDH(2) = PAMULT*SIN(PY(3))/(PY(1)+PRTAN)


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

! now calculate the local radial gradient of n
      
ZREF_UP  = ZHWT1*PREFRAC(KK+1,IK)+ZHWT2*PREFRAC(KK+1,IKP1)
ZREF_LOW = ZHWT1*PREFRAC(KK,IK) + ZHWT2*PREFRAC(KK,IKP1)

ZRAD_UP = ZHWT1*PRADIUS(KK+1,IK)+ZHWT2*PRADIUS(KK+1,IKP1)
ZRAD_LOW = ZHWT1*PRADIUS(KK,IK) + ZHWT2*PRADIUS(KK,IKP1)


ZKVAL = LOG(ZREF_LOW/ZREF_UP)/(ZRAD_UP-ZRAD_LOW)

ZED = MAX(0.0_JPRB,(PY(1)+PRTAN-ZRAD_LOW))

ZDNDR = - 1.0E-6_JPRB*ZKVAL*ZREF_LOW*EXP(-ZKVAL*ZED)

ZDNDR2 = MAX(-1.5E-7_JPRB,ZDNDR)


!!if (abs(zdndr) > 0.15E-6_JPRB) then

!   write (*,*) '################################'
   
!   write (*,*) 'biggradients',kk,ik,zhwt1,zhwt2,zkval
!   write (*,*) 'big-gradients',py(1),prtan,zrad_low,(py(1)+prtan-zrad_low)
!   write (*,*) 'big grads',pradius(kk,ik),pradius(kk,ikp1)
!   write (*,*) 'big rads2',pradius(kk+1,ik),pradius(kk+1,ikp1)
!   write (*,*) 'big ref1',prefrac(kk,ik),prefrac(kk,ikp1)
!   write (*,*) 'big ref2',prefrac(kk+1,ik),prefrac(kk+1,ikp1)
!   write (*,*) 'rads',zrad_up,zrad_low
!   write (*,*) 'refs',zref_up,zref_low
!   write (*,*) 'ref-gradient',zdndr
!   write (*,*) 'deriv3',-SIN(py(3))*(1.0_JPRB/(py(1)+prtan) + zdndr2)
!   write (*,*) 'deriv4',- SIN(py(3))*zdndr   
   

!   write (*,*) '~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~' 

!endif 

PDYDH(3) = -SIN(PY(3))*(1.0_JPRB/(PY(1)+PRTAN) + ZDNDR2)

PDYDH(4) = - SIN(PY(3))*ZDNDR


IF (LHOOK) CALL DR_HOOK('GPSPDERIVS',1,ZHOOK_HANDLE)

END SUBROUTINE GPSPDERIVS
