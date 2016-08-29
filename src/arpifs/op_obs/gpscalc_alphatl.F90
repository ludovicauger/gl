SUBROUTINE GPSCALC_ALPHATL(K_NOBS,K_NLEV,P_ROC,P_A,P_REFRAC,P_REFRAC_PRIME, &
                         & P_NR,P_NR_PRIME,P_TEMP,P_TEMP_PRIME,P_ALPHA_PRIME)

!**** *gpscalc_alphaTL* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alphaTL(K_NOBS,K_NLEV,P_A,P_REFRAC,P_REFRAC_PRIME, &
!                        & P_NR,P_NR_PRIME,P_ALPHA_PRIME)

!     WHERE K_NOBS         =  number of observed bending angles
!           K_NLEV         =  number of full model levels
!           P_A            =  impact parameter values
!           P_RERAC        =  refractivity on the full model levels
!           P_RERAC_PRIME  =  perturbed refractivity on the full model levels
!           P_NR           =  refractive index*radius on the full model levels
!           P_NR_PRIME     =  perturbed refractive index*radius on the full model levels
!           P_ALPHA_PRIME  =  bending angles


!     gpscalc_alphatl is called from gpsro_tl

!**   METHOD
!     ------
!     1) calculate the exponential decay of refractivity with nr between model levels
!     2) evaluates the bending angle integral for each impact parameter

!**   EXTERNALS
!     ---------
!     1) fcserf calculates the Gaussian error function

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     Sean Healy      2009/03/03 : Bug-fix initialise "P_ALPHA_PRIME(:)  = RMDI"
!     Sean Healy      2010/03/26 : Maximum kval introduced
!     -------------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI

USE YOMCST   , ONLY : RPI
USE YOMLIMB  , ONLY : RINT_HEIGHT

IMPLICIT NONE

! subroutine args.

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NOBS! size of ob. vector
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NLEV! no. of refractivity levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_ROC
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_A(K_NOBS) ! impact parameter
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC(K_NLEV) ! refractivity values on levels
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_REFRAC_PRIME(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR(K_NLEV) ! index * radius product
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR_PRIME(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP_PRIME(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ALPHA_PRIME(K_NOBS) ! bending angle
! local variables

INTEGER(KIND=JPIM) :: I,I_N,IBOT,JBOT,I_KBOT    ! counters
REAL(KIND=JPRB) :: Z_KVAL(K_NLEV-1)             ! refractivity decay rates
REAL(KIND=JPRB) :: Z_KVAL_PRIME(K_NLEV-1)       ! perturbed "

REAL(KIND=JPRB) :: Z_ROOT_2A, Z_ROOT_PI                       ! sqrt(2*a), sqrt(pi)
REAL(KIND=JPRB) :: Z_NR_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_NR_MID_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA_PRIME(K_NLEV)
REAL(KIND=JPRB) :: Z_DVAL(K_NLEV)                           !
REAL(KIND=JPRB) :: Z_DVAL_PRIME(K_NLEV)                           !

REAL(KIND=JPRB) :: Z_REF_LOW                    ! lower refractivity value
REAL(KIND=JPRB) :: Z_REF_LOW_PRIME              ! perturbed "
REAL(KIND=JPRB) :: Z_NR_LOW                     ! lower nr value
REAL(KIND=JPRB) :: Z_NR_LOW_PRIME               ! perturbed "
REAL(KIND=JPRB) :: Z_TUP,Z_TLOW                 ! upper/lower limits
REAL(KIND=JPRB) :: Z_TUP_PRIME,Z_TLOW_PRIME     ! perturbed "
REAL(KIND=JPRB) :: Z_DALPHA                     ! change in bending angle
REAL(KIND=JPRB) :: Z_DALPHA_PRIME               ! perturbed "
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT          ! new variables to remove eff func.call
REAL(KIND=JPRB) :: ZERF_UP_PRIME,ZERF_LOW_PRIME,ZT_PRIME
REAL(KIND=JPRB) :: ZINT_UP,ZINT_LOW, ZDIFF_INT              !
REAL(KIND=JPRB) :: ZINT_UP_PRIME,ZINT_LOW_PRIME, ZDIFF_INT_PRIME              !
REAL(KIND=JPRB) :: ZP1, ZP2, ZP3
REAL(KIND=JPRB) :: ZP1_PRIME, ZP2_PRIME, ZP3_PRIME
REAL(KIND=JPRB) :: ZDN_DX,ZDN_DX_PRIME          ! used when gradient +ve
REAL(KIND=JPRB) :: ZPART1,ZPART2,ZPART3
REAL(KIND=JPRB) :: ZPART1_PRIME,ZPART2_PRIME,ZPART3_PRIME
REAL(KIND=JPRB) :: ZUVAL,ZUVAL_PRIME
REAL(KIND=JPRB) :: ZED(K_NLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHATL',0,ZHOOK_HANDLE)

! set impact heights

ZED(:) = P_NR(:) - P_ROC


P_ALPHA_PRIME(:)  = RMDI
Z_KVAL_PRIME(:)   = 0.0_JPRB

JBOT = 1

DO

  IF (P_REFRAC(JBOT) > 0.0_JPRB .AND. P_NR(JBOT) > 0.0_JPRB) EXIT

  JBOT = JBOT + 1

ENDDO

! cannot integrate through super refracting layer

I_KBOT = K_NLEV

DO I=K_NLEV,JBOT+1,-1


  IF ((P_NR(I_KBOT) - P_NR(I_KBOT-1)) < 10.0_JPRB) EXIT

  I_KBOT = I_KBOT - 1

ENDDO

JBOT = MAX(JBOT,I_KBOT)

! calculate the exponential decay rate between levels

DO I=JBOT,K_NLEV-1

  Z_KVAL(I) = LOG(P_REFRAC(I)/P_REFRAC(I+1)) / &
   & MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I)))

! limit the kval

  IF (Z_KVAL(I) > 1.0E-6_JPRB) THEN

    Z_KVAL_PRIME(I) = &
     & ((Z_KVAL(I)*(P_NR_PRIME(I)-P_NR_PRIME(I+1))) + &
     & (P_REFRAC_PRIME(I)/P_REFRAC(I)-              &
     & P_REFRAC_PRIME(I+1)/P_REFRAC(I+1)))/        &
     & MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I)))

  ELSE

! ensure positive kval

    Z_KVAL(I) = 1.0E-6_JPRB

    Z_KVAL_PRIME(I) = 0.0_JPRB
  ENDIF

! for new refractivity terms

  Z_NR_MID(I)   = 0.5_JPRB*(P_NR(I) + P_NR(I+1))

  Z_NR_MID_PRIME(I) = 0.5_JPRB*(P_NR_PRIME(I) + P_NR_PRIME(I+1))

  Z_TEMP_MID(I) = 0.5_JPRB*(P_TEMP(I) + P_TEMP(I+1))

  Z_TEMP_MID_PRIME(I)=0.5_JPRB*(P_TEMP_PRIME(I) + P_TEMP_PRIME(I+1))

  Z_BETA(I)     = (P_TEMP(I+1) - P_TEMP(I))/ &
  & MAX(1.0_JPRB,((P_NR(I+1) - P_NR(I))))

  IF ((P_NR(I+1) - P_NR(I)) > 1.0_JPRB) THEN

     Z_BETA_PRIME(I) = &
    &(P_TEMP_PRIME(I+1) - P_TEMP_PRIME(I))/(P_NR(I+1) - P_NR(I)) - &
    &(P_NR_PRIME(I+1) - P_NR_PRIME(I))*Z_BETA(I)/(P_NR(I+1) - P_NR(I))

  ELSE

     Z_BETA_PRIME(I) =P_TEMP_PRIME(I+1) - P_TEMP_PRIME(I)

  ENDIF

  Z_DVAL(I) = (P_NR(I) -Z_NR_MID(I))**2

  Z_DVAL_PRIME(I) = &
   &2.0_JPRB*(P_NR(I) -Z_NR_MID(I))*(P_NR_PRIME(I) -Z_NR_MID_PRIME(I))


!
! introduce maximum kval SBH
!

  IF (Z_KVAL(I) > (0.157_JPRB/P_REFRAC(I))) THEN

     Z_KVAL(I) = 0.157_JPRB/P_REFRAC(I)

! tl

     Z_KVAL_PRIME(I) = - 0.157_JPRB/P_REFRAC(I)**2*P_REFRAC_PRIME(I)

  ENDIF



ENDDO

! now calculate the bending angle values

Z_ROOT_PI  = SQRT(RPI)

DO I_N=1,K_NOBS

  IF (P_A(I_N) < P_NR(JBOT) .OR. P_A(I_N) > P_NR(K_NLEV) .OR. P_A(I_N) == RMDI) CYCLE

  Z_ROOT_2A = SQRT(2.0_JPRB*P_A(I_N))

  IBOT = JBOT

  DO

    IF ((P_NR(IBOT+1) - P_A(I_N)) > 1.0_JPRB .OR. IBOT == K_NLEV-1) EXIT

    IBOT=IBOT+1

  ENDDO

!  set bending angle value

  P_ALPHA_PRIME(I_N) = 0.0_JPRB

  DO I = IBOT, K_NLEV-1

    Z_REF_LOW = P_REFRAC(I)

    Z_REF_LOW_PRIME = P_REFRAC_PRIME(I)

    Z_NR_LOW  = P_NR(I)

    Z_NR_LOW_PRIME = P_NR_PRIME(I)

    IF ((P_REFRAC(I+1)-P_REFRAC(I)) > -1.0E-10_JPRB) THEN
!
! Allow the refractivity to increase with height when calculating bending angle
! Occurs in ~ 8% of cases.

! Assume a constant gradient

       ZDN_DX = (P_REFRAC(I+1)-P_REFRAC(I))/(P_NR(I+1)-P_NR(I))

       ZDN_DX_PRIME = &
       &(P_REFRAC_PRIME(I+1)-P_REFRAC_PRIME(I))/(P_NR(I+1)-P_NR(I)) - &
       &ZDN_DX/(P_NR(I+1)-P_NR(I))*(P_NR_PRIME(I+1)-P_NR_PRIME(I))

       Z_TUP = SQRT( P_NR(I+1)-P_A(I_N))

       Z_TUP_PRIME = 0.5_JPRB/SQRT( P_NR(I+1)-P_A(I_N))*P_NR_PRIME(I+1)

       Z_TLOW = 0.0_JPRB

       Z_TLOW_PRIME = 0.0_JPRB

       IF (I > IBOT)  THEN

          Z_TLOW = SQRT( P_NR(I)-P_A(I_N))
          Z_TLOW_PRIME = 0.5_JPRB/SQRT( P_NR(I)-P_A(I_N))*P_NR_PRIME(I)
       ENDIF

       Z_DALPHA  = - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* ZDN_DX*(Z_TUP-Z_TLOW)

       Z_DALPHA_PRIME  = - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* &
       &(ZDN_DX_PRIME*(Z_TUP-Z_TLOW) + ZDN_DX*(Z_TUP_PRIME-Z_TLOW_PRIME))


       P_ALPHA_PRIME(I_N) = P_ALPHA_PRIME(I_N) + Z_DALPHA_PRIME

    ELSE

! normal calculation

       Z_TUP = SQRT(Z_KVAL(I)*(P_NR(I+1)-P_A(I_N)))

       Z_TUP_PRIME = 0.5_JPRB*(Z_KVAL_PRIME(I)*(P_NR(I+1)-P_A(I_N)) + &
       & Z_KVAL(I)*P_NR_PRIME(I+1))/Z_TUP

       Z_TLOW = 0.0_JPRB

       Z_TLOW_PRIME = 0.0_JPRB

       IF (I > IBOT) THEN

          Z_TLOW = SQRT(Z_KVAL(I)*(P_NR(I)  -P_A(I_N)))

          Z_TLOW_PRIME = 0.5_JPRB*(Z_KVAL_PRIME(I)*(P_NR(I)-P_A(I_N)) + &
       & Z_KVAL(I)*P_NR_PRIME(I))/Z_TLOW

       ENDIF

! re-written to remove error function calls.

       IF (I == IBOT) THEN

          ZERF_LOW = 0.0_JPRB

          ZERF_LOW_PRIME = 0.0_JPRB

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)

          ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*Z_TUP_PRIME

          ZERF_UP= &
      &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))

          ZERF_UP_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(Z_TUP*Z_TUP))*ZT_PRIME + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))* &
      &2.0_JPRB*Z_TUP*Z_TUP_PRIME

       ELSEIF (I > IBOT .AND. I < K_NLEV-1) THEN


! lower

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)
          ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*Z_TLOW_PRIME


          ZERF_LOW = &
      &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))

          ZERF_LOW_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(Z_TLOW*Z_TLOW))*ZT_PRIME + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))* &
      &2.0_JPRB*Z_TLOW*Z_TLOW_PRIME


! upper

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)
          ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*Z_TUP_PRIME

          ZERF_UP  = &
      &1.0_JPRB -(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))

          ZERF_UP_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(Z_TUP*Z_TUP))*ZT_PRIME + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))* &
      &2.0_JPRB*Z_TUP*Z_TUP_PRIME

       ELSE

! includes extrapolation

          ZERF_UP = 1.0_JPRB

          ZERF_UP_PRIME = 0.0_JPRB

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)
          ZT_PRIME = - ZT/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*Z_TLOW_PRIME

          ZERF_LOW = &
       &1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))

          ZERF_LOW_PRIME = &
      &-(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*EXP(-(Z_TLOW*Z_TLOW))*ZT_PRIME + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))* &
      &2.0_JPRB*Z_TLOW*Z_TLOW_PRIME


       ENDIF


! new terms. If Z_BETA = 0.0, this should produce old result.

       ZP1 = Z_KVAL(I)
       ZP2 = 0.0_JPRB
       ZP3 = 0.0_JPRB

       ZP1_PRIME = Z_KVAL_PRIME(I)
       ZP2_PRIME = 0.0_JPRB
       ZP3_PRIME = 0.0_JPRB


       IF ( I < K_NLEV-1 .AND. ZED(I) > RINT_HEIGHT) THEN

          ZUVAL =  Z_BETA(I)/Z_TEMP_MID(I)
          ZUVAL_PRIME = &
        & Z_BETA_PRIME(I)/Z_TEMP_MID(I)-ZUVAL/Z_TEMP_MID(I)*Z_TEMP_MID_PRIME(I)

          ZPART1 = ZUVAL

          ZPART1_PRIME =ZUVAL_PRIME

          ZPART2 = 0.5_JPRB*Z_KVAL(I)*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I)) -(P_A(I_N)-Z_NR_MID(I))

          ZPART2_PRIME = 0.5_JPRB*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I))*Z_KVAL_PRIME(I) - &
         & 0.5_JPRB*Z_KVAL(I)*(2.0_JPRB*(P_A(I_N)-Z_NR_MID(I))*Z_NR_MID_PRIME(I) + Z_DVAL_PRIME(I)) + &
         & Z_NR_MID_PRIME(I)


          ZP1 = Z_KVAL(I)*(1.0_JPRB + ZPART1*ZPART2)


          ZP1_PRIME = Z_KVAL_PRIME(I)* ZP1/Z_KVAL(I) + Z_KVAL(I)* &
        & (ZPART1*ZPART2_PRIME +ZPART1_PRIME*ZPART2)

! calculate ZP2

          ZPART1 = Z_KVAL(I)*ZUVAL
          ZPART1_PRIME = ZUVAL*Z_KVAL_PRIME(I)+ Z_KVAL(I)*ZUVAL_PRIME

          ZPART2 = Z_KVAL(I)*(P_A(I_N)-Z_NR_MID(I))-1.0_JPRB
          ZPART2_PRIME =(P_A(I_N)-Z_NR_MID(I))*Z_KVAL_PRIME(I) - &
      &   Z_KVAL(I)*Z_NR_MID_PRIME(I)

          ZP2 = ZPART1*ZPART2

          ZP2_PRIME =ZPART1*ZPART2_PRIME + ZPART2*ZPART1_PRIME

!!          ZP2 = &
!!    &Z_KVAL(i)*ZUVAL*(Z_KVAL(i)*(P_A(I_N)-Z_NR_MID(i))-1.0_JPRB)

! calculate ZP3


          ZP3 =  0.5_JPRB*Z_KVAL(I)**2*ZUVAL

          ZP3_PRIME = 0.5_JPRB*Z_KVAL(I)**2*ZUVAL_PRIME + ZUVAL*Z_KVAL(I)*Z_KVAL_PRIME(I)

       ENDIF


! again split into 3 terms to make the coding clearer

       ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(I))

       ZPART1_PRIME = - 0.5_JPRB*ZPART1/Z_KVAL(I)*Z_KVAL_PRIME(I)

       ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))

       ZPART2_PRIME = &
      &ZP1_PRIME -0.5_JPRB/Z_KVAL(I)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))*Z_KVAL_PRIME(I) + &
      &0.5_JPRB/Z_KVAL(I)*(ZP2_PRIME + 1.5_JPRB/Z_KVAL(I)*(ZP3_PRIME - ZP3/Z_KVAL(I)*Z_KVAL_PRIME(I)))

       ZPART3 = ZERF_UP

       ZPART3_PRIME = ZERF_UP_PRIME

       ZINT_UP = ZPART1*ZPART2*ZPART3

       ZINT_UP_PRIME = ZPART2*ZPART3*ZPART1_PRIME + &
      &                ZPART1*ZPART3*ZPART2_PRIME + &
      &                ZPART1*ZPART2*ZPART3_PRIME

! second part of zint_up

       ZPART1 = EXP(-Z_KVAL(I)*(P_NR(I+1)-P_A(I_N)))

       ZPART1_PRIME = -ZPART1*(Z_KVAL_PRIME(I)*(P_NR(I+1)-P_A(I_N))+Z_KVAL(I)*P_NR_PRIME(I+1))

       ZPART2 = SQRT(P_NR(I+1)-P_A(I_N))/Z_KVAL(I)

       ZPART2_PRIME = -ZPART2/Z_KVAL(I)*Z_KVAL_PRIME(I)+0.5_JPRB*ZPART2/(P_NR(I+1)-P_A(I_N))*P_NR_PRIME(I+1)

       ZPART3 = ZP2 + ZP3* (P_NR(I+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))

       ZPART3_PRIME = ZP2_PRIME + ZP3_PRIME*(P_NR(I+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(I)) + &
    &  ZP3*(P_NR_PRIME(I+1) -1.5_JPRB/Z_KVAL(I)**2*Z_KVAL_PRIME(I))

       ZINT_UP = ZINT_UP - ZPART1*ZPART2*ZPART3

       ZINT_UP_PRIME = ZINT_UP_PRIME -ZPART2*ZPART3*ZPART1_PRIME - &
    &                                 ZPART1*ZPART3*ZPART2_PRIME - &
    &                                 ZPART1*ZPART2*ZPART3_PRIME


! lower limit of integral

       ZINT_LOW = 0.0_JPRB
       ZINT_LOW_PRIME = 0.0_JPRB

       IF (I > IBOT) THEN

          ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(I))

          ZPART1_PRIME = - 0.5_JPRB*ZPART1/Z_KVAL(I)*Z_KVAL_PRIME(I)


          ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))

          ZPART2_PRIME = &
      &   ZP1_PRIME -0.5_JPRB/Z_KVAL(I)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))*Z_KVAL_PRIME(I) + &
      &   0.5_JPRB/Z_KVAL(I)*(ZP2_PRIME + 1.5_JPRB/Z_KVAL(I)*(ZP3_PRIME - ZP3/Z_KVAL(I)*Z_KVAL_PRIME(I)))

          ZPART3 = ZERF_LOW

          ZPART3_PRIME = ZERF_LOW_PRIME

          ZINT_LOW = ZPART1*ZPART2*ZPART3

          ZINT_LOW_PRIME = ZPART2*ZPART3*ZPART1_PRIME + &
      &                    ZPART1*ZPART3*ZPART2_PRIME + &
      &                    ZPART1*ZPART2*ZPART3_PRIME


          ZPART1 = EXP(-Z_KVAL(I)*(P_NR(I)-P_A(I_N)))

          ZPART1_PRIME = -ZPART1*(Z_KVAL_PRIME(I)*(P_NR(I)-P_A(I_N))+Z_KVAL(I)*P_NR_PRIME(I))

          ZPART2 = SQRT(P_NR(I)-P_A(I_N))/Z_KVAL(I)

          ZPART2_PRIME = -ZPART2/Z_KVAL(I)*Z_KVAL_PRIME(I)+0.5_JPRB*ZPART2/(P_NR(I)-P_A(I_N))*P_NR_PRIME(I)

          ZPART3 = ZP2 + ZP3* (P_NR(I)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))

          ZPART3_PRIME = ZP2_PRIME + ZP3_PRIME*(P_NR(I)-P_A(I_N)+1.5_JPRB/Z_KVAL(I)) + &
    &     ZP3*(P_NR_PRIME(I) -1.5_JPRB/Z_KVAL(I)**2*Z_KVAL_PRIME(I))

          ZINT_LOW = ZINT_LOW - ZPART1*ZPART2*ZPART3

          ZINT_LOW_PRIME = ZINT_LOW_PRIME -ZPART2*ZPART3*ZPART1_PRIME - &
    &                                      ZPART1*ZPART3*ZPART2_PRIME - &
    &                                      ZPART1*ZPART2*ZPART3_PRIME

       ENDIF

       ZDIFF_INT = ZINT_UP - ZINT_LOW

       ZDIFF_INT_PRIME = ZINT_UP_PRIME - ZINT_LOW_PRIME


       Z_DALPHA    =  &
     &   1.0E-6_JPRB * Z_ROOT_2A *  &
     &   Z_REF_LOW*EXP(Z_KVAL(I)*(Z_NR_LOW-P_A(I_N)))*ZDIFF_INT

! add to total.

       Z_DALPHA_PRIME = Z_DALPHA * ( &
     & Z_REF_LOW_PRIME/MAX(1.0E-10_JPRB,Z_REF_LOW) + &
     & ZDIFF_INT_PRIME/MAX(1.0E-10_JPRB,ZDIFF_INT) + &
     & Z_KVAL(I)*Z_NR_LOW_PRIME + &
     & (Z_NR_LOW-P_A(I_N))* Z_KVAL_PRIME(I))

       P_ALPHA_PRIME(I_N) = P_ALPHA_PRIME(I_N) + Z_DALPHA_PRIME


    ENDIF

  ENDDO


ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHATL',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHATL
