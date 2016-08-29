SUBROUTINE GPSCALC_ALPHAAD(K_NOBS,K_NLEV,P_ROC,P_A,P_REFRAC,P_REFRAC_HAT, &
                         & P_NR,P_NR_HAT,P_TEMP,P_TEMP_HAT,P_ALPHA_HAT)


!**** *gpscalc_alphaAD* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.

!     PURPOSE
!     -------
!     It evaluates the bending angle integral for each impact parameter

!**   INTERFACE
!     ---------

!     CALL gpscalc_alphaad(K_NOBS,K_NLEV,P_A,P_REFRAC,P_REFRAC_HAT, &
!                        & P_NR,P_NR_HAT,P_ALPHA_HAT)

!     WHERE K_NOBS         =  number of observed bending angles
!           K_NLEV         =  number of full model levels
!           P_A            =  impact parameter values
!           P_RERAC        =  refractivity on the full model levels
!           P_RERAC_HAT    =  Adjoint refractivity on the full model levels
!           P_NR           =  refractive index*radius on the full model levels
!           P_NR_HAT       =  Adjoint refractive index*radius on the full model levels
!           P_ALPHA_HAT    =  Adjoint bending angles


!     gpscalc_alphaad is called from gpsro_ad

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
!     Sean Healy      2010/03/26 : Limit the kval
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_REFRAC_HAT(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR(K_NLEV) ! index * radius product
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_NR_HAT(K_NLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_TEMP_HAT(K_NLEV) ! temp on model levs
REAL(KIND=JPRB)   ,INTENT(INOUT) :: P_ALPHA_HAT(K_NOBS) ! bending angle
! local variables

INTEGER(KIND=JPIM) :: I,I_N,IBOT,JBOT,I_KBOT  ! counters
REAL(KIND=JPRB) :: Z_KVAL(K_NLEV-1)           ! refractivity decay rates
REAL(KIND=JPRB) :: Z_KVAL_SAVE(K_NLEV-1)      ! refractivity decay rates
REAL(KIND=JPRB) :: Z_KVAL_HAT(K_NLEV-1)       ! Adjoint "

REAL(KIND=JPRB) :: Z_ROOT_2A, Z_ROOT_PI                       ! sqrt(2*a), sqrt(pi)
REAL(KIND=JPRB) :: Z_NR_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_NR_MID_HAT(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID_HAT(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA_HAT(K_NLEV)
REAL(KIND=JPRB) :: Z_DVAL(K_NLEV)                           !
REAL(KIND=JPRB) :: Z_DVAL_HAT(K_NLEV)                           !

REAL(KIND=JPRB) :: Z_REF_LOW                  ! lower refractivity
REAL(KIND=JPRB) :: Z_REF_LOW_HAT              ! Adjoint "
REAL(KIND=JPRB) :: Z_NR_LOW                   ! lower nr product
REAL(KIND=JPRB) :: Z_NR_LOW_HAT               ! Adjoint "
REAL(KIND=JPRB) :: Z_TUP,Z_TLOW               ! limits used in erf
REAL(KIND=JPRB) :: Z_TUP_HAT,Z_TLOW_HAT       ! Adjoint "
REAL(KIND=JPRB) :: Z_DALPHA                   ! Change in bending angle
REAL(KIND=JPRB) :: Z_DALPHA_HAT               ! Adjoint "
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT          ! new variables to remove eff func.call
REAL(KIND=JPRB) :: ZERF_UP_HAT,ZERF_LOW_HAT,ZT_HAT

REAL(KIND=JPRB) :: ZINT_UP,ZINT_LOW,ZDIFF_INT              !
REAL(KIND=JPRB) :: ZINT_UP_HAT,ZINT_LOW_HAT, ZDIFF_INT_HAT              !
REAL(KIND=JPRB) :: ZP1, ZP2, ZP3
REAL(KIND=JPRB) :: ZP1_HAT, ZP2_HAT, ZP3_HAT
REAL(KIND=JPRB) :: ZDN_DX,ZDN_DX_HAT          ! used when gradient +ve
REAL(KIND=JPRB) :: ZPART1,ZPART2,ZPART3
REAL(KIND=JPRB) :: ZPART1_HAT,ZPART2_HAT,ZPART3_HAT
REAL(KIND=JPRB) :: ZUVAL,ZUVAL_HAT
REAL(KIND=JPRB) :: ZED(K_NLEV)                              ! impact height

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Initialise local adjoint variables

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHAAD',0,ZHOOK_HANDLE)
Z_REF_LOW_HAT = 0.0_JPRB
Z_NR_LOW_HAT =0.0_JPRB
Z_KVAL_HAT(:) = 0.0_JPRB
Z_DALPHA_HAT = 0.0_JPRB
Z_TLOW_HAT = 0.0_JPRB
Z_TUP_HAT = 0.0_JPRB
ZERF_UP_HAT = 0.0_JPRB
ZERF_LOW_HAT = 0.0_JPRB
ZT_HAT = 0.0_JPRB

Z_NR_MID_HAT(:) = 0.0_JPRB
Z_TEMP_MID_HAT(:) = 0.0_JPRB
Z_BETA_HAT(:) = 0.0_JPRB
Z_DVAL_HAT(:) = 0.0_JPRB
ZINT_UP_HAT = 0.0_JPRB
ZINT_LOW_HAT = 0.0_JPRB
ZDIFF_INT_HAT = 0.0_JPRB
ZP1_HAT = 0.0_JPRB
ZP2_HAT = 0.0_JPRB
ZP3_HAT = 0.0_JPRB
ZDN_DX_HAT = 0.0_JPRB
ZPART1_HAT = 0.0_JPRB
ZPART2_HAT = 0.0_JPRB
ZPART3_HAT = 0.0_JPRB
ZUVAL_HAT  = 0.0_JPRB

! set impact heights

ZED(:) = P_NR(:) - P_ROC


! calculate the exponential decay rate between levels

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

! store this value for "IF" statement in adjoint code

  Z_KVAL_SAVE(I) = Z_KVAL(I)

  Z_KVAL(I) = MAX(1.0E-6_JPRB,Z_KVAL(I))

! introduce maximum refractivity gradient SBH

  Z_KVAL(I) = MIN(Z_KVAL(I), (0.157_JPRB/P_REFRAC(I)))

! for new refractivity terms

  Z_NR_MID(I)   = 0.5_JPRB*(P_NR(I) + P_NR(I+1))

  Z_TEMP_MID(I) = 0.5_JPRB*(P_TEMP(I) + P_TEMP(I+1))

  Z_BETA(I)     = (P_TEMP(I+1) - P_TEMP(I))/ &
  & MAX(1.0_JPRB,((P_NR(I+1) - P_NR(I))))

  Z_DVAL(I) = (P_NR(I) -Z_NR_MID(I))**2


ENDDO

! now calculate the bending angle values

Z_ROOT_PI  = SQRT(RPI)

DO I_N=K_NOBS,1,-1

  IF (P_A(I_N) < P_NR(JBOT) .OR. P_A(I_N) > P_NR(K_NLEV) .OR. P_A(I_N) == RMDI) CYCLE

  Z_ROOT_2A = SQRT(2.0_JPRB*P_A(I_N))

  IBOT = JBOT

  DO

    IF ((P_NR(IBOT+1) - P_A(I_N)) > 1.0_JPRB .OR. IBOT == K_NLEV-1) EXIT

    IBOT=IBOT+1

  ENDDO

!  set bending angle value

  DO I = K_NLEV-1,IBOT,-1


    Z_REF_LOW = P_REFRAC(I)

    Z_NR_LOW  = P_NR(I)


! limits used in the error function

    IF ((P_REFRAC(I+1)-P_REFRAC(I)) > -1.0E-10_JPRB) THEN
!
! Allow the refractivity to increase with height when calculating bending angle
! Occurs in ~ 8% of cases.

! Assume a constant gradient

       ZDN_DX = (P_REFRAC(I+1)-P_REFRAC(I))/(P_NR(I+1)-P_NR(I))

       Z_TUP = SQRT( P_NR(I+1)-P_A(I_N))

       Z_TLOW = 0.0_JPRB

       IF (I > IBOT)  Z_TLOW = SQRT( P_NR(I)-P_A(I_N))

       Z_DALPHA  = - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* ZDN_DX*(Z_TUP-Z_TLOW)

    ELSE

! normal calculation

       Z_TUP = SQRT(Z_KVAL(I)*(P_NR(I+1)-P_A(I_N)))

       Z_TLOW = 0.0_JPRB

       IF (I > IBOT) Z_TLOW = SQRT(Z_KVAL(I)*(P_NR(I)  -P_A(I_N)))

! re-written to remove error function calls.

       IF (I == IBOT) THEN

          ZERF_LOW = 0.0_JPRB

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)

          ZERF_UP= &
        & 1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))



       ELSEIF (I > IBOT .AND. I < K_NLEV-1) THEN


! lower

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)

          ZERF_LOW = &
        & 1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))

! upper

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)

          ZERF_UP  = &
        & 1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TUP*Z_TUP))

       ELSE

! includes extrapolation

          ZERF_UP = 1.0_JPRB

          ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)

          ZERF_LOW = &
        & 1.0_JPRB-(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*EXP(-(Z_TLOW*Z_TLOW))

       ENDIF

! new terms. If Z_BETA = 0.0, this should produce old result.

       ZP1 = Z_KVAL(I)
       ZP2 = 0.0_JPRB
       ZP3 = 0.0_JPRB

       IF ( I < K_NLEV-1 .AND. ZED(I) > RINT_HEIGHT) THEN

! below the model top


          ZP1 = Z_KVAL(I)*(1.0_JPRB + Z_BETA(I)/Z_TEMP_MID(I)* &
      & (0.5_JPRB*Z_KVAL(I)*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I)) -(P_A(I_N)-Z_NR_MID(I))))


          ZP2 = &
      & Z_KVAL(I)*Z_BETA(I)/Z_TEMP_MID(I)*(Z_KVAL(I)*(P_A(I_N)-Z_NR_MID(I))-1.0_JPRB)


          ZP3 =  &
      &   0.5_JPRB*Z_KVAL(I)**2*Z_BETA(I)/Z_TEMP_MID(I)

       ENDIF

! upper limit of integral


       ZINT_UP = Z_ROOT_PI/SQRT(Z_KVAL(I))* &
    & (ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I)))*ZERF_UP


       ZINT_UP = ZINT_UP - EXP(-Z_KVAL(I)*(P_NR(I+1)-P_A(I_N)))* &
    &         SQRT(P_NR(I+1)-P_A(I_N))/Z_KVAL(I)*(ZP2 + ZP3* ( &
    &         (P_NR(I+1)-P_A(I_N))+1.5_JPRB/Z_KVAL(I)))


! lower limit of integral

       ZINT_LOW = 0.0_JPRB

       IF (I > IBOT) THEN

          ZINT_LOW = Z_ROOT_PI/SQRT(Z_KVAL(I))* &
    &    (ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+ 1.5_JPRB*ZP3/Z_KVAL(I)))*ZERF_LOW


          ZINT_LOW = ZINT_LOW - EXP(-Z_KVAL(I)*(P_NR(I)-P_A(I_N)))* &
    &         SQRT(P_NR(I)-P_A(I_N))/Z_KVAL(I)*(ZP2 + ZP3* ( &
    &         (P_NR(I)-P_A(I_N))+1.5_JPRB/Z_KVAL(I)))



       ENDIF

       ZDIFF_INT = ZINT_UP - ZINT_LOW

       Z_DALPHA    =  &
     &   1.0E-6_JPRB * Z_ROOT_2A *  &
     &   Z_REF_LOW*EXP(Z_KVAL(I)*(Z_NR_LOW-P_A(I_N)))*ZDIFF_INT

! add to total.

    ENDIF


! adjoint bit


    IF ((P_REFRAC(I+1)-P_REFRAC(I)) > -1.0E-10_JPRB) THEN
!
! Allow the refractivity to increase with height when calculating bending angle
! Occurs in ~ 8% of cases.

       ZDN_DX = (P_REFRAC(I+1)-P_REFRAC(I))/(P_NR(I+1)-P_NR(I))

       Z_TUP = SQRT( P_NR(I+1)-P_A(I_N))

       Z_TLOW = 0.0_JPRB

       IF (I > IBOT)  Z_TLOW = SQRT( P_NR(I)-P_A(I_N))

       Z_DALPHA_HAT = Z_DALPHA_HAT + P_ALPHA_HAT(I_N)
       P_ALPHA_HAT(I_N) = P_ALPHA_HAT(I_N)

       ZDN_DX_HAT = ZDN_DX_HAT - 2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* &
      &(Z_TUP-Z_TLOW)*Z_DALPHA_HAT

       Z_TUP_HAT = Z_TUP_HAT -2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* &
      &ZDN_DX*Z_DALPHA_HAT

       Z_TLOW_HAT = Z_TLOW_HAT +2.0E-6_JPRB*SQRT(2.0_JPRB*P_A(I_N))* &
      &ZDN_DX*Z_DALPHA_HAT

       Z_DALPHA_HAT = 0.0_JPRB

       IF (I > IBOT)  THEN

          P_NR_HAT(I) = P_NR_HAT(I) + 0.5_JPRB/SQRT( P_NR(I)-P_A(I_N))*Z_TLOW_HAT
          Z_TLOW_HAT = 0.0_JPRB
       ENDIF

       Z_TLOW_HAT = 0.0_JPRB

       P_NR_HAT(I+1) = P_NR_HAT(I+1) +0.5_JPRB/SQRT( P_NR(I+1)-P_A(I_N))*Z_TUP_HAT
       Z_TUP_HAT = 0.0_JPRB

       P_REFRAC_HAT(I+1) = P_REFRAC_HAT(I+1) + ZDN_DX_HAT/(P_NR(I+1)-P_NR(I))
       P_REFRAC_HAT(I  ) = P_REFRAC_HAT(I  ) - ZDN_DX_HAT/(P_NR(I+1)-P_NR(I))

       P_NR_HAT(I+1) = P_NR_HAT(I+1) - ZDN_DX/(P_NR(I+1)-P_NR(I))*ZDN_DX_HAT
       P_NR_HAT(I  ) = P_NR_HAT(I  ) + ZDN_DX/(P_NR(I+1)-P_NR(I))*ZDN_DX_HAT
       ZDN_DX_HAT = 0.0_JPRB


    ELSE

! normal calculation


       Z_DALPHA_HAT = Z_DALPHA_HAT + P_ALPHA_HAT(I_N)
       P_ALPHA_HAT(I_N) = P_ALPHA_HAT(I_N)

       Z_REF_LOW_HAT = &
     & Z_REF_LOW_HAT + Z_DALPHA/MAX(1.0E-10_JPRB,Z_REF_LOW)*Z_DALPHA_HAT

       ZDIFF_INT_HAT = &
     & ZDIFF_INT_HAT + Z_DALPHA/MAX(1.0E-10_JPRB,ZDIFF_INT)*Z_DALPHA_HAT

       Z_NR_LOW_HAT = &
     & Z_NR_LOW_HAT + Z_DALPHA*Z_KVAL(I)*Z_DALPHA_HAT

       Z_KVAL_HAT(I) = &
     & Z_KVAL_HAT(I) + Z_DALPHA*(Z_NR_LOW-P_A(I_N))*Z_DALPHA_HAT

       Z_DALPHA_HAT = 0.0_JPRB

       ZINT_UP_HAT = ZINT_UP_HAT + ZDIFF_INT_HAT
       ZINT_LOW_HAT = ZINT_LOW_HAT - ZDIFF_INT_HAT
       ZDIFF_INT_HAT = 0.0_JPRB

       IF (I > IBOT) THEN

          ZPART1 = EXP(-Z_KVAL(I)*(P_NR(I)-P_A(I_N)))
          ZPART2 = SQRT(P_NR(I)-P_A(I_N))/Z_KVAL(I)
          ZPART3 = ZP2 + ZP3* (P_NR(I)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))

          ZPART1_HAT = ZPART1_HAT - ZPART2*ZPART3*ZINT_LOW_HAT
          ZPART2_HAT = ZPART2_HAT - ZPART1*ZPART3*ZINT_LOW_HAT
          ZPART3_HAT = ZPART3_HAT - ZPART1*ZPART2*ZINT_LOW_HAT
          ZINT_LOW_HAT = ZINT_LOW_HAT

          ZP2_HAT = ZP2_HAT + ZPART3_HAT
          ZP3_HAT = ZP3_HAT + (P_NR(I)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))*ZPART3_HAT
          P_NR_HAT(I) = P_NR_HAT(I) + ZP3*ZPART3_HAT
          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - ZP3*1.5_JPRB/Z_KVAL(I)**2*ZPART3_HAT
          ZPART3_HAT = 0.0_JPRB

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) -ZPART2/Z_KVAL(I)*ZPART2_HAT
          P_NR_HAT(I) = P_NR_HAT(I) + 0.5_JPRB*ZPART2/(P_NR(I)-P_A(I_N))*ZPART2_HAT
          ZPART2_HAT = 0.0_JPRB

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - ZPART1*(P_NR(I)-P_A(I_N))*ZPART1_HAT
          P_NR_HAT(I) = P_NR_HAT(I) - ZPART1*Z_KVAL(I)*ZPART1_HAT
          ZPART1_HAT = 0.0_JPRB


          ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(I))
          ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))
          ZPART3 = ZERF_LOW

          ZPART1_HAT = ZPART1_HAT + ZPART2*ZPART3*ZINT_LOW_HAT
          ZPART2_HAT = ZPART2_HAT + ZPART1*ZPART3*ZINT_LOW_HAT
          ZPART3_HAT = ZPART3_HAT + ZPART1*ZPART2*ZINT_LOW_HAT
          ZINT_LOW_HAT = 0.0_JPRB

          ZERF_LOW_HAT = ZERF_LOW_HAT + ZPART3_HAT
          ZPART3_HAT = 0.0_JPRB

      ! check

          ZP1_HAT = ZP1_HAT + ZPART2_HAT
          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) -0.5_JPRB/Z_KVAL(I)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))*ZPART2_HAT
          ZP2_HAT = ZP2_HAT + 0.5_JPRB/Z_KVAL(I)*ZPART2_HAT
          ZP3_HAT = ZP3_HAT + 0.75_JPRB/Z_KVAL(I)**2*ZPART2_HAT
          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - 0.75_JPRB*ZP3/Z_KVAL(I)**3*ZPART2_HAT
          ZPART2_HAT = 0.0_JPRB


          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - 0.5_JPRB*ZPART1/Z_KVAL(I)*ZPART1_HAT
          ZPART1_HAT = 0.0_JPRB


       ENDIF

       ZINT_LOW_HAT = 0.0_JPRB

       ZPART1 = EXP(-Z_KVAL(I)*(P_NR(I+1)-P_A(I_N)))
       ZPART2 = SQRT(P_NR(I+1)-P_A(I_N))/Z_KVAL(I)
       ZPART3 = ZP2 + ZP3* (P_NR(I+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))

       ZPART1_HAT = ZPART1_HAT - ZPART2*ZPART3*ZINT_UP_HAT
       ZPART2_HAT = ZPART2_HAT - ZPART1*ZPART3*ZINT_UP_HAT
       ZPART3_HAT = ZPART3_HAT - ZPART1*ZPART2*ZINT_UP_HAT
       ZINT_UP_HAT = ZINT_UP_HAT

       ZP2_HAT = ZP2_HAT + ZPART3_HAT
       ZP3_HAT = ZP3_HAT + (P_NR(I+1)-P_A(I_N)+1.5_JPRB/Z_KVAL(I))*ZPART3_HAT
       P_NR_HAT(I+1) = P_NR_HAT(I+1) + ZP3*ZPART3_HAT
       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - ZP3*1.5_JPRB/Z_KVAL(I)**2*ZPART3_HAT
       ZPART3_HAT = 0.0_JPRB

       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) -ZPART2/Z_KVAL(I)*ZPART2_HAT
       P_NR_HAT(I+1) = P_NR_HAT(I+1) + 0.5_JPRB*ZPART2/(P_NR(I+1)-P_A(I_N))*ZPART2_HAT
       ZPART2_HAT = 0.0_JPRB


       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - ZPART1*(P_NR(I+1)-P_A(I_N))*ZPART1_HAT
       P_NR_HAT(I+1) = P_NR_HAT(I+1) - ZPART1*Z_KVAL(I)*ZPART1_HAT
       ZPART1_HAT = 0.0_JPRB


       ZPART1 = Z_ROOT_PI/SQRT(Z_KVAL(I))
       ZPART2 = ZP1 + 0.5_JPRB/Z_KVAL(I)*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))
       ZPART3 = ZERF_UP

       ZPART1_HAT = ZPART1_HAT + ZPART2*ZPART3*ZINT_UP_HAT
       ZPART2_HAT = ZPART2_HAT + ZPART1*ZPART3*ZINT_UP_HAT
       ZPART3_HAT = ZPART3_HAT + ZPART1*ZPART2*ZINT_UP_HAT
       ZINT_UP_HAT = 0.0_JPRB


       ZERF_UP_HAT = ZERF_UP_HAT + ZPART3_HAT
       ZPART3_HAT = 0.0_JPRB


      ! check

       ZP1_HAT = ZP1_HAT + ZPART2_HAT
       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) -0.5_JPRB/Z_KVAL(I)**2*(ZP2+1.5_JPRB*ZP3/Z_KVAL(I))*ZPART2_HAT
       ZP2_HAT = ZP2_HAT + 0.5_JPRB/Z_KVAL(I)*ZPART2_HAT
       ZP3_HAT = ZP3_HAT + 0.75_JPRB/Z_KVAL(I)**2*ZPART2_HAT
       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - 0.75_JPRB*ZP3/Z_KVAL(I)**3*ZPART2_HAT
       ZPART2_HAT = 0.0_JPRB

       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) - 0.5_JPRB*ZPART1/Z_KVAL(I)*ZPART1_HAT
       ZPART1_HAT = 0.0_JPRB


! calculation on zp1,zp2,zp3


       IF ( I < K_NLEV-1 .AND. ZED(I) > RINT_HEIGHT) THEN

! calculate ZP3

          ZUVAL =  Z_BETA(I)/Z_TEMP_MID(I) ! convenient variable for layer.

          ZUVAL_HAT = ZUVAL_HAT + 0.5_JPRB*Z_KVAL(I)**2*ZP3_HAT
          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) + ZUVAL*Z_KVAL(I)*ZP3_HAT
          ZP3_HAT = 0.0_JPRB

! calculate ZP2

          ZPART1 = Z_KVAL(I)*ZUVAL
          ZPART2 = Z_KVAL(I)*(P_A(I_N)-Z_NR_MID(I))-1.0_JPRB

          ZPART1_HAT = ZPART1_HAT + ZPART2*ZP2_HAT
          ZPART2_HAT = ZPART2_HAT + ZPART1*ZP2_HAT
          ZP2_HAT = 0.0_JPRB

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) +(P_A(I_N)-Z_NR_MID(I))*ZPART2_HAT
          Z_NR_MID_HAT(I) = Z_NR_MID_HAT(I) -Z_KVAL(I)*ZPART2_HAT
          ZPART2_HAT = 0.0_JPRB

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) +ZUVAL*ZPART1_HAT
          ZUVAL_HAT = ZUVAL_HAT + Z_KVAL(I)*ZPART1_HAT
          ZPART1_HAT = 0.0_JPRB

! calculate ZP1

          ZPART1 = ZUVAL
          ZPART2 = 0.5_JPRB*Z_KVAL(I)*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I)) -(P_A(I_N)-Z_NR_MID(I))

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) + (1.0_JPRB + ZPART1*ZPART2)*ZP1_HAT
          ZPART1_HAT = ZPART1_HAT + Z_KVAL(I)*ZPART2*ZP1_HAT
          ZPART2_HAT = ZPART2_HAT + Z_KVAL(I)*ZPART1*ZP1_HAT
          ZP1_HAT = 0.0_JPRB

          Z_KVAL_HAT(I) = Z_KVAL_HAT(I) + &
        & 0.5_JPRB*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I))*ZPART2_HAT
          Z_NR_MID_HAT(I) = Z_NR_MID_HAT(I) - &
        & Z_KVAL(I)*(P_A(I_N)-Z_NR_MID(I))*ZPART2_HAT
          Z_DVAL_HAT(I) = Z_DVAL_HAT(I) - 0.5_JPRB*Z_KVAL(I)*ZPART2_HAT
          Z_NR_MID_HAT(I) = Z_NR_MID_HAT(I)+ZPART2_HAT
          ZPART2_HAT = 0.0_JPRB

          ZUVAL_HAT = ZUVAL_HAT + ZPART1_HAT
          ZPART1_HAT = 0.0_JPRB

          Z_BETA_HAT(I) = Z_BETA_HAT(I) + ZUVAL_HAT/Z_TEMP_MID(I)
          Z_TEMP_MID_HAT(I) = Z_TEMP_MID_HAT(I) - ZUVAL/Z_TEMP_MID(I)*ZUVAL_HAT
          ZUVAL_HAT = 0.0_JPRB


       ENDIF

       Z_KVAL_HAT(I) = Z_KVAL_HAT(I) + ZP1_HAT
       ZP1_HAT = 0.0_JPRB
       ZP2_HAT = 0.0_JPRB
       ZP3_HAT = 0.0_JPRB


! ajoint of erfs


       IF (I == IBOT) THEN

       ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)

       Z_TUP_HAT = Z_TUP_HAT + &
    & (0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*  &
   &   EXP(-(Z_TUP*Z_TUP))*2.0_JPRB*Z_TUP*ZERF_UP_HAT

       ZT_HAT = ZT_HAT - &
     & (0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*   &
     & EXP(-(Z_TUP*Z_TUP))*ZERF_UP_HAT

       ZERF_UP_HAT = 0.0_JPRB

       Z_TUP_HAT = Z_TUP_HAT - ZT/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*ZT_HAT
       ZT_HAT = 0.0_JPRB


       ZERF_LOW_HAT = 0.0_JPRB


       ELSEIF (I > IBOT .AND. I < K_NLEV-1) THEN

! upper

       ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TUP)

       Z_TUP_HAT = Z_TUP_HAT + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*  &
      &EXP(-(Z_TUP*Z_TUP))*2.0_JPRB*Z_TUP*ZERF_UP_HAT

       ZT_HAT = ZT_HAT - &
      &(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)*   &
      &EXP(-(Z_TUP*Z_TUP))*ZERF_UP_HAT

       ZERF_UP_HAT = 0.0_JPRB

       Z_TUP_HAT = Z_TUP_HAT - ZT/(1.0_JPRB+0.47047_JPRB*Z_TUP)*0.47047_JPRB*ZT_HAT
       ZT_HAT = 0.0_JPRB

! lower

       ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)

       Z_TLOW_HAT = Z_TLOW_HAT + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*  &
      &EXP(-(Z_TLOW*Z_TLOW))*2.0_JPRB*Z_TLOW*ZERF_LOW_HAT

       ZT_HAT = ZT_HAT - &
      &(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)* &
      &EXP(-(Z_TLOW*Z_TLOW))*ZERF_LOW_HAT

      ZERF_LOW_HAT = 0.0_JPRB

      Z_TLOW_HAT = Z_TLOW_HAT - ZT/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*ZT_HAT
      ZT_HAT = 0.0_JPRB


      ELSE

! includes extrapolation

      ZT = 1.0_JPRB/(1.0_JPRB+0.47047_JPRB*Z_TLOW)

       Z_TLOW_HAT = Z_TLOW_HAT + &
      &(0.3480242_JPRB-(0.0958798_JPRB-0.7478556_JPRB*ZT)*ZT)*ZT*  &
      &EXP(-(Z_TLOW*Z_TLOW))*2.0_JPRB*Z_TLOW*ZERF_LOW_HAT

       ZT_HAT = ZT_HAT - &
      &(0.3480242_JPRB-(0.1917596_JPRB-2.2435668_JPRB*ZT)*ZT)* &
      &EXP(-(Z_TLOW*Z_TLOW))*ZERF_LOW_HAT

      ZERF_LOW_HAT = 0.0_JPRB

      Z_TLOW_HAT = Z_TLOW_HAT - ZT/(1.0_JPRB+0.47047_JPRB*Z_TLOW)*0.47047_JPRB*ZT_HAT
      ZT_HAT = 0.0_JPRB


      ZERF_UP_HAT = 0.0_JPRB


      ENDIF


      IF (I > IBOT) THEN

      Z_KVAL_HAT(I) = &
       & Z_KVAL_HAT(I) + 0.5_JPRB*(P_NR(I)-P_A(I_N))/Z_TLOW*Z_TLOW_HAT

      P_NR_HAT(I) = &
       & P_NR_HAT(I) + 0.5_JPRB*Z_KVAL(I)/Z_TLOW*Z_TLOW_HAT

      Z_TLOW_HAT = 0.0_JPRB

      ENDIF

      Z_TLOW_HAT = 0.0_JPRB

! limits used in the error function

      Z_KVAL_HAT(I) = &
    & Z_KVAL_HAT(I) + 0.5_JPRB*(P_NR(I+1)-P_A(I_N))/Z_TUP*Z_TUP_HAT

      P_NR_HAT(I+1) = &
    & P_NR_HAT(I+1) + 0.5_JPRB*Z_KVAL(I)/Z_TUP*Z_TUP_HAT

      Z_TUP_HAT = 0.0_JPRB

    ENDIF

    P_REFRAC_HAT(I) = P_REFRAC_HAT(I) + Z_REF_LOW_HAT

    Z_REF_LOW_HAT = 0.0_JPRB

    P_NR_HAT(I) = P_NR_HAT(I) + Z_NR_LOW_HAT

    Z_NR_LOW_HAT = 0.0_JPRB


  ENDDO

  P_ALPHA_HAT(I_N) = 0.0_JPRB

ENDDO

! Adjoint of K values

DO I=K_NLEV-1,JBOT,-1


! new maximum kval

  IF (Z_KVAL_SAVE(I) > (0.157_JPRB/P_REFRAC(I))) THEN

! maximum size of kval

     P_REFRAC_HAT(I) = P_REFRAC_HAT(I) - 0.157_JPRB/P_REFRAC(I)**2*Z_KVAL_HAT(I)

     Z_KVAL_HAT(I) = 0.0_JPRB

  ENDIF

! new dval bit

  P_NR_HAT(I) = P_NR_HAT(I) +2.0_JPRB*(P_NR(I) -Z_NR_MID(I))*Z_DVAL_HAT(I)
  Z_NR_MID_HAT(I) = Z_NR_MID_HAT(I) - 2.0_JPRB*(P_NR(I) -Z_NR_MID(I))*Z_DVAL_HAT(I)
  Z_DVAL_HAT(I) = 0.0_JPRB

! temp gradient

  IF ((P_NR(I+1) - P_NR(I)) > 1.0_JPRB) THEN

     P_TEMP_HAT(I+1) = P_TEMP_HAT(I+1) + Z_BETA_HAT(I)/(P_NR(I+1) - P_NR(I))
     P_TEMP_HAT(I  ) = P_TEMP_HAT(I  ) - Z_BETA_HAT(I)/(P_NR(I+1) - P_NR(I))

     P_NR_HAT(I+1) = P_NR_HAT(I+1) - Z_BETA(I)/(P_NR(I+1) - P_NR(I))*Z_BETA_HAT(I)
     P_NR_HAT(I  ) = P_NR_HAT(I  ) + Z_BETA(I)/(P_NR(I+1) - P_NR(I))*Z_BETA_HAT(I)
     Z_BETA_HAT(I) = 0.0_JPRB

  ELSE

     P_TEMP_HAT(I+1) = P_TEMP_HAT(I+1) + Z_BETA_HAT(I)
     P_TEMP_HAT(I  ) = P_TEMP_HAT(I  ) - Z_BETA_HAT(I)
     Z_BETA_HAT(I) = 0.0_JPRB

  ENDIF

  P_TEMP_HAT(I)   = P_TEMP_HAT(I) + 0.5_JPRB*Z_TEMP_MID_HAT(I)
  P_TEMP_HAT(I+1) = P_TEMP_HAT(I+1) + 0.5_JPRB*Z_TEMP_MID_HAT(I)
  Z_TEMP_MID_HAT(I) = 0.0_JPRB

  P_NR_HAT(I)   = P_NR_HAT(I)   + 0.5_JPRB*Z_NR_MID_HAT(I)
  P_NR_HAT(I+1) = P_NR_HAT(I+1) + 0.5_JPRB*Z_NR_MID_HAT(I)
  Z_NR_MID_HAT(I) = 0.0_JPRB


  IF (Z_KVAL_SAVE(I) > 1.0E-6_JPRB) THEN

    P_NR_HAT(I) = P_NR_HAT(I) + &
     & Z_KVAL(I)/MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I)))*Z_KVAL_HAT(I)

    P_NR_HAT(I+1) = P_NR_HAT(I+1) - &
     & Z_KVAL(I)/MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I)))*Z_KVAL_HAT(I)

    P_REFRAC_HAT(I) = P_REFRAC_HAT(I) + &
     & Z_KVAL_HAT(I)/(P_REFRAC(I)*MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I))))

    P_REFRAC_HAT(I+1) = P_REFRAC_HAT(I+1) - &
     & Z_KVAL_HAT(I)/(P_REFRAC(I+1)*MAX(1.0_JPRB,(P_NR(I+1)-P_NR(I))))

  ENDIF

  Z_KVAL_HAT(I) = 0.0_JPRB

ENDDO

P_ALPHA_HAT(:) = 0.0_JPRB
Z_KVAL_HAT(:)  = 0.0_JPRB

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHAAD',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHAAD
