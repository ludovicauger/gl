SUBROUTINE GPSCALC_ALPHA(K_NOBS,K_NLEV,P_ROC,P_A,P_REFRAC,P_NR,P_Z,P_TEMP,P_ALPHA,P_N, &
                       & P_DNDZ,P_D2NDZ2,K_LEVM,LD_QC1,LD_QC2,P_PWT)

!**** *gpscalc_alpha* - part of the GPSRO observation operator.

!     S. Healy             ECMWF          2004/10/26
!     Based on a EUMETSAT GRAS-SAF routine that was Dr'd automatically by the CY27 merge.

!     PURPOSE
!     -------
!     It evaluates the bending angle integral
!     as well as the refractivity and refractivity vertical gradient
!     and the second order derivative d2N/dz2
!     given an impact parameter.

!**   INTERFACE
!     ---------

!     CALL gpscalc_alpha(K_NOBS,K_NLEV,P_A,P_REFRAC,P_NR,P_Z,P_ALPHA,P_N, &
!                        P_DNDZ,P_D2NDZ2,K_LEVM,LD_QC1,LD_QC2

!     WHERE K_NOBS   =  number of observed bending angles
!           K_NLEV   =  number of full model levels
!           P_A      =  impact parameter values
!           P_RERAC  =  refractivity on the full model levels
!           P_NR     =  refractive index*radius on the full model levels
!           P_Z      =  geometric heights of the full model levels
!           P_TEMP   =  Temp. on model levels.
!           P_ALPHA  =  bending angles at impact parameter P_A
!           P_N      =  refractivity at impact parameter P_A
!           P_DNDZ   =  refrac. vertical gradient at impact parameter P_A
!           P_D2NDZ2 =  2nd derivative of refractivity w.r.t hgt in the layer
!           K_LEVM   =  number of the model layer where lies the obs
!           LD_QC1   =  flag which indicates whether the 1st order derivative
!                       of refrac. w.r.t. height stays within allowed bounds
!           LD_QC2   =  flag which indicates whether the 2nd order derivative
!                       of refrac. w.r.t. height stays within allowed bounds


!     gpscalc_alpha is called from gpsro_op

!**   METHOD
!
!     1) calculate the exponential decay of refractivity with nr between model levels
!     2) evaluates the bending angle integral for each impact parameter

!**   EXTERNALS
!     ---------
!     1) fcserf calculates the Gaussian error function

!**   MODIFICATIONS
!     -------------
!     Sean Healy      2004/10/26 : Original
!     Sean Healy      2007/11/12 : Removal of error function calls.
!     Paul Poli       2006/09/12 : Added output of P_N, P_DNDZ, K_LEVM
!     Paul Poli       2006/11/09 : Added output of P_D2NDZ2,LD_QC1,LD_QC2
!     Sean Healy      2010/03/26 : Introduced maximum refractivity gradient
!     Sean Healy      2010/11/26 : store P_PWT for estimating pressure at ob
!     Sean Healy      2013/02/08 : Changes to integral for linear temp. gradient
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_NR(K_NLEV) ! index * radius product
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_Z(K_NLEV)  ! geometric height
REAL(KIND=JPRB)   ,INTENT(IN)    :: P_TEMP(K_NLEV)  ! Temperature
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_ALPHA(K_NOBS) ! bending angle
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_N(K_NOBS) ! refractivity
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_DNDZ(K_NOBS) ! refrac. vertical gradient
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_D2NDZ2(K_NOBS) ! 2nd order derivative
INTEGER(KIND=JPIM),INTENT(OUT)   :: K_LEVM(K_NOBS) ! model layer number
LOGICAL           ,INTENT(OUT)   :: LD_QC1(K_NOBS), LD_QC2(K_NOBS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_PWT(K_NOBS) !

! local variables

INTEGER(KIND=JPIM) :: I,I_N,IBOT,JBOT,I_KBOT                ! counters
REAL(KIND=JPRB) :: Z_KVAL(K_NLEV-1)                         ! decay rates
REAL(KIND=JPRB) :: Z_NR_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_TEMP_MID(K_NLEV)
REAL(KIND=JPRB) :: Z_BETA(K_NLEV)
REAL(KIND=JPRB) :: Z_DVAL(K_NLEV)                           !
REAL(KIND=JPRB) :: Z_LVAL(K_NLEV)                           ! dn/dz value
REAL(KIND=JPRB) :: Z_MVAL(K_NLEV-1)                         ! d2n/dz2 value
REAL(KIND=JPRB) :: Z_ROOT_2A, Z_ROOT_PI                     ! sqrt(2*a), sqrt(pi)
REAL(KIND=JPRB) :: Z_REF_LOW                                ! lower refractivity value
REAL(KIND=JPRB) :: Z_INDREF_LOW                             ! lower refractive index value
REAL(KIND=JPRB) :: Z_NR_LOW                                 ! lower nr value
REAL(KIND=JPRB) :: Z_TUP,Z_TLOW
REAL(KIND=JPRB) :: ZDN_DX                                   ! used when gradient +ve
REAL(KIND=JPRB) :: Z_DALPHA                                 ! change in bending angle
REAL(KIND=JPRB) :: ZERF_UP,ZERF_LOW,ZT                      ! new variables to remove eff func.call
REAL(KIND=JPRB) :: ZINT_UP,ZINT_LOW, ZDIFF_INT              !
REAL(KIND=JPRB) :: ZP1, ZP2, ZP3
REAL(KIND=JPRB) :: ZED(K_NLEV)                              ! impact height
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA',0,ZHOOK_HANDLE)

! set impact heights

ZED(:) = P_NR(:) - P_ROC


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
  Z_KVAL(I) = MAX(1.0E-6_JPRB,Z_KVAL(I))

! introduce maximum refractivity gradient SBH

  Z_KVAL(I) = MIN(Z_KVAL(I), (0.157_JPRB/P_REFRAC(I)))

  Z_LVAL(I) = (P_REFRAC(I+1)-P_REFRAC(I)) / &
   & MAX(1.0_JPRB,(P_Z(I+1)-P_Z(I)))


 ! for extra refractivity terms

  Z_NR_MID(I)   = 0.5_JPRB*(P_NR(I) + P_NR(I+1))

  Z_TEMP_MID(I) = 0.5_JPRB*(P_TEMP(I) + P_TEMP(I+1))

  Z_BETA(I)     = (P_TEMP(I+1) - P_TEMP(I))/ &
  &MAX(1.0_JPRB,((P_NR(I+1) - P_NR(I))))

  Z_DVAL(I) = (P_NR(I) -Z_NR_MID(I))**2

ENDDO

Z_LVAL(K_NLEV)=Z_LVAL(K_NLEV-1)

! calculate the second order derivative

DO I=JBOT,K_NLEV-1

  Z_MVAL(I) = (Z_LVAL(I+1)-Z_LVAL(I)) / &
   & MAX(1.0_JPRB,(P_Z(I+1)-P_Z(I)))

ENDDO

! now calculate the bending angle, refractivity and refractivity vertical
! gradient values

P_ALPHA(:) = RMDI
P_N(:)     = RMDI
P_DNDZ(:)  = RMDI
P_D2NDZ2(:)= RMDI
K_LEVM(:)  = 0
LD_QC1(:)  = .TRUE.
LD_QC2(:)  = .TRUE.
P_PWT(:)   = RMDI   !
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

  P_ALPHA(I_N) = 0.0_JPRB

  DO I = IBOT, K_NLEV-1

    IF ( I == IBOT) THEN

      Z_REF_LOW = P_REFRAC(IBOT)*EXP(-Z_KVAL(IBOT)*(P_A(I_N)-P_NR(IBOT)))
      Z_NR_LOW = P_A(I_N)
      Z_INDREF_LOW = 1.0_JPRB+1.0E-6_JPRB*Z_REF_LOW
      P_DNDZ(I_N) = 1.0_JPRB / ( (P_NR(IBOT+1)-P_NR(IBOT))/ &
          & (LOG(P_REFRAC(IBOT+1)/P_REFRAC(IBOT))*Z_REF_LOW* &
          &  Z_INDREF_LOW) - &
          & 1.0E-6_JPRB*P_A(I_N)/Z_INDREF_LOW/Z_INDREF_LOW )
      P_D2NDZ2(I_N) = Z_MVAL(IBOT)
      P_N(I_N)    = Z_REF_LOW
      K_LEVM(I_N) = IBOT

! for estimating the pressure at the ob.

      P_PWT(I_N) = (P_NR(IBOT+1)-P_A(I_N))/MAX(1.0_JPRB,(P_NR(IBOT+1)-P_NR(IBOT)))
      P_PWT(I_N) = MIN(MAX(P_PWT(I_N),0.0_JPRB),1.0_JPRB)


      LD_QC1(I_N) = LD_QC1(I_N).AND. &
                 & (Z_LVAL(IBOT)<-0.001E-3).AND. &
                 & (Z_LVAL(IBOT)/=RMDI).AND. &
                 & (Z_LVAL(I)/=0.)

    ENDIF

! now used for all levels

    Z_REF_LOW = P_REFRAC(I)
    Z_NR_LOW  = P_NR(I)


    LD_QC1(I_N) = LD_QC1(I_N).AND.(Z_LVAL(I)>-50.E-3)
    LD_QC2(I_N) = LD_QC2(I_N).AND.(Z_MVAL(I)>=-100.E-6).AND. &
              &  (Z_MVAL(I)<=100.E-6)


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

       P_ALPHA(I_N) = P_ALPHA(I_N) + Z_DALPHA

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

       IF ( I < K_NLEV-1 .AND. ZED(I) > RINT_HEIGHT) THEN  ! no correction below 10 km

! below the model top


          ZP1 = Z_KVAL(I)*(1.0_JPRB + Z_BETA(I)/Z_TEMP_MID(I)* &
      & (0.5_JPRB*Z_KVAL(I)*((P_A(I_N)-Z_NR_MID(I))**2 - Z_DVAL(I)) -(P_A(I_N)-Z_NR_MID(I))))


          ZP2 = &
        & Z_KVAL(I)*Z_BETA(I)/Z_TEMP_MID(I)*(Z_KVAL(I)*(P_A(I_N)-Z_NR_MID(I))-1.0_JPRB)


          ZP3 =  &
        & 0.5_JPRB*Z_KVAL(I)**2*Z_BETA(I)/Z_TEMP_MID(I)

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

       P_ALPHA(I_N) = P_ALPHA(I_N) + Z_DALPHA

    ENDIF

  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('GPSCALC_ALPHA',1,ZHOOK_HANDLE)

END SUBROUTINE GPSCALC_ALPHA
