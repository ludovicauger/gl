      SUBROUTINE GRTEST(SIMUL,SCAPR,KDIM,PX,PF,PG,PDXINI,KNBMAX)

!***   *GRTEST* - Test of the cost-function and its gradient

!     Explicit arguments : (all input)
!     --------------------
!  SIMUL : External simulator with following interface:
!    subroutine SIMUL(KI,KDIM,ZX,ZF,ZG,KIT)
!    integer, intent(in) :: KI,KD,KIT    ! unused var, dimension, index
!    real, intent(in) :: ZX(KDIM)      ! vector X
!    real, intent(out) :: ZF,ZG(KDIM)  ! cost J(X), gradJ(X)
!  SCAPR : External scalar product with following interface:
!    subroutine SCAPR(KDIM,ZX,ZY,ZP)
!    integer, intent(in) :: KDIM            ! dimension
!    real, intent(in) :: ZX(KDIM),ZY(KDIM)  ! vectors X and Y
!    real, intent(out) :: ZP                ! inner product <X,Y>
!  KDIM : input space dimension
!  PX(KDIM) : point X at which the testing will be done
!  PF : precomputed value of cost function J at point X
!  PG(KDIM) : precomputed vector gradJ at point X
!  PDXINI : initial size for the test perturbation
!  KNBMAX : max number of test steps allowed

!     Externals : SCALAI, SCAPR dummy arguments of this subroutine
!     -----------

!     Method :
!     --------
!     The aim is to characterize mathematically the cost-function J on a
!  line in the KDIM-dimensional space defined by point X and direction H.
!  Arbitrarily H is defined by -gradJ(X), the useful direction for
!  minimization. Let us denote by f the real function f(a)=J(X+a.H). A
!  sequence of characteristic quantities are computed and displayed for
!  various values of a :
!           a=PDX, PDX*10, PDX*100 ... PDX*10**KNBMAX
!  The sequence is prematuraly terminated if f(a)-f(0) changes of sign,
!  which normally indicates we are overshooting the minimum of f (assuming
!  J is convex and H points downwards the slope of J). The characteristic
!  quantities TC0,T1,TC1,T2... test increasingly high orders of regularity.
!  Refer to the comments below for the explanation of each quantity.
!    Owing to numerical truncation errors, the tests normally fail for very 
!  small perturbations. The maximum quality of the test results, even for a
!  bug-free simulator, is limited to a few digits, depending on the machine.

!     Reference : 
!     -----------
!  Comments in this source code.
!  ECMWF Research Department documentation of the IFS
!     Modifications :
!     ---------------
!  87-10-15 M.Hamrud and P.Courtier ECMWF : Original version
!  95-11-30 F.Bouttier ECMWF : f90 rewriting to test quadraticity/convexity,
!                              distinguish gradient and perturbation concepts,
!                              do the test even if gradJ=0
!  97-08    T. Bergot : no test if L801TL=T (cost function never changes!)
!-----------------------------------------------------------------------------
      USE YOMVRTL
      IMPLICIT LOGICAL(L)

!       Interface
      EXTERNAL SIMUL,SCAPR
      INTEGER, INTENT(IN) :: KDIM,KNBMAX
      REAL, INTENT(IN) ::  PX(KDIM),PF,PG(KDIM),PDXINI
!       Main local variables
      REAL ZH(KDIM)                                            ! test direction
      REAL ZABUF(0:KNBMAX),ZFABUF(0:KNBMAX),ZDFABUF(0:KNBMAX)  ! test storage
      REAL ZY(KDIM),ZFY,ZGY(KDIM)          ! perturbed X, J(X), gradJ(X)
      REAL ZF0,ZDF0,ZA,ZFA,ZDFA,ZB,ZFB     ! f(0),df(0),a,f(a),df(a),f(b),df(b)
      REAL ZTC0,ZT1,ZTC1,ZTC1A,ZT2,ZTC2,ZTF2,ZT3    ! regularity test functions
      REAL ZAL,ZFAL,ZBL,ZFBL,ZTF2L         ! last a,f(a),b,f(b),TF2-test
      REAL ZTC00,ZTC02,ZTC10,ZTC12         ! first (i.e. small-scale) tests
      REAL ZERMIN,ZT1TST,ZT2SMA,ZREF
      INTEGER IOUT,ITEST,IBEST,IDIG,JJ

!         1. Initializations
!            ---------------

!       printing output unit number
      IOUT=6
      WRITE(IOUT,*) 'GRTEST: TEST COST-FUNCTION AND ITS GRADIENT'
      IF(PDXINI.LT.EPSILON(PDXINI))THEN
        WRITE(IOUT,*) ' ERROR GRTEST, PDXINI=',PDXINI
        CALL ABOR1(' ERROR PDXINI IN GRTEST ')
      ENDIF
      IF (L801TL) THEN
        WRITE(IOUT,*) ' ERROR GRTEST : L801TL true !!'
        WRITE(IOUT,*) 'trajectory never changes..., ie'
        WRITE(IOUT,*) 'cost function never changes!! no test!!'
        CALL ABOR1(' Error L801TL in grtest ')
!L801TL=.FALSE.
      ENDIF

!          1.1 Define perturbation direction ZH

      WRITE(IOUT,*) 'The test direction is the opposite ',
     &              'of the gradient'
      ZH(:)=-PG(:)

!          1.2 Set function f value and derivative at origin

      ZF0=PF
      CALL SCAPR(KDIM,PG,ZH,ZDF0)
      WRITE(IOUT,*) 'GRTEST F(0)=',ZF0,' DF(0)=',ZDF0
      IF(ZDF0.GT.0.)
     &    WRITE(IOUT,*) 'GRTEST Warning, DF should be negative'
      IF(ABS(ZDF0).LT.SQRT(EPSILON(ZDF0)))THEN
        WRITE(IOUT,*) 'GRTEST WARNING, DERIVATIVE IS TOO SMALL'
      ENDIF
 

!       2. Loop on test point
!          ------------------

      ITEST=0
      TSTLOOP : DO 
        ZA=PDXINI*(10.**ITEST)
        IF(ZA.LE.SQRT(TINY(ZA))) 
     &    CALL ABOR1('GRTEST INTERNAL ERROR ZA<EPS')
        WRITE(IOUT,*) 'GRTEST TEST NO.',ITEST+1,' ALPHA=',ZA

!           2.1 Compute f and df at new point y=x+a.h

        ZY(:)=PX(:)+ZA*ZH(:)
        WRITE(IOUT,*) '   calling simulator...'
        CALL SIMUL(4,KDIM,ZY,ZFY,ZGY,ITEST+1)
        ZFA=ZFY
        CALL SCAPR(KDIM,ZGY,ZH,ZDFA)
        WRITE(IOUT,*) '   results from simulator with ALPHA=',ZA,' :'
        WRITE(IOUT,*) 'GRTEST F(a)=',ZFA,' DF(a)=',ZDFA
        ZABUF(ITEST)=ZA
        ZFABUF(ITEST)=ZFA
        ZDFABUF(ITEST)=ZDFA

!          2.2 Quantity TC0=f(a)/f(0)-1

!         if f is continuous then TC0->1 at origin,
!         at least linearly with a.

        IF(ABS(ZF0).LT.TINY(ZF0))THEN
!           do not compute T1 in this unlikely case
          WRITE(IOUT,*) 'GRTEST Warning: ZF0 is suspiciously small.'
          WRITE(IOUT,*) 'GRTEST F(a)-F(0)=',ZFA-ZF0
        ELSE
          ZTC0=ZFA/ZF0-1.
          WRITE(IOUT,*) 'GRTEST continuity TC0=',ZTC0
        ENDIF
!                           f(a)-f(0)
!          2.3 Quantity T1=-----------
!                            a.df(0)

!         if df is the gradient then T1->1 at origin,
!         linearly with a. T1 is undefined if df(0)=0.
        IF(ABS(ZA*ZDF0).LT.SQRT(TINY(ZF0)))THEN
          WRITE(IOUT,*) 'GRTEST Warning: could not compute ',
     &      'gradient test T1, a.df(0)=',ZA*ZDF0
        ELSE
          ZT1=(ZFA-ZF0)/(ZA*ZDF0)
          WRITE(IOUT,*) 'GRTEST gradient T1=',ZT1
        ENDIF

!         2.4 Quantity TC1=( f(a)-f(0)-a.df(0) )/a

!         if df is the gradient and df is continuous,
!         then TC1->0 linearly with a.
        ZTC1=(ZFA-ZF0-ZA*ZDF0)/ZA
        WRITE(IOUT,*) 'GRTEST grad continuity TC1=',ZTC1

!         2.5 Quantity T2=( f(a)-f(0)-a.df(0) )*2/a**2

!         if d2f exists then T2 -> d2f(0) linearly with a.
        ZT2=(ZFA-ZF0-ZA*ZDF0)*2./(ZA**2)
        WRITE(IOUT,*) 'GRTEST second derivative T2=',ZT2

!         2.6 Quantity TC1A=df(a)-df(0)

!         if df is the gradient in a and df is continuous,
!         then TC1A->0 linearly with a.
        ZTC1A=ZDFA-ZDF0
        WRITE(IOUT,*) 'GRTEST a-grad continuity TC1A=',ZTC1A

!         2.7 Quantity TC2=( 2(f(0)-f(a))+ a(df(0)+df(a))/a**2

!         if f is exactly quadratic, then TC2=0, always: numerically
!         it has to -> 0 when a is BIG. Otherwise TC2->0 linearly for
!         small a is trivially implied by TC1A and T2.
        ZTC2=(2.*(ZF0-ZFA)+ZA*(ZDF0+ZDFA))/(ZA**2)
        WRITE(IOUT,*) 'GRTEST quadraticity TC2=',ZTC2

!         2.7 Quantity T3=( 2(f(0)-f(a)) + a (df(0)+df(a)) )*6/a**3

!         if d3f exists then T3-> d3f(0) linearly with a.
!         (you don't believe it ? Eliminate d2f(0) between Taylor
!         formulae for f(a) and df(a) in the vicinity of 0).
!         Corollary: if f is quadratic then T3->0 linearly with a.
!         Warning: this quantity is truncation error-prone.
        ZT3=(2.*(ZF0-ZFA)+ZA*(ZDF0+ZDFA))*6./(ZA**3)
        WRITE(IOUT,*) 'GRTEST third derivative T3=',ZT3

!                           2   f(0)-f(b)   f(a)-f(b)
!         2.8 Quantity TF2=---( --------- + --------- )
!                           a       b          a-b
!         if 0, a and b are distinct and f is quadratic then
!         TF2=d2f, always. The estimate is most stable when a,b are big.
!         This test works only after two loops, but it is immune against
!         gradient bugs. 
        IF(ITEST.GE.1)THEN
          ZB=ZABUF(ITEST-1)
          ZFB=ZFABUF(ITEST-1)
          IF((ZB.EQ.ZA).OR.(ZA.EQ.0.).OR.(ZB.EQ.0))THEN
            WRITE(IOUT,*) 'GRTEST ERROR A=',ZA,' B=',ZB
            CALL ABOR1('GRTEST NULL PERTURBATION(S)')
          ENDIF
          ZTF2=2./ZA*((ZF0-ZFB)/ZB+(ZFA-ZFB)/(ZA-ZB))
          WRITE(IOUT,*) 'GRTEST convexity ZTF2=',ZTF2
        ENDIF

!          2.9 End loop

        IF( (ITEST.GT.1) .AND. ( ZDF0*(ZFA-ZF0).LT.0.) )THEN
          WRITE(IOUT,*) 'GRTEST PREMATURE END, cost function ',
     &        'variations disagree with initial gradient.'
          EXIT TSTLOOP
        ENDIF
        IF(ITEST.EQ.KNBMAX-1)THEN
          WRITE(IOUT,*) 'GRTEST End, max number of tests reached.'
          EXIT TSTLOOP
        ENDIF
        ITEST=ITEST+1
      ENDDO TSTLOOP
      WRITE(IOUT,*) 'GRTEST ',ITEST+1,' tests have been performed.'

!          3. Comment on the results

!       less than 4 tests -> bad gradient or too small PDXINI
!       TC0(0)/TC0(2)<.011 -> df looks continuous
!       item with (T1<1 and 1-T1 is min) = best grad test item
!       TC1(bgti)/TC1(bgti+2)<.011 -> df looks continuous
!       T2(bgti+2) = Taylor d2f estimate(small-scale)
!       log10(1-T1) at bgti = gradient quality
!       T2(last) = Taylor d2f estimate (large-scale)
!       TF2(last)= finite-difference d2f estimate (large-scale)
!       TC3(last)= Taylor d3f estimate (large-scale)
!       reldif(TF2(last),TF2(last-1)) = precision on quadraticity

!          3.1 Fundamental checks

      WRITE(IOUT,*) 'GRTEST TENTATIVE CONCLUSIONS :'
      IF(ITEST.LT.4)THEN
        WRITE(IOUT,*) 
     &  'GRTEST too few tests have been done to say anything.'
        WRITE(IOUT,*) 'GRTEST The gradient is bad, or the initial',
     &                ' test step (RDX) is too big or too small.'
      ELSE
        ZTC00=ABS(ZFABUF(0)-ZF0)
        ZTC02=ABS(ZFABUF(2)-ZF0)
        IF( ZTC00/ZABUF(0) .LE. 1.5*(ZTC02/ZABUF(2)) )THEN
          WRITE(IOUT,*) 'GRTEST function f looks continous.'
        ELSE
          WRITE(IOUT,*) 'GRTEST WARNING f does not look continuous',
     &         ' (perhaps truncation problem)'
        ENDIF

!          3.2 Gradient quality

        IBEST=-1
        IF(ABS(ZDF0).LT.SQRT(TINY(ZF0)))THEN
          WRITE(IOUT,*) 'GRTEST The gradient is 0, which is unusual !'
          ZTC10=ABS(ZFABUF(0)-ZF0)
          ZTC12=ABS(ZFABUF(2)-ZF0)
          IF( ZTC10/ZABUF(0)**2 .LE. 1.1*ZTC12/ZABUF(2)**2)THEN
            WRITE(IOUT,*) 'GRTEST The gradient looks good anyway.'
          ENDIF
        ELSE
!           Find best gradient test index (IBEST preinitialized before)
          ZERMIN=HUGE(ZERMIN)
          DO JJ=0,ITEST
            ZT1TST=(ZFABUF(JJ)-ZF0)/(ZABUF(JJ)*ZDF0)
            IF((ZT1TST.LT.1.).AND.((1.-ZT1TST).LT.ZERMIN))THEN
              IBEST=JJ
              ZERMIN=1.-ZT1TST
            ENDIF
          ENDDO
          IF(IBEST.EQ.-1)THEN
            WRITE(IOUT,*) 'GRTEST gradient test problem : bad ',
     &        'gradient, non-convex cost, or truncation errors ?'
          ELSE
            IDIG=INT(-LOG(ZERMIN+TINY(ZERMIN))/LOG(10.))
            WRITE(IOUT,*) 'GRTEST the best gradient test found has ',
     &        IDIG,' satisfactory digits.'
            IF(IDIG.LE.2)THEN
              WRITE(IOUT,*) 'GRTEST: THE GRADIENT IS TOO BAD TO USE.'
            ELSEIF(IDIG.LE.4)THEN
              WRITE(IOUT,*) 'GRTEST: THE GRADIENT IS SUSPICIOUS.'
            ELSEIF(IDIG.LE.6)THEN
              WRITE(IOUT,*) 'GRTEST: THE GRADIENT IS ACCEPTABLE.'
            ELSE
              WRITE(IOUT,*) 'GRTEST: THE GRADIENT IS EXCELLENT.'
            ENDIF
          ENDIF
          IF(IBEST.LE.ITEST-2)THEN
            ZTC10=ABS(ZFABUF(IBEST)-ZF0-ZABUF(IBEST)*ZDF0)
     &             /ZABUF(IBEST)
            ZTC12=ABS(ZFABUF(IBEST+2)-ZF0-ZABUF(IBEST+2)*ZDF0)
     &             /ZABUF(IBEST+2)
            IF(ZTC10/ZABUF(IBEST).LE. 1.1*ZTC12/ZABUF(IBEST+2) )THEN
              WRITE(IOUT,*) 'GRTEST Gradient convergence looks good.'
            ELSE
              WRITE(IOUT,*) 'GRTEST WARNING the gradient convergence',
     &         ' looks bad. Bug or truncation error ?'
            ENDIF
          ELSE
            WRITE(IOUT,*) 'GRTEST could not check grad convergence.'
          ENDIF
        ENDIF

!            3.3 Quadraticity

        IF((IBEST.NE.-1).AND.(IBEST.LT.ITEST-2))THEN
!           Use T2 no.ibest+2 because it seems the most stable one
          ZT2SMA=(ZFABUF(IBEST+2)-ZF0-ZABUF(IBEST+2)*ZDF0)
     &           *2./(ZABUF(IBEST+2)**2)
          WRITE(IOUT,*) 'GRTEST small-scale Taylor estimate of ',
     &           'd2f=',ZT2SMA
        ENDIF
!           Last T2/TC3 are still in ZT2/ZTC3
        WRITE(IOUT,*) 'GRTEST large-scale Taylor estimate of ',
     &           'd2f=',ZT2
        ZREF=(ABS(ZT2SMA)+ABS(ZT2))/2.
        IF(ZREF.GT.TINY(ZREF))THEN
          IF(ABS(ZT2SMA-ZT2)/ZREF.GT.1.E-4)THEN
            WRITE(IOUT,*) 'GRTEST WARNING: small- and large scale ',
     &       ' d2f estimates disagree.'
            WRITE(IOUT,*) 'GRTEST: PERHAPS NO SMALL-SCALE QUADRATICITY.'
          ENDIF
        ENDIF
        IF(ABS(ZT2).GT.SQRT(TINY(ZT2)))THEN
          WRITE(IOUT,*) 'GRTEST large-scale d3f/d2f=',ZT3/ZT2
          IDIG=INT(-LOG(ABS(ZT3/ZT2)+TINY(ZT3))/LOG(10.)+1.)
          WRITE(IOUT,*) 'GRTEST the Taylor quadraticity',
     &          ' test has ',IDIG,' satisfactory digits.'
          IF(IDIG.LE.2)THEN
            WRITE(IOUT,*) 'GRTEST: THE T-QUADRATICITY IS BAD.'
          ELSEIF(IDIG.LE.4)THEN
            WRITE(IOUT,*) 'GRTEST: THE T-QUADRATICITY IS SUSPICIOUS.'
          ELSEIF(IDIG.LE.6)THEN
            WRITE(IOUT,*) 'GRTEST: THE T-QUADRATICITY IS ACCEPTABLE.'
          ELSE
            WRITE(IOUT,*) 'GRTEST: THE T-QUADRATICITY IS EXCELLENT.'
          ENDIF
        ELSE
          WRITE(IOUT,*) 'GRTEST could not test Taylor quadraticity,',
     &      ' second derivative is too small (which is suspicious)'
        ENDIF

!         finite difference quadraticity test (gradient-free)
        ZAL=ZABUF(ITEST-1)
        ZFAL=ZFABUF(ITEST-1)
        ZBL=ZABUF(ITEST-2)
        ZFBL=ZFABUF(ITEST-2)
        ZTF2L=2./ZAL*((ZF0-ZFBL)/ZBL+(ZFAL-ZFBL)/(ZAL-ZBL))
        WRITE(IOUT,*) 'GRTEST compare two large-scale ',
     &      'finite-difference estimates of d2f :'
        WRITE(IOUT,*) 'GRTEST ',ZTF2L,' ',ZTF2
        ZREF=(ABS(ZTF2L)+ABS(ZTF2))/2.
        IF(ZREF.LT.TINY(ZREF))THEN
          WRITE(IOUT,*) 'GRTEST they are too small to decide whether ',
     &                  'they agree or not.'
        ELSE
          IDIG=INT(-LOG(ABS(ZTF2L-ZTF2)/ZREF+TINY(ZTF2))/LOG(10.)+1.)
          WRITE(IOUT,*) 'GRTEST the fin.dif. estimates of d2f ',
     &                  'have ',IDIG,' satisfactory digits.'
          IF(IDIG.LE.2)THEN
            WRITE(IOUT,*) 'GRTEST: THE FD-QUADRATICITY IS BAD.'
          ELSEIF(IDIG.LE.4)THEN
            WRITE(IOUT,*) 'GRTEST: THE FD-QUADRATICITY IS SUSPICIOUS.'
          ELSEIF(IDIG.LE.6)THEN
            WRITE(IOUT,*) 'GRTEST: THE FD-QUADRATICITY IS ACCEPTABLE.'
          ELSE
            WRITE(IOUT,*) 'GRTEST: THE FD-QUADRATICITY IS EXCELLENT.'
          ENDIF
        ENDIF

!          3.4 Third derivative

        WRITE(IOUT,*) 'GRTEST large-scale noisy Taylor ',
     &    'estimate of d3f=',ZT3

!       Close if(itest.lt.3)
      ENDIF

      WRITE(IOUT,*) 'GRTEST Goodbye.'
      RETURN
      END SUBROUTINE GRTEST


