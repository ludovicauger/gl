      SUBROUTINE COVOICR(PLO1,PLA1,KTY1,PLO2,PLA2,KTY2,PCOV)

!**** *COVOICR*  - Parameterization of 1 guess covariance

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOICR(PLO1,PLA1,KTY1,PLO2,PLA2,KTY2,PCOV)

!     Explicit arguments :
!     --------------------
!        input: PLO1,PLA1,KTY1 longitude,latitude,param typ for point 1
!               (see NCMVNM in the analysis doc:1=z,3=U,4=V)
!               PLO2,PLA2,KTY2 ditto for point 2
!        output: PCOV covariance between 1 and 2 (to be multiplied
!                by the height stderrors)

!     Implicit arguments :
!     --------------------
!        input : first-guess parameterization of correlations
!                RADINIT correlation le,gth
!                ERRTROP/ERREQUA ageostrophism latitudes

!     Method.
!     -------
!        1. Initializations of various constants
!        2. Computation depending on types

!     Externals.
!     ----------
!        Called by COVOICO

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-13 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,ROMEGA   ,RA       ,RG
      USE YOMKAL   , ONLY : RADINIT  ,ERRTROP  ,ERREQUA  ,LOICR
      USE YOMANCS  , ONLY : RADIANS  ,RDEGREES

      IMPLICIT LOGICAL(L)
      INTEGER KTY1,KTY2
      REAL PLO1,PLO2,PLA1,PLA2,PCOV

!*    1. Initializations
!        ---------------

      IF(LOICR)THEN
        WRITE(NULOUT,*) ' COVOICR correlation:'
        WRITE(NULOUT,*) 'cov between 2 obs :'
        WRITE(NULOUT,*)
     &  ' 1- lon=',RDEGREES*PLO1,' lat=',RDEGREES*PLA1,' typ=',KTY1,
     &  ' 2- lon=',RDEGREES*PLO2,' lat=',RDEGREES*PLA2,' typ=',KTY2
      ENDIF
!       horizontal distance
      ZSLA=PLA1+PLA2
      ZDLA=PLA1-PLA2
      ZDLO=PLO1-PLO2
      ZCOSA=.5*(COS(ZDLA)*(COS(ZDLO)+1)+COS(ZSLA)*(COS(ZDLO)-1))
      ZCOSA=MIN(MAX(-1.,ZCOSA),1.)
      ZDIS=RA*ACOS(ZCOSA)
!       Useful quantities  (ZX,ZY) = vector 2->1 = ok for first param
      IF(ZDLO.GT.RPI) ZDLO=ZDLO-2.*RPI
      IF(ZDLO.LT.-RPI) ZDLO=ZDLO+2.*RPI
      ZX=RA*COS(ZSLA/2.)*ZDLO
      ZY=RA*ZDLA
!      variations on the (z,wind) coupling with latitude
      IF (ABS(PLA1)*RDEGREES.GT.ERREQUA) THEN
        ZGF1=RG/(2.*ROMEGA*SIN(PLA1))
      ELSE
        IF(PLA1.GT.0.) THEN
          ZGF1=RG/(2.*ROMEGA*SIN(ERREQUA*RADIANS))
        ELSE
          ZGF1=-RG/(2.*ROMEGA*SIN(ERREQUA*RADIANS))
        ENDIF
      ENDIF
      IF (ABS(PLA2)*RDEGREES.GT.ERREQUA) THEN
        ZGF2=RG/(2.*ROMEGA*SIN(PLA2))
      ELSE
        IF(PLA2.GT.0.) THEN
          ZGF2=RG/(2.*ROMEGA*SIN(ERREQUA*RADIANS))
        ELSE
          ZGF2=-RG/(2.*ROMEGA*SIN(ERREQUA*RADIANS))
        ENDIF
      ENDIF
      ZA=RADINIT*RADINIT
!       ageostrophism= (Phi,Psi)-model correlation
      ZAGEO1=0.9*MAX(0.,MIN(1.,(ABS(RDEGREES*PLA1)-ERREQUA)/
     &   (ERRTROP-ERREQUA)))
      ZAGEO2=0.9*MAX(0.,MIN(1.,(ABS(RDEGREES*PLA2)-ERREQUA)/
     &   (ERRTROP-ERREQUA)))
      ZB1=ZGF1*ZAGEO1
      ZB2=ZGF2*ZAGEO2
!       Phi-model horizontal correlation
      ZCOR=EXP(-(ZDIS*ZDIS)/(2.*ZA))

      IF(LOICR) THEN
        WRITE(NULOUT,*) ' dis=',ZDIS,' zcor=',ZCOR,' x=',ZX,' y=',ZY
        WRITE(NULOUT,*) ' zgf1=',ZGF1,' zgf2=',ZGF2,
     & ' zageo1=',ZAGEO1,' zageo2=',ZAGEO2
      ENDIF

!*    2. Computation depending on parameter types
!        ----------------------------------------

      IF (((KTY1.NE.1).AND.(KTY1.NE.3).AND.(KTY1.NE.4)).OR.
     &    ((KTY2.NE.1).AND.(KTY2.NE.3).AND.(KTY2.NE.4))) THEN
        WRITE(0,*) ' COVOICR:KTY1=',KTY1,' KTY2=',KTY2
        CALL ABOR1('Error COVOICR: param type not in correl model')
      ENDIF

!       Correlation model

      IF((KTY1.EQ.1).AND.(KTY2.EQ.1)) THEN
! zz    (z,z) correlation  (avoid correl greater than 1)
        PCOV=ZCOR
        IF(LOICR)WRITE(NULOUT,*) ' (z,z) correlation=',PCOV
      ELSEIF((KTY1.EQ.3).AND.(KTY2.EQ.1)) THEN
! Uz    (U,z) correlation
        PCOV=ZCOR*ZB1*(ZY/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (U,z) correlation=',PCOV
      ELSEIF((KTY1.EQ.1).AND.(KTY2.EQ.3)) THEN
! zU    (z,U) correlation
        PCOV=ZCOR*ZB2*(-ZY/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (z,U) correlation=',PCOV
      ELSEIF((KTY1.EQ.4).AND.(KTY2.EQ.1)) THEN
! Vz    (V,z) correlation
        PCOV=ZCOR*ZB1*(-ZX/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (V,z) correlation=',PCOV
      ELSEIF((KTY1.EQ.1).AND.(KTY2.EQ.4)) THEN
! zV    (z,V) correlation
        PCOV=ZCOR*ZB2*(ZX/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (z,V) correlation=',PCOV
      ELSEIF((KTY1.EQ.3).AND.(KTY2.EQ.4)) THEN
! UV    (U,V) correlation : cross derivatives = multiplication
        PCOV=ZCOR*ZB1*(ZY/ZA)*ZB2*(ZX/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (U,V) correlation=',PCOV
      ELSEIF((KTY1.EQ.4).AND.(KTY2.EQ.3)) THEN
! VU    (V,U) correlation : cross derivatives = multiplication
        PCOV=ZCOR*ZB1*(-ZX/ZA)*ZB2*(-ZY/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (V,U) correlation=',PCOV
      ELSEIF((KTY1.EQ.3).AND.(KTY2.EQ.3)) THEN
! UU    (U,U) correlation : second order derivative
        PCOV=ZCOR*ZB1*ZB2/ZA*(1.-ZY*ZY/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (U,U) correlation=',PCOV
      ELSEIF((KTY1.EQ.4).AND.(KTY2.EQ.4)) THEN
! VV    (V,V) correlation : second order derivative
        PCOV=ZCOR*ZB1*ZB2/ZA*(1.-ZX*ZX/ZA)
        IF(LOICR)WRITE(NULOUT,*) ' (V,V) correlation=',PCOV
      ELSE
        CALL ABOR1('Error in parameter selection')
      ENDIF

      RETURN
      END SUBROUTINE COVOICR
