!-----------------------------------------------------------------
!--------------- special set of characters for RCS information
!-----------------------------------------------------------------
! $Source: /home/lebeaupin/MesoNH/SOURCE/MYBUG4_6/DIAGSTRESS/mode_coare30_psi.f90,v $ $Revision: 1.1 $ $Date: 2006/09/19 13:04:11 $
!-----------------------------------------------------------------
MODULE MODE_COARE30_PSI
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
 INTERFACE PSIFCTU
  MODULE PROCEDURE PSIFUNCTU
 END INTERFACE
 INTERFACE PSIFCTT
  MODULE PROCEDURE PSIFUNCTT
 END INTERFACE
!
CONTAINS
!
!---------------------------------------------------------------------------------------
!
!#######################################################################################
FUNCTION PSIFUNCTU(PZL) RESULT(PSIFCTU)
!#######################################################################################
!
!****  *PSIFUNCTU*
!
!       PURPOSE
!       -------
!       To evaluate the stability function psi for wind speed (if KID=1) or
!       for temperature or humidity profiles (if KID.ne.1) from stability parameter
!       z/L. 
!
!       EXTERNAL
!       --------
!
!       IMPLICIT ARGUMENTS
!       ------------------
!
!       REFERENCE
!       ---------
!       Lik79 : Liu, W. T., K. B. Katsaros, and J. A. Businger, 1979: 
!       Bulk parameterization of air-sea exchanges of heat and water vapor including 
!       the molecular constraints at the interface. J. Atm. Sci., 36, 1722--1735.
!       DyH70 : Dyer, A. J., and B. B. Hicks, 1970: Flux-gradient relationship 
!       in the constant flux layer. Quart. J. Roy. Meteor. Soc., 96, 715--721.
!
!       AUTHOR
!       ------
!
!       MODIFICATIONS
!       -------------
!-------------------------------------------------------------------------------
IMPLICIT NONE
!
!        0.  Declaration
!
!        0.1 declaration of arguments
!
REAL, INTENT(IN)    :: PZL  !Obukhovs stability parameter
REAL                :: PSIFCTU !function psi value
!        0.2 declaration of local variables
REAL :: ZY,ZX,ZC,ZPSIC,ZPSIK,ZF
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COARE30_PSI:PSIFUNCTU',0,ZHOOK_HANDLE)
IF(PZL<0.)  THEN
  ZX   =(1.0-15.*PZL)**0.25         ! Kansas unstable
  ZPSIK=2.0*LOG((1.0+ZX)/2.0)+LOG((1.0+ZX*ZX)/2.0)&
             -2.0*atan(ZX)+2.0*atan(1.0)
  ZY   =(1.0-10.15*PZL)**0.3333     ! Convective
  ZPSIC=1.5*LOG((ZY*ZY+ZY+1.)/3.)-(3.0**0.5)*atan((2.0*ZY+1.0)/ &
            (3.0**0.5))+4.0*atan(1.0)/(3.0**0.5)
  ZF   =PZL*PZL/(1.0+PZL*PZL) 
!
  PSIFCTU=(1.-ZF)*ZPSIK+ZF*ZPSIC
ELSE
  ZC=MIN(50.,0.35*PZL)           ! Stable
  PSIFCTU=-((1.+1.*PZL)**1.+0.6667*(PZL-14.28)/EXP(ZC)+8.525)
ENDIF

IF (LHOOK) CALL DR_HOOK('MODE_COARE30_PSI:PSIFUNCTU',1,ZHOOK_HANDLE)
END FUNCTION PSIFUNCTU
!---------------------------------------------------------------------------------------
!
!#######################################################################################
FUNCTION PSIFUNCTT(PZL) RESULT(PSIFCTT)
!#######################################################################################
!
!****  *PSIFUNCTU*
!
!       PURPOSE
!       -------
!       To evaluate the stability function psi for wind speed (if KID=1) or
!       for temperature or humidity profiles (if KID.ne.1) from stability parameter
!       z/L. 
!
!       EXTERNAL
!       --------
!
!       IMPLICIT ARGUMENTS
!       ------------------
!
!       REFERENCE
!       ---------
!       Lik79 : Liu, W. T., K. B. Katsaros, and J. A. Businger, 1979: 
!       Bulk parameterization of air-sea exchanges of heat and water vapor including 
!       the molecular constraints at the interface. J. Atm. Sci., 36, 1722--1735.
!       DyH70 : Dyer, A. J., and B. B. Hicks, 1970: Flux-gradient relationship 
!       in the constant flux layer. Quart. J. Roy. Meteor. Soc., 96, 715--721.
!
!       AUTHOR
!       ------
!
!       MODIFICATIONS
!       -------------
!-------------------------------------------------------------------------------
IMPLICIT NONE
!
!        0.  Declaration
!
!        0.1 declaration of arguments
!
REAL, INTENT(IN)    :: PZL  !Obukhovs stability parameter
REAL                :: PSIFCTT !function psi value
!        0.2 declaration of local variables
REAL :: ZX,ZY,ZC,ZPSIC,ZPSIK,ZF
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_COARE30_PSI:PSIFUNCTT',0,ZHOOK_HANDLE)
IF(PZL<0.)  THEN
  ZX   =(1.-15.*PZL)**.5         ! Kansas unstable
  ZPSIK=2.0*LOG((1.0+ZX)/2.0)
  ZY   =(1.0-34.15*PZL)**0.3333  ! Convective
  ZPSIC=1.5*LOG((ZY*ZY+ZY+1.0)/3.0)-(3.0**0.5)*atan((2.0*ZY+1.0)/(3.0**0.5))&
       &+4.0*atan(1.0)/(3.0**0.5)
  ZF   =PZL*PZL/(1.0+PZL*PZL) 
!
  PSIFCTT=(1.-ZF)*ZPSIK+ZF*ZPSIC
ELSE
  ZC=MIN(50.,0.35*PZL)           ! Stable
 PSIFCTT=-((1.+2.*PZL/3.)**1.5+0.6667*(PZL-14.28)/EXP(ZC)+8.525)
ENDIF

IF (LHOOK) CALL DR_HOOK('MODE_COARE30_PSI:PSIFUNCTT',1,ZHOOK_HANDLE)
END FUNCTION PSIFUNCTT
!
END MODULE MODE_COARE30_PSI
