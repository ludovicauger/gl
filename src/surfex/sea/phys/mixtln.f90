MODULE MODI_MIXTL_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
  INTERFACE 
    SUBROUTINE MIXTL_n(PFSOL,PFNSOL,PSFTEAU,PSFU,PSFV,PSEATEMP)
!
REAL, DIMENSION(:)  ,INTENT(IN)       :: PFSOL   ! solar flux (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PFNSOL  ! non solar flux (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTEAU ! fresh water flux(kg/m2/s)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFU    ! zonal stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFV    ! meridian stress (Pa)
!
REAL, DIMENSION(:)  ,INTENT(OUT)    :: PSEATEMP! sea surface temperature (K)
!
    END SUBROUTINE MIXTL_n
  END INTERFACE 
END MODULE MODI_MIXTL_n
!############################################################################
    SUBROUTINE MIXTL_n(PFSOL,PFNSOL,PSFTEAU,PSFU,PSFV,PSEATEMP)
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################################
!
!!****  *MIXTLN (1D MODEL)*  
!!
!!    PURPOSE
!!    -------
!     Oceanic 1D model in TKE Closure scheme
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    REFERENCE
!!    ---------
!     Gaspar et al, 1990 : A simple eddy kinetic energy model for simulations of 
!     the oceanic vertical mixing : Tests at station Papa and Long-term upper ocean 
!     study site, JGR, 95,C9, 16,179--16,193. 
!!      
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Météo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS
USE MODD_OCEAN_CSTS
USE MODD_SEAFLUX_n, ONLY : XSEABATHY
USE MODD_OCEAN_n
USE MODD_OCEAN_GRID_n
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:)  ,INTENT(IN)       :: PFSOL   ! solar flux (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PFNSOL  ! non solar flux (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTEAU ! fresh water flux(kg/m2/s)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFU    ! zonal stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFV    ! meridian stress (Pa)
!
REAL, DIMENSION(:)  ,INTENT(OUT)    :: PSEATEMP! sea surface temperature (K)
!*      0.2    declarations of local variables
!
INTEGER :: J,JJ,JPT,IN
INTEGER :: IK1,IK2,IKK1
INTEGER :: I,JLOOP
!
REAL    :: ZSEUIL,ZECLS,ZEMIN,ZEMAX,ZTEST
INTEGER :: IKHML
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ADVT,ADVS !advection horiz. temperature and salinity
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ADVU,ADVV !advection horiz. of current
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ADVE      !advection of turbulent kinetic energy
!
!
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZKMES,ZKMED,ZKMEWM,ZKMEWS
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZA,ZB,ZC,ZY        !matrices pour resolution numérique
COMPLEX, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZAV,ZBV,ZCV     !matrices pour resolution numérique
COMPLEX, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZAC,ZBC,ZCC,ZYC !matrices pour resolution numérique
COMPLEX, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX,2) :: ZUC           ! vecteur vent en ecriture complexe
REAL                         :: ZF,ZDTFG,ZDTF1G,ZDTIZCE
REAL                         :: ZSSTENDMAX                     !maximum value for the SST tendance (K/s)
REAL                         :: ZALG,ZALGDT
REAL, DIMENSION(SIZE(PFSOL)) :: ZUSTAR2,ZEWS
REAL                         :: ZEE,ZPOT,ZXLME,ZXLPE,ZXROD,ZAUX,ZXDL
REAL                         :: ZDU,ZDV,ZRICH,ZDRHODZ
REAL, DIMENSION(NOCKMIN:NOCKMAX) :: ZPTH,ZPDY
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZPROTH,ZPRODY,ZTENDE,ZDIFFV
!
COMPLEX, DIMENSION(NOCKMIN:NOCKMAX) :: ZOMU,ZWU
REAL, DIMENSION(NOCKMIN:NOCKMAX) :: ZOME,ZWE !vector for matrix inversion
REAL, DIMENSION(NOCKMIN:NOCKMAX) :: ZOMS,ZWS,ZOMT,ZWT
REAL, DIMENSION(NOCKMIN:NOCKMAX) :: ZU,ZV,ZT,ZS,ZE
REAL :: ZTRELAX
REAL, DIMENSION(SIZE(PFSOL),NOCKMIN:NOCKMAX) :: ZZDRHO
REAL :: ZT1, ZT2, ZT3, ZS1, ZS2
!----------------------------------------------------------------------------
!       1.     Initializations
!!__________________________________________________________________________
!Take account of an horizontale advection
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N',0,ZHOOK_HANDLE)
ADVT(:,:)=0.
ADVS(:,:)=0.
ADVU(:,:)=0.
ADVV(:,:)=0.
ADVE(:,:)=0.
!-------------------------------------------------------------------------------
!
ZSSTENDMAX=1./(5.*60.) !maximum = 1°C/ 5mn
!
ZSEUIL=2.23E-3
ZTEST=0.
IKHML=1
ZEMIN=1.E-3
ZEMAX=0.1
IK1= NOCKMIN+1
IK2= NOCKMIN+2
IKK1=NOCKMAX-1
!
!
ZU(:)=0.
ZV(:)=0.
ZT(:)=0.
ZS(:)=0.
ZE(:)=0.
!
!-------------------------------------------------------------------------------
!precalculation of DRHO
ZT1=13.5
ZT2=-0.19494
ZT3=-0.49038E-2
ZS1=32.6
ZS2=0.77475
ZZDRHO(:,:)=(XSEAT(:,:)-ZT1)*(ZT2+ZT3*(XSEAT(:,:)-ZT1)) + ZS2*(XSEAS(:,:)-ZS1)
!
!iterations on grid points
DO JPT=1,SIZE(PFSOL)
!!
!!------------------------------------------------------------------------------
!!
!!       2.     Oceanic vertical mixing 
!!              -----------------------
!!
!!       2.a    Mixing length and coefficient 
!!              -----------------------------
!
  ZF=4.*XPI*SIN(45.*XPI/180.)/86400.
  ZDTFG=XOCEAN_TSTEP*XGAMA*ZF
  ZDTF1G=XOCEAN_TSTEP*(1.-XGAMA)*ZF
  ZALG = XG / XRHOSW
  ZALGDT = XOCEAN_TSTEP*ZALG
  ZDTIZCE = XOCEAN_TSTEP/XZCE
  XSEAHMO(JPT)=0.
  DO J=IK1,NOCKMAX
    IF (XSEAE(JPT,J)>=(ZEMIN*SQRT(2.))) THEN
      XSEAHMO(JPT)=XSEAHMO(JPT)-XDZ1(J)
    ENDIF
  ENDDO
!!
  ZUSTAR2(JPT)=SQRT(PSFU(JPT)*PSFU(JPT)+PSFV(JPT)*PSFV(JPT))/XRHOSW
  ZEWS(JPT)=ZUSTAR2(JPT)
!!
  DO J=IK1,IKK1
    ZEE=XSEAE(JPT,J)**2/ZALG
    ZXLME=0.
    ZPOT=0.
    ZXROD=(ZZDRHO(JPT,J)+ ZZDRHO(JPT,J+1))*0.5
    IN=J
    DO JJ=J+1,NOCKMAX
      ZAUX=ZPOT+XDZ2(JJ)*(ZZDRHO(JPT,JJ)-ZXROD)
      IF (ZAUX<ZEE) THEN
        IN=JJ
        ZPOT=ZPOT+XDZ2(JJ)*(ZZDRHO(JPT,JJ)-ZXROD)
        ZXLME=ZXLME+XDZ2(JJ)
      ENDIF
    ENDDO
    IF (IN==J) THEN
      ZXLME=2.*((XZ2(J)-XZHOC(J+1))/(ZZDRHO(JPT,J+1)-ZXROD))/ZALG
      ZXLME=SQRT(ZXLME)*XSEAE(JPT,J)
    ELSE
      IF (IN/=NOCKMAX) THEN
        ZXDL=(ZEE-ZPOT)/(ZZDRHO(JPT,IN+1)-ZXROD)
        ZXLME=ZXLME+ZXDL
      ENDIF
    ENDIF
    ZXLPE=0.
    ZPOT=0.
    IN=J
    DO JJ=J-1,NOCKMIN,-1
      ZAUX=ZPOT+XDZ2(JJ+1)*(ZXROD-ZZDRHO(JPT,JJ+1))
      IF (ZAUX<ZEE) THEN
        IN=JJ
        ZPOT=ZPOT+XDZ2(JJ+1)*(ZXROD-ZZDRHO(JPT,JJ+1))
        ZXLPE=ZXLPE+XDZ2(JJ+1)
      ENDIF
    ENDDO
    IF (IN==J) THEN
      ZXLPE=2.*((XZHOC(J)-XZ2(J))/(ZXROD-ZZDRHO(JPT,J)))/ZALG
      ZXLPE=SQRT(ZXLPE)*XSEAE(JPT,J)
    ELSE 
      IF (IN/=NOCKMIN) THEN
        ZXDL=(ZEE-ZPOT)/(ZXROD-ZZDRHO(JPT,IN))
        ZXLPE=ZXLPE+ZXDL
      ENDIF
    ENDIF
    XLE(JPT,J)=SQRT(ZXLME*ZXLPE)
    XLK(JPT,J)=XLE(JPT,J)
    XKMEL(JPT,J)=XCKL*XLK(JPT,J)*XSEAE(JPT,J)
  ENDDO
!!
  XLE(JPT,NOCKMAX)=XLE(JPT,IKK1)
  XLK(JPT,NOCKMAX)=XLE(JPT,NOCKMAX)
  XKMEL(JPT,NOCKMAX)=XCKL*XLK(JPT,NOCKMAX)*XSEAE(JPT,NOCKMAX)
!!
  XKMELM(JPT,IK1)=XKMEL(JPT,IK1)
  DO J=IK2,NOCKMAX
    XKMELM(JPT,J)= (XKMEL(JPT,J)+XKMEL(JPT,J-1))/2.
  ENDDO
!!
!!       2.b    Diapycnal mixing
!!              ----------------
!!
  DO J=IKK1,IK1,-1
    ZKMES(JPT,J) =0.
    ZKMEWM(JPT,J)=0.
    ZKMEWS(JPT,J)=0.
    ZKMED(JPT,J) =0.
    IF ((ZTEST==0.).AND.(XSEAE(JPT,J)>=ZSEUIL)) THEN
      IKHML=J
      ZTEST=1.
    ENDIF
  ENDDO
  DO J=IKHML,IKK1
    ZDRHODZ=(ZZDRHO(JPT,J)-ZZDRHO(JPT,J+1))/XDZ1(J)
    ZDU=XSEAU(JPT,J+1)-XSEAU(JPT,J)
    ZDV=XSEAV(JPT,J+1)-XSEAV(JPT,J)
    ZRICH=-ZALG*ZDRHODZ / (ZDU**2+ZDV**2) / XK4(J)
!!coefficient de mélange aux ondes internes
!    ZKMEWM(JPT,J)=1.E-3
!    ZKMEWS(JPT,J)=1.E-4
!!coefficient de mélange du au cisaillement
!    IF(ZRICH>7.) ZKMES(JPT,J) = 0.
!    IF((ZRICH<=7.).AND.(ZRICH>=0.)) ZKMES(JPT,J) = &
!       &5.E-3*(1.-(ZRICH/0.7)*(ZRICH/0.7))**3
!    IF(ZRICH<0.) ZKMES(JPT,J) = 5.E-3
  ENDDO
!
!!       2.c    Numerical resolution of evolution equations
!!              -------------------------------------------
!
  DO J=IK1,NOCKMAX
    ZUC(JPT,J,1)=XSEAU(JPT,J)*(1.,0.)+XSEAV(JPT,J)*(0.,1.)
  ENDDO
!
!*Current evolution
  ZA(JPT,IK1)=0.
  ZAC(JPT,IK1)=(0.,0.)
  ZC(JPT,IK1)=XOCEAN_TSTEP*XK2(IK1)*(XKMEL(JPT,IK1)+ZKMES(JPT,IK1)+&
     &ZKMEWS(JPT,IK1)+ZKMED(JPT,IK1))
  ZCV(JPT,IK1)=XOCEAN_TSTEP*XK2(IK1)*(XKMEL(JPT,IK1)+ZKMES(JPT,IK1)+&
     &ZKMEWM(JPT,IK1)+ZKMED(JPT,IK1))
  ZCC(JPT,IK1)=ZCV(JPT,IK1)*(1.,0.)
  ZB(JPT,IK1)=1.-ZC(JPT,IK1)
  ZBV(JPT,IK1)=1.-ZCV(JPT,IK1)
  ZBC(JPT,IK1)=ZBV(JPT,IK1)*(1.,0.)+(0.,1.)*ZDTFG
!
  ZYC(JPT,IK1)=ZUC(JPT,IK1,1)-(XOCEAN_TSTEP/XDZ2(IK1))*(-PSFU(JPT)*(-1.,0.)&
       &/XRHOSW-PSFV(JPT)*(0.,-1.)/XRHOSW)-(0.,1.)*ZUC(JPT,IK1,1)*ZDTF1G+&
       &XOCEAN_TSTEP*(ADVU(JPT,IK1)*(1.,0.)+ADVV(JPT,IK1)*(0.,1.))
!
  DO J=IK2,IKK1
    ZA(JPT,J)      = XOCEAN_TSTEP*XK1(J)*(XKMEL(JPT,J-1)+ZKMES(JPT,J-1)&
       &+ZKMEWS(JPT,J-1)+ZKMED(JPT,J-1))
     ZAV(JPT,J)    = XOCEAN_TSTEP*XK1(J)*(XKMEL(JPT,J-1)+ZKMES(JPT,J-1)&
        &+ZKMEWM(JPT,J-1)+ZKMED(JPT,J-1))
     ZAC(JPT,J)    = ZAV(JPT,J)*(1.,0.)
     ZC(JPT,J)     = XOCEAN_TSTEP*XK2(J)*(XKMEL(JPT,J)+ZKMES(JPT,J)&
        &+ZKMEWS(JPT,J)+ZKMED(JPT,J))
     ZCV(JPT,J)    = XOCEAN_TSTEP*XK2(J)*(XKMEL(JPT,J)+ZKMES(JPT,J)&
        &+ZKMEWM(JPT,J)+ZKMED(JPT,J))
     ZCC(JPT,J)    = ZCV(JPT,J)*(1.,0.)
     ZB(JPT,J)     = 1.-ZA(JPT,J)-ZC(JPT,J)
     ZBV(JPT,J)    = 1.-ZAV(JPT,J)-ZCV(JPT,J)
     ZBC(JPT,J)    = ZBV(JPT,J)*(1.,0.)+(0.,1.)*ZDTFG
     ZYC(JPT,J)    = ZUC(JPT,J,1)-ZUC(JPT,J,1)*(0.,1.)*ZDTF1G+&
        &(ADVU(JPT,J)*(1.,0.)+ADVV(JPT,J)*(0.,1.))*XOCEAN_TSTEP
  ENDDO
! 
  ZA(JPT,NOCKMAX)    = 0.
  ZAV(JPT,NOCKMAX)   = 0.
  ZAC(JPT,NOCKMAX)   = ZAV(JPT,NOCKMAX)*(1.,0.)
  ZB(JPT,NOCKMAX)    = 1.-ZA(JPT,NOCKMAX)
  ZBV(JPT,NOCKMAX)   = 1.-ZAV(JPT,NOCKMAX)
  ZBC(JPT,NOCKMAX)   = ZBV(JPT,NOCKMAX)*(1.,0.)+(0.,1.)*ZDTFG
  ZC(JPT,NOCKMAX)    = 0.
  ZCC(JPT,NOCKMAX)   = (0.,0.)
  ZYC(JPT,NOCKMAX)   = ZUC(JPT,NOCKMAX,1)-ZUC(JPT,NOCKMAX,1)*(0.,1.)*&
       &ZDTF1G+(ADVU(JPT,NOCKMAX)*(1.,0.)&
       &+ADVV(JPT,NOCKMAX)*(0.,1.))*XOCEAN_TSTEP
!
!
!
  ZOMU(IK1) = 1./ZBC(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZOMU(JLOOP)=1./(ZBC(JPT,JLOOP)&
         &-ZAC(JPT,JLOOP)*ZOMU(JLOOP-1)*ZCC(JPT,JLOOP-1))
  ENDDO
  ZWU(IK1) = ZOMU(IK1)*ZYC(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZWU(JLOOP)=ZOMU(JLOOP)*(ZYC(JPT,JLOOP)-ZAC(JPT,JLOOP)*ZWU(JLOOP-1))
  ENDDO
!
  ZUC(JPT,NOCKMAX,2)=ZWU(NOCKMAX)
  DO JLOOP=IK1,IKK1
    I=NOCKMAX-JLOOP
    ZUC(JPT,I,2)=ZWU(I)-ZOMU(I)*ZCC(JPT,I)*ZUC(JPT,I+1,2)
  ENDDO
!
  DO J=IK1,NOCKMAX
    ZU(J)  = REAL(ZUC(JPT,J,2))
    ZV(J)  = AIMAG(ZUC(JPT,J,2))
  ENDDO
!
!*Temperature evolution
  ZY(JPT,IK1)=XSEAT(JPT,IK1)+(XOCEAN_TSTEP/XDZ2(IK1))*(PFNSOL(JPT)&
     &+XRAY(IK1)*PFSOL(JPT))+ADVT(JPT,IK1)*XOCEAN_TSTEP
  DO J=IK2,NOCKMAX
    ZY(JPT,J)=XSEAT(JPT,J)+(XOCEAN_TSTEP/XDZ2(J))&
       &*XRAY(J)*PFSOL(JPT)+ADVT(JPT,J)*XOCEAN_TSTEP
  ENDDO
!
!
!
  ZOMT(IK1) = 1./ZB(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZOMT(JLOOP)=1./(ZB(JPT,JLOOP)&
         &-ZA(JPT,JLOOP)*ZOMT(JLOOP-1)*ZC(JPT,JLOOP-1))
  ENDDO
  ZWT(IK1) = ZOMT(IK1)*ZY(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZWT(JLOOP)=ZOMT(JLOOP)*(ZY(JPT,JLOOP)-ZA(JPT,JLOOP)*ZWT(JLOOP-1))
  ENDDO
!
  ZT(NOCKMAX)=ZWT(NOCKMAX)
  DO JLOOP=IK1,IKK1
    I=NOCKMAX-JLOOP
    ZT(I)=ZWT(I)-ZOMT(I)*ZC(JPT,I)*ZT(I+1)
  ENDDO
!
!*Salinity Evolution
  ZY(JPT,IK1)=XSEAS(JPT,IK1)+(XOCEAN_TSTEP/XDZ2(IK1))&
     &*PSFTEAU(JPT)*XSEAS(JPT,IK1)+ADVS(JPT,IK1)*XOCEAN_TSTEP
  DO J=IK2,NOCKMAX
    ZY(JPT,J)=XSEAS(JPT,J)+ADVS(JPT,J)*XOCEAN_TSTEP
  ENDDO
!
!
!
  ZOMS(IK1) = 1./ZB(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZOMS(JLOOP)=1./(ZB(JPT,JLOOP)&
         &-ZA(JPT,JLOOP)*ZOMS(JLOOP-1)*ZC(JPT,JLOOP-1))
  ENDDO
  ZWS(IK1) = ZOMS(IK1)*ZY(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZWS(JLOOP)=ZOMS(JLOOP)*(ZY(JPT,JLOOP)-ZA(JPT,JLOOP)*ZWS(JLOOP-1))
  ENDDO
!
  ZS(NOCKMAX)=ZWS(NOCKMAX)
  DO JLOOP=IK1,IKK1
    I=NOCKMAX-JLOOP
    ZS(I)=ZWS(I)-ZOMS(I)*ZC(JPT,I)*ZS(I+1)
  ENDDO
!
!
!*Evolution of the square root of TKE
!computation of density gradient
 ZTRELAX     = XDZ1(IK1)**2/(MAX(1.E-10,XKMEL(JPT,IK1)))
 ZTRELAX     = MIN(XOCEAN_TSTEP,ZTRELAX) 
 ZDRHODZ=(ZZDRHO(JPT,IK1)-ZZDRHO(JPT,IK1+1))/XDZ1(IK1)
  ZA(JPT,IK1)=0.
  ZC(JPT,IK1)=XOCEAN_TSTEP*XK3(IK1)*XKMELM(JPT,IK1+1)
  ZDU=XSEAU(JPT,IK1+1)-XSEAU(JPT,IK1)
  ZDV=XSEAV(JPT,IK1+1)-XSEAV(JPT,IK1)
  ZPTH(IK1)=0.5*XCKL*XLK(JPT,IK1)*ZALGDT*ZDRHODZ
  ZPDY(IK1)=0.5*XCKL*XLK(JPT,IK1)*XOCEAN_TSTEP*XK4(IK1)*(ZDU**2+ZDV**2)
  ZB(JPT,IK1)=1.-ZC(JPT,IK1)+ZDTIZCE*XSEAE(JPT,IK1)/XLE(JPT,IK1)&
       &+XSEAE(JPT,IK1)/ZTRELAX*XOCEAN_TSTEP 
  ZY(JPT,IK1)=XSEAE(JPT,IK1)*(1.+0.5*ZDTIZCE*XSEAE(JPT,IK1)/XLE(JPT,IK1))&
       &+ZPTH(IK1)+ZPDY(IK1)+(XOCEAN_TSTEP/XDZ1(IK1))*ZEWS(JPT)&
       &+ADVE(JPT,IK1)*XOCEAN_TSTEP
!bilan TKE
  ZPRODY(JPT,IK1)=XKMEL(JPT,IK1)*XK4(IK1)*(ZDU**2+ZDV**2)
  ZPROTH(JPT,IK1)=XKMEL(JPT,IK1)*ZALG*ZDRHODZ
!
  DO J=IK2,IKK1
    ZTRELAX     = XDZ1(J)**2/(MAX(1.E-10,XKMEL(JPT,J)))
    ZTRELAX     = MIN(XOCEAN_TSTEP,ZTRELAX) 
    ZDRHODZ   = (ZZDRHO(JPT,J)-ZZDRHO(JPT,J+1))/XDZ1(J)
    ZC(JPT,J)     = XOCEAN_TSTEP*XK3(J)*XKMELM(JPT,J+1)
    ZA(JPT,J)     = XOCEAN_TSTEP*XK2(J)*XKMELM(JPT,J)
    ZDU       = XSEAU(JPT,J+1)-XSEAU(JPT,J)
    ZDV       = XSEAV(JPT,J+1)-XSEAV(JPT,J)
    ZPDY(J)   = 0.5*XCKL*XLK(JPT,J)*XOCEAN_TSTEP*XK4(J)*(ZDU**2+ZDV**2)
    ZPTH(J)   = 0.5*XCKL*XLK(JPT,J)*ZALGDT*ZDRHODZ
    ZB(JPT,J)     = 1.-ZA(JPT,J)-ZC(JPT,J)+ZDTIZCE*XSEAE(JPT,J)/XLE(JPT,J)&
         &+XSEAE(JPT,J)/ZTRELAX*XOCEAN_TSTEP 
    ZY(JPT,J)     = XSEAE(JPT,J)*(1.+0.5*ZDTIZCE*XSEAE(JPT,J)/XLE(JPT,J))&
             &+ZPTH(J)+ZPDY(J)+ADVE(JPT,J)*XOCEAN_TSTEP
!
    ZPRODY(JPT,J) = XKMEL(JPT,J)*XK4(J)*(ZDU**2+ZDV**2)
    ZPROTH(JPT,J) = XKMEL(JPT,J)*ZALG*ZDRHODZ
  ENDDO
!
!Thermal and dynamical production is set to 0. at the water column's base. 
!The dissipation is expressed at level NOCKMAX
  ZPTH(NOCKMAX)=ZPTH(IKK1)
  ZPDY(NOCKMAX)=ZPDY(IKK1)
  ZA(JPT,NOCKMAX)    = 0.
  ZC(JPT,NOCKMAX)    = 0.
  ZB(JPT,NOCKMAX)    = 1.-ZA(JPT,NOCKMAX)+ZDTIZCE*XSEAE(JPT,NOCKMAX)&
       &/XLE(JPT,NOCKMAX)
  ZY(JPT,NOCKMAX)    = XSEAE(JPT,NOCKMAX)*(1.+0.5*ZDTIZCE*XSEAE(JPT,NOCKMAX)/&
       &XLE(JPT,NOCKMAX))+ZPTH(NOCKMAX)+ZPDY(NOCKMAX)&
       &+ADVE(JPT,NOCKMAX)*XOCEAN_TSTEP 
  ZPRODY(JPT,NOCKMAX)= 0.
  ZPROTH(JPT,NOCKMAX)= 0.
!
!
!
  ZOME(IK1) = 1./ZB(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZOME(JLOOP)=1./(ZB(JPT,JLOOP)&
         &-ZA(JPT,JLOOP)*ZOME(JLOOP-1)*ZC(JPT,JLOOP-1))
  ENDDO
  ZWE(IK1) = ZOME(IK1)*ZY(JPT,IK1)
  DO JLOOP=IK2,NOCKMAX
    ZWE(JLOOP)=ZOME(JLOOP)*(ZY(JPT,JLOOP)-ZA(JPT,JLOOP)*ZWE(JLOOP-1))
  ENDDO
!
  ZE(NOCKMAX)=ZWE(NOCKMAX)
  DO JLOOP=IK1,IKK1
    I=NOCKMAX-JLOOP
    ZE(I)=ZWE(I)-ZOME(I)*ZC(JPT,I)*ZE(I+1)
  ENDDO
!
! Transformation to preserve E >EMIN
  DO J=IK1,NOCKMAX
    ZE(J)  = MAX(ZEMIN,ZE(J))
! Transformation to preserve E <EMAX; secure if mixt crash
!    ZE(J)  = MIN(ZE(J),ZEMAX)
!bilan TKE
    ZTENDE(JPT,J)=(ZE(J)*ZE(J)-XSEAE(JPT,J)*XSEAE(JPT,J))/XOCEAN_TSTEP
    ZDIFFV(JPT,J)=ZTENDE(JPT,J)-ZPRODY(JPT,J)-ZPROTH(JPT,J)
  ENDDO
!------------------------------------------------------------------------------
!!       3.     New oceanic profiles
!!              --------------------
!!
  IF ((ABS(ZT(IK1)-XSEAT(JPT,IK1))/XOCEAN_TSTEP)<=ZSSTENDMAX) THEN !secure if mixt crash
    IF (LPROGSST) XSEATEND(JPT)=(ZT(IK1)-XSEAT(JPT,IK1))/XOCEAN_TSTEP
    DO J=IK1,NOCKMAX
      XSEAU(JPT,J)  = ZU(J)
      XSEAV(JPT,J)  = ZV(J)
      XSEAT(JPT,J)  = ZT(J)
      XSEAS(JPT,J)  = ZS(J)
      XSEAE(JPT,J)  = ZE(J)
    ENDDO
    XSEAU(JPT,NOCKMIN)  = ZU(IK1)
    XSEAV(JPT,NOCKMIN)  = ZV(IK1)
    XSEAT(JPT,NOCKMIN)  = ZT(IK1)
    XSEAS(JPT,NOCKMIN)  = ZS(IK1)
    XSEAE(JPT,NOCKMIN)  = ZE(IK1)
  ENDIF
!bathymetrie
  DO J=IK1,NOCKMAX
    IF (XSEABATH(JPT,J)==0.) THEN
      XSEAU(JPT,J)  = XSEAU(JPT,J-1)
      XSEAV(JPT,J)  = XSEAV(JPT,J-1)
      XSEAT(JPT,J)  = XSEAT(JPT,J-1) 
      XSEAS(JPT,J)  = XSEAS(JPT,J-1)
      XSEAE(JPT,J)  = XSEAE(JPT,J-1)
    ENDIF
  ENDDO
!!
!
!SST diagnosticed with 1D oceanic model
  PSEATEMP(JPT)=XSEAT(JPT,IK1)+XTT
!-------------------------------------------------------------------------------
!
ENDDO !end of iterations on sea surfex grid points
!!------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N',1,ZHOOK_HANDLE)
CONTAINS
!-------------------------------------------------------------------------------
!!           #########################################
             FUNCTION C10(U) RESULT(C)
!            ##########################################
!
!!****  *C1OFCT* 
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL ::  C,U ! coefficient and wind module
!
!-------------------------------------------------------------------------------
!
!*       1.     COMPUTE C
!               ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:C10',0,ZHOOK_HANDLE)
C = 0.001 * (0.8+0.065*U)
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:C10',1,ZHOOK_HANDLE)
END FUNCTION C10
!-------------------------------------------------------------------------------
!
!!           #########################################
             FUNCTION RHO(T,S) RESULT(R)
!            ##########################################
!
!!****  *RHO* 
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL ::  T,S ! oceanic temperature and salinity
REAL ::  R   ! density
!
!*       0.2 local variables
!
REAL :: DET,DES
!-------------------------------------------------------------------------------
!
!*       1.     COMPUTE C
!               ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:RHO',0,ZHOOK_HANDLE)
DET = T-13.5
DES = S-32.6
R = XRHOSWREF + DET*(-0.19494-0.49038E-2*DET) + 0.77475*DES
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:RHO',1,ZHOOK_HANDLE)
END FUNCTION RHO
!
!-------------------------------------------------------------------------------
!
!!           #########################################
             FUNCTION RHOP(T,TP,SP) RESULT(RP)
!            ##########################################
!
!!****  *RHOP* 
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL ::  T,TP,SP ! oceanic temperature and salinity
REAL ::  RP   ! density
!
!*       0.2 local variables
!
REAL :: DET
!-------------------------------------------------------------------------------
!*       1.     COMPUTE RP
!               ----------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:RHOP',0,ZHOOK_HANDLE)
DET = T-13.5
RP = TP*(-0.19494-0.49038E-2*2.*DET) + 0.77475*SP
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:RHOP',1,ZHOOK_HANDLE)
END FUNCTION RHOP
!
!-------------------------------------------------------------------------------
!
!!           #########################################
             FUNCTION DRHODT(T) RESULT(R)
!            ##########################################
!
!!****  *DRHODT* 
!!
!!    PURPOSE
!!    -------
!!    dérivée de la densité par rapport à T
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL ::  T ! oceanic temperature
REAL ::  R   ! density
!
!*       0.2 local variables
!
REAL :: DET
!-------------------------------------------------------------------------------
!*       1.     COMPUTE R
!               ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:DRHODT',0,ZHOOK_HANDLE)
DET = T-13.5
R = -0.19494-0.49038E-2*2.*DET
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:DRHODT',1,ZHOOK_HANDLE)
END FUNCTION DRHODT
!
!-------------------------------------------------------------------------------
!
!!           #########################################
             FUNCTION DRHO(T,S) RESULT(R)
!            ##########################################
!
!!****  *DRHO* 
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL ::  T,S ! oceanic temperature and salinity
REAL ::  R   ! density
!
!*       0.2 local variables
!
REAL :: DET,DES
!-------------------------------------------------------------------------------
!*       1.     COMPUTE R
!               ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:DRHO',0,ZHOOK_HANDLE)
DET = T-13.5
DES = S-32.6
R = DET*(-0.19494-0.49038E-2*DET)+0.77475*DES
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:DRHO',1,ZHOOK_HANDLE)
END FUNCTION DRHO
!
!-------------------------------------------------------------------------------
!
!!           #########################################
             FUNCTION PROSCA(U1,V1,O1,EC1,DZ1,U2,V2,O2,EC2,DZ2) RESULT(P)
!            ##########################################
!
!!****  *PROSCA*
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!     
!!    REFERENCE
!!    ---------
!!    
!!     
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Meteo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!!
!-------------------------------------------------------------------------------
!*       0.     DECLARATIONS
!               ------------
!*       0.1 declaration of arguments and results
!
REAL,DIMENSION(:) ::  U1,V1,O1,EC1  
REAL,DIMENSION(:)  ::  U2,V2,O2,EC2  
REAL,DIMENSION(:)  ::  DZ1,DZ2
REAL ::  P            ! produit scalaire
!
!*       0.2 local variables
!
INTEGER :: JLOOP
!-------------------------------------------------------------------------------
!*       1.     COMPUTE P
!               ---------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MIXTL_N:PROSCA',0,ZHOOK_HANDLE)
P=0.
DO JLOOP=1, SIZE(U1)
  P = P + (U1(JLOOP)*U2(JLOOP)+V1(JLOOP)*V2(JLOOP)+&
       &O1(JLOOP)*O2(JLOOP))*DZ2(JLOOP) + (EC1(JLOOP)*EC2(JLOOP)*DZ1(JLOOP))
ENDDO
!
IF (LHOOK) CALL DR_HOOK('MIXTL_N:PROSCA',1,ZHOOK_HANDLE)
END FUNCTION PROSCA
!
!-------------------------------------------------------------------------------

END SUBROUTINE MIXTL_n
