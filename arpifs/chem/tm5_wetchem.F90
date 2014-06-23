SUBROUTINE TM5_WETCHEM(KIDIA, KFDIA, KLON,PDT,PTEMP,PAP,PRS,PLP,PY0,PHPLUS,PY)
!**********************************************************************
!     
!TM5_wetchem - aqueous phase chemistry of sulfur  (and other)
!programmed by Ad Jeuken (KNMI) and Frank Dentener (IMAU)
!adapted for TM5 by Maarten Krol (IMAU) 1-2002
!
!purpose
!-------
!oxidation of SO2 and uptake of other gases in the aqueous phase
!
!interface
!---------
!PY0    initial concentration - at the end of this routine PY0 will be updated 
!       with the final concentrations 'PY' because otherwise the conc.changes due 
!       to wet chemistry will be 'forgotten' in TM5_DO_EBI. 
!PDT    chemistry timestep
!PY     concentrations at time is t
!   
!method
!------
!implicit solution of oxidation of SO2
!
!external
!--------
!none
!
!reference
!---------
!-
!**********************************************************************

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RNAVO,RMD
USE YOM_YGFL , ONLY : YGFL
USE YOMLUN   , ONLY : NULOUT, NULERR 
USE TM5_CHEM_MODULE,only: nreacw,ntlow,ntemp,kso2hp,kso2o3, &
 &  henry,imsa,iso4,ihno3,inh4,ih2o2,io3,iso2,inh3,ino3_a

IMPLICIT NONE

! input/output

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON
REAL(KIND=JPRB),intent(in)         :: PDT 
REAL(KIND=JPRB), intent(inout)     :: PY0(KLON,YGFL%NCHEM)
REAL(KIND=JPRB), intent(in)        :: PTEMP(KLON)
REAL(KIND=JPRB), INTENT(IN)        :: PRS(KLON)
REAL(KIND=JPRB), INTENT(IN)        :: PLP(KLON)
REAL(KIND=JPRB), intent(in)        :: PAP(KLON) ! cloud cover
REAL(KIND=JPRB), intent(OUT)       :: PHPLUS(KLON) ! concentration H+
REAL(KIND=JPRB), intent(inout)     :: PY(KLON,YGFL%NCHEM+3) 


! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

INTEGER(KIND=JPIM)        :: itemp,iter,JL
REAL(KIND=JPRB)           :: ZX1,ZX2,ZX3,Zb1,Zb2,Zso2x,Zdso2,Zdisc,Zdnh3,Zxso2o3a,Zxso2o3b
REAL(KIND=JPRB),PARAMETER :: co2=3.20E-4,rg=0.08314
REAL(KIND=JPRB)                 :: ZAIRD
REAL(KIND=JPRB),DIMENSION(KLON) :: ZXLIQ   ! liquid water content 
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkso2  ! Henry's constant for sulfur dioxide
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkh2o2 ! Henry's constant for hydroperoxide
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhko3       ! Henry's constant for ozone
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkso2      ! Dissociation constant for SO2
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkhso3     ! Dissociation constant for HSO3-
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkh2o      ! dissociation constant water
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdknh3      ! dissociation constant ammonia
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhknh3      ! Henry's constant ammonia
REAL(KIND=JPRB),DIMENSION(KLON) :: Zhkco2      ! Henry's constant CO2
REAL(KIND=JPRB),DIMENSION(KLON) :: Zdkco2      ! Dissociation constant CO2
REAL(KIND=JPRB) :: Zphs4                       ! effective dissolvation of S(IV)
REAL(KIND=JPRB) :: Zphso2                      ! effective dissolvation of SO2
REAL(KIND=JPRB) :: Zphh2o2                     ! effective dissolvation of H2O2
REAL(KIND=JPRB) :: Zphozone                    ! effective dissolvation of O3
REAL(KIND=JPRB),DIMENSION(KLON) :: ZPH         ! pH
REAL(KIND=JPRB) :: ZA1,ZA2,ZA,ZB,ZC,ZZ         ! help variables
REAL(KIND=JPRB) :: ZXCOV,ZXLIQR,ZXL,ZTEMP,ZRT,ZTR ! meteo
REAL(KIND=JPRB),DIMENSION(KLON,nreacw)   :: ZRW ! reaction rates
LOGICAL,DIMENSION(KLON)::  LLcloudy

! --- begin --------------------------------
IF (LHOOK) CALL DR_HOOK('TM5_WETCHEM',0,ZHOOK_HANDLE )

!-----------------------------
! wet phase reactions
!-----------------------------


DO JL=KIDIA,KFDIA
  LLcloudy(JL)=.false.

   ZTEMP=PTEMP(JL)
   ZAIRD = 7.24291e16_JPRB*PRS(JL)/ZTEMP
   ! zx1: kg water to m3 water	(m3 water/ kg air)
   ZX1=PLP(JL)*1.e-3_JPRB 
   ZX2=RMD*1.e3_JPRB*ZAIRD/RNAVO    ! kg/m3 (air)
   ZXLIQ(JL) = ZX1/ZX2                            ! dimensionless number (m^3/m^3)
   ! avoid negatives and artificial values(1e-10 is about 0.0001 g/m3)
   if ( ZXLIQ(JL) < 1e-10_JPRB ) ZXLIQ(JL)=0._JPRB 

  ! lwc is dimensionless 
  IF ((ZXLIQ(JL) > 1e-10_JPRB).and.(PAP(JL) > 0.01_JPRB)) THEN 
    LLcloudy(JL)=.true. 
    ZTR=(1._JPRB/ZTEMP-1._JPRB/298_JPRB)
    ZRT=ZTEMP*rg
    ITEMP=MIN(NTEMP,MAX(1_JPIM, nint(ZTEMP-float(ntlow))))
    !
    ! Henry and dissociation equilibria
    !
    Zdkh2o(JL) =1.01e-14_JPRB*exp(-6706.0_JPRB *ZTR)   !h2o<=>hplus+so3--
    Zhkco2(JL) =3.4e-2_JPRB*exp(2420._JPRB*ZTR)        ! is already dimensionless
    !CMK BUG 092005 hkco2(JL) =3.4e-2*(2420.*ZTR)     ! is already dimensionless
    Zdkco2(JL) =4.5E-7_JPRB*exp(-1000._JPRB*ZTR)       !co2aq<=>hco3- + hplus
    Zhkso2(JL) =henry(iso2,itemp)*ZRT                   !dimensionless
    Zdknh3(JL) =1.8e-5_JPRB*exp(-450._JPRB*ZTR)        !nh3<=>nh4+ + OH-
    Zhknh3(JL) =henry(inh3,itemp)*ZRT                   !dimensionless
    Zhkh2o2(JL)=henry(ih2o2,itemp)*ZRT                  !dimensionless
    Zhko3(JL)  =henry(io3,itemp)*ZRT                    !dimensionless
    Zdkso2(JL) =1.7e-2_JPRB*exp(2090._JPRB*ZTR)        !so2<=>hso3m+hplus
    Zdkhso3(JL)=6.6e-8_JPRB*exp(1510._JPRB*ZTR)        !hso3m<=>so3-- + hplus
    !
    ! calculate H+ from initial sulfate, ammonium, hno3, and nh3
    ! if solution is strongly acidic no further calculations are performed
    !

    ZXL=ZXLIQ(JL)*RNAVO*1e-3_JPRB/PAP(JL)
    !ZX1 is initial strong acidity from SO4 and NO3
    !
    !acidity from strong acids alone
    !  
    PHPLUS(JL)=(2._JPRB*PY0(JL,iso4)+PY0(JL,imsa)-PY0(JL,inh4)+ &
       &               PY0(JL,ihno3)+PY0(JL,ino3_a))/ZXL
    PHPLUS(JL)=max(PHPLUS(JL),1e-20_JPRB)
 
  ENDIF
ENDDO
DO iter=1,10
  DO JL=KIDIA,KFDIA
         ! only if solution pH>4.5
       IF ( LLcloudy(JL)  ) THEN
          IF (  (PHPLUS(JL) < 3e-5_JPRB) ) THEN
            ZXL=ZXLIQ(JL)*RNAVO*1e-3_JPRB/PAP(JL)
            ZX1=(2._JPRB*PY0(JL,iso4)+PY0(JL,imsa)+PY0(JL,ihno3)+PY0(JL,ino3_a))/ZXL    
            !ZX2 is initial total NHx
            ZX2=(PY0(JL,inh3)+PY0(JL,inh4))/ZXL
            !ZX3 is combined dissolution and solubility const for CO2
            ZX3=Zdkco2(JL)*Zhkco2(JL)*co2 
            ZA1=Zdkh2o(JL)/Zdknh3(JL)*(1._JPRB+1._JPRB/Zhknh3(JL)) ! integration constant
            ZA2=PY0(JL,iso2)/ZXL      !initial SO2
            ZZ =ZA2/(PHPLUS(JL)/Zdkso2(JL)*(1._JPRB+1._JPRB/Zhkso2(JL))+ &
              &  Zdkhso3(JL)/PHPLUS(JL)+1._JPRB)
            ZA=1._JPRB+ZX2/(ZA1+PHPLUS(JL))
            ZB=-ZX1-ZZ
            ZC=-ZX3-2._JPRB*Zdkhso3(JL)*ZZ
            ZZ=max(0._JPRB,(ZB*ZB-4._JPRB*ZA*ZC))
            PHPLUS(JL)=max(1.e-10_JPRB,(-ZB+sqrt(ZZ))/(2._JPRB*ZA))
        ENDIF
      ENDIF
   ENDDO ! 
ENDDO  !iter
DO JL=KIDIA,KFDIA
  IF (LLcloudy(JL)) THEN
    ZTEMP=PTEMP(JL)
    ZTR=(1._JPRB/ZTEMP-1._JPRB/298_JPRB)
    ZXLIQR=ZXLIQ(JL)/PAP(JL)
    ZXL=ZXLIQ(JL)*RNAVO*1e-3_JPRB/PAP(JL)
    ZPH(JL)=-log10(PHPLUS(JL))     ! pH for diagnostics 

    ! phase factor ratio of aqueous phase to gas phase concentration

    Zphs4   = Zhkso2(JL) *(1._JPRB+Zdkso2(JL)/PHPLUS(JL)+ &
            & Zdkso2(JL)*Zdkhso3(JL)/PHPLUS(JL)/PHPLUS(JL))*ZXLIQR
    Zphso2  =Zhkso2(JL)  *ZXLIQR
    Zphh2o2 =Zhkh2o2(JL) *ZXLIQR
    Zphozone=Zhko3(JL)   *ZXLIQR

    ! the original rate equations could be partly in look-up table

    ZRW(JL,KSO2HP) =8e4_JPRB    *exp(-3560._JPRB*ZTR)/(0.1_JPRB+PHPLUS(JL))
    ZXSO2O3A       =4.39e11_JPRB*exp(-4131._JPRB/ZTEMP)+2.56e3_JPRB*exp(-966._JPRB/ZTEMP)  !S(IV)
    ZXSO2O3B       =2.56e3_JPRB *exp(-966._JPRB /ZTEMP)/PHPLUS(JL)  
    !divide by [H+]!S(IV)

    !  make rate constants dimensionless by multiplying 
    !  by (1./ZXLIQR/avo=6e20)  
    !  multiply with the fractions of concentrations residing 
    !  in the aqueous phase

    ZRW(JL,KSO2HP)=ZRW(JL,KSO2HP)/ZXL*Zphso2/(1._JPRB+Zphs4)*Zphh2o2/(1._JPRB+Zphh2o2)
    ZRW(JL,KSO2O3)=(ZXSO2O3A+ZXSO2O3B)/ZXL*Zphs4/(1._JPRB+Zphs4)*Zphozone/ &
                & (1._JPRB+Zphozone)
  ENDIF !cloudy
ENDDO ! JL LOOP


DO JL=KIDIA,KFDIA
   !
   ! only cloud chemistry if substantial amount of clouds are present 
   !
   IF (LLcloudy(JL)) THEN
      !
      ! oxidation of S(IV) by O3
      !
      Zso2x=PY0(JL,iso2)
      ZXCOV=PAP(JL)
      ZX1=min(100._JPRB,ZRW(JL,kso2o3)*PY0(JL,io3)*PDT)
      Zdso2=PY0(JL,iso2)*ZXCOV*(exp(-ZX1)-1._JPRB)
      !only applied to ZXCOV part of cloud
      Zdso2=max(-PY0(JL,io3)*ZXCOV,Zdso2)! limit to o3 availability
      PY(JL,iso2)=PY0(JL,iso2)+Zdso2 
      !NOTE CMK: paralel MPI should take care here!
      PY(JL,iso4)=PY0(JL,iso4)-Zdso2
      PY(JL,io3) =PY0(JL,io3) +Zdso2

      !
      ! oxidation of S(IV) by H2O2
      !
      !*** here we explicitly solve the dv: 
      !    y'=P-Q*y-R*y*y (P and Q are 0=>b3=0.)
      !
      Zso2x=PY(JL,iso2)
      IF ( Zso2x > tiny(Zso2x) ) THEN
        Zb1=ZRW(JL,kso2hp)
        Zb2=Zb1*(PY0(JL,ih2o2)-Zso2x)
        Zdisc=min(100._JPRB,sqrt(Zb2*Zb2))     ! disc is b2 for b3=0.0
        ZX1=(Zb2-Zdisc)/(-2._JPRB*Zb1)          ! in this case ZX1 =0.
        ZX2=(Zb2+Zdisc)/(-2._JPRB*Zb1)
        ZX3=(Zso2x-ZX1)/(Zso2x-ZX2)*exp(-Zdisc*PDT)
        Zso2x=(ZX1-ZX2*ZX3)/(1.-ZX3)
        Zdso2=(Zso2x-PY(JL,iso2))*ZXCOV
        Zdso2=max(Zdso2,-PY0(JL,ih2o2)*ZXCOV)
        PY(JL,iso2)  = PY(JL,iso2)+Zdso2         ! dso2 is loss of SO2 and H2O2
        PY(JL,iso4)  = PY(JL,iso4)-Zdso2
        PY(JL,ih2o2) = PY0(JL,ih2o2)+Zdso2 
      ENDIF

      !
      ! NH3 uptake in cloud droplets is limited by H2SO4 availability
      ! no HNO3 is considered at this point
      ! assume instantaneous uptake of NH3 incloud  only in cloudy part
      !
      Zdnh3=max((2._JPRB*PY(JL,iso4)+PY0(JL,imsa)-PY0(JL,inh4))*ZXCOV,0._JPRB)
      Zdnh3=max(-PY0(JL,inh3)*ZXCOV,-Zdnh3)
      PY(JL,inh3)=PY0(JL,inh3)+Zdnh3    ! dnh3 is loss of NH3  
      PY(JL,inh4)=PY0(JL,inh4)-Zdnh3

      ! Finally update PY0 concentrations
     
      
      ! Finally also update PY0 concentrations
      
      PY0(JL,inh3)=PY(JL,inh3)
      PY0(JL,inh4)=PY(JL,inh4)
      PY0(JL,iso2)=PY(JL,iso2)
      PY0(JL,iso4)=PY(JL,iso4)
      PY0(JL,io3) =PY(JL,io3)
      PY0(JL,ih2o2)=PY(JL,ih2o2)

   ENDIF     !cloudy
ENDDO 


IF (LHOOK) CALL DR_HOOK('TM5_WETCHEM',1,ZHOOK_HANDLE )
END SUBROUTINE TM5_WETCHEM
