MODULE COTWORESTRESS_MOD
CONTAINS
SUBROUTINE COTWORESTRESS(KIDIA,KFDIA,KLON,KVTYPE,&
     & PTM1, PQM1  ,PAPHM1,&
     & PTSKM1M,&
     & PEVAP, PLAI,  &
     & PSRFD ,PRAQ, PMU0, &
     & PF2, PQS,  &
     & PAN, PAG,PRD, &
     & PWET,PDSP,PDMAXT)

  !**   *COTWORESTRESS* - CALCULATES NET ASSIMILATION OF CO2 AND CANOPY CONDUCTANCE

  !     A. Boone       * Meteo-France *     27/10/97
  !     (following Belair)
  !     MODIFIED BY
  !     V. Masson and V. Rivailland            12/03
  !     modification of ISBA routines order
  !     M.H. Voogt (KNMI) "C-Tessel"  09/2005
  !     S. Lafont (ECMWF) C-TESSEL 18/05

  !     PURPOSE
  !     -------
  !     Calculates net assimilation of CO2 and leaf/canopy conductance.

  !     INTERFACE
  !     ---------
  !     COTWORESTRESS IS CALLED BY *VSURF_MOD*

  !     PARAMETER     DESCRIPTION                                   UNITS
  !     ---------     -----------                                   -----
  !     INPUT PARAMETERS (INTEGER):

  !     *KVTYPE*       VEGETATION TYPE CORRESPONDING TO TILE

  !     INPUT PARAMETERS (REAL)

  !     *PTM1*         TEMPERATURE AT T-1                            K
  !     *PQM1*         SPECIFIC HUMIDITY AT T-1                      KG/KG
  !     *PAPHM1*       PRESSURE AT T-1                               PA
  !     *PTSKM1M*      SURFACE TEMPERATURE                           K
  !     *PEVAP*        PRELIMINARY MOISTURE FLUX                     KG/M2/S
  !     *PLAI*         LEAF AREA INDEX                               M2/M2
  !     *PSRFD*        DOWNWARD SHORT WAVE RADIATION FLUX AT SURFACE W/M2
  !     *PRAQ*         PRELIMINARY AERODYNAMIC RESISTANCE            S/M
  !     *PMU0*        LOCAL COSINE OF INSTANTANEOUS MEAN SOLAR ZENITH ANGLE
  !     *PF2*          SOIL MOISTURE STRESS FUNCTION                 -
  !     *PQS*          SATURATION Q AT SURFACE                       KG/KG

  !     OUTPUT PARAMETERS (REAL):

  !     *PAN*          NET CO2 ASSIMILATION OVER CANOPY          KG_CO2/M2/S
  !                    positive downwards, to be changed for diagnostic output
  !     *PAG*          GROSS CO2 ASSIMILATION OVER CANOPY        KG_CO2/M2/S
  !                    positive downwards, to be changed for diagnostic output
  !     *PRD*          DARK RESPIRATION                          KG_CO2/M2/S
  !                    positive upwards
  !     *PWET*         "BULK" STOMATAL RESISTANCE = canopy resistance  S/M
  !     *PDSP*         specific humidity deficit for PDHVEGS
  !     *PDMAXT*       maximum specific humidity deficit for PDHVEGS

  !     METHOD
  !     ------
  !     Calvet et al. 1998 Forr. Agri. Met. [from model of Jacobs(1994)]

  !     REFERENCE
  !     ---------
  !     Calvet et al. 1998 Forr. Agri. Met.

  !     ------------------------------------------------------------------------

  USE PARKIND1     ,ONLY : JPIM, JPRB
  USE YOMHOOK      ,ONLY : LHOOK,   DR_HOOK
  USE YOS_CST      ,ONLY : RTT, RD, RETV
  USE YOS_AGS      ,ONLY : RPARCF, RRACCF, RCONDCTMIN, &
       &                         RDMAXN, RDMAXX, RAW, RASW, RBW, &
       &                         RCO2, RABC, RPOI, &
       &                         RVFZEROST, RVEPSO, RVGAMM, RVQDGAMM, &
       &                         RVQDGMES, RVT1GMES, RVT2GMES, RVAMMAX, &
       &                         RVQDAMMAX, RVT1AMMAX, RVT2AMMAX, &
       &                         RVGMES, RVGC, &
       &                         LVSTRESS, RVAH, RVBH, RVF2I, RVDMAX
  USE CCETR_MOD
  USE COTWO_MOD

  IMPLICIT NONE
  INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA
  INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA
  INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
  INTEGER(KIND=JPIM),INTENT(IN)    :: KVTYPE(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM1(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM1(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHM1(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSKM1M(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVAP(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAI(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PSRFD(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PRAQ(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PMU0(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PF2(KLON)
  REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAN(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PAG(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRD(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PWET(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDSP(KLON)
  REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDMAXT(KLON)

  !*         0.     LOCAL VARIABLES.
  !                 ----- ----------

  INTEGER(KIND=JPIM) :: JL,JINT   ! index for loops

  REAL(KIND=JPRB)    :: ZTSK(KLON), ZIA(KLON), ZGAMMT(KLON), ZRHO(KLON), &
       & ZDSP(KLON), ZCO2(KLON), ZMU0(KLON), ZAMMAX(KLON), ZGMEST(KLON), &
       & ZTAN(KLON), ZTAG(KLON), ZTRD(KLON), ZTGS(KLON), ZXIA(KLON), &
       & ZAN0(KLON), ZAG0(KLON), ZRD0(KLON), ZGS0(KLON), ZXTGS(KLON), &
       & ZDMAXSTAR(KLON), ZFZEROT(KLON), ZDMAXT(KLON), ZFZEROSTAR(KLON), &
       & ZFZERON(KLON), ZGMESTN(KLON),ZRVGC(KLON),ZRVEPSO(KLON),Z1(KLON)

  !  ZTSK    = surface/skin temperature (degrees C)
  !  ZIA     = absorbed PAR at the top of the canopy (W m-2)
  !  ZGAMMT  = CO2 compensation point at T=Tskin (kgCO2 kgAir-1)
  !  ZRHO    = air density (kg m-3)
  !  ZDSP    = corrected specific humidity deficit (kg kg-1)
  !  ZCO2    = corrected atmospheric concentration of CO2 at canopy level (kgCO2 kgAir-1)
  !  ZMU0   = cosine of solar zenith angle
  !  ZAMMAX  = leaf photosynthetic capacity at T=Tskin (kgCO2 kgAir-1 m s-1)
  !  ZGMEST  = mesophyll conductance at T=Tskin corrected for moisture stress (m s-1)
  !  ZTAN    = sum for integrated net assimilation (kgCO2 kgAir-1 m s-1)
  !  ZTAG    = sum for integrated gross assimilation (kgCO2 kgAir-1 m s-1)
  !  ZTRD    = sum for integrated dark respiration (kgCO2 kgAir-1 m s-1)
  !  ZTGS    = sum for integrated leaf conductance (m s-1)
  !  ZXIA    = absorbed PAR at different Gaussian levels in the canopy (W m-2)
  !  ZAN0    = net assimilation at each interval in the canopy (kgCO2 kgAir-1 m s-1)
  !  ZAG0    = gross assimilation at each interval in the canopy (kgCO2 kgAir-1 m s-1)
  !  ZRD0    = dark respiration at each interval in the canopy (kgCO2 kgAir-1 m s-1)
  !  ZGS0    = leaf conductance at each interval in the canopy (m s-1)
  !  ZXTGS   = total canopy conductance (m s-1)

  !  ZFZEROT = fzero: ideal value of f, no photorespiration or specific humidity deficit
  !            (-)
  !  ZDMAXT  = maximum specific humidity deficit of atmosphere tolerated by
  !            vegetation (kg kg-1)
  !  ZDMAXSTAR = maximum specific humidity deficit of atmosphere tolerated
  !              by vegetation without soil water stress (kg kg-1)
  !  ZFZEROSTAR= fzero without soil water stress for woody vegetation
  !              (-)
  !  ZFZERON = minimum value for fzero in defensive woody strategy
  !  ZGMESTN = gmest value at pf2=rvf2i in offensive woody strategy

  !     -------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COTWORESTRESS_MOD:COTWORESTRESS',0,ZHOOK_HANDLE)

! initialization of local variables
  DO JL=KIDIA,KFDIA
ZTSK(JL)=0.0_JPRB
ZIA(JL)=0.0_JPRB
ZGAMMT(JL)=0.0_JPRB
ZRHO(JL)=0.0_JPRB
ZDSP(JL)=0.0_JPRB
ZCO2(JL)=0.0_JPRB
ZMU0(JL)=0.0_JPRB
ZAMMAX(JL)=0.0_JPRB
ZGMEST(JL)=0.0_JPRB
ZTAN(JL)=0.0_JPRB
ZTAG(JL)=0.0_JPRB
ZTRD(JL)=0.0_JPRB
ZTGS(JL)=0.0_JPRB
ZXIA(JL)=0.0_JPRB
ZAN0(JL)=0.0_JPRB
ZAG0(JL)=0.0_JPRB
ZRD0(JL)=0.0_JPRB
ZGS0(JL)=0.0_JPRB
ZXTGS(JL)=0.0_JPRB
ZDMAXSTAR(JL)=0.0_JPRB
ZFZEROT(JL)=0.0_JPRB
ZDMAXT(JL)=0.0_JPRB
ZFZEROSTAR(JL)=0.0_JPRB
ZFZERON(JL)=0.0_JPRB
ZGMESTN(JL)=0.0_JPRB
ZRVGC(JL)=0.0_JPRB
ZRVEPSO(JL)=0.0_JPRB
Z1(JL) =0.0_JPRB
  ENDDO

 ! Skin temperature : convert from K to C
  DO JL=KIDIA,KFDIA
     ! Skin temperature : convert from K to C
     ZTSK(JL)=PTSKM1M(JL)-RTT
     Z1(JL)=0.1_JPRB*(ZTSK(JL)-25._JPRB)
     ! Absorbed PAR
     ZIA(JL)=PSRFD(JL)*RPARCF
  ENDDO
  !-------------------------------------
  ! moisture stress response (offensive/defensive strategy) for woody (trees) and
  ! herbaceaus (grass,crops) vegetation:
  ! Add soil moisture stress effect to leaf conductance:
  DO JL=KIDIA,KFDIA
     IF (KVTYPE(JL)>= 0._JPRB) THEN
     ZGMEST(JL)=RVGMES(KVTYPE(JL))
     ZFZEROT(JL)=RVFZEROST(KVTYPE(JL))
     ZDMAXT(JL)=RVDMAX(KVTYPE(JL))
     ZRVGC(JL)=RVGC(KVTYPE(JL))
     ZRVEPSO(JL)=RVEPSO(KVTYPE(JL))
  ELSE
     ZGMEST(JL)=0._JPRB
     ZFZEROT(JL)=0._JPRB
     ZDMAXT(JL)=0._JPRB
     ZRVGC(JL)=0._JPRB
     ZRVEPSO(JL)=0._JPRB
  ENDIF
ENDDO

! VEGETATION TYPES ARE:
! 1  DECIDUOUS
! 2  CONIFEROUS
! 3  EVERGREEN
! 4  C3 GRASS
! 5  C4 GRASS
! 6  C3 CROPS
! 7  C4 CROPS

! MATCHING BATS table with ECOCLIMAP table

! (1)  ! Crops, Mixed Farming                   =>! 7  C4 CROPS
! (2)  ! Short Grass                            =>! 4  C3 GRASS
! (3)  ! Evergreen Needleleaf Trees             =>! 2  CONIFEROUS
! (4)  ! Deciduous Needleleaf Trees             =>! 2  CONIFEROUS
! (5)  ! Deciduous Broadleaf Trees              =>! 1  DECIDUOUS
! (6)  ! Evergreen Broadleaf Trees              =>! 3  EVERGREEN
! (7)  ! Tall Grass                             =>! 5  C4 GRASS
! (8)  ! Desert                                 => ?
! (9)  ! Tundra                                 =>! 5  C4 GRASS
! (10) ! Irrigated Crops                        =>! 6  C3 CROPS
! (11) ! Semidesert                             =>! 5  C4 GRASS
! (12) ! Ice Caps and Glaciers                  =>?
! (13) ! Bogs and Marshes                       =>! 4  C3 GRASS
! (14) ! Inland Water                           =>?
! (15) ! Ocean                                  =>?
! (16) ! Evergreen Shrubs                       =>! 5  C4 GRASS
! (17) ! Deciduous Shrubs                       =>! 4  C3 GRASS
! (18) ! Mixed Forest/woodland                  =>! 1  DECIDUOUS
! (19) ! Interrupted Forest                     =>! 1  DECIDUOUS
! (20) ! Water and Land Mixtures                =>! 4  C3 GRASS

  ! herbaceous-----------herbaceous------------herbaceous-----------herbaceous---
  DO JL=KIDIA,KFDIA
!     IF (KVTYPE(JL) == 4 .OR. KVTYPE(JL) == 5 .OR. KVTYPE(JL) == 6 .OR. KVTYPE(JL) == 7) THEN  !ECOCLIMAP classification
     IF (KVTYPE(JL) == 1 .OR. KVTYPE(JL) == 2 .OR. KVTYPE(JL) == 7 .OR. KVTYPE(JL) == 9 .OR. &
       & KVTYPE(JL) == 10 .OR. KVTYPE(JL) == 11 .OR. KVTYPE(JL) == 13 .OR. KVTYPE(JL) == 16 .OR. &
       & KVTYPE(JL) == 17 .OR. KVTYPE(JL) == 20 .OR. KVTYPE(JL) == 0) THEN  !BATS classification matching

       ZDMAXSTAR(JL)=EXP((LOG(ZGMEST(JL)*1000._JPRB)-RVAH(KVTYPE(JL)))/RVBH(KVTYPE(JL)))/1000._JPRB
    ! compensation point: temperature response
     ZGAMMT(JL)=RVGAMM(KVTYPE(JL))*EXP(Z1(JL)*LOG(RVQDGAMM(KVTYPE(JL))))

        ! defensive soil water stress response AND soil moist above critical value
        IF (LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) >= RVF2I(KVTYPE(JL)))) THEN
           ZDMAXT(JL)=RDMAXN+(ZDMAXSTAR(JL)-RDMAXN)*(PF2(JL)-RVF2I(KVTYPE(JL)))/(1._JPRB-RVF2I(KVTYPE(JL)))
           ZGMEST(JL)=EXP(RVAH(KVTYPE(JL))+RVBH(KVTYPE(JL))*LOG(ZDMAXT(JL)*1000._JPRB))/1000._JPRB

           ! defensive soil water stress response AND soil moist below critical value
        ELSEIF (LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) < RVF2I(KVTYPE(JL)))) THEN
           ZDMAXT(JL)=RDMAXN
           ZGMEST(JL)=(EXP(RVAH(KVTYPE(JL))+RVBH(KVTYPE(JL))*LOG(RDMAXN*1000._JPRB))/1000._JPRB)*&
                & PF2(JL)/RVF2I(KVTYPE(JL))

           ! offensive soil water stress response AND soil moist above critical value
        ELSEIF (.NOT. LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) >= RVF2I(KVTYPE(JL)))) THEN
           ZDMAXT(JL)=RDMAXX+(ZDMAXSTAR(JL)-RDMAXX)*(PF2(JL)-RVF2I(KVTYPE(JL)))/(1._JPRB-RVF2I(KVTYPE(JL)))
           ZGMEST(JL)=EXP(RVAH(KVTYPE(JL))+RVBH(KVTYPE(JL))*LOG(ZDMAXT(JL)*1000._JPRB))/1000._JPRB

           ! offensive soil water stress response AND soil moist below critical value
        ELSEIF (.NOT. LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) < RVF2I(KVTYPE(JL)))) THEN
           ZDMAXT(JL)=RDMAXX*PF2(JL)/RVF2I(KVTYPE(JL))
           ZGMEST(JL)=EXP(RVAH(KVTYPE(JL))+RVBH(KVTYPE(JL))*LOG(RDMAXX*1000._JPRB))/1000._JPRB
        ENDIF

       ! Modification Seb
       !to  limit photosynthesis below wilting point
        IF (.NOT. LVSTRESS(KVTYPE(JL)) .AND. ((ZDMAXT(JL) <= RDMAXN)) ) THEN

            ZDMAXT(JL) = RDMAXN
            ZGMEST(JL) = (EXP(RVAH(KVTYPE(JL))+RVBH(KVTYPE(JL))*LOG(RDMAXN*1000._JPRB))/1000._JPRB)*PF2(JL)/RVF2I(KVTYPE(JL))
        ENDIF


        ! woody-------------woody-------------woody-------------woody------------woody

!     ELSEIF (KVTYPE(JL) == 1 .OR. KVTYPE(JL) == 2 .OR. KVTYPE(JL) == 3) THEN  !ECOCLIMAP classification
     ELSEIF (KVTYPE(JL) == 3 .OR. KVTYPE(JL) == 4 .OR. KVTYPE(JL) == 5 .OR. KVTYPE(JL) == 6 .OR. &
           & KVTYPE(JL) == 18 .OR. KVTYPE(JL) == 19) THEN  !BATS classification matching
     ! compensation point: temperature response
     ZGAMMT(JL)=RVGAMM(KVTYPE(JL))*EXP(Z1(JL)*LOG(RVQDGAMM(KVTYPE(JL))))
        ZFZEROSTAR(JL)=(RAW-LOG(ZGMEST(JL)*1000._JPRB))/RBW
        ZFZERON(JL)=(RASW-LOG(ZGMEST(JL)*1000._JPRB))/RBW
        ZGMESTN(JL)=EXP(RASW-RBW*ZFZEROSTAR(JL))/1000._JPRB

        ! defensive soil water stress response AND soil moist above critical value
        IF (LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) >= RVF2I(KVTYPE(JL)))) THEN
           ZFZEROT(JL)=ZFZERON(JL)+(ZFZEROSTAR(JL)-ZFZERON(JL))*(PF2(JL)-RVF2I(KVTYPE(JL)))/&
                &(1._JPRB-RVF2I(KVTYPE(JL)))
!           ZGMEST(JL)=EXP(RASW-RBW*ZFZEROT(JL))

           ! defensive soil water stress response AND soil moist below critical value
        ELSEIF (LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) < RVF2I(KVTYPE(JL)))) THEN
           ZGMEST(JL)=MAX(1.0E-6_JPRB,ZGMEST(JL)*PF2(JL)/RVF2I(KVTYPE(JL)))
           ZFZEROT(JL)=MIN(.95_JPRB,(RASW-LOG(ZGMEST(JL)*1000._JPRB))/RBW)

           ! offensive soil water stress response AND soil moist above critical value
        ELSEIF (.NOT. LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) >= RVF2I(KVTYPE(JL)))) THEN
           ZGMEST(JL)=ZGMESTN(JL)+(ZGMEST(JL)-ZGMESTN(JL))*(PF2(JL)-RVF2I(KVTYPE(JL)))/(1._JPRB-RVF2I(KVTYPE(JL)))
           ZFZEROT(JL)=ZFZEROSTAR(JL)

           ! offensive soil water stress response AND soil moist below critical value
        ELSEIF (.NOT. LVSTRESS(KVTYPE(JL)) .AND. (PF2(JL) < RVF2I(KVTYPE(JL)))) THEN
           ZGMEST(JL)=ZGMESTN(JL)*PF2(JL)/RVF2I(KVTYPE(JL))
           ZFZEROT(JL)=MIN(.95_JPRB,(RASW-LOG(ZGMEST(JL)*1000._JPRB))/RBW)
        ENDIF

     ENDIF
  END DO

  DO JL=KIDIA,KFDIA
     PDMAXT(JL)=ZDMAXT(JL)
     !-------------------------

     ! specific humidity deficit (kg kg-1) corrected to canopy level
     ZRHO(JL)=PAPHM1(JL)/( RD*PTM1(JL)*(1._JPRB+RETV*PQM1(JL)))
     !ZDSP=MAX(0._JPRB,PQS-PQM1-PEVAP*PRAQ/ZRHO)
     ! bug correction S.lafont  PEVAP is <0 so it is +PEVAP
     PDSP(JL)=MAX(0._JPRB,PQS(JL)-PQM1(JL)+PEVAP(JL)*PRAQ(JL)/ZRHO(JL))

     ! Atmospheric concentration for CO2, not taking into account the aerodynamic
     ! resistance for CO2, since we work with a respiration calibration
     ZCO2=RCO2
     ! originally it was:
!     ZCO2=RCO2+PRAQ*RRACCF*PCO2FLUX/ZRHO

     ! Cosine of solar zenith angle
     ! the minimum value of 0.1 is chosen, in order to prevent a division by zero
     ! in CCETR. (SWdown is interpolated, so it can have values higher than zero,
     ! while the sun has not risen yet).
     ZMU0(JL)=MAX(PMU0(JL),0.1_JPRB)
  END DO


  DO JL=KIDIA,KFDIA
     ! Compute temperature response functions for Am,max and gmes:
     IF (KVTYPE(JL)>=0._JPRB) THEN
! print *,' KVTYPE(JL)=',KVTYPE(JL), 'RVQDAMMAX=',RVQDAMMAX(KVTYPE(JL))

     ZAMMAX(JL)=(RVAMMAX(KVTYPE(JL))*EXP(Z1(JL)*LOG(RVQDAMMAX(KVTYPE(JL))))) &
          & /((1._JPRB+EXP(0.3_JPRB*(RVT1AMMAX(KVTYPE(JL))-ZTSK(JL))))* &
          & (1._JPRB+EXP(0.3_JPRB*(ZTSK(JL)-RVT2AMMAX(KVTYPE(JL))))))
     ZGMEST(JL)=(ZGMEST(JL)*EXP(Z1(JL)*LOG(RVQDGMES(KVTYPE(JL))))) &
          & /((1._JPRB+EXP(0.3_JPRB*(RVT1GMES(KVTYPE(JL))-ZTSK(JL))))* &
          & (1._JPRB+EXP(0.3_JPRB*(ZTSK(JL)-RVT2GMES(KVTYPE(JL))))))
  ENDIF
  END DO
  ! Integration over the canopy:
  ! SIZE(RABC) increments are used to approximate the integral.
  DO JL=KIDIA,KFDIA
     ZTAN(JL)=0._JPRB
     ZTAG(JL)=0._JPRB
     ZTRD(JL)=0._JPRB
     ZTGS(JL)=0._JPRB
  END DO

  DO JINT=1,SIZE(RABC)
     ! jint=1 is the lowest part of the canopy, jint=size(rabc) is the highest part.
     !  Diffusion of incident radiation:

     CALL CCETR(KIDIA,KFDIA,KLON,KVTYPE,ZIA,ZMU0,RABC(JINT),PLAI,ZXIA)

     !  Compute conductance and assimilation of CO2:
     CALL COTWO(KIDIA,KFDIA,KLON,ZAN0,ZAG0,ZRD0,ZGS0,ZRVGC,ZCO2, &
          & PDSP,ZDMAXT,ZXIA,ZGAMMT, &
          & ZFZEROT,ZGMEST,ZRVEPSO,ZAMMAX)

     DO JL=KIDIA,KFDIA
        ZTAN(JL)=ZTAN(JL)+ZAN0(JL)*RPOI(JINT)
        ZTAG(JL)=ZTAG(JL)+ZAG0(JL)*RPOI(JINT)
        ZTRD(JL)=ZTRD(JL)+ZRD0(JL)*RPOI(JINT)
        ZTGS(JL)=ZTGS(JL)+ZGS0(JL)*RPOI(JINT)
     END DO
  END DO

  ! Net assimilation, gross assimilation and dark respiration over canopy
  ! (kgCO2 m-2 s-1) An,Ag positive downwards (to be changed in co2.F90 for
  ! diagnostic output), Rd positive upwards
  DO JL=KIDIA,KFDIA
     IF (KVTYPE(JL)>0._JPRB) THEN
        PAN(JL)=ZTAN(JL)*PLAI(JL)*ZRHO(JL)
        PAG(JL)=ZTAG(JL)*PLAI(JL)*ZRHO(JL)
        PRD(JL)=ZTRD(JL)*PLAI(JL)*ZRHO(JL)

        ! Total conductance over canopy (m s-1)
        ZXTGS(JL)=ZTGS(JL)*PLAI(JL)

        ! Canopy resistance from Ags (s m-1)
        PWET(JL)=1._JPRB/MAX(RCONDCTMIN,ZXTGS(JL))
     ELSE
        PAN(JL)  =0._JPRB
        PAG(JL)  =0._JPRB
        PRD(JL)  =0._JPRB
        ZTGS(JL) =0._JPRB
        ZXTGS(JL)=0._JPRB
        PWET(JL) =0._JPRB
     ENDIF
  END DO


IF (LHOOK) CALL DR_HOOK('COTWORESTRESS_MOD:COTWORESTRESS',1,ZHOOK_HANDLE)
END SUBROUTINE COTWORESTRESS
END MODULE COTWORESTRESS_MOD
