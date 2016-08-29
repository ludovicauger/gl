SUBROUTINE M7_DELCOA &
  & (KIDIA   , KFDIA , KLON    , KLEV,   &
  &  PAERML  , PAERNL, PM6RP   , PA4DELT , PANEW,    &
  &  PA      , PB    , PBFRACT1, PBFRACT2, &
  &  PBFRACT5, PSO4_5, PSO4_6  , PSO4_7    )
  ! 
  !    Authors: 
  !    --------- 
  !    E. Vignati and J. Wilson, JRC/EI (original source)                09/2000
  !    P. Stier, MPI                    (f90-version, changes, comments)    2001 
  ! 
  !    Version/History: 
  !    ----------------
  !    equivalent to the version delco_n2 of the m7 boxmodel 
  !    + use of the analytical solution 
  ! 
  !    Purpose 
  !    --------- 
  !    This routine calculates changes in number concentration of 
  !    each aerosol mode over the time step, due to coagulation with 
  !    the current mode and all higher ones. 
  ! 
  !    Method: 
  !    ----------- 
  !    *delcoa*  integrates for each mode dn/dt=c -a*n^2 -b*n  over ztmst  
  ! 
  !    The resulting particles are assumed to reside in the 
  !    mode of highest mode of the pair of particles colliding. 
  !    1+1=>1 1+2=>2 1+3=>3, 2+2=>2 2+3=>3, 3+3=>3. 
  !    zc is now non zero for mode 1 only (nucleation). 
  !    All formation of higher mode particles is handled in dconc. 
  ! 
  !   0For climatological studies, 5 day accumulation mode concs are  
  !    within a factor of 2 of the full model.  
  ! 
  !    Interface 
  !    ----------- 
  !    *m7_delcoa* is called from *m7_dnum* 
  ! 
  !    Externals 
  !    ----------- 
  !    none 
  ! 
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !
 
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOMPHY2   ,ONLY : YRPHY2
USE YO_AERO_M7 ,ONLY : NMOD,    NSOL,    NAERMOD,             & 
  &                    IAITI,   IBCKI,   IOCKI,   IBCKS,      & 
  &                    IOCKS,   IBCAS,   IOCAS,   IBCCS,      &
  &                    IOCCS,   IDUCI,   IDUAI,   IACCI,      &
  &                    ICOAI,   IAITS

USE YOMLUN    ,ONLY : NULOUT

                                  
  IMPLICIT NONE 

  !--- Parameter list:
  !
  ! paerml          = total aerosol mass for each compound 
  !                   [molec. cm-3 for sulphate; ug m-3 for others]
  ! paernl          = aerosol number for each mode [cm-3]
  ! pm6rp           = mean mode actual radius (wet radius for soluble modes 
  !                   and dry radius for insoluble modes) [cm]
  ! pa4delt(:,:,:)  = change in H2SO4 mass of the respective mode over one timstep 
  !                   due to:
  !                      - nucleation of H2SO4 (calculated in m7_nuck)
  !                      - coagulation (calculated in m7_concoag)
  ! panew           = number of nucleated particles (during 1 timestep) [1] 
  ! pa              = unimodal coagulation coefficient (zcom(mod)) []
  ! pb              = inter-modal coagulation with higher modes
  !                   (zcom(mod) * n(jmod+1)) []
  ! pbfractx(:,:,y) = fraction of the total number of particles removed by 
  !                   coagulation from mode x that is moved to mode y+1 [1]
  ! pso4_x          = mass of sulphate condensed on insoluble mode x [molec. cm-3]
  ! 
  !--- Local variables:
  !
  ! zansum          = aerosol number in the respective mode [cm-3]
  ! zxxsum          = aerosol mass for compound xx in the respective
  !                   mode, e.g. xx = bc, oc, a4 (sulfate) 
  !                   [g cm-3 for bc,oc and molec. cm-3 for sulfate]
  ! zxxav           = average mass of a sulfate particle in the respective
  !                   mode [molecules]
  ! zxxavy          = average mass of species xx in mode y []
  !                   where xx is ss, du, bc, oc, or a4 for sulfate
  !                   [molecules for sulfate and ug for others]
  ! zanli(:,:,:)    = Number of particles moved by the inter-modal 
  !                   coagulation []
  ! zansq(:,:,:)    = Number of particles moved by the intra-modal 
  !                   coagulation []
  ! zaernt(:,:,:)   = New particle number n(t+dt) after the integration
  !                   of the aerosol dynamics equation [cm-3]

  !--- Parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV
 
REAL(KIND=JPRB),INTENT(IN) :: &
  & PANEW(KLON ,KLEV),               PM6RP(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(OUT) :: &
  & PA4DELT(KLON ,KLEV,NAERMOD)
 
REAL(KIND=JPRB),INTENT(INOUT) :: &
  & PAERML(KLON ,KLEV,NAERMOD),   PAERNL(KLON ,KLEV,NMOD) 
 
REAL(KIND=JPRB),INTENT(INOUT) :: PBFRACT1(KLON ,KLEV,NMOD-1),  PBFRACT2(KLON ,KLEV,NMOD-1),     & 
  &                PBFRACT5(KLON ,KLEV,3)
 
REAL(KIND=JPRB),INTENT(IN) :: PA(KLON ,KLEV,NMOD),          PB(KLON ,KLEV,NMOD)
 
REAL(KIND=JPRB),INTENT(IN) :: PSO4_5(KLON ,KLEV),           PSO4_6(KLON ,KLEV),              & 
  &                PSO4_7(KLON ,KLEV)
 
  ! Local variables: 
 
INTEGER(KIND=JPIM) :: JMOD, JL, JK, JKMOD
 
REAL(KIND=JPRB) :: ZA4AV1(KLON ,KLEV),           ZA4AV2(KLON ,KLEV),              & 
  &                ZBCAV2(KLON ,KLEV),           ZOCAV2(KLON ,KLEV),              &
  &                ZBCAV3(KLON ,KLEV),           ZOCAV3(KLON ,KLEV),              & 
  &                ZBCAV4(KLON ,KLEV),           ZOCAV4(KLON ,KLEV),              & 
  &                ZBCAV5(KLON ,KLEV),           ZOCAV5(KLON ,KLEV),              & 
  &                ZDUAV6(KLON ,KLEV),           ZDUAV7(KLON ,KLEV) 
 
REAL(KIND=JPRB) :: ZANLI(KLON ,KLEV,NMOD),       ZANSQ(KLON ,KLEV,NMOD),          &
  &                ZAERNT(KLON ,KLEV,NMOD) 

REAL(KIND=JPRB) :: ZM6RP(NMOD),                  ZCRTCST(NMOD)

  ! Auxiliary variables: 
 
REAL(KIND=JPRB) :: ZANSUM, ZBCSUM, ZOCSUM, ZA4SUM, ZA4AV,                         & 
  &                ZTOP,   ZBOT,   ZATOT,  ZANSE,  ZANLE,                         & 
  &                ZE1,    ZF1,    ZF2,    ZF3,    ZF4,    ZR1,                   &
  &                ZTMST,  ZC

REAL(KIND=JPRB) :: ZAMLOSS5,      ZAMLOSS6,      ZAMLOSS7,      ZANLOSS5,         &
  &                ZANLOSS6,      ZANLOSS7,      ZTLOSS,        ZBFOFAC,   ZMS,   &
  &                ZBFNFAC,       ZBFTOT,        ZAERNI,        ZANYTNT,          &
  &                ZANYTNI,       ZANYTNS,       ZANYTNM,       ZTOTN,            &
  &                ZAERNS

REAL(KIND=JPRB) :: ZEPSNUM

#include "m7_coat.intfb.h"
#include "m7_concoag.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DELCOA',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YRPHY2%TSPHY)

  !--- 0) Initialisations: ------------------------------------------------ 
 
  ZTMST  = TSPHY

  ZEPSNUM=1.E-10_JPRB                          ! sufficient number of particles
 
  ZA4AV       = 0._JPRB 
  ZA4AV1(:,:) = 0._JPRB
  ZA4AV2(:,:) = 0._JPRB
  ZBCAV2(:,:) = 0._JPRB
  ZOCAV2(:,:) = 0._JPRB
  ZBCAV3(:,:) = 0._JPRB
  ZOCAV3(:,:) = 0._JPRB
  ZBCAV4(:,:) = 0._JPRB
  ZOCAV4(:,:) = 0._JPRB
  ZBCAV5(:,:) = 0._JPRB
  ZOCAV5(:,:) = 0._JPRB
 
  !--- 1) Insoluble modes 
  ! 
  DO JK=1,KLEV 
     DO JL=KIDIA,KFDIA 

        !--- Dust modes insoluble: 
        !    Calculate average mass (used in concoag)

        IF(PAERNL(JL,JK,IACCI) > 0.0_JPRB) THEN
           ZDUAV6(JL,JK) = (PAERML(JL,JK,IDUAI)*1.E-6_JPRB) / PAERNL(JL,JK,IACCI)
        ELSE
           ZDUAV6(JL,JK)=0._JPRB
        ENDIF
        IF(PAERNL(JL,JK,ICOAI) > 0.0_JPRB) THEN
           ZDUAV7(JL,JK) = (PAERML(JL,JK,IDUCI)*1.E-6_JPRB) / PAERNL(JL,JK,ICOAI)
        ELSE
           ZDUAV7(JL,JK)=0._JPRB 
        ENDIF

        !--- Aitken mode insoluble:
        !    Only considered process: 
        !    Coagulation and transfer from the insoluble aitken mode 
        !    to the soluble aitken and accumulation modes.

        ZANSUM=PAERNL(JL,JK,IAITI) 
        ZBCSUM=PAERML(JL,JK,IBCKI)*1.E-6_JPRB 
        ZOCSUM=PAERML(JL,JK,IOCKI)*1.E-6_JPRB 
        ZAERNT(JL,JK,IAITI)=ZANSUM 
        ZANLI(JL,JK,IAITI)=0.0_JPRB 
        ZANSQ(JL,JK,IAITI)=0.0_JPRB 

        !--- Calculations only in presence of sufficient particles:

!        IF (zansum > 1.E-10_JPRB) THEN 
        IF (ZANSUM > ZEPSNUM) THEN 
 
           ! --- Average mass for a bc/oc particle in the aitken mode [ug]:

           ZBCAV5(JL,JK)=ZBCSUM/ZANSUM 
           ZOCAV5(JL,JK)=ZOCSUM/ZANSUM 

           !--- 1.1) Case of no coagulation:
           !
           !         (pa(jl,jk,iaiti) < 1.e-15 .AND. pb(jl,jk,iaiti) < 1.e-15) 
           !
           !         => Nothing to be done
              
           !--- 1.2) Case with coagulation:

           IF (PA(JL,JK,IAITI) >= 1.E-15_JPRB .OR. PB(JL,JK,IAITI) >= 1.E-15_JPRB) THEN
                 
              !--- 1.2.1) Case of no inter-modal coagulation:
              !           dn/dt = -a*n**2 => 
              !           n(t)  = n0/(1 + n0*a*(t-t0))

              IF (PB(JL,JK,IAITI) < 1.E-15_JPRB) THEN 
                 ZAERNT(JL,JK,IAITI)=ZANSUM/(1.0_JPRB+ZANSUM*PA(JL,JK,IAITI)*ZTMST) 
                 ZANLI(JL,JK,IAITI)=0.0_JPRB 
                 ZANSQ(JL,JK,IAITI)=ZANSUM-ZAERNT(JL,JK,IAITI) 

              !--- 1.2.2) Case with inter- and intra-modal coagulation:
              !           dn/dt = -a*n**2 - b*n => 
              !           n(t)  = (b*n0*exp(-b(t-t0)))/((n0*a)(1-exp(-b(t-t0)))+b)
              ELSE   
                 !--- Calculate n(t+dt):
                 ZE1=EXP(-PB(JL,JK,IAITI)*ZTMST) 
                 ZTOP=PB(JL,JK,IAITI)*ZANSUM*ZE1 
                 ZBOT=ZANSUM*PA(JL,JK,IAITI)*(1.0_JPRB-ZE1)+PB(JL,JK,IAITI) 
                 ZAERNT(JL,JK,IAITI)=ZTOP/ZBOT 
                 !--- Limit n(t+dt) to available particle in the mode:
                 ZAERNT(JL,JK,IAITI)=MIN(ZAERNT(JL,JK,IAITI), ZANSUM) 
                 !--- Total change in particle numbers of the mode due to coagulation:
                 ZATOT=ZANSUM-ZAERNT(JL,JK,IAITI) 
                 !--- Contribution of the intra-modal coagulation:
                 ZANSE=ZANSUM*ZANSUM*PA(JL,JK,IAITI)
                 !--- Contribution of the inter-modal coagulation:
                 ZANLE=ZANSUM*PB(JL,JK,IAITI) 
                 !--- Number of particles moved by the inter-modal coagulation:
                 ZANLI(JL,JK,IAITI)=ZATOT*ZANLE/(ZANSE+ZANLE) 
                 !--- Number of particles moved by the intra-modal coagulation:
                 ZANSQ(JL,JK,IAITI)=ZATOT*ZANSE/(ZANSE+ZANLE) 
              ENDIF 

              !--- 1.2.3) Change masses of the insoluble aitken mode due to 
              !           intra-modal coagulation and the coagulation with the
              !           nucleation mode (transfers to the soluble modes
              !           of the particles coagulating with the nucleation mode 
              !           are done in m7_concoag):
 
              PAERML(JL,JK,IBCKI)=( ZAERNT(JL,JK,IAITI) +                    &
                &                   ZANSQ(JL,JK,IAITI)  +                    &
                &                   PBFRACT5(JL,JK,1)*ZANLI(JL,JK,IAITI) ) * & 
                &                   ZBCAV5(JL,JK)*1.E6_JPRB 

              PAERML(JL,JK,IOCKI)=( ZAERNT(JL,JK,IAITI) +                    &
                &                   ZANSQ(JL,JK,IAITI)  +                    &
                &                   PBFRACT5(JL,JK,1)*ZANLI(JL,JK,IAITI) ) * & 
                &                   ZOCAV5(JL,JK)*1.E6_JPRB 
              
              !--- 1.2.4) Change the numbers of the insoluble aitken mode due to 
              !           intra-modal coagulation:
 
              PAERNL(JL,JK,IAITI)=ZAERNT(JL,JK,IAITI)   +                    &
                &                 PBFRACT5(JL,JK,1)*ZANLI(JL,JK,IAITI)
 
              !--- 1.2.5) Store changes in masses of compounds in the insoluble 
              !           aitken mode due to inter-modal coagulation:
              !           (zanli(:,:,x)   = total number of particles moved from mode x
              !            pbfract5(:,:,x)= fraction of the total number of particles
              !                             moved from mode 5 that is moved to mode x   )
 
              PA4DELT(JL,JK,IBCKS)=PBFRACT5(JL,JK,2)*ZANLI(JL,JK,IAITI)*ZBCAV5(JL,JK)*1.E6_JPRB 
              PA4DELT(JL,JK,IOCKS)=PBFRACT5(JL,JK,2)*ZANLI(JL,JK,IAITI)*ZOCAV5(JL,JK)*1.E6_JPRB 
              PA4DELT(JL,JK,IBCAS)=PBFRACT5(JL,JK,3)*ZANLI(JL,JK,IAITI)*ZBCAV5(JL,JK)*1.E6_JPRB 
              PA4DELT(JL,JK,IOCAS)=PBFRACT5(JL,JK,3)*ZANLI(JL,JK,IAITI)*ZOCAV5(JL,JK)*1.E6_JPRB 
 
           ENDIF
        ENDIF
     ENDDO
  ENDDO
  ! 
  !--- 2) Soluble modes: --------------------------------------------------
  ! 
!CDIR unroll=5
  MODE : DO JMOD=1,NSOL 
     LEVEL : DO JK=1,KLEV 
        LONGITUDE : DO JL=KIDIA,KFDIA 

           !--- Nucleation mode:
           IF (JMOD  ==  1) THEN 
              ZANSUM=PAERNL(JL,JK,JMOD)+PANEW(JL,JK) 
              ZA4SUM=PAERML(JL,JK,JMOD)+PA4DELT(JL,JK,1)
           !--- Others:
           ELSE 
              ZANSUM=PAERNL(JL,JK,JMOD) 
              ZA4SUM=PAERML(JL,JK,JMOD)
           ENDIF 

           IF (JMOD == 2) THEN 
              ZBCSUM=PAERML(JL,JK,IBCKS)*1.E-6_JPRB 
              ZOCSUM=PAERML(JL,JK,IOCKS)*1.E-6_JPRB 
           ENDIF 
           IF (JMOD == 3) THEN 
              ZBCSUM=PAERML(JL,JK,IBCAS)*1.E-6_JPRB 
              ZOCSUM=PAERML(JL,JK,IOCAS)*1.E-6_JPRB 
           ENDIF 
           IF (JMOD == 4) THEN 
              ZBCSUM=PAERML(JL,JK,IBCCS)*1.E-6_JPRB 
              ZOCSUM=PAERML(JL,JK,IOCCS)*1.E-6_JPRB 
           ENDIF 

           ZAERNT(JL,JK,JMOD)=ZANSUM 
           ZANLI(JL,JK,JMOD)=0.0_JPRB 
           ZANSQ(JL,JK,JMOD)=0.0_JPRB 

           !--- Calculations only in presence of sufficient particles:

!           IF (zansum > 1.E-10_JPRB) THEN 
           IF (ZANSUM > ZEPSNUM) THEN 

              ZA4AV=ZA4SUM/ZANSUM 

              IF (JMOD == 1) THEN 
                 ZA4AV1(JL,JK)=ZA4AV 
              ELSEIF (JMOD == 2) THEN 
                 ZBCAV2(JL,JK)=ZBCSUM/ZANSUM 
                 ZOCAV2(JL,JK)=ZOCSUM/ZANSUM 
                 ZA4AV2(JL,JK)=ZA4AV 
              ELSEIF (JMOD == 3) THEN 
                 ZBCAV3(JL,JK)=ZBCSUM/ZANSUM 
                 ZOCAV3(JL,JK)=ZOCSUM/ZANSUM                  
              ELSEIF (JMOD == 4) THEN 
                 ZBCAV4(JL,JK)=ZBCSUM/ZANSUM 
                 ZOCAV4(JL,JK)=ZOCSUM/ZANSUM 
              ENDIF

              !--- 2.1) Case of no coagulation:
              !         
              IF (PA(JL,JK,JMOD) < 1.E-15_JPRB .AND. PB(JL,JK,JMOD) < 1.E-15_JPRB) THEN 
 
                 !--- Nucleation in mode 1 only. 
                 !    Nothing to be done for other modes.

                 IF(JMOD == 1) THEN 
                    PAERML(JL,JK,JMOD)=ZA4SUM
                    PAERNL(JL,JK,JMOD)=ZANSUM
                 ENDIF 
 
              !--- 2.2) Case with coagulation:

              ELSE 

                 !--- 2.2.1) Case of no nucleation:

                 !--- Not Mode 1 or Nucleation rate below 1/s:

                 IF ( (JMOD  /=  1) .OR. (PANEW(JL,JK)/ZTMST < 1.0_JPRB) ) THEN

                    PAERNL(JL,JK,JMOD)=ZANSUM 

                    !--- 2.2.1a) Case of no inter-modal coagulation:
                    !            dn/dt = -a*n**2 => 
                    !            n(t)  = n0/(1 + n0*a*(t-t0))

                    IF (PB(JL,JK,JMOD) < 1.E-15_JPRB) THEN 
                       ZAERNT(JL,JK,JMOD)=ZANSUM/(1.0_JPRB+ZANSUM*PA(JL,JK,JMOD)*ZTMST) 
                       ZANLI(JL,JK,JMOD)=0.0_JPRB 
                       ZANSQ(JL,JK,JMOD)=ZANSUM-ZAERNT(JL,JK,JMOD) 

                    !--- 2.2.1b) Case with inter- and intra-modal coagulation:
                    !            dn/dt = -a*n**2 - b*n => 
                    !            n(t)  = (b*n0*exp(-b(t-t0)))/((n0*a)(1-exp(-b(t-t0)))+b)

                    ELSE            
                       !--- Calculate n(t+dt):

!
                       WRITE(NULOUT,9111) JL,JK,JMOD,PB(JL,JK,JMOD),ZTMST
9111                   FORMAT(1X,'m7_delcoa ',3I5,2E13.5)
!
                       ZE1=EXP(-PB(JL,JK,JMOD)*ZTMST) 
                       ZTOP=PB(JL,JK,JMOD)*ZANSUM*ZE1 
                       ZBOT=ZANSUM*PA(JL,JK,JMOD)*(1.0_JPRB-ZE1)+PB(JL,JK,JMOD) 
                       ZAERNT(JL,JK,JMOD)=ZTOP/ZBOT 
                       !--- Limit n(t+dt) to available particle in the mode:
                       ZAERNT(JL,JK,JMOD)=MIN(ZAERNT(JL,JK,JMOD), ZANSUM) 
                       !--- Total change in particle numbers of the mode due to coagulation:
                       ZATOT=ZANSUM-ZAERNT(JL,JK,JMOD) 
                       !--- Contribution of the intra-modal coagulation:
                       ZANSE=ZANSUM*ZANSUM*PA(JL,JK,JMOD)
                       !--- Contribution of the inter-modal coagulation:
                       ZANLE=ZANSUM*PB(JL,JK,JMOD) 
                       !--- Number of particles moved by the inter-modal coagulation:
                       ZANLI(JL,JK,JMOD)=ZATOT*ZANLE/(ZANSE+ZANLE) 
                       !--- Number of particles moved by the intra-modal coagulation:
                       ZANSQ(JL,JK,JMOD)=ZATOT*ZANSE/(ZANSE+ZANLE) 
                    ENDIF 
                 
                 !--- 2.2.2) Case with nucleation:

                 ELSEIF ( (JMOD  ==  1) .AND. (PANEW(JL,JK)/ZTMST >= 1.0_JPRB) ) THEN

                    !--- 2.2.2a) Nucleation, inter- and intra-modal coagulation:
                    !            dn/dt = -a*n**2 - b*n + c => 
                    !            n(t)  = -(b/(2a)) + 
                    !                    R/2a * [ ((1 - (-2ax0-b+R)/(+2ax0+b+R))exp(-Rt)) /
                    !                             ((1 + (-2ax0-b+R)/(+2ax0+b+R))exp(-Rt))  ]
                    !            where:  R=SQRT(b**2+4ac)
                    !
                    !            If b/=0 then always a/=0. The only case where a would be 0
                    !            and b unequal zero is the case of no pre-existing particles 
                    !            in the nucleation mode but pre-existing particles in other
                    !            modes. For this case a is calculated for an assumed radius
                    !            of a critical cluster in m7_coaset. 

                    IF (PB(JL,JK,JMOD) >= 1.E-15_JPRB) THEN
                       !--- Calculate n(t):
                       !--- c:
                       ZC=PANEW(JL,JK)/ZTMST
                       !--- R:
                       ZF1=PB(JL,JK,JMOD)*PB(JL,JK,JMOD)+4.0_JPRB*PA(JL,JK,JMOD)*ZC 
                       ZR1=SQRT(ZF1) 
                       !--- exp(-Rt):
                       ZE1=EXP(-ZR1*ZTMST) 
                       !--- 2ax0+b:
                       ZF2=2.0_JPRB*PA(JL,JK,JMOD)*PAERNL(JL,JK,JMOD)+PB(JL,JK,JMOD) 
                       !--- Term in squared bracket:
                       ZF3=ZE1*(ZR1-ZF2)/(ZR1+ZF2) 
                       ZF4=(1.0_JPRB-ZF3)/(1.0_JPRB+ZF3) 
                       !--- n(t):
                       ZAERNT(JL,JK,JMOD)=(ZR1*ZF4-PB(JL,JK,JMOD))/2.0_JPRB/PA(JL,JK,JMOD) 
                       !--- Limit n(t+dt) to available particle in the mode:
                       ZAERNT(JL,JK,JMOD)=MIN(ZAERNT(JL,JK,JMOD), ZANSUM) 
                       !--- Total change in particle numbers of the mode due to coagulation:
                       ZATOT=ZANSUM-ZAERNT(JL,JK,JMOD) 
                       !--- Contribution of the intra-modal coagulation:
                       ZANSE=ZANSUM*ZANSUM*PA(JL,JK,JMOD)
                       !--- Contribution of the inter-modal coagulation:
                       ZANLE=ZANSUM*PB(JL,JK,JMOD) 
                       !--- Number of particles moved by the inter-modal coagulation:
                       ZANLI(JL,JK,JMOD)=ZATOT*ZANLE/(ZANSE+ZANLE) 
                       !--- Number of particles moved by the intra-modal coagulation:
                       ZANSQ(JL,JK,JMOD)=ZATOT*ZANSE/(ZANSE+ZANLE) 

                    !--- 2.2.2b) Nucleation and intra-modal coagulation:
                    !            dn/dt = -a*n**2 - b*n + c with b=0 =>
                    !            dn/dt = -a*n**2 + c => 
                    !            n(t)  = R/2a * [ ((1 - (-2ax0+R)/(+2ax0+R))exp(-Rt)) /
                    !                             ((1 + (-2ax0+R)/(+2ax0+R))exp(-Rt))  ]
                    !            where:  R=SQRT(4ac)
                    !
                    !            Can be shown to be equivalent to:
                    !
                    !            n(t)  = R1*((x0+R1)/(x0-R1)+exp(-SQRT(-4ac)t)) / 
                    !                       ((x0+R1)/(x0-R1)-exp(-SQRT(-4ac)t))
                    !            where R1=SQRT(c/a)

                    ELSEIF (PB(JL,JK,JMOD) < 1.E-15_JPRB) THEN 
                       !--- c:
                       ZC=PANEW(JL,JK)/ZTMST
                       !--- R1:
                       ZR1=SQRT(ZC/PA(JL,JK,JMOD)) 
                       !--- exp(-Rt):
                       ZE1=EXP(-ZR1*2.0_JPRB*PA(JL,JK,JMOD)*ZTMST)
                       !--- n(t):
                       ZF1=(PAERNL(JL,JK,JMOD)+ZR1)/(PAERNL(JL,JK,JMOD)-ZR1) 
                       ZTOP=ZR1*(ZF1+ZE1) 
                       ZBOT=ZF1-ZE1 
                       IF (ZBOT < 1.E-15_JPRB) THEN 
                          ZAERNT(JL,JK,JMOD)=ZANSUM 
                       ELSE 
                          ZAERNT(JL,JK,JMOD)=ZTOP/ZBOT 
                       ENDIF 
                       !--- Limit n(t+dt) to available particle in the mode:
                       ZAERNT(JL,JK,JMOD)=MIN(ZAERNT(JL,JK,JMOD), ZANSUM) 
                       !--- Number of particles moved by the inter-modal coagulation:
                       ZANLI(JL,JK,JMOD)=0.0_JPRB 
                       !--- Number of particles moved by the intra-modal coagulation:
                       ZANSQ(JL,JK,JMOD)=ZANSUM-ZAERNT(JL,JK,JMOD) 
                    ENDIF 
                 ENDIF 
                 !---2.2.3 New bit for insoluble/souble coagulation
                 !--- sum total insoluble+soluble paticles in mode jmod JJNW
                 IF (JMOD  ==  1 .AND. ZANLI(JL,JK,JMOD)>0.0_JPRB) THEN
                 ZAERNI=PAERNL(JL,JK,IAITI)+PAERNL(JL,JK,IACCI)+PAERNL(JL,JK,ICOAI)
                 ZAERNS=ZANSUM+PAERNL(JL,JK,IAITS)
!                 zaerns=zansum
                 ZTOTN=ZAERNS+ZAERNI
                 IF (ZAERNS  >  ZAERNI .AND. ZAERNI  >  0.0_JPRB) THEN
                    ! calculate analytical solution no of mixed particles for coagulation
                    ! between paernl(jl,jk,jmod) soluble particles and zaerni insouble of
                    ! the same dimensions
                    IF (ZAERNI  >  1.0_JPRB) THEN
                       ZANYTNI=4.0_JPRB*ZAERNI/((2.0_JPRB+PA(JL,JK,JMOD)*ZTMST*ZTOTN)*         &
                         &                      (2.0_JPRB+PA(JL,JK,JMOD)*ZTMST*(ZTOTN-ZAERNI)))
                    ELSE
                      ZANYTNI = 0.0_JPRB
                    ENDIF
                    ZANYTNT=2.0_JPRB*ZTOTN/(2.0_JPRB+PA(JL,JK,JMOD)*ZTMST*ZTOTN)
                    ZANYTNS=4.0_JPRB*ZAERNS/((2.0_JPRB+PA(JL,JK,JMOD)*ZTMST*ZTOTN)*            &
                      &                      (2.0_JPRB+PA(JL,JK,JMOD)*ZTMST*(ZTOTN-ZAERNS)))
                    ZANYTNM=ZANYTNT-(ZANYTNI+ZANYTNS)
                    ZANYTNM=MIN(ZANYTNM,ZAERNI)
                    ZANYTNI=ZAERNI-ZANYTNM
                    ZANYTNS=ZAERNT(JL,JK,JMOD)
!CDIR UNROLL=7
                    DO JKMOD=1,NMOD
                       ZM6RP(JKMOD)=PM6RP(JL,JK,JKMOD)
                    ENDDO

                    CALL M7_COAT(ZM6RP,ZCRTCST)

                    ZAMLOSS5=PAERNL(JL,JK,5)/ZAERNI*ZANYTNM*ZCRTCST(5)
                    ZANLOSS5=ZAMLOSS5/ZA4AV
                    ZAMLOSS6=PAERNL(JL,JK,6)/ZAERNI*ZANYTNM*ZCRTCST(6)
                    ZANLOSS6=ZAMLOSS6/ZA4AV
                    ZAMLOSS7=PAERNL(JL,JK,7)/ZAERNI*ZANYTNM*ZCRTCST(7)
                    ZANLOSS7=ZAMLOSS7/ZA4AV
                    ZTLOSS=ZANLOSS5+ZANLOSS6+ZANLOSS7
                    ZMS=ZANSQ(JL,JK,JMOD)*0.95_JPRB

                    ZTLOSS=MIN(ZTLOSS,ZANSQ(JL,JK,JMOD)*0.95_JPRB)                               
                    ZBFOFAC=ZANLI(JL,JK,JMOD)/(ZANLI(JL,JK,JMOD)+ZTLOSS)
                    ZBFNFAC=ZTLOSS/(ZANLI(JL,JK,JMOD)+ZTLOSS)
                    ZANLI(JL,JK,JMOD)=ZANLI(JL,JK,JMOD)+ZTLOSS
                    ZANSQ(JL,JK,JMOD)=ZANSQ(JL,JK,JMOD)-ZTLOSS
                    ZBFTOT=0.0_JPRB
!CDIR UNROLL=7
                    DO JKMOD=1,NMOD
                       IF(JKMOD>JMOD) THEN
                          PBFRACT1(JL,JK,JKMOD-JMOD)=PBFRACT1(JL,JK,JKMOD-JMOD)*ZBFOFAC
                          IF (JKMOD >= 5) THEN
                             PBFRACT1(JL,JK,JKMOD-JMOD)=PBFRACT1(JL,JK,JKMOD-JMOD)+                  &
                               &                        ZBFNFAC*PAERNL(JL,JK,JKMOD)/ZAERNI
                          ENDIF
                          ZBFTOT=ZBFTOT+PBFRACT1(JL,JK,JKMOD-JMOD)
                       ENDIF
                    ENDDO       
!CDIR UNROLL=7
                    DO JKMOD=1,NMOD
                       IF (JKMOD>JMOD) THEN
                          PBFRACT1(JL,JK,JKMOD-JMOD)=PBFRACT1(JL,JK,JKMOD-JMOD)/ZBFTOT
                       ENDIF
                    ENDDO
                 ENDIF
                 ENDIF
                 !---- End of new inslouble/soluble caogulation routine JJNW
                 !--- 2.3) Change masses and numbers of the respective modes to account-----------
                 !         for intra-modal coagulation (zansq) and coagulation with
                 !         higher modes (zaernt):
                 !
                 !--- 2.3.1) Change mass of the sulfur compounds:

                 PAERML(JL,JK,JMOD)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZA4AV 
 
                 !--- 2.3.2) Change mass of the carbon compounds:

                 IF (JMOD == 2) THEN 
                    PAERML(JL,JK,IBCKS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZBCAV2(JL,JK)*1.E6_JPRB 
                    PAERML(JL,JK,IOCKS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZOCAV2(JL,JK)*1.E6_JPRB 
                 ELSEIF (JMOD == 3) THEN 
                    PAERML(JL,JK,IBCAS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZBCAV3(JL,JK)*1.E6_JPRB 
                    PAERML(JL,JK,IOCAS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZOCAV3(JL,JK)*1.E6_JPRB 
                 ELSEIF (JMOD == 4) THEN 
                    PAERML(JL,JK,IBCCS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZBCAV4(JL,JK)*1.E6_JPRB 
                    PAERML(JL,JK,IOCCS)=(ZAERNT(JL,JK,JMOD)+ZANSQ(JL,JK,JMOD))*ZOCAV4(JL,JK)*1.E6_JPRB 
                 ENDIF 

                 !--- 2.3.3) Particle numbers:
 
                 PAERNL(JL,JK,JMOD)=ZAERNT(JL,JK,JMOD)!@@@+zansq(jl,jk,jmod)/2.0 
 
                 !--- 2.4) Calculate changes in particle masses due to inter-modal --------------
                 !         coagulation:

                 !--- 2.4.1) Transfer of mass from mode 1 to other modes:

                 IF (JMOD  ==  1) THEN 
                     
                    ! Mass from 1 to 2: 
 
                    PA4DELT(JL,JK,2)=PBFRACT1(JL,JK,1)*ZANLI(JL,JK,1)*ZA4AV 
 
                    ! Mass from 1 to 2 due to coag. with 5:
 
                    PA4DELT(JL,JK,2)=PA4DELT(JL,JK,2)+PBFRACT1(JL,JK,4)*ZANLI(JL,JK,1)*ZA4AV 
 
                    ! Mass from 1 to 3:
 
                    PA4DELT(JL,JK,3)=PBFRACT1(JL,JK,2)*ZANLI(JL,JK,1)*ZA4AV 
 
                    ! Mass from 1 to 3 due to coag. with 6:
 
                    PA4DELT(JL,JK,3)=PA4DELT(JL,JK,3)+PBFRACT1(JL,JK,5)*ZANLI(JL,JK,1)*ZA4AV 
 
                    ! Mass from 1 to 4: 
 
                    PA4DELT(JL,JK,4)=PBFRACT1(JL,JK,3)*ZANLI(JL,JK,1)*ZA4AV 
 
                    ! Mass from 1 to 4 due to coag. with 7:
 
                    PA4DELT(JL,JK,4)=PA4DELT(JL,JK,4)+PBFRACT1(JL,JK,6)*ZANLI(JL,JK,1)*ZA4AV 

                 !---  2.4.2) Transfer of mass from mode 2 to other modes:
 
                 ELSEIF (JMOD  ==  2) THEN 
 
                    ! Mass from 2 to 3: 
                     
                    PA4DELT(JL,JK,3)=PA4DELT(JL,JK,3)+PBFRACT2(JL,JK,2)*ZANLI(JL,JK,2)*ZA4AV 
                    PA4DELT(JL,JK,IBCAS)=PA4DELT(JL,JK,IBCAS)+                                & 
                      &                  PBFRACT2(JL,JK,2)*ZANLI(JL,JK,2)*ZBCAV2(JL,JK)*1.E6_JPRB 
                    PA4DELT(JL,JK,IOCAS)=PA4DELT(JL,JK,IOCAS)+                                & 
                      &                  PBFRACT2(JL,JK,2)*ZANLI(JL,JK,2)*ZOCAV2(JL,JK)*1.E6_JPRB 
 
                    ! Mass from 2 to 3 due to coag. with 6: 
 
                    PA4DELT(JL,JK,3)=PA4DELT(JL,JK,3)+PBFRACT2(JL,JK,5)*ZANLI(JL,JK,2)*ZA4AV 
                    PA4DELT(JL,JK,IBCAS)=PA4DELT(JL,JK,IBCAS)+                                & 
                      &                  PBFRACT2(JL,JK,5)*ZANLI(JL,JK,2)*ZBCAV2(JL,JK)*1.E6_JPRB 
                    PA4DELT(JL,JK,IOCAS)=PA4DELT(JL,JK,IOCAS)+                                & 
                      &                  PBFRACT2(JL,JK,5)*ZANLI(JL,JK,2)*ZOCAV2(JL,JK)*1.E6_JPRB 

                    ! Mass from 2 to 4: 
 
                    PA4DELT(JL,JK,4)=PA4DELT(JL,JK,4)+PBFRACT2(JL,JK,3)*ZANLI(JL,JK,2)*ZA4AV 
                    PA4DELT(JL,JK,IBCCS)=PA4DELT(JL,JK,IBCCS)+                                & 
                      &                  PBFRACT2(JL,JK,3)*ZANLI(JL,JK,2)*ZBCAV2(JL,JK)*1.E6_JPRB 
                    PA4DELT(JL,JK,IOCCS)=PA4DELT(JL,JK,IOCCS)+                                & 
                      &                  PBFRACT2(JL,JK,3)*ZANLI(JL,JK,2)*ZOCAV2(JL,JK)*1.E6_JPRB 

                    ! Mass from 2 to 4 due to coag. with 7: 
 
                    PA4DELT(JL,JK,4)=PA4DELT(JL,JK,4)+PBFRACT2(JL,JK,6)*ZANLI(JL,JK,2)*ZA4AV 
                    PA4DELT(JL,JK,IBCCS)=PA4DELT(JL,JK,IBCCS)+                                & 
                      &                  PBFRACT2(JL,JK,6)*ZANLI(JL,JK,2)*ZBCAV2(JL,JK)*1.E6_JPRB 
                    PA4DELT(JL,JK,IOCCS)=PA4DELT(JL,JK,IOCCS)+                                & 
                      &                  PBFRACT2(JL,JK,6)*ZANLI(JL,JK,2)*ZOCAV2(JL,JK)*1.E6_JPRB 

                    ! Mass from 2 due to coagulation of 2 with 5 remains in 2:
                    !
                    !@@@ No effect as pbfract2(:,:,4)=0.!
                    !@@@ (Not needed as it is assumed that 5 coagulates with 2 
                    !@@@ and therefor the masses in 2 remain unchanged!)

                    PA4DELT(JL,JK,2)=PA4DELT(JL,JK,2)+PBFRACT2(JL,JK,4)*ZANLI(JL,JK,2)*ZA4AV
                    PA4DELT(JL,JK,IBCKS)=PA4DELT(JL,JK,IBCKS)+                                &
                      &                  PBFRACT2(JL,JK,4)*ZANLI(JL,JK,2)*ZBCAV2(JL,JK)*1.E6_JPRB
                    PA4DELT(JL,JK,IOCKS)=PA4DELT(JL,JK,IOCKS)+                                &
                      &                  PBFRACT2(JL,JK,4)*ZANLI(JL,JK,2)*ZOCAV2(JL,JK)*1.E6_JPRB
 
                 ENDIF
              ENDIF
           ENDIF
        ENDDO LONGITUDE 
     ENDDO LEVEL 
  ENDDO MODE 

  !--- 3) Calculate transfer from the insoluble to the soluble modes: -------------------------
 
  CALL M7_CONCOAG (KIDIA   , KFDIA , KLON  , KLEV   , &
    &              PAERML  , PAERNL, PM6RP , PA4DELT, ZANLI , & 
    &              ZA4AV1  , ZA4AV2, ZBCAV5, ZOCAV5 , ZDUAV6, & 
    &              ZDUAV7  , PSO4_5, PSO4_6, PSO4_7 ,         &
    &              PBFRACT1, PBFRACT2                         )
 
 
  !--- 4) Final change of the aerosol masses due to nucleation, -------------------------------
  !       inter-modal coagulation and condensation on the insoluble modes:
  !       (Nucleation mode already done above.)

  DO JMOD=2,NAERMOD 
     PAERML(KIDIA:KFDIA,:,JMOD)=PAERML(KIDIA:KFDIA,:,JMOD)+PA4DELT(KIDIA:KFDIA,:,JMOD) 
  ENDDO 
   
!----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_DELCOA',1,ZHOOK_HANDLE)
END SUBROUTINE M7_DELCOA
