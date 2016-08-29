SUBROUTINE M7_WETDEP &
  &( KIDIA , KFDIA , KLON , KLEV, KTOP,  & ! dimensions
  &  PXTP10, PXTP1C,                     & ! mixing ratios (ambient, in-cloud, downdraft)
  &  PMFU  , PMFUXT, PRHOU,              & ! convective properties (not needed for stratiform)
  &  PXTM1 ,                             & ! stratiform properties (not needed for convective)
  &  PMLWC , PMIWC , PMRATEPR, PMRATEPS, & ! cloud properties
  &  PFRAIN, PFSNOW, PFEVAPR,  PFSUBLS,  & !   "       "
  &  PACLC , PMSNOWACL, LDSTRAT,         & !   "       "
  &  PTM1  , PDPG  , PLFRAC,             & ! thermodynamic quantities
  &  PXTTE ,                             & ! mixing ratio tendency
  &  PTSPHY                              &
  &)

  ! *xt_wetdep* calculates the wet deposition of tracers
  !
  ! Authors:
  ! --------
  ! Philip Stier,     MPI-MET, Hamburg       2001 - 2004
  ! Claudia Timmreck, MPI-MET, Hamburg            - 2001
  ! Johann Feicher,   MPI-MET, Hamburg            - 2001

  ! JJMorcrette 20091215, Adaptation to ECMWF-IFS
  !
  ! Method:
  ! -------
  ! Currently the scavenging ratios are described in dependence of mode
  ! stratiform or convective cloud type. This will/might be replaced by the 
  ! explicit formulation of nucleation and impaction scavenging. 
  !
  ! Externals:
  ! ----------
  !
  ! References:
  ! -----------
  !
  ! Variables:
  ! ----------
  ! pxtp10         = ambient tracer mass mixing ratio at t=t+dt 
  !                  units: [kg(tracer) kg-1(air)] incoming and returned
  !                         [kg(tracer) m-2]       during calculation
  ! pxtp1c         = in-cloud tracer mass mixing ratio at t=t+dt 
  !                  units: [kg(tracer) kg-1(air)] incoming and returned
  !                         [kg(tracer) m-2]       during calculation
  !
  ! zxtfracwat     = total fraction of the tracer associated with water 
  !                  that is in the water phase [%]
  ! zxtfracice     = total fraction of the tracer associated with ice 
  !                  that is in the ice phase [%]
  ! zxtfracXXX_YYY = fraction of the tracer associated with water 
  !                  that is in the XXX phase due to process YYY 
  !                  where YYY=(nuc: nucleation; imp: impaction; 
  !                  dif: gaseous diffusion) [%]
  ! zdxtwat        = total change of the tracer in the water phase during
  !                  one timestep [kg m-2]
  ! zdxtice        = total change of the tracer in the ice phase during
  !                  one timestep [kg m-2]

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM  , JPRB
USE YOMHOOK   ,ONLY : LHOOK , DR_HOOK

!  USE mo_kind,         ONLY: dp
!  USE mo_time_control, ONLY: time_step_len, delta_time
!  USE mo_tracer,       ONLY: trlist, ntrac,     &
!                             GAS, AEROSOLMASS, AEROSOLNUMBER
!  USE mo_exception,    ONLY: finish
!  USE mo_aero_mem,     ONLY: precipform, precipevap, uparfrac
!  USE mo_aero_m7,      ONLY: nmod
!  USE mo_aero_mem,     ONLY: wdep, wdepinst
!  USE mo_aero_mem,     ONLY: wdep_conv, wdep_strat
!  USE mo_constants,    ONLY: tmelt

USE YO_AERO_M7,ONLY : NMOD, NMODE, NTRAC, CPHAS, CTRAC, &
  &                   LWETD                    , &
  &                   CSR_STRAT_WAT, CSR_STRAT_MIX, CSR_STRAT_ICE, &
  &                   CSR_CONV, RBCR, RBCS, RWU
USE YOMCST    ,ONLY : RTT
USE YOMLUN    ,ONLY : NULOUT
  
IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDSTRAT ! Indicates stratiform clouds (call from cloud)

!  INTEGER :: kbdim,     kproma,       klev,     ktop,  krow
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV, KTOP

REAL(KIND=JPRB),INTENT(IN) :: PMLWC(KLON ,KLEV),       PMIWC(KLON ,KLEV),        &
  &                           PMRATEPR(KLON ,KLEV),    PMRATEPS(KLON ,KLEV),     &
  &                           PFRAIN(KLON ,KLEV),      PFSNOW(KLON ,KLEV),       &
  &                           PFEVAPR(KLON ,KLEV),     PFSUBLS(KLON ,KLEV),      &
  &                           PACLC(KLON ,KLEV),       PMSNOWACL(KLON ,KLEV),    &
  &                           PTM1(KLON ,KLEV),        PDPG(KLON ,KLEV),         &
  &                           PMFU(KLON ,KLEV),        PRHOU(KLON ,KLEV),        &
  &                           PLFRAC(KLON ,KLEV),      PXTM1(KLON ,KLEV,NTRAC)

REAL(KIND=JPRB),INTENT(IN) :: PTSPHY

REAL(KIND=JPRB),INTENT(INOUT) :: PXTP1C(KLON ,KLEV,NTRAC), PXTP10(KLON ,KLEV,NTRAC), &
  &                              PMFUXT(KLON ,KLEV,NTRAC), PXTTE(KLON ,KLEV,NTRAC)


  !--- Local variables:

LOGICAL :: LLAEROSOL,  LLGAS

INTEGER(KIND=JPIM) :: JL, JK, JT, IMOD

REAL(KIND=JPRB):: ZTMST,     ZQTMST

REAL(KIND=JPRB):: ZILWC, ZXTICE, ZXTWAT, ZXTP1, ZMPREC, ZFPREC, ZEPS, &
  &               ZDXTWAT, ZDXTICE, ZDXTCOL, ZDXTEVAP, ZDEP, ZMIN, ZMIN2

REAL(KIND=JPRB):: ZXTFRACWAT,              ZXTFRACICE,           &
  &               ZXTTE_STRAT,             ZXTTE_CONV                

REAL(KIND=JPRB):: ZSUMP(KLON ),            ZSUMCLCP(KLON ),      &
  &               ZDEPINT(KLON )

REAL(KIND=JPRB):: ZMLWC(KLON ,KLEV),       ZMIWC(KLON ,KLEV),    &
  &               ZICE(KLON ,KLEV),        ZCLCEFF(KLON ,KLEV),  &
  &               ZEFFICE(KLON ,KLEV),     ZEFFWAT(KLON ,KLEV),  &
  &               ZREVAP(KLON ,KLEV),      ZACLC(KLON ,KLEV)

REAL(KIND=JPRB):: ZXTFRACWAT_DIF(KLON ,KLEV),                    &
  &               ZXTFRACWAT_NUC(KLON ,KLEV),                    &
  &               ZXTFRACWAT_IMP(KLON ,KLEV),                    &
  &               ZXTFRACICE_DIF(KLON ,KLEV),                    &
  &               ZXTFRACICE_NUC(KLON ,KLEV),                    &
  &               ZXTFRACICE_IMP(KLON ,KLEV),                    &
  &               ZXTFRAC_COL(KLON ,KLEV)


  !--- Diagnostic stream:

!  REAL(KIND=JPRB),        POINTER :: wdep_p(:,:)
!  REAL(KIND=JPRB),        POINTER :: wdepinst_p(:,:)
!  REAL(KIND=JPRB),        POINTER :: wdep_conv_p(:,:), wdep_strat_p(:,:)

  !--- Constants:

!REAL(KIND=JPRB), PARAMETER :: zmin =1.e-10_JPRB, &
!  &                           zmin2=1.e-20_JPRB

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!     ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_WETDEP',0,ZHOOK_HANDLE)

  !--- 0) Initializations:

!  IF (nmod /= 7) CALL finish('xt_wetdep',' incompatible number of modes')
  IF (NMOD /= 7) CALL ABOR1('xt_wetdep : incompatible number of modes')


  ZMIN =1.E-10_JPRB
  ZMIN2=1.E-20_JPRB

!!  zeps=EPSILON(1.0_JPRB)
!  zeps=100._JPRB*TINY(1.0_JPRB)
  ZEPS=1.E-32_JPRB

  ZTMST=PTSPHY
  ZQTMST=1._JPRB/ZTMST

  ZSUMCLCP(:) = 0._JPRB
  ZSUMP(:)    = 0._JPRB

  ZACLC(:,:)  = 0._JPRB 



  !--- 1) Calculate hydrological parameters:

  DO JK=KTOP,KLEV
     DO JL=KIDIA, KFDIA

        !--- 1.1) Calculate ice mass-fraction of the total water:

        ZMIWC(JL,JK)=MAX(PMIWC(JL,JK),0._JPRB)
        ZMLWC(JL,JK)=MAX(PMLWC(JL,JK),0._JPRB)

        ZACLC(JL,JK)=PACLC(JL,JK)

        ZILWC=ZMIWC(JL,JK)+ZMLWC(JL,JK)

        IF(ZILWC > ZMIN) THEN
           ZICE(JL,JK)=ZMIWC(JL,JK)/ZILWC
        ELSE
           ZACLC(JL,JK)=0._JPRB
           ZICE(JL,JK)=0._JPRB
        ENDIF

        !--- 1.2) Calculate autoconversion rate:

        IF(PMIWC(JL,JK) > ZMIN) THEN
           ZEFFICE(JL,JK)=PMRATEPS(JL,JK)/ZMIWC(JL,JK)
           ZEFFICE(JL,JK)=MAX(0._JPRB,MIN(1._JPRB,ZEFFICE(JL,JK)))
        ELSE
           ZEFFICE(JL,JK)=0._JPRB
        ENDIF

        IF(PMLWC(JL,JK) > ZMIN) THEN
           ZEFFWAT(JL,JK)=(PMRATEPR(JL,JK)+PMSNOWACL(JL,JK))/ZMLWC(JL,JK)
           ZEFFWAT(JL,JK)=MAX(0._JPRB,MIN(1._JPRB,ZEFFWAT(JL,JK)))
        ELSE
           ZEFFWAT(JL,JK)=0._JPRB
        ENDIF

        !--- 1.3) Calculate the effective grid-box fraction 
        !         affected by precipitation (zclceff):

        !--- Precipitation formation:

        ZMPREC=PMRATEPR(JL,JK)+PMRATEPS(JL,JK)+PMSNOWACL(JL,JK)

        !--- Store for diagnostics [kg m-2 s-1]:

!        precipform(jl,jk,krow)=zmprec*pdpg(jl,jk)/ztmst

        !--- 1.3.1) Stratiform clouds:

        IF (LDSTRAT) THEN

           !--- Precipitaion-formation weighted averaging:

           ZSUMCLCP(JL)=ZSUMCLCP(JL)+ZACLC(JL,JK)*ZMPREC
           ZSUMP(JL)=ZSUMP(JL)+ZMPREC

           IF(ZSUMP(JL) > ZMIN2) THEN
              ZCLCEFF(JL,JK)=ZSUMCLCP(JL)/ZSUMP(JL)
           ELSE
              ZCLCEFF(JL,JK)=0._JPRB
           ENDIF

        !--- 1.3.2) Convective clouds:

        ELSE

           !--- Assume updraft area fraction as precipitating 
           !    fraction of grid box
           !
           !    Estimate updraft area from prescribed updraft
           !    velocities

           ZCLCEFF(JL,JK)=PMFU(JL,JK)/(RWU*PRHOU(JL,JK))

!           uparfrac(jl,jk,krow)=zclceff(jl,jk)

        ENDIF

        !--- 1.4) Re-evaporation

        ZFPREC=PFRAIN(JL,JK)+PFSNOW(JL,JK)

        IF(ZFPREC > ZMIN) THEN
           ZREVAP(JL,JK)=(PFEVAPR(JL,JK)+PFSUBLS(JL,JK))/ZFPREC
        ELSE
           ZREVAP(JL,JK)=0._JPRB
        ENDIF

        ZREVAP(JL,JK)=MAX(0._JPRB,MIN(1._JPRB,ZREVAP(JL,JK)))

        !--- Store re-evaporatio + sublimation for diagnostics:
        
!        precipevap(jl,jk,krow)=pfevapr(jl,jk)+pfsubls(jl,jk)

     ENDDO
  ENDDO


  !--- 2) Scavenging:

  TRACER : DO JT=1, NTRAC

     !--- Initialization:

!     imod    =trlist%ti(jt)%mode
!     LLAEROSOL=(trlist%ti(jt)%nphase==AEROSOLMASS .OR. trlist%ti(jt)%nphase==AEROSOLNUMBER)
!     LLGAS    =trlist%ti(jt)%nphase==GAS
     IMOD = NMODE(JT)
     LLAEROSOL=.FALSE.
     LLGAS    =.FALSE.
     IF (CPHAS(JT) == 'AMS' .OR. CPHAS(JT) == 'ANU') THEN
       LLAEROSOL=.TRUE.
     ENDIF
     IF (CPHAS(JT) == 'GAS') THEN
       LLGAS=.TRUE.
     ENDIF

     ZDEPINT(KIDIA:KFDIA)    = 0._JPRB

     ZXTFRACWAT           = 0._JPRB
     ZXTFRACICE           = 0._JPRB

     ZXTFRACWAT_NUC(:,:)  = 0._JPRB
     ZXTFRACWAT_IMP(:,:)  = 0._JPRB
     ZXTFRACWAT_DIF(:,:)  = 0._JPRB
     ZXTFRACICE_NUC(:,:)  = 0._JPRB
     ZXTFRACICE_IMP(:,:)  = 0._JPRB
     ZXTFRACICE_DIF(:,:)  = 0._JPRB
     ZXTFRAC_COL(:,:)     = 0._JPRB

!     nwetdep :IF (trlist%ti(jt)%nwetdep>0) THEN
     NWETDEP :IF (LWETD(JT)) THEN

        !--- Consistency check:

!        IF(.NOT.(LLAEROSOL .OR. &
!                 trlist%ti(jt)%fullname=='SO2'.OR.trlist%ti(jt)%fullname=='SO4_gas')) THEN
!           CALL finish('xt_wetdep',' scavenging parameters not defined for '//trlist%ti(jt)%fullname)
        IF (.NOT. (LLAEROSOL .OR. CTRAC(JT) == 'SO2' .OR. (CTRAC(JT) == 'SO4' .AND. CPHAS(JT) == 'GAS') ) ) THEN
           WRITE(NULOUT,FMT='(''xt_wetdep: scavenging parameters not defined for JT='',I3)') JT
           CALL ABOR1('xt_wetdep: scavenging parameters not defined') 
        ENDIF

        !--- Get diagostic fields:

!        wdep_p     => wdep(jt)%ptr
!        wdep_strat_p => wdep_strat(jt)%ptr
!        wdep_conv_p  => wdep_conv(jt)%ptr
!        wdepinst_p => wdepinst(jt)%ptr

!        wdepinst_p(kidia:kfdia,krow)=0._JPRB

        !--- 2.1) Calculate scavenging parameters:

        !--- 2.1.1) Aerosols:

        IF(LDSTRAT) THEN

        IF(LLAEROSOL) THEN

           !--- Nucleation and impaction in water clouds:

           WHERE(PTM1(KIDIA:KFDIA,:)> RTT)

              ZXTFRACWAT_NUC(KIDIA:KFDIA,:)=CSR_STRAT_WAT(IMOD)
              ZXTFRACICE_NUC(KIDIA:KFDIA,:)=CSR_STRAT_WAT(IMOD)

           !--- Nucleation and impaction in mixed clouds:

           ELSEWHERE(PTM1(KIDIA:KFDIA,:)>238.15_JPRB)

              ZXTFRACWAT_NUC(KIDIA:KFDIA,:)=CSR_STRAT_MIX(IMOD)
              ZXTFRACICE_NUC(KIDIA:KFDIA,:)=CSR_STRAT_MIX(IMOD)

           ELSEWHERE

           !--- Nucleation and impaction in cold clouds:

              ZXTFRACWAT_NUC(KIDIA:KFDIA,:)=CSR_STRAT_WAT(IMOD)
              ZXTFRACICE_NUC(KIDIA:KFDIA,:)=CSR_STRAT_ICE(IMOD)

           ENDWHERE

           !--- Below-cloud scavenging:
           !    Calculate fraction of below cloud scavenged tracer
           !    dM/M = -C dt where the mean scavenging coefficient C = Cn x R where Cn is normalized 
           !    scavenging coefficient (above) and R is the rain-rate kg m-2 s-1, dt is the timestep

           WHERE(ZACLC(KIDIA:KFDIA,:) < ZMIN)

              ZXTFRAC_COL(KIDIA:KFDIA,:)=ZTMST*(RBCR(IMOD)*PFRAIN(KIDIA:KFDIA,:)+RBCS(IMOD)*PFSNOW(KIDIA:KFDIA,:))
              ZXTFRAC_COL(KIDIA:KFDIA,:)=MAX(0._JPRB,ZXTFRAC_COL(KIDIA:KFDIA,:))

           ELSEWHERE

              ZXTFRAC_COL(KIDIA:KFDIA,:)=0._JPRB

           ENDWHERE

        !--- 2.2.2) Gases:

        ELSEIF (LLGAS) THEN

!           IF(trlist%ti(jt)%basename=='SO2') THEN
           IF (CTRAC(JT) == 'SO2') THEN 

              !--- Gas phase scavenging utilizing the liquid fraction of total SO2 
              !    calculated from Henry's law in xt_chemistry:

              ZXTFRACWAT_DIF(KIDIA:KFDIA,:)=PLFRAC(KIDIA:KFDIA,:)
              ZXTFRACICE_DIF(KIDIA:KFDIA,:)=0._JPRB
                 
!           ELSEIF(trlist%ti(jt)%fullname=='SO4_gas') THEN
           ELSEIF (CTRAC(JT) == 'SO4' .AND. CPHAS(JT) == 'GAS') THEN

              ZXTFRACWAT_DIF(KIDIA:KFDIA,:)=1.0_JPRB
              ZXTFRACICE_DIF(KIDIA:KFDIA,:)=0._JPRB

           ENDIF

        ENDIF

        DO  JK=KTOP,KLEV
           DO JL=KIDIA, KFDIA

           !--- Weight mixing ratios with cloud fraction:

           PXTP1C(JL,JK,JT)=PXTP1C(JL,JK,JT)*ZACLC(JL,JK)
           PXTP10(JL,JK,JT)=PXTP10(JL,JK,JT)*(1._JPRB-ZACLC(JL,JK))


           !--- 2.2) Partitioning between ice and liquid phase:

           !--- Associate tracer masses in the cloud fraction to water phase
           !    and ice phase according to the respective mass fractions:

           ZXTICE=PXTP1C(JL,JK,JT)*ZICE(JL,JK)
           ZXTWAT=PXTP1C(JL,JK,JT)*(1._JPRB-ZICE(JL,JK))


           !--- 2.3) Calculate the scavenging parameter as sum over the processes:

           ZXTFRACWAT=ZXTFRACWAT_NUC(JL,JK)+ZXTFRACWAT_IMP(JL,JK)+ZXTFRACWAT_DIF(JL,JK)
           ZXTFRACICE=ZXTFRACICE_NUC(JL,JK)+ZXTFRACICE_IMP(JL,JK)+ZXTFRACICE_DIF(JL,JK)

           !--- Confine the fraction between 0% and 100% :
              
           ZXTFRACWAT=MAX(0._JPRB,MIN(1._JPRB,ZXTFRACWAT))
           ZXTFRACICE=MAX(0._JPRB,MIN(1._JPRB,ZXTFRACICE))


           !---  2.4) Calculate the changes in concentration and the deposition flux
           !          (R:Rain S:Snow 0:out of cloud)

           ZDXTWAT=0._JPRB
           ZDXTICE=0._JPRB

           !--- 3.1) In-cloud scavenging:

           !--- Change in in-cloud tracer concentration:

           IF(ZACLC(JL,JK) > ZMIN) THEN
              ZDXTWAT=ZXTWAT*ZXTFRACWAT*ZEFFWAT(JL,JK)
              ZDXTICE=ZXTICE*ZXTFRACICE*ZEFFICE(JL,JK)
           ENDIF

           !--- In-cloud tracer concentration:

           ZXTWAT = ZXTWAT - ZDXTWAT
           ZXTICE = ZXTICE - ZDXTICE

           PXTP1C(JL,JK,JT)=ZXTWAT+ZXTICE

           !--- Local deposition mass-flux [grid-box mean kg m-2 s-1]:

           ZDEP=(ZDXTWAT+ZDXTICE)*PDPG(JL,JK) / ZTMST

           !--- Integrated deposition mass flux:

           ZDEPINT(JL) = ZDEPINT(JL) + ZDEP


           !--- 3.2) Below cloud scavenging:

           IF(LLAEROSOL .AND. ZCLCEFF(JL,JK) > ZMIN) THEN

              ZDXTCOL=PXTP10(JL,JK,JT)*ZCLCEFF(JL,JK)*ZXTFRAC_COL(JL,JK)

              PXTP10(JL,JK,JT)=PXTP10(JL,JK,JT)-ZDXTCOL

              ZDEPINT(JL)=ZDEPINT(JL)+ZDXTCOL*PDPG(JL,JK)/ZTMST

           ENDIF


           !--- 3.3) Re-evaporation:

           ZDXTEVAP=ZDEPINT(JL)*ZREVAP(JL,JK)

           !--- Reduce integrated deposition mass flux:

           ZDEPINT(JL)=ZDEPINT(JL)-ZDXTEVAP

           !--- Stratiform: attribute evaporated mass to ambient air:

           PXTP10(JL,JK,JT)=PXTP10(JL,JK,JT)+ZDXTEVAP/PDPG(JL,JK)*ZTMST


           !--- 3.4) Total tendency:

           ZXTP1=PXTM1(JL,JK,JT)+PXTTE(JL,JK,JT)*ZTMST

           ZXTTE_STRAT=((PXTP10(JL,JK,JT)+PXTP1C(JL,JK,JT))-ZXTP1) / ZTMST

           PXTTE(JL,JK,JT)=PXTTE(JL,JK,JT)+ZXTTE_STRAT

           ENDDO
        ENDDO

        !--- 3.5 Diagnostics:

!        DO jl=1, kproma
!           wdep_p(jl,krow)    =wdep_p(jl,krow)+zdepint(jl)*delta_time
!           wdep_strat_p(jl,krow)=wdep_strat_p(jl,krow)+zdepint(jl)*delta_time
!           wdepinst_p(jl,krow)=zdepint(jl)
!        ENDDO


        ELSE ! Convective:

        IF(LLAEROSOL) THEN

           !--- Nucleation and impaction:

           ZXTFRACWAT_NUC(KIDIA:KFDIA,:)=CSR_CONV(IMOD)
           ZXTFRACICE_NUC(KIDIA:KFDIA,:)=CSR_CONV(IMOD)

           !--- Below-cloud scavenging:
           !    Calculate fraction of below cloud scavenged tracer
           !    dM/M = -C dt where the mean scavenging coefficient C = Cn x R where Cn is normalized 
           !    scavenging coefficient (above) and R is the rain-rate kg m-2 s-1, dt is the timestep

           WHERE(ZACLC(KIDIA:KFDIA,:) < ZMIN)

              ZXTFRAC_COL(KIDIA:KFDIA,:)=ZTMST*(RBCR(IMOD)*PFRAIN(KIDIA:KFDIA,:)+RBCS(IMOD)*PFSNOW(KIDIA:KFDIA,:))
              ZXTFRAC_COL(KIDIA:KFDIA,:)=MAX(0._JPRB,ZXTFRAC_COL(KIDIA:KFDIA,:))

           ELSEWHERE

              ZXTFRAC_COL(KIDIA:KFDIA,:)=0._JPRB

           ENDWHERE

        !--- 2.2.2) Gases:

        ELSEIF (LLGAS) THEN

!           IF(trlist%ti(jt)%basename=='SO2') THEN
           IF (CTRAC(JT) == 'SO2') THEN 

              !--- Gas phase scavenging utilizing the liquid fraction of total SO2 
              !    calculated from Henry's law in xt_chemistry:

              ZXTFRACWAT_DIF(KIDIA:KFDIA,:)=PLFRAC(KIDIA:KFDIA,:)
              ZXTFRACICE_DIF(KIDIA:KFDIA,:)=0._JPRB
                 
!           ELSEIF(trlist%ti(jt)%fullname=='SO4_gas') THEN
           ELSEIF (CTRAC(JT) == 'SO4' .AND. CPHAS(JT) == 'GAS') THEN

              ZXTFRACWAT_DIF(KIDIA:KFDIA,:)=1.0_JPRB
              ZXTFRACICE_DIF(KIDIA:KFDIA,:)=0._JPRB

           ENDIF

        ENDIF

        DO  JK=KTOP,KLEV
           DO JL=KIDIA, KFDIA

              !--- 2.2) Partitioning between ice and liquid phase:

              !--- Associate tracer masses in the cloud fraction to water phase
              !    and ice phase according to the respective mass fractions:

              ZXTICE=PXTP1C(JL,JK,JT)*ZICE(JL,JK)
              ZXTWAT=PXTP1C(JL,JK,JT)*(1._JPRB-ZICE(JL,JK))


              !--- 2.3) Calculate the scavenging parameter as sum over the processes:

              ZXTFRACWAT=ZXTFRACWAT_NUC(JL,JK)+ZXTFRACWAT_IMP(JL,JK)+ZXTFRACWAT_DIF(JL,JK)
              ZXTFRACICE=ZXTFRACICE_NUC(JL,JK)+ZXTFRACICE_IMP(JL,JK)+ZXTFRACICE_DIF(JL,JK)

              !--- Confine the fraction between 0% and 100% :
              
              ZXTFRACWAT=MAX(0._JPRB,MIN(1._JPRB,ZXTFRACWAT))
              ZXTFRACICE=MAX(0._JPRB,MIN(1._JPRB,ZXTFRACICE))


              !---  2.4) Calculate the changes in concentration and the deposition flux
              !          (R:Rain S:Snow 0:out of cloud)

              ZDXTWAT=0._JPRB
              ZDXTICE=0._JPRB

              !--- 3.1) In-cloud scavenging:

              !--- Change in updraft tracer concentration:

              IF(ZACLC(JL,JK) > ZMIN) THEN
                 ZDXTWAT=ZXTWAT*ZXTFRACWAT*ZEFFWAT(JL,JK)
                 ZDXTICE=ZXTICE*ZXTFRACICE*ZEFFICE(JL,JK)
              ENDIF


              !--- Update updraft tracer concentration:

              ZXTWAT = ZXTWAT - ZDXTWAT
              ZXTICE = ZXTICE - ZDXTICE

              PXTP1C(JL,JK,JT)=ZXTWAT+ZXTICE

              !--- Local deposition mass-flux [grid-box mean kg m-2 s-1]:

              ZDEP=(ZDXTWAT+ZDXTICE)*PMFU(JL,JK)

              !--- Integrated deposition mass flux:

              ZDEPINT(JL) = ZDEPINT(JL) + ZDEP

              !--- Update updraft mass flux:

              PMFUXT(JL,JK,JT)=PXTP1C(JL,JK,JT)*PMFU(JL,JK)

              !--- Local tendency:

              ZXTTE_CONV=-ZDEP/PDPG(JL,JK)

              !--- 3.2) Below cloud scavenging:

              IF(LLAEROSOL .AND. ZCLCEFF(JL,JK) > ZMIN) THEN

                 ZDXTCOL=PXTP10(JL,JK,JT)*ZCLCEFF(JL,JK)*ZXTFRAC_COL(JL,JK)

                 ZXTTE_CONV=ZXTTE_CONV-ZDXTCOL/ZTMST

                 ZDEPINT(JL)=ZDEPINT(JL)+ZDXTCOL/ZTMST*PDPG(JL,JK)

              ENDIF

              !--- 3.3) Re-evaporation:

              ZDXTEVAP=ZDEPINT(JL)*ZREVAP(JL,JK)

              !--- Reduce integrated deposition mass flux:

              ZDEPINT(JL)=ZDEPINT(JL)-ZDXTEVAP

              !--- Convective: change local tendency:

              ZXTTE_CONV=ZXTTE_CONV+ZDXTEVAP/PDPG(JL,JK)


              !--- 4.4) Total tendency:

              PXTTE(JL,JK,JT)=PXTTE(JL,JK,JT)+ZXTTE_CONV

           ENDDO
        ENDDO

        !--- 4.5) Diagnostics:

!        DO jl=1, kproma
!           wdep_p(jl,krow)=wdep_p(jl,krow)+zdepint(jl)*delta_time
!           wdep_conv_p(jl,krow)=wdep_conv_p(jl,krow)+zdepint(jl)*delta_time
!           wdepinst_p(jl,krow)=wdepinst_p(jl,krow)+zdepint(jl)
!        ENDDO

     ENDIF

     ENDIF NWETDEP

  ENDDO TRACER

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_WETDEP',1,ZHOOK_HANDLE)
END SUBROUTINE M7_WETDEP
