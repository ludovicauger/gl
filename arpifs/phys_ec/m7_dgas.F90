SUBROUTINE M7_DGAS &
  &( YDPHY2,KIDIA , KFDIA , KLON  , KLEV, &
  &  PSO4G , PAERML, PAERNL, &
  &  PTP1  , PAPP1 , PM6RP , &
  &  PSO4_5, PSO4_6, PSO4_7, &
  &  PDZ                     )
  !
  !**** *m7_dgas*  calculates the transfer of mass due to 
  !                sulfate condensation on soluble and 
  !                insoluble modes.
  !
  !    Authors:
  !    -----------
  !    J. Wilson, E. Vignati, JRC/EI (original source)                05/2000
  !    P. Stier, MPI                 (f90-version, changes, comments)    2001   
  !
  !    Purpose:
  !    -----------
  !    This routine calculates the changes in aerosol mass and
  !    gas phase sulfate due to sulfate condensation.
  !
  !**  Interface:
  !    -----------
  !    *m7_dgas* is called from *m7*
  !
  !    Method:
  !    -----------------
  !    The transfer of sulfate to the particles is based on
  !    Fuchs (1959). Soluble and insoluble particles are distinguished
  !    by a different accommodation coefficient "caccso4" defined
  !    in mo_aero_m7.
  !    (Currently 1.0 for soluble and 0.3 for insoluble modes). 
  !
  !    Externals
  !    -----------
  !    none
  !
  !    References:
  !    -----------
  !    Fuchs, N.A. (1959). Evaporation and droplet growth in gaseous media;
  !       Pergamon, New York, pp72.
  ! 
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

!USE mo_time_control,  ONLY: time_step_len, delta_time
USE YOMPHY2   ,ONLY : TPHY2
!USE YO_AERO_M7,ONLY : wh2so4,  rerg,    avo,                     &
USE YO_AERO_M7,ONLY : WH2SO4,  RERG,                     &
  &                   FMAX,    CACCSO4,                  &
  &                   NMOD,    NAERMOD,                  &
  &                   ISO4NS,  ISO4KS,  ISO4AS,  ISO4CS

!no_diag USE YO_DIA_M7  ,ONLY : d_cond_so4 ! ??????
USE YOMCST    ,ONLY : RPI

  IMPLICIT NONE
  !
  !--- Parameter list:
  !
!- Inputs
!  ------
! papp1
! ptp1
! pm6rp     = mean mode actual radius (wet radius for soluble modes 
!             and dry radius for insoluble modes) [cm]
! pdz       = layer thickness dz for diagnostics [m]

!- Outputs
!  -------
! pso4_x    = mass of sulphate condensed on insoluble mode x [molec. cm-3]


!- In/Out
!  ------
! pso4g     = mass of gas phase sulfate [molec. cm-3]


  ! 
  !--- Local Variables:
  !
  ! zde       = molecular diffusion []
  ! zvelb     = velocity []
  ! zcondo    = condensation coefficient []
  ! zc2(nmod) = flux of sulfate condensing on the respective mode 
  !             per sulfate gas phase concentration []
  ! zcondo    = total flux of condensing sulfate 
  !             per sulfate gas phase concentration []
  ! zfcond    = total mass of condensing sulfate for one timestep []

!no_diag INTEGER(KIND=JPIM),INTENT(IN) :: kidia, kfdia, klon, klev, krow
TYPE(TPHY2)       ,INTENT(INOUT):: YDPHY2
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: PTP1(KLON ,KLEV), PAPP1(KLON ,KLEV)     , &
  &                           PDZ(KLON ,KLEV) , PM6RP(KLON ,KLEV,NMOD)
  !
REAL(KIND=JPRB),INTENT(OUT):: PAERNL(KLON ,KLEV,NMOD), PAERML(KLON ,KLEV,NAERMOD), &
  &                           PSO4_5(KLON ,KLEV)     , &
  &                           PSO4_6(KLON ,KLEV)     , PSO4_7(KLON ,KLEV)

REAL(KIND=JPRB),INTENT(INOUT)::PSO4G(KLON ,KLEV)
  
  !
  ! Local variables:

INTEGER(KIND=JPIM) :: JL,         JK,         JMOD
  
REAL(KIND=JPRB) :: ZFCOND,     ZFTOT,      ZPBYONE,    ZDE2,                   & 
  &                ZVELB,      ZXIBC,      ZM6RP,      ZF1,                    &
  &                ZQTMST,     ZTSPHY

REAL(KIND=JPRB) :: ZCONDO(KLON ,KLEV)

REAL(KIND=JPRB) :: ZC2(KLON ,KLEV,NMOD)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DGAS',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY)
  !--- 0) Initialisations: -------------------------------------------------

ZTSPHY=TSPHY

  ZCONDO(:,:)=0.0_JPRB
      
  ZC2(:,:,:) = 0.0_JPRB  

  ZQTMST=1._JPRB/ZTSPHY
  
  !--- 1) Calculate condensation rate for cm diameter sulphate aerosols: ---
  !
  DO JMOD=1,NMOD
     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
           IF (PM6RP(JL,JK,JMOD) > 0._JPRB) THEN

              !--- Diffusion coefficient (Reference???):

              ZPBYONE=1000.0_JPRB / (PAPP1(JL,JK)/100.0_JPRB)

              ZDE2=0.073_JPRB * ZPBYONE * (PTP1(JL,JK) / 298.15_JPRB)**1.5_JPRB  

              !--- Mean molecule velocity (Moore, 1962 (S+P equ. 8.2)):

              ZVELB=SQRT(8.0_JPRB * RERG * PTP1(JL,JK) / RPI / WH2SO4)  

              !--- ???Fuchs???

              ZXIBC=8.0_JPRB * ZDE2 / RPI / ZVELB
              !
              ! Use count median radius:

              ZM6RP=PM6RP(JL,JK,JMOD)

              !--- Distance from particle up to which the kinetic regime applies:

              ZF1=( (ZM6RP + ZXIBC)**3 - (ZM6RP**2 + ZXIBC**2)**1.5_JPRB ) /&
                &   (3.0_JPRB * ZM6RP * ZXIBC) - ZM6RP

              !--- Diffusive flux to single particle surface:
              !    (Elisabetta's thesis: fraction in equ. 2.26)

              ZC2(JL,JK,JMOD)=(4.0_JPRB * RPI * ZDE2 * ZM6RP ) /&
                &            ((4.0_JPRB * ZDE2) / (ZVELB * ZM6RP * CACCSO4(JMOD)) +&
                &             (ZM6RP/(ZM6RP+ZF1))                              )

              !--- Total diffusive flux to all particles in the respective mode:
              !    (per concentration of gas phase sulfate)

              ZC2(JL,JK,JMOD)=ZC2(JL,JK,JMOD) * PAERNL(JL,JK,JMOD)

              !--- Total diffusive flux to all particles in all modes:
              !    (per concentration of gas phase sulfate)

              ZCONDO(JL,JK)=ZCONDO(JL,JK)+ ZC2(JL,JK,JMOD)  

           ENDIF
        ENDDO
     ENDDO
  ENDDO
  !
  !--- 2) Calculation of the new sulfate aerosol masses and of the ---------
  !       mass of sulfate condensing on the respective modes:
  !
  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA
        IF(ZCONDO(JL,JK) > 0._JPRB.AND.PSO4G(JL,JK) > 1.E-10_JPRB) THEN

           !--- Total diffusive flux to all particles in all modes:

           ZFCOND=ZCONDO(JL,JK)*PSO4G(JL,JK)

           !--- Total mass of sulfate condensing during 1 timestep:

           ZFTOT=ZFCOND*ZTSPHY
           
           !--- Limit condensing sulfate to 
           !    fmax[%] x (available gas-phase sulfate) :

           ZFCOND=MIN(ZFTOT,(PSO4G(JL,JK)*FMAX)) 

           !--- Remaining gas phase sulfate:
           
           PSO4G(JL,JK)=PSO4G(JL,JK)-ZFCOND
           
           !--- Add mass to sulfate compounds:
           !    zc2(:,:,jmod)/zcondo = fraction of total sulfate flux
           !                           that condenses on mode jmod
           !    => (   "    )*zfcond = mass of sulfate condensing on
           !                           the respective mode

           PAERML(JL,JK,ISO4NS)=PAERML(JL,JK,ISO4NS)+&
             &                  ZC2(JL,JK,ISO4NS)/ZCONDO(JL,JK)*ZFCOND
           PAERML(JL,JK,ISO4KS)=PAERML(JL,JK,ISO4KS)+&
             &                  ZC2(JL,JK,ISO4KS)/ZCONDO(JL,JK)*ZFCOND
           PAERML(JL,JK,ISO4AS)=PAERML(JL,JK,ISO4AS)+&
             &                  ZC2(JL,JK,ISO4AS)/ZCONDO(JL,JK)*ZFCOND
           PAERML(JL,JK,ISO4CS)=PAERML(JL,JK,ISO4CS)+&
             &                  ZC2(JL,JK,ISO4CS)/ZCONDO(JL,JK)*ZFCOND

           !--- Mass of sulphate condensing on the insoluble modes:
           !    (Transfer from insoluble to soluble modes 
           !     calculated in m7_concoag.)
           
           PSO4_5(JL,JK)=ZC2(JL,JK,5)/ZCONDO(JL,JK)*ZFCOND
           PSO4_6(JL,JK)=ZC2(JL,JK,6)/ZCONDO(JL,JK)*ZFCOND
           PSO4_7(JL,JK)=ZC2(JL,JK,7)/ZCONDO(JL,JK)*ZFCOND

           !--- Vertically integrate mass of condensated sulfate for diagnostics
           !    Convert [molec. cm-3] to [kg(S) m-2]:
           
!no_diag           d_cond_so4(jl,krow)=d_cond_so4(jl,krow) + ((zfcond*32._JPRB*1.E3_JPRB)/avo)*pdz(jl,jk)&
!no_diag                               *zqtmst*ztsphy
!!!                               *zqtmst*delta_time   (funny bit in the original code)  !!!

        ELSE 

           PSO4_5(JL,JK)=0._JPRB
           PSO4_6(JL,JK)=0._JPRB
           PSO4_7(JL,JK)=0._JPRB

        ENDIF
     ENDDO
  ENDDO

!--------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_DGAS',1,ZHOOK_HANDLE)
END SUBROUTINE M7_DGAS
