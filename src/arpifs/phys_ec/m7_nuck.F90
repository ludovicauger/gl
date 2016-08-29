SUBROUTINE M7_NUCK &
  &( KIDIA  , KFDIA, KLON   , KLEV , &
  &  PSO4G  , PTP1 , PRELHUM, PANEW, &
  &  PA4DELT, PDZ  , PTSPHY          &
  &)
  !      
  !  Authors:
  !  --------
  !  J. Wilson, E. Vignati, JRC/EI, original source                 09/2000
  !  P. Stier, MPI                  f90-version, 
  !                                 changes, 
  !                                 comments,
  !                                 modularisation and 
  !                                 implementation of 
  !                                 Vehkamaeki (2002)             2001-2003

  !  JJMorcrette 20100115 Adaptation to ECMWF-IFS
  !
  !  Purpose:                                                           
  !  --------
  !  This routine calls the routines for the computation of the 
  !  nucleation rate znucrate [molec. cm-3 s-1] and, for 
  !  Vehkamaeki (2002), of the number of molecules in the critical
  !  cluster from a given gas phase H2SO4 concentration 
  !  pso4g [molec. cm-3]. It also calculates the integrated change of 
  !  H2SO4 gas phase mass over one timestep due to nucleation 
  !  pa4delt(:,:,1) [molec. cm-3] as well as the number of nucleated 
  !  particles panew [1] during the timestep. Whilst this is done 
  !  analytically for the old Kulmala (1998) parameterization, it has
  !  to be done numerically for the new Vehkamaeki (2002) scheme.
  !
  !  Interface:
  !  ----------
  !  *m7_nuck* is called from *m7_dnum*
  !
  !  Method:
  !  -------
  !
  !  1) Kulmala et al. (1998):
  !
  !  For the Kulmala et al. (1998) scheme the formula for binary
  !  nucleation is rewritten to take the form 
  !  znucrate = exp[zalpha+ln(pso4g)*beta]. 
  !  Equation numbers are taken from Kulmala et al. (1998).
  !  After the calculation of the nucleation rate znucrate, it is 
  !  integrated in 2) analytically over one timestep, i.e.:
  !
  !  Integration of:
  ! 
  !  znucrate=d(critn*znav)/dt=exp[zalpha + zbeta*ln(znav)]
  !
  !  gives znav(t0+dt, znav(t0)) where znav(t0) is pso4g.
  !  znav is temporarily stored in zso4g_new and confined between
  !  0 and pso4g. 
  !  The number of nucleated particles is then calculated by 
  !  assuming a fixed critical mass critn of newly nucleated 
  !  particles and dividing the total mass of nucleated sulfate 
  !  by this critical mass of one nucleated particle. 
  !
  !
  !  2) Vehkamaeki et al. (2002):
  !  
  !  An analytical integration of the nucleation equation is not
  !  possible, therefor the nucleation rate is simply multiplied
  !  by dt, implying a fixed gas-phase H2SO4 concentration over 
  !  the timestep.
  !@@@ The dependency of the results on the used timestep 
  !@@@ should be checked carefully in a sensitivity study! 
  !  The number of nucleated particles is then calculated by 
  !  taking the calculated critical mass critn of newly nucleated 
  !  particles and dividing the total mass of nucleated sulfate 
  !  by this critical mass of one nucleated particle. 
  !  
  !  Externals:
  !  ----------
  !  m7_nucl_ku
  !  m7_nucl_ve
  !
  !  References:
  !  -----------
  !  Vehkamaeki et al. (2002), An improved parameterization for sulfuric
  !     acid/water nucleation rates for tropospheric and stratospheric
  !     conditions, J. Geophys. Res, 107, D22, 4622
  !  Kulmala et al. (1998), Parameterizations for sulfuric acid/water
  !     nucleation rates. J. Geophys. Res., 103, No D7, 8301-8307
  !  Vignatti, E. (1999), Modelling Interactions between Aerosols and 
  !     Gaseous Compounds in the Polluted Marine Atmosphere. PhD-Thesis,
  !     RISO National Laborartory Copenhagen, Riso-R-1163(EN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!  USE mo_time_control,  ONLY: time_step_len, delta_time
!  USE mo_kind,          ONLY: dp
!  USE mo_aero_mem,      ONLY: d_nuc_so4
!  USE mo_aero_nucl,     ONLY: nucl_kulmala, nucl_vehkamaeki

!   USE YO_AERO_M7,       ONLY: critn, naermod, nnucl, avo
   USE YO_AERO_M7,       ONLY: CRITN, NAERMOD, NNUCL

  IMPLICIT NONE

  !--- Parameters:
  !
  ! pso4g          = mass of gas phase sulfate [molec. cm-3]
  ! ptp1           = atmospheric temperature at time t+1 [K]
  ! prelhum        = atmospheric relative humidity [%]
  ! pa4delt(:,:,1) = mass of H2SO4 added to the nucleation mode due 
  !                  to nucleation of H2SO4 over ztmst. 
  !                  Equilvalent to the integral of H2SO4 gas loss 
  !                  due to nucleation over timestep ztmst. [molec. cm-3]
  ! panew          = number of nucleated particles over timestep ztmst
  !                  panew=pa4delt/critn i.e. mass of formed sulfate 
  !                  divided by an assumed mass of a nucleus. [cm-3]
  !        
  !--- Local variables:
  !
  ! zso4g_new      = temporay storage of gas phase sulfate [molec. cm-3]
  ! zncrit         = number of molecules in the critical cluster [1]
  !
  ! See comments!

!  INTEGER :: kproma, kbdim, klev, krow
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)    :: PTSPHY 
REAL(KIND=JPRB),INTENT(IN)    :: PDZ(KLON ,KLEV), PTP1(KLON ,KLEV), PRELHUM(KLON ,KLEV)

REAL(KIND=JPRB),INTENT(INOUT) :: PSO4G(KLON ,KLEV)

REAL(KIND=JPRB),INTENT(OUT)   :: PA4DELT(KLON ,KLEV,NAERMOD), PANEW(KLON ,KLEV)

  ! Local variables:

INTEGER(KIND=JPIM) :: JK,          JL

REAL(KIND=JPRB):: ZTMST,       ZQTMST,       ZF1,          ZEPS

REAL(KIND=JPRB):: ZNUCRATE(KLON ,KLEV),  & ! nucleation rate [m-3 s-1] !@@@ Make consistent with Kulmala
  &               zso4g_new(klon ,klev), & ! new gas phase sulfate concentration [molec. cm-3]
  &               zalpha(klon ,klev),    & ! auxiliary coefficient for the analytical integration of Kulmala
  &               zbeta(klon ,klev),     & ! auxiliary coefficient for the analytical integration of Kulmala
  &               zncrit(klon ,klev)       ! number of molecules in the critical cluster [1]

#include "m7_nucl_ve.intfb.h"
#include "m7_nucl_ku.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_NUCK',0,ZHOOK_HANDLE)

  !--- 0) Initialisations: ------------------------------------------------------
  
ZTMST=PTSPHY

ZQTMST=1._JPRB/ZTMST

!!zeps=EPSILON(1.0_JPRB)
!zeps=TINY(1.0_JPRB)
ZEPS=1.E-32_JPRB

  !--- 1) Calculate nucleation rate:

  IF(NNUCL==1) THEN
 
!-- nucleation rate from Vehkamaeki

     CALL M7_NUCL_VE &
       &( KIDIA   , KFDIA  , KLON , KLEV, & ! ECMWF dimensions
       &  ptp1    , prelhum, pso4g      , & ! ECMWF temperature, relative humidity
       &  znucrate, zncrit                )  

     !--- Calculate updated gas phase concentration:
     !
     !    N(t)   = N(0)   - znucrate   * zncrit * dt
     !    [cm-3] = [cm-3] - [cm-3 s-1] * [1]    * [s] 

     DO JK=1, KLEV
        DO JL=KIDIA,KFDIA

           ZSO4G_NEW(JL,JK)=PSO4G(JL,JK)-(ZNUCRATE(JL,JK)*ZNCRIT(JL,JK)*ZTMST)

        ENDDO
     ENDDO

  ELSEIF (NNUCL==2) THEN

     ZNCRIT(:,:)=CRITN

!-- nucleation rate from Kulmala
     CALL M7_NUCL_KU &
       &( KIDIA   , KFDIA , KLON   , KLEV, &
       &  PSO4G   , PTP1  , PRELHUM,       &
       &  ZNUCRATE, ZALPHA, ZBETA          )

     !--- 2) Analytical integration of the nucleation rate (Eq. 19) ----------------
     !       over timestep ztmst assuming no new H2SO4(g) production:
     !
     !       d(N_av/critn)/dt=exp(alpha + beta*ln(N_av)) => ... =>
     !           
     !       N_av(t0+dt)=
     !       [N_av(t0)**(1-beta) + critn*(1-beta)exp(alpha)*dt]**(1/(1-beta)
     !

     DO JK=1, KLEV
        DO JL=KIDIA,KFDIA

           IF (ZNUCRATE(JL,JK) > 1E-10_JPRB) THEN
              ZF1 = PSO4G(JL,JK)**(1.0_JPRB-ZBETA(JL,JK))-CRITN*EXP(ZALPHA(JL,JK))*(1.0_JPRB-ZBETA(JL,JK))*ZTMST
              ZSO4G_NEW(JL,JK) = EXP(LOG(ZF1)/(1.0_JPRB - ZBETA(JL,JK)))
           ELSE
              ZSO4G_NEW(JL,JK) = PSO4G(JL,JK)
           ENDIF

        ENDDO
     ENDDO

  ENDIF

  !--- 3) Calculate changes in gas-phase and aerosol mass and aerosol numbers: --

  DO JK=1, KLEV
     DO JL=KIDIA,KFDIA

        IF( ZNUCRATE(JL,JK) > ZEPS  ) THEN

  !--- 3.1) Security check:

           ZSO4G_NEW(JL,JK) = MAX(ZSO4G_NEW(JL,JK), 0.0_JPRB)
           ZSO4G_NEW(JL,JK) = MIN(ZSO4G_NEW(JL,JK), PSO4G(JL,JK))
   
  !--- 3.2) Calculate mass of nucleated H2SO4 (equals the net 
  !         gas phase H2SO4 loss):
  ! 
           PA4DELT(JL,JK,1) = (PSO4G(JL,JK)-ZSO4G_NEW(JL,JK))
  !
  !--- 3.3) Calculate the number of nucleated particles (nucleated mass 
  !         divided by the assumed mass of a critical cluster critn):

           PANEW(JL,JK)=PA4DELT(JL,JK,1)/ZNCRIT(JL,JK)      
  !
  !--- 3.4) Calculate changes in gas phase H2SO4 due to nucleation:
  !
           PSO4G(JL,JK)=PSO4G(JL,JK)-PA4DELT(JL,JK,1)

  !--- 4) Vertically integrate mass of nucleated sulfate for diagnostics
  !       Convert [molec. cm-3] to [kg(S) m-2]:

!!           d_nuc_so4(jl,krow)=d_nuc_so4(jl,krow) + ((pa4delt(jl,jk,1)*32._JPRB*1.E3_JPRB)/avo) &
!!                              *pdz(jl,jk)*zqtmst*delta_time

        ENDIF

     ENDDO
  ENDDO

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_NUCK',1,ZHOOK_HANDLE)
END SUBROUTINE M7_NUCK
