SUBROUTINE M7_NUCL_KU &
  &( KIDIA  , KFDIA , KLON   , KLEV, &  ! ECMWF dims
  &  pso4g  , ptp1  , prelhum      , & 
  &  pbnrate, palpha, pbeta          )

    
    !  Authors:
    !  --------
    !  P. Stier, MPI-Met, Hamburg,    from the original f77 code
    !                                 in the routine m7_nuck        2001-2003
    !  J. Wilson, E. Vignati, JRC/EI, original source                 09/2000

    !  JJMorcrette  20100115 Adaptation to ECMWF-IFS
    !
    !  Purpose:                                                           
    !  --------                                                           
    !  This routine calculates the instananeous nucleation rate            
    !  znucrate [molec. cm-3 s-1] from a given gas phase H2SO4 concentration      
    !  pso4g [molec. cm-3]. It also calculates the integrated change of 
    !  H2SO4 gas phase mass over one timestep due to nucleation 
    !  pa4delt(:,:,1) [molec. cm-3] as well as the number of nucleated 
    !  particles panew [1] during the timestep.
    !
    !  Interface:
    !  ----------
    !  *m7_nucl_ku* is called from *m7_nuck*
    !
    !  Method:
    !  -------
    !  Kulmala et al. (1998) 's formula for binary nucleation is 
    !  rewritten to take the form znucrate = exp[zalpha+ln(pso4g)*beta]. 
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
    !  Externals:
    !  ----------
    !  None

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YO_AERO_M7, ONLY: BK
USE YOMCST    , ONLY: RTT

    IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN)  :: PSO4G(KLON ,KLEV), PTP1(KLON ,KLEV), PRELHUM(KLON ,KLEV)       
      
REAL(KIND=JPRB),INTENT(OUT) :: PBNRATE(KLON ,KLEV), PALPHA(KLON ,KLEV), PBETA(KLON ,KLEV)

INTEGER(KIND=JPIM) :: JL,          JK

REAL(KIND=JPRB) :: ZNWV,        ZLN_NAC,      ZTK,         ZSUPSAT,  &
  &                ZPEH2O,      ZPEH2SO4,     ZRA,         ZXAL,     &
  &                ZTKN,        ZSSN,         ZDELTA

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_NUCL_KU',0,ZHOOK_HANDLE)

    !---1) Calculation of the nucleation rate: ----------------------------
    
    DO JK=1,KLEV
       DO JL=KIDIA,KFDIA

          IF (PSO4G(JL,JK)  >  1.E-5_JPRB) THEN
             ZTK=PTP1(JL,JK)
             ZSUPSAT=PRELHUM(JL,JK)
             !
             !--- 1.1) Restrict t, and rh to limits where the parameterization ok:
             !
             ZTKN = MAX(ZTK, 220.0_JPRB)
             ZSSN = MIN(ZSUPSAT, 0.90_JPRB)

             !
             !--- 1.2) Equlibrium vapour pressures (Jaeker-Mirabel (1995), JGR):
             !
             !--- H2O equlibrium vapour pressure (Tabata):
             !
             ZPEH2O=0.750064_JPRB*(10._JPRB**(8.42926609_JPRB-1827.17843_JPRB/          &
               &    ZTKN-71208.271_JPRB/ZTKN/ZTKN))*1333._JPRB/BK/ZTKN
             !
             !--- H2SO4 equlibrium vapour pressure at 360 
             !@@@ Check source: which Ayers?
             !
             ZPEH2SO4=EXP(-10156._JPRB/ZTKN+16.259_JPRB)*7.6E2_JPRB*1333._JPRB/BK/ZTKN
             !
             !--- H2SO4 equlibrium vapour pressure - correction of ayers
             !    by kulmala - currently not used
             !
             !     payers=exp(-10156/360+16.259)*7.6e2
             !     zpeh2so4=exp(log(payers)+10156*(-1./ztkn+1./360.+0.38/(905-360) * &
             !              (1+log(360./ztkn)-360./ztkn)))*1333/bk/ztkn
             !
             !--- 1.3) Relative acidity (0.0 -1.0):
             ! 
             ZRA=PSO4G(JL,JK)/ZPEH2SO4
             !
             !--- 1.4) Water vapour molecule concentration [cm-3]:
             !
             ZNWV=ZSUPSAT*ZPEH2O
             !
             !--- 1.5) Factor delta in Eq. 22:
             ! 
             ZDELTA=1.0_JPRB+(ZTKN-RTT)/RTT
             !
             !--- 1.6) Molefraction of H2SO4 in the critical cluster 
             !         minus the H2SO4(g) term in Eq. 17:
             !
             ZXAL = 1.2233_JPRB-0.0154_JPRB*ZRA/(ZRA+ZSSN)-0.0415_JPRB*LOG(ZNWV)+ 0.0016_JPRB*ZTKN 
             !
             !--- 1.7) Exponent of the critical cluster (Eq. 18):
             !
             ZLN_NAC = -14.5125_JPRB+0.1335_JPRB*ZTKN-10.5462_JPRB*ZSSN+1958.4_JPRB*ZSSN/ZTKN
             !
             !--- 1.8) Sum of all terms in Eq. 20 containing H2SO4(g):
             !
             PBETA(JL,JK) = 25.1289_JPRB - 4890.8_JPRB/ZTKN + 7643.4_JPRB*0.0102_JPRB/ZTKN - &
               &            2.2479_JPRB*ZDELTA*ZSSN - 1.9712_JPRB*0.0102_JPRB*ZDELTA/ZSSN
             ! 
             !--- 1.9) Sum all terms in Eq. 20 not containing H2SO4(g):
             !
             PALPHA(JL,JK) = ZLN_NAC*(-25.1289_JPRB + 4890.8_JPRB/ZTKN + 2.2479_JPRB*ZDELTA*ZSSN) - &
               &             1743.3_JPRB/ZTKN + ZXAL*(7643.4_JPRB/ZTKN - 1.9712_JPRB*ZDELTA/ZSSN)
             !
             !--- 1.10) Nucleation rate [cm-3 s-1] (Kulmala et al., 1998):
             !
             PBNRATE(JL,JK) = EXP(PALPHA(JL,JK)+LOG(PSO4G(JL,JK))*PBETA(JL,JK))

          ELSE

             PALPHA(JL,JK) =0._JPRB 
             PBETA(JL,JK)  =0._JPRB
             PBNRATE(JL,JK)=0._JPRB

          ENDIF ! pso4g(jl,jk) > 1.e-5
       ENDDO ! kproma
    ENDDO !klev

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_NUCL_KU',1,ZHOOK_HANDLE)
END SUBROUTINE M7_NUCL_KU
