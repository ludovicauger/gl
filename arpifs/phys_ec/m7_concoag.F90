SUBROUTINE M7_CONCOAG (KIDIA   , KFDIA , KLON  , KLEV, &
  &                    PAERML  , PAERNL, PM6RP , PA4DELT, PANLI,  &
  &                    PA4AV1  , PA4AV2, PBCAV5, POCAV5,  PDUAV6, &
  &                    PDUAV7  , PSO4_5, PSO4_6, PSO4_7,          &
  &                    PBFRACT1, PBFRACT2                         )
  !
  !   *m7_concoag*
  !
  !   Author:
  !   ----------
  !   E. Vignati, JRC/EI     (original source)                09/2000
  !   P. Stier, MPI          (f90-version, changes, comments)    2001 

  !   Version:
  !   ----------
  !   This version is equivalent to the version concoa_n of the boxmodel. 
  !
  !   Purpose
  !   ----------
  !   m7_concoag transfers aerosol mass and numbers from the insoluble
  !   to the soluble modes.
  !
  !   Interface:
  !   ----------
  !   *m7_concoag* is called from *m7_delcoa*
  !
  !   Externals
  !   ----------
  !   none
  !
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7,ONLY : NMOD,    NAERMOD,                  &
  &                   IBCKS,   IBCKI,   IOCKS,  IOCKI,   &
  &                   IDUAS,   IDUCS,   IDUAI,  IDUCI,   &
  &                   IAITI,   IACCI,   ICOAI,           &
  &                   IAITS,   IACCS,   ICOAS

  IMPLICIT NONE 

!--- Parameters:
!
!- Inputs
!  ------
! panli(:,:,x)    = total number of particles moved by inter-modal 
!                   coagulation from mode x [cm-3]
! pm6rp           = mean mode actual radius (wet radius for soluble modes 
!                   and dry radius for insoluble modes) [cm]
! pxxavy          = average mass of species xx in mode y []!@@@
!                   where xx is ss, du, bc, oc, or a4 for sulfate
! pbfractx(:,:,y) = fraction of the total number of particles removed by 
!                   coagulation from mode x that is moved to mode y+1 [1] 
!                   !@@@ Clumsy notation! Should be moved to mode y !!!
! pso4_x          = mass of sulphate condensed on insoluble mode x [molec. cm-3]
!
!- In/out
!  ------
! paerml          = total aerosol mass for each compound 
!                   [molec. cm-3 for sulphate and ug m-3 for bc, oc, ss, and dust]
! paernl          = aerosol number for each mode [cm-3]
! pa4delt(:,:,:)  = change in H2SO4 mass of the respective mode over one timstep 
!                   due to:
!                      - nucleation of H2SO4 (calculated in m7_nuck)
!                      - coagulation (calculated here in m7_concoag)
!

  !--- Local variables / Constants:
  !
  ! zso4x    = available mass of sulfate from mode 1 and 2 
  !            condensing and coagulating on mode x (x = insoluble modes 5,6,7).  
  !
  ! zcrtcst  = Critical constant, i.e. number of sulfate molecules to cover 
  !            an average particle of the mode with a layer of the thickness
  !            determined by cLayerThickness in mo_aero_m7. Calculated by
  !            m7_coat.
  !
  ! =>         zso4x/zcrtcst is the total number of particles that could be moved
  !            from insoluble mode x to soluble modes.
  !
  ! zcrit_x  = total available number of particles in mode x that are moved from 
  !            insoluble mode x to the corresponding soluble mode.

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: &
  & PANLI(KLON ,KLEV,NMOD),      PM6RP(KLON ,KLEV,NMOD),               &
  & PA4AV1(KLON ,KLEV),          PA4AV2(KLON ,KLEV),                   &
  & PBCAV5(KLON ,KLEV),          POCAV5(KLON ,KLEV),                   &
  & PBFRACT1(KLON ,KLEV,NMOD-1), PBFRACT2(KLON ,KLEV,NMOD-1),          &
  & PDUAV6(KLON ,KLEV),          PDUAV7(KLON ,KLEV),                   &
  & PSO4_5(KLON ,KLEV),          PSO4_6(KLON ,KLEV),                   &
  & PSO4_7(KLON ,KLEV)
              
REAL(KIND=JPRB),INTENT(INOUT) :: &
  & PAERML(KLON ,KLEV,NAERMOD),  PAERNL(KLON ,KLEV,NMOD),              &
  & PA4DELT(KLON ,KLEV,NAERMOD)


  ! Local variables:

INTEGER(KIND=JPIM) :: JL,          JK,            JMOD   

REAL(KIND=JPRB) :: ZCRIT_5,     ZCRIT_6,       ZCRIT_7,                &
  &                ZSO45,       ZSO46,         ZSO47,                  &
  &                ZEPS

REAL(KIND=JPRB) :: ZM6RP(NMOD), ZCRTCST(NMOD)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "m7_coat.intfb.h"
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_CONCOAG',0,ZHOOK_HANDLE)

  !--- 0) Initializations:

!!  zeps=EPSILON(1._JPRB)
!  zeps=100._JPRB*TINY(1._JPRB)
  ZEPS=1.E-32_JPRB


  !--- 1) Redistribution of mass and numbers after nucleation, coagulation ----
  !       and coagulation calculated in the preceeding subroutines:

  DO JK=1,KLEV
     DO JL=KIDIA,KFDIA

        !--- 1.1) Sum mass of sulphate added to modes 5, 6, and 7 due to 
        !         coagulation with modes 1 and 2 (1st term) and the mass
        !         of sulfate condensed on the insoluble mode x (pso4_x):
        
        ZSO45=PANLI(JL,JK,1)*PBFRACT1(JL,JK,4)*PA4AV1(JL,JK)+PSO4_5(JL,JK)

        ZSO46=PANLI(JL,JK,1)*PBFRACT1(JL,JK,5)*PA4AV1(JL,JK)+                &
          &   PANLI(JL,JK,2)*PBFRACT2(JL,JK,5)*PA4AV2(JL,JK)+PSO4_6(JL,JK)

        ZSO47=PANLI(JL,JK,1)*PBFRACT1(JL,JK,6)*PA4AV1(JL,JK)+                &
          &   PANLI(JL,JK,2)*PBFRACT2(JL,JK,6)*PA4AV2(JL,JK)+PSO4_7(JL,JK)

        !--- 1.2) Determine number of particles that can be sufficiently coated
        !         by the available sulfate to be transfered to the soluble modes:

        !    Optimization of the call of m7_coat to allow for unroll and 
        !    subsequent vectorization.

!CDIR UNROLL=7
        DO JMOD = 1, NMOD
          ZM6RP(JMOD) = PM6RP(JL,JK,JMOD)
        ENDDO

        CALL M7_COAT(ZM6RP,ZCRTCST)

        !@@@ Changed security check to allow for inconsistent radii:

        IF(PAERNL(JL,JK,IAITI) >= 1.E-5_JPRB .AND. ZCRTCST(5)>ZEPS) THEN
           ZCRIT_5=MIN(PAERNL(JL,JK,IAITI), ZSO45/ZCRTCST(5))
        ELSE
           ZCRIT_5=0._JPRB
        ENDIF
        IF(PAERNL(JL,JK,IACCI) >= 1.E-5_JPRB .AND. ZCRTCST(6)>ZEPS) THEN
           ZCRIT_6=MIN(PAERNL(JL,JK,IACCI), ZSO46/ZCRTCST(6))
        ELSE
           ZCRIT_6=0._JPRB
        ENDIF
        IF(PAERNL(JL,JK,ICOAI) >= 1.E-5_JPRB .AND. ZCRTCST(7)>ZEPS) THEN
           ZCRIT_7=MIN(PAERNL(JL,JK,ICOAI), ZSO47/ZCRTCST(7))
        ELSE
           ZCRIT_7=0._JPRB
        ENDIF

        !--- 1.3) Number of particles moved from the mode 5 to 2 due to
        !         interaction with 1 and due to condensation:
        
        PAERNL(JL,JK,IAITS)=PAERNL(JL,JK,IAITS)+ZCRIT_5
        PAERNL(JL,JK,IAITI)=PAERNL(JL,JK,IAITI)-ZCRIT_5
        
        !--- 1.4) Mass moved from mode 5 to 2:
        
        PA4DELT(JL,JK,2)=PA4DELT(JL,JK,2)+PSO4_5(JL,JK)
        PA4DELT(JL,JK,IBCKS)=PA4DELT(JL,JK,IBCKS)+ZCRIT_5*PBCAV5(JL,JK)*1.E6_JPRB
        PA4DELT(JL,JK,IOCKS)=PA4DELT(JL,JK,IOCKS)+ZCRIT_5*POCAV5(JL,JK)*1.E6_JPRB

        !--- 1.5) Mass remaining in mode 5:
        
        PAERML(JL,JK,IBCKI)=PAERML(JL,JK,IBCKI)-ZCRIT_5*PBCAV5(JL,JK)*1.E6_JPRB
        PAERML(JL,JK,IOCKI)=PAERML(JL,JK,IOCKI)-ZCRIT_5*POCAV5(JL,JK)*1.E6_JPRB

        !--- 1.6) Number of particles moved from the mode 6 to 3:
        
        PAERNL(JL,JK,IACCS)=PAERNL(JL,JK,IACCS)+ZCRIT_6
        PAERNL(JL,JK,IACCI)=PAERNL(JL,JK,IACCI)-ZCRIT_6
        
        !--- 1.7) Mass moved from mode 6 to 3:

        PA4DELT(JL,JK,3)=PA4DELT(JL,JK,3)+PSO4_6(JL,JK)
        PA4DELT(JL,JK,IDUAS)=PA4DELT(JL,JK,IDUAS)+ZCRIT_6*PDUAV6(JL,JK)*1.E6_JPRB

        !--- 1.8) Mass remaining in mode 6:

        PAERML(JL,JK,IDUAI)=PAERML(JL,JK,IDUAI)-ZCRIT_6*PDUAV6(JL,JK)*1.E6_JPRB
        
        !--- 1.9) Number of particles moved from the mode 7 to 4:

        PAERNL(JL,JK,ICOAS)=PAERNL(JL,JK,ICOAS)+ZCRIT_7
        PAERNL(JL,JK,ICOAI)=PAERNL(JL,JK,ICOAI)-ZCRIT_7

        !--- 1.10) Mass moved from mode 7 to 4:
        
        PA4DELT(JL,JK,4)=PA4DELT(JL,JK,4)+PSO4_7(JL,JK)
        PA4DELT(JL,JK,IDUCS)=PA4DELT(JL,JK,IDUCS)+ZCRIT_7*PDUAV7(JL,JK)*1.E6_JPRB

        !--- 1.11) Mass remaining in mode 7:

        PAERML(JL,JK,IDUCI)=PAERML(JL,JK,IDUCI)-ZCRIT_7*PDUAV7(JL,JK)*1.E6_JPRB

     ENDDO
  ENDDO

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_CONCOAG',1,ZHOOK_HANDLE)
END SUBROUTINE M7_CONCOAG
