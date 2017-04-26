SUBROUTINE M7 ( KIDIA, KFDIA,   KLON,   KLEV  , & ! ECMWF indices
  &             PAPP1, PRELHUM, PTP1,   PDZ   , & !   "   thermodynamics
  &             PSO4G, PSO2G,   PAERML, PAERNL, & !  M7   tracers
  &             PM6RP, PM6DRY,  PRHOP,  PWW     ) !   "   aerosol properties
  !
  !   ****m7* Aerosol model for the system so4,bc,oc,ss,dust in 7 modes.
  !
  !   Authors:
  !   ---------
  !   E. Vignati, JRC/EI     (original source)                   2000
  !   P. Stier, MPI          (f90-version, changes, comments)    2001 
  !
  !   Purpose
  !   ---------
  !   Aerosol model for the system so4,bc,oc,ss,dust in 7 modes.
  !
  !   Externals
  !   ---------
  !
  !   *m7_averageproperties* 
  !       calculates the average mass for all modes and the particle 
  !       dry radius and density for the insoluble modes.
  !    
  !   *m7_equiz*   
  !       calculates the ambient radius of sulphate particles
  !
  !   *m7_equimix* 
  !       calculates the ambient radius of so4,bc,oc (dust) particles
  !
  !   *m7_equil* 
  !       calculates the ambient radius of so4,ss particles 
  !
  !   *m7_dgas*    
  !       calculates the sulfate condensation on existing particles
  !
  !   *m7_dnum*    
  !       calculates new gas phase sulfate and aerosol numbers and masses
  !       after condensation, nucleation and coagulation over one timestep
  !
  !   *m7_dconc*   
  !       repartitions aerosol number and mass between the
  !       the modes to account for condensational growth and the formation
  !       of an accumulation mode from the upper tail of the aitken mode and 
  !       of a coarse mode from the upper tail of the accumulation mode
  !
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7 ,ONLY : LSNUCL, LSCOAG, LSCOND,         &
  &                    NMOD,   NSS,    NSOL,   NAERMOD

  IMPLICIT NONE 

  !--- Parameter list:
  !
  !  papp1      = atmospheric pressure at time t+1 [Pa]
  !  prelhum    = atmospheric relative humidity [% (0-1)]
  !  ptp1       = atmospheric temperature at time t+1 [K]
  !  pso4g      = mass of gas phase sulfate [molec. cm-3]
  !  pso2g      = mass of gas phase SO2 [molec. cm-3]
  !  paerml     = total aerosol mass for each compound 
  !               [molec. cm-3 for sulphate and ug m-3 for bc, oc, ss, and dust]
  !  paernl     = aerosol number for each mode [cm-3]
  !  prhop      = mean mode particle density [g cm-3]
  !  pdz        = layer thickness dz for diagnostics [m]
  !  pm6rp      = mean mode actual radius (wet radius for soluble modes 
  !               and dry radius for insoluble modes) [cm]
  !  pm6dry     = dry radius for soluble modes [cm]
  !  pww        = aerosol water content for each mode [kg(water) m-3(air)]
  !
  !--- Local variables:
  !
  !  zttn       = average mass for single compound in each mode 
  !               [in molec. for sulphate and in ug for bc, oc, ss, and dust]
  !  zhplus     = number of h+ in mole [???] (kg water)-1
  !  zso4_x     = mass of sulphate condensed on insoluble mode x [molec. cm-3]
  !               (calculated in dgas used in concoag)


  ! Parameters:

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: &
  & PRELHUM(KLON ,KLEV),        PAPP1(KLON ,KLEV),           &
  & PTP1(KLON ,KLEV),           PDZ(KLON ,KLEV),             &
  & PSO2G(KLON ,KLEV)
 
REAL(KIND=JPRB),INTENT(OUT):: &
  & PAERML(KLON ,KLEV,NAERMOD), PAERNL(KLON ,KLEV,NMOD),     &
  & PM6RP(KLON ,KLEV,NMOD),     PM6DRY(KLON ,KLEV,NSOL),     &
  & PRHOP(KLON ,KLEV,NMOD),     PWW(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(INOUT) :: PSO4G(KLON ,KLEV)

  ! Local variables:

REAL(KIND=JPRB) :: &
  & ZSO4_5(KLON ,KLEV),         ZSO4_6(KLON ,KLEV),          &
  & ZSO4_7(KLON ,KLEV)

REAL(KIND=JPRB) :: ZHPLUS(KLON ,KLEV,NSS)

REAL(KIND=JPRB) :: ZTTN(KLON ,KLEV,NAERMOD)

#include "m7_averageproperties.intfb.h"
#include "m7_dnum.intfb.h"
#include "m7_dgas.intfb.h"
#include "m7_equiz.intfb.h"
#include "m7_equil.intfb.h"
#include "m7_equimix.intfb.h"
#include "m7_dconc.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7',0,ZHOOK_HANDLE)

  !
  !--- 0) Initialisations: -------------------------------------------------
  !
  ZHPLUS(:,:,:) = 0._JPRB
  PM6DRY(:,:,:) = 0._JPRB 
  PM6RP(:,:,:)  = 0._JPRB
  ZTTN(:,:,:)   = 0._JPRB
  PRHOP(:,:,:)  = 0._JPRB
  PWW(:,:,:)    = 0._JPRB 
  ZSO4_5(:,:)   = 0._JPRB
  ZSO4_6(:,:)   = 0._JPRB
  ZSO4_7(:,:)   = 0._JPRB
  !
  !
  !--- 1) Calculation of particle properties under ambient conditions: -----
  !
  !--- 1.1) Calculate mean particle mass for all modes 
  !         and dry radius and density for the insoluble modes.
  !
  CALL M7_AVERAGEPROPERTIES(KIDIA, KFDIA, KLON , KLEV, PAERNL, PAERML, ZTTN, PM6RP, PRHOP)
  !
  !--- 1.2) Calculate ambient count median radii and density 
  !         for lognormal distribution of particles.
  !
  !         Sulfate particles:
  !
  CALL M7_EQUIZ(KIDIA  , KFDIA, KLON  , KLEV, &
    &           PAPP1  , ZTTN , PTP1  , &
    &           PRELHUM, PM6RP, PM6DRY, &
    &           PRHOP  , PWW  , PAERNL  )
  !         
  !         Mixed particles with sulfate, b/o carbon and dust: 
  !
  CALL M7_EQUIMIX(KIDIA  , KFDIA, KLON  , KLEV, &
    &             PAPP1  , ZTTN , PTP1  , &
    &             PRELHUM, PM6RP, PM6DRY, &
    &             PRHOP  , PWW  , PAERNL  )
  !
  !         Accumulation and coarse mode particles in presence of
  !         sea salt particles:
  !
  CALL M7_EQUIL(KIDIA  , KFDIA , KLON  , KLEV, &
    &           PRELHUM, PAERML, PAERNL, &
    &           PM6RP  , PM6DRY, ZHPLUS, PWW , PRHOP  , PTP1 )




!---------------------------------------------------------------------------------
  !
  !--- 2) Calculate changes in aerosol mass and gas phase sulfate ----------
  !       due to sulfate condensation:
  !       No change in particle mass/number relationships.
  !
!!  IF (lscond) CALL m7_dgas(kidia , kfdia , klon  , klev, krow, &
  IF (LSCOND) CALL M7_DGAS(KIDIA , KFDIA , KLON  , KLEV, &
                &          PSO4G , PAERML, PAERNL, & 
                &          PTP1  , PAPP1 , PM6RP , &
                &          ZSO4_5, ZSO4_6, ZSO4_7, &
                &          PDZ                     )



!---------------------------------------------------------------------------------
  !
  !
  !--- 3) Calculate change in particle number concentrations ---------------
  !       due to nucleation and coagulation:
  !       Change particle mass/number relationships.
  !
!!  IF (lsnucl.OR.lscoag) CALL m7_dnum(kidia , kfdia  , klon  , klev , krow, &
  IF (LSNUCL.OR.LSCOAG) CALL M7_DNUM(KIDIA , KFDIA  , KLON  , KLEV , &
                          &          PSO4G , PAERML , PAERNL, PTP1 , &
                          &          PAPP1 , PRELHUM, PM6RP , PRHOP, &
                          &          ZSO4_5, ZSO4_6 , ZSO4_7, PDZ    )



!---------------------------------------------------------------------------------
  !
  !
  !--- 4) Recalculation of particle properties under ambient conditions: ---
  !
  !--- 4.1) Recalculate mean masses for all modes 
  !         and dry radius and density for the insoluble modes.
  !
  CALL M7_AVERAGEPROPERTIES(KIDIA, KFDIA, KLON , KLEV, PAERNL, PAERML, ZTTN, PM6RP, PRHOP)
  !
  !--- 4.2) Calculate ambient count median radii and density 
  !         for lognormal distribution of particles.
  !
  !         Sulfate particles:
  !
  CALL M7_EQUIZ(KIDIA  , KFDIA, KLON  , KLEV, &
    &           PAPP1  , ZTTN , PTP1  , &
    &           PRELHUM, PM6RP, PM6DRY, &
    &           PRHOP  , PWW  , PAERNL  )
  !
  !         Mixed particles with sulfate, b/o carbon and dust:
  !
  CALL M7_EQUIMIX(KIDIA  , KFDIA, KLON  , KLEV, &
    &             PAPP1  , ZTTN , PTP1  , &
    &             PRELHUM, PM6RP, PM6DRY, &
    &             PRHOP  , PWW  , PAERNL  )
  !
  !         Accumulation and coarse mode particles in presence of
  !         sea salt particles:  
  ! 
  CALL M7_EQUIL(KIDIA  , KFDIA , KLON  , KLEV, &
    &           PRELHUM, PAERML, PAERNL, &
    &           PM6RP  , PM6DRY, ZHPLUS, PWW , PRHOP  , PTP1 )



!---------------------------------------------------------------------------------
  !
  !--- 5) Repartitition particles among the modes: -------------------------
  !
  IF (LSCOND.OR.LSCOAG) THEN
     
     CALL M7_DCONC(KIDIA, KFDIA, KLON , KLEV, PAERML, PAERNL, PM6DRY)
     
  ENDIF



!---------------------------------------------------------------------------------
  !
  !--- 6) Recalculation of particle properties under ambient conditions: ---
  !
  !--- 6.1) Calculate mean particle mass for all modes 
  !         and dry radius and density for the insoluble modes:
  !
  CALL M7_AVERAGEPROPERTIES(KIDIA, KFDIA, KLON , KLEV, PAERNL, PAERML, ZTTN, PM6RP, PRHOP)
  !
  !--- 6.2) Calculate ambient count median radii and density 
  !         for lognormal distribution of particles.
  !
  !         Sulfate particles:
  !
  CALL M7_EQUIZ(KIDIA  , KFDIA, KLON  , KLEV, &
    &           PAPP1  , ZTTN , PTP1  , &
    &           PRELHUM, PM6RP, PM6DRY, &
    &           PRHOP  , PWW  , PAERNL  )
  !
  !         Mixed particles with sulfate, b/o carbon and dust: 
  !
  CALL M7_EQUIMIX(KIDIA  , KFDIA, KLON  , KLEV, &
    &             PAPP1  , ZTTN , PTP1  , &
    &             PRELHUM, PM6RP, PM6DRY, &
    &             PRHOP  , PWW  , PAERNL  )
  !
  !         Accumulation and coarse mode particles in presence of
  !         sea salt particles:
  !
  CALL M7_EQUIL(KIDIA  , KFDIA , KLON  , KLEV, &
    &           PRELHUM, PAERML, PAERNL, &
    &           PM6RP  , PM6DRY, ZHPLUS, PWW , PRHOP  , PTP1 )
  !

!----------------------------------------------------------------------
 IF (LHOOK) CALL DR_HOOK('M7',1,ZHOOK_HANDLE)
END SUBROUTINE M7
