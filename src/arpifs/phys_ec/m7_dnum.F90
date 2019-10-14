SUBROUTINE M7_DNUM(YDPHY2,KIDIA , KFDIA  , KLON  , KLEV , &
  &                PSO4G , PAERML , PAERNL, PTP1 , &
  &                PAPP1 , PRELHUM, PM6RP , PRHOP, &
  &                PSO4_5, PSO4_6 , PSO4_7, PDZ    )
  !
  !  *m7_dnum*  changes gas phase sulfate, aerosol numbers and masses
  !             due to nucleation and coagulation
  !
  !  Authors:
  !  ---------
  !  J. Wilson  and E. Vignati, JRC/EI (original source)                09/2000
  !  P. Stier, MPI                     (f90-version, changes, comments)    2001 
  !
  !  Version: 
  !  --------- 
  !  This version is equivalent to the version dnum2 of the m7 boxmodel. 
  !
  !  Purpose
  !  ---------
  !  This routine calculates new gas phase sulfate and aerosol
  !  numbers and masses after timestep ztmst.
  !
  !  Interface
  !  -----------
  !  *m7_dnum* is called from *m7*
  !
  !  Externals
  !  -----------
  !  *m7_coaset*   calculates the coagulation kernels
  !  *m7_nuck*     calculates the integral mass nucleated sulfate and
  !                the number of nucleated particles over one timestep
  !  *m7_delcoa*   integrates equations for the changes in aerosol numbers
  !                dn/dt=c -an2 -bn over one timestep and calculates the 
  !                corresponding changes in aerosol masses
  !  *m7_concoag*  calculates particle numbers and mass moved from the 
  !                insoluble to the mixed modes due to coagulation with
  !                smaller mixed particles and condensation of H2SO4.
  !
  !  Warning:
  !  --------
  !  For optimization purposes currently only "physically reasonable" elements of the
  !  coagulation kernel zcom are calculated in m7_concoag. These elements are specified
  !  in the matrix locoagmask in mo_aero_m7. Check carefully and adapt locoagmask 
  !  accordingly  before changes in the code below.
  ! 
  !  Modifications:
  !  --------------
  !  20091112: JJMorcrette, Adaptation to ECMWF IFS 
  !

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YO_AERO_M7,ONLY : NAERMOD, NMOD,  LSNUCL, LSCOAG
USE YOMPHY2   ,ONLY : TPHY2

  IMPLICIT NONE

  !--- Parameters:
  !
  !  pso4g      = mass of gas phase sulfate [molec. cm-3]
  !  paerml     = total aerosol mass for each compound 
  !               [molec. cm-3 for sulphate and ug m-3 for bc, oc, ss, and dust]
  !  paernl     = aerosol number for each mode [cm-3]
  !  ptp1       = atmospheric temperature at time t+1 [K]
  !  papp1      = atmospheric pressure at time t+1 [Pa]
  !  prelhum    = atmospheric relative humidity [%]
  !  pdz        = layer thickness dz for diagnostics [m]
  !  pm6rp      = mean mode actual radius (wet radius for soluble modes 
  !               and dry radius for insoluble modes) [cm]
  !  prhop      = mean mode particle density [g cm-3]
  !  pso4_x     = mass of sulphate condensed on insoluble mode x []
  !
  !--- Local variables:
  !
  ! zcom            = general coagulation coefficient []
  !                   (calculated in m7_coaset)
  ! za              = effectively used coagulation coefficient for 
  !                   unimodal coagulation []
  ! zb              = effectively used coagulation coefficient for 
  !                   inter-modal coagulation []
  ! zbfractx(:,:,y) = fraction of the total number of particles removed by 
  !                   coagulation from mode x (finally calculated in m7_delcoa)
  !                   that is moved to mode y / y+1 (modes 5,6,7 and mode 1,2 resp.) [1]
  !                   !@@@ Careful! Inconsistent usage!!!
  ! za4delt(:,:,:)  = change in H2SO4 mass of the respective mode over one timstep 
  !                   due to:
  !                      - nucleation of H2SO4 (calculated in m7_nuck)
  !                      - coagulation (calculated in m7_concoag)
  ! zanew           = number of nucleated particles
  !                   zanew=za4delt/critn i.e. mass of formed sulfate 
  !                   divided by an assumed mass of a nucleus. []
  !                   (calculated in m7_nuck)
  ! zxxavy          = average mass of species xx in mode y []
  !                   where xx is ss, du, bc, oc, or a4 for sulfate
  !                   [molecules for sulfate and ug for others]
  !
  !@@@ to be continued!

  !--- Parameters:

!!no_diag INTEGER(KIND=JPIM),INTENT(IN)    :: kidia, kfdia, klon, klev, krow
TYPE(TPHY2)        ,INTENT(INOUT) :: YDPHY2
INTEGER(KIND=JPIM) ,INTENT(IN)    :: KIDIA, KFDIA, KLON, KLEV

REAL(KIND=JPRB),INTENT(IN) :: PTP1(KLON ,KLEV),           &
  &                           PAPP1(KLON ,KLEV),          PRELHUM(KLON ,KLEV),              &
  &                           PSO4_5(KLON ,KLEV),         PSO4_6(KLON ,KLEV),               &
  &                           PSO4_7(KLON ,KLEV),         PDZ(KLON ,KLEV)

REAL(KIND=JPRB),INTENT(OUT):: PAERML(KLON ,KLEV,NAERMOD), PAERNL(KLON ,KLEV,NMOD),          &
  &                           PM6RP(KLON ,KLEV,NMOD),     PRHOP(KLON ,KLEV,NMOD)

REAL(KIND=JPRB),INTENT(INOUT) :: PSO4G(KLON ,KLEV)

             
  ! Local Variables:

INTEGER(KIND=JPIM) :: JL, JK

REAL(KIND=JPRB) :: ZANEW(KLON ,KLEV)

REAL(KIND=JPRB) :: ZA(KLON ,KLEV,NMOD),        ZB(KLON ,KLEV,NMOD),              &
  &                ZA4DELT(KLON ,KLEV,NAERMOD)

REAL(KIND=JPRB) :: ZBFRACT1(KLON ,KLEV,NMOD-1),ZBFRACT2(KLON ,KLEV,NMOD-1),      &
  &                ZBFRACT5(KLON ,KLEV,3),     ZBFRACT6(KLON ,KLEV,2),           &
  &                ZBFRACT7(KLON ,KLEV,2)
             
REAL(KIND=JPRB) :: ZCOM(KLON ,KLEV,NMOD,NMOD)

#include "m7_nuck.intfb.h"
#include "m7_delcoa.intfb.h"
#include "m7_coaset.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DNUM',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY)
  !--- 0) Initialisations: ----------------------------------------------

  ZA4DELT(:,:,:) = 0._JPRB  ! Mode 1 changed by m7_nuck if lsnucl=TRUE .
                            ! Has to be initialized for the other modes.
  ZANEW(:,:)     = 0._JPRB  ! Changed by m7_nuck if lsnucl=TRUE .

  !--- 1) Calculate  coagulation coefficients: --------------------------
  !
  IF (LSCOAG) CALL M7_COASET(KIDIA, KFDIA, KLON , KLEV, PAERNL, PTP1, &
                &            PAPP1, PM6RP, PRHOP, ZCOM        )
  !
  !--- 2) Calculate nucleation rate, number of nucleated particles ------
  !       and changes in gas phase sulfate mass.
  !
!!no_diag  IF (lsnucl) CALL m7_nuck(kidia  , kfdia, klon   , klev , krow,  &
  IF (LSNUCL) CALL M7_NUCK(KIDIA  , KFDIA, KLON   , KLEV , &
                &          PSO4G  , PTP1 , PRELHUM, ZANEW, &
                &          ZA4DELT, PDZ  , TSPHY           )

  !
  !--- 3) Assign coagulation coefficients (unimodal coagulation)---------
  !       and the normalised fraction of particle numbers moved 
  !       between the modes (inter-modal coagulation):
  !
  !       The general equation for dn/dt for each mode is:
  !
  !       dn/dt=-za*n^2 - zb*n + zc
  !
  !       where za=unimodal coagulation coefficient (zcom(mod))
  !             zb=inter-modal coagulation with higher modes
  !                (zcom(mod) * n(jmod+1))
  !             zc=particle formation rate 
  !                (=zanew/ztmst if jmod=1, zero for higher modes) 
  !
  !             zb is zero when n(jmod+1)=zero, or jmod=naermod
  !
  IF (LSCOAG) THEN

     DO JK=1,KLEV
        DO JL=KIDIA,KFDIA 

           !---  3.1) Unimodal coagulation coefficients:
           !@@@Coag:
           ZA(JL,JK,1)=ZCOM(JL,JK,1,1)/2._JPRB    ! Unimodal coagulation
           ZA(JL,JK,2)=ZCOM(JL,JK,2,2)/2._JPRB    ! only allowed for modes
           ZA(JL,JK,3)=ZCOM(JL,JK,3,3)/2._JPRB    ! 1,2,3 and 5.
           ZA(JL,JK,4)=0._JPRB
           ZA(JL,JK,5)=ZCOM(JL,JK,5,5)/2._JPRB
           ZA(JL,JK,6)=0._JPRB
           ZA(JL,JK,7)=0._JPRB
           !
           !---  3.2) Inter-modal coagulation - soluble modes
           ! 
           !--- Sum all higher mode coagulation terms for 
           !    soluble modes 1,2,3,4:
           !
           !--- 3.2.1) Mode 1:
           
           !--- Number of particles (zbfract1(:,:,x)) that are moved 
           !    from mode 1 to the mode x+1 :
           !    !@@@ Clumsy! Change to x - also in concoag!!!
           ZBFRACT1(JL,JK,1)=ZCOM(JL,JK,2,1)*PAERNL(JL,JK,2)
           ZBFRACT1(JL,JK,2)=ZCOM(JL,JK,3,1)*PAERNL(JL,JK,3)
           ZBFRACT1(JL,JK,3)=ZCOM(JL,JK,4,1)*PAERNL(JL,JK,4)
           ZBFRACT1(JL,JK,4)=ZCOM(JL,JK,5,1)*PAERNL(JL,JK,5)
           ZBFRACT1(JL,JK,5)=ZCOM(JL,JK,6,1)*PAERNL(JL,JK,6)
           ZBFRACT1(JL,JK,6)=ZCOM(JL,JK,7,1)*PAERNL(JL,JK,7)
           !
           !--- Sum of all particles that are moved from mode 1:
           !
           ZB(JL,JK,1)=ZBFRACT1(JL,JK,1)+ZBFRACT1(JL,JK,2)+            &
             &         ZBFRACT1(JL,JK,3)+ZBFRACT1(JL,JK,4)+            &
             &         ZBFRACT1(JL,JK,5)+ZBFRACT1(JL,JK,6)
           !
           !--- Normalize number of particles by the total number of 
           !    particles moved from mode 1:
           !
           IF (ZB(JL,JK,1) > 0.0_JPRB) THEN
              ZBFRACT1(JL,JK,1)=ZBFRACT1(JL,JK,1)/ZB(JL,JK,1)
              ZBFRACT1(JL,JK,2)=ZBFRACT1(JL,JK,2)/ZB(JL,JK,1)
              ZBFRACT1(JL,JK,3)=ZBFRACT1(JL,JK,3)/ZB(JL,JK,1)
              ZBFRACT1(JL,JK,4)=ZBFRACT1(JL,JK,4)/ZB(JL,JK,1)
              ZBFRACT1(JL,JK,5)=ZBFRACT1(JL,JK,5)/ZB(JL,JK,1)
              ZBFRACT1(JL,JK,6)=ZBFRACT1(JL,JK,6)/ZB(JL,JK,1)
           ENDIF
           !
           !--- 3.2.2) Mode 2:
           !
           !--- Number of particles (zbfract1(:,:,x)) that are moved 
           !    from mode 2 to the mode x+1 :
           !
           ZBFRACT2(JL,JK,2)=ZCOM(JL,JK,3,2)*PAERNL(JL,JK,3)
           ZBFRACT2(JL,JK,3)=ZCOM(JL,JK,4,2)*PAERNL(JL,JK,4)
           !zbfract2(jl,jk,4)=zcom(jl,jk,5,2)*paernl(jl,jk,5)
           ZBFRACT2(JL,JK,4)=0._JPRB
           ZBFRACT2(JL,JK,5)=ZCOM(JL,JK,6,2)*PAERNL(JL,JK,6)
           ZBFRACT2(JL,JK,6)=ZCOM(JL,JK,7,2)*PAERNL(JL,JK,7)
           
           !--- Sum of all particles that are moved from mode 2:
           
           ZB(JL,JK,2)=ZBFRACT2(JL,JK,2)+ZBFRACT2(JL,JK,3)+            &
             &         ZBFRACT2(JL,JK,4)+ZBFRACT2(JL,JK,5)+            &
             &         ZBFRACT2(JL,JK,6)

           !--- Normalize particle numbers by the total number of 
           !    particles moved from mode 2:

           IF (ZB(JL,JK,2) > 0.0_JPRB) THEN
              ZBFRACT2(JL,JK,2)=ZBFRACT2(JL,JK,2)/ZB(JL,JK,2)
              ZBFRACT2(JL,JK,3)=ZBFRACT2(JL,JK,3)/ZB(JL,JK,2)
              ZBFRACT2(JL,JK,4)=ZBFRACT2(JL,JK,4)/ZB(JL,JK,2)
              ZBFRACT2(JL,JK,5)=ZBFRACT2(JL,JK,5)/ZB(JL,JK,2)
              ZBFRACT2(JL,JK,6)=ZBFRACT2(JL,JK,6)/ZB(JL,JK,2)
           ENDIF
        
           !--- 3.2.3) Mode 3 and Mode 4 - considered ineffective:

           ZB(JL,JK,3)=0.0_JPRB

           ZB(JL,JK,4)=0.0_JPRB

           !
           !--- 3.3) Inter-modal coagulation - insoluble modes
           !
           !         For the insoluble modes coagulation with soluble modes
           !         is a sink as they are transfered to the corresponding
           !         mixed/solublemode. Therefore, terms with a lower mode 
           !         number or the same mode number are included. 
           !         (!@@@ There are still some switches for testing.)
           !
           !--- 3.3.1) Mode 5:
           !
           !--- Number of particles (zbfract5(:,:,x)) that are moved 
           !    from mode 5 to the mode x:
           
           !@@@ zbfract5(jl,jk,1)= zcom(jl,jk,1,5)*paernl(jl,jk,1)    
           ZBFRACT5(JL,JK,1)=0._JPRB
           ZBFRACT5(JL,JK,2)=ZCOM(JL,JK,2,5)*PAERNL(JL,JK,2)
           ZBFRACT5(JL,JK,3)=ZCOM(JL,JK,3,5)*PAERNL(JL,JK,3)
           
           !--- Sum of all particles that are moved from mode 5:
           
           ZB(JL,JK,5)=ZBFRACT5(JL,JK,1)+ZBFRACT5(JL,JK,2)+ZBFRACT5(JL,JK,3)
           
           !--- Normalize number of particles by the total number of 
           !    particles moved from mode 5:
           
           IF (ZB(JL,JK,5) > 0.0_JPRB) THEN
              ZBFRACT5(JL,JK,1)=ZBFRACT5(JL,JK,1)/ZB(JL,JK,5)
              ZBFRACT5(JL,JK,2)=ZBFRACT5(JL,JK,2)/ZB(JL,JK,5)
              ZBFRACT5(JL,JK,3)=ZBFRACT5(JL,JK,3)/ZB(JL,JK,5)
           ENDIF
           
           !--- 3.3.2) Mode 6:
           
           !--- Number of particles (zbfract6(:,:,x)) that are moved 
           !    from mode 6 to the mode x:
           
           !@@@zbfract6(jl,jk,1)=zcom(jl,jk,1,6)*paernl(jl,jk,1)
           !@@@zbfract6(jl,jk,2)=zcom(jl,jk,2,6)*paernl(jl,jk,2)
           ZBFRACT6(JL,JK,1)=0._JPRB
           ZBFRACT6(JL,JK,2)=0._JPRB
           
           !--- Sum of all particles that are moved from mode 6:
           
           ZB(JL,JK,6)=ZBFRACT6(JL,JK,1)+ZBFRACT6(JL,JK,2)
           
           !--- Normalize number of particles by the total number of 
           !    particles moved from mode 6:
           
           IF (ZB(JL,JK,6) > 0.0_JPRB) THEN
              ZBFRACT6(JL,JK,1)=ZBFRACT6(JL,JK,1)/ZB(JL,JK,6)
              ZBFRACT6(JL,JK,2)=ZBFRACT6(JL,JK,2)/ZB(JL,JK,6)
           ENDIF
           
           !--- 3.3.3) Mode 7:
           
           !--- Number of particles (zbfract7(:,:,x)) that are moved 
           !    from mode 7 to the mode x:
           
           !@@@ zbfract7(jl,jk,1)=zcom(jl,jk,1,7)*paernl(jl,jk,1)
           !@@@ zbfract7(jl,jk,2)=zcom(jl,jk,2,7)*paernl(jl,jk,2)
           ZBFRACT7(JL,JK,1)=0._JPRB
           ZBFRACT7(JL,JK,2)=0._JPRB  
           
           !--- Sum of all particles that are moved from mode 7:
           
           ZB(JL,JK,7)=ZBFRACT7(JL,JK,1)+ZBFRACT7(JL,JK,2)
           
           !--- Normalize number of particles by the total number of 
           !    particles moved from mode 7:
           
           IF (ZB(JL,JK,7) > 0.0_JPRB) THEN
              ZBFRACT7(JL,JK,1)=ZBFRACT7(JL,JK,1)/ZB(JL,JK,7)
              ZBFRACT7(JL,JK,2)=ZBFRACT7(JL,JK,2)/ZB(JL,JK,7)
           ENDIF

        ENDDO
     ENDDO
     !
  ELSE

     ZA(:,:,:)       = 0._JPRB
     ZB(:,:,:)       = 0._JPRB
     ZBFRACT1(:,:,:) = 0._JPRB
     ZBFRACT2(:,:,:) = 0._JPRB
     ZBFRACT5(:,:,:) = 0._JPRB
     ZBFRACT6(:,:,:) = 0._JPRB
     ZBFRACT7(:,:,:) = 0._JPRB

  ENDIF !(lscoag)
  !
  !
  CALL M7_DELCOA(YDPHY2,  &
    &            KIDIA   , KFDIA , KLON    , KLEV    , PAERML,   &
    &            PAERNL  , PM6RP , ZA4DELT , ZANEW   , &
    &            ZA      , ZB    , ZBFRACT1, ZBFRACT2, &
    &            ZBFRACT5, PSO4_5, PSO4_6  , PSO4_7    )

!--------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('M7_DNUM',1,ZHOOK_HANDLE)
END SUBROUTINE M7_DNUM
