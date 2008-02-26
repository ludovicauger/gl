SUBROUTINE GPSPNG( &
 & KSTART   ,KEND     ,POROGL   ,POROGM   , &
 & PSPT0    ,PSPT0L   ,PSPT0M   , &
 & PUT0     ,PUT0L    ,PVT0     ,PVT0L    ,PDIVT0   , &
 & PVORT0   ,PTT0     ,PTT0L    ,PTT0M    ,PQT0     , &
 & PQT0L    ,PQT0M    ,PO3T0    ,PO3T0L   ,PO3T0M   , &
 & PLT0     ,PLT0L    ,PLT0M    ,PIT0     ,PIT0L    , &
 & PIT0M    ,PRT0     ,PST0     ,PGT0     ,PAT0     , &
 & PSPD0    ,PSPD0L   ,PSPD0M   ,PSVD0    ,PSVD0L   , &
 & PSVD0M                                           , &
 & PGMVNHX0 ,PGMVNHX0L,PGMVNHX0M                      &
 & )

! GPSPNG - gridpoint sponge for vertical plane 2D model

! Purpose
! -------
!   Perform relaxation towards background state in upper part of model domain.
!   See SUPONG for description of sponge deficiencies.

! Interface
! ---------
!   KSTART  - start of work
!   KEND    - end of work
!   POROGL  - zonal derivative of surface geopotential
!   POROGM  - meridional derivative of surface geopotential
!   PSPT0   - ln(pi_S)
!   PSPT0L  - zonal derivative of ln(pi_S)
!   PSPT0M  - meridional derivative of ln(pi_S)
!   PUT0    - U-wind
!   PUT0L   - zonal derivative of U-wind
!   PVT0    - V-wind
!   PVT0L   - zonal derivative of V-wind
!   PDIVT0  - divergence
!   PVORT0  - vorticidy
!   PTT0    - temperature
!   PTT0L   - zonal derivative of temperature
!   PTT0M   - meridional derivative of temperature
!   PQT0    - specific humidity
!   PQT0L   - zonal derivative of specific humidity
!   PQT0M   - meridional derivative of specific humidity
!   PO3T0   - ozone fraction
!   PO3T0L  - zonal derivative of ozone fraction
!   PO3T0M  - meridional derivative of ozone fraction
!   PLT0    - liquid water fraction
!   PLT0L   - zonal derivative of liquid water fraction
!   PLT0M   - meridional derivative of liquid water fraction
!   PIT0    - ice fraction
!   PIT0L   - zonal derivative of ice fraction
!   PIT0M   - meridional derivative of ice fraction
!   PAT0    - cloud fraction
!   PSPD0   - NH pressure departure
!   PSPD0L  - zonal derivative of NH pressure departure
!   PSPD0M  - meridional derivative of NH pressure departure
!   PSVD0   - (pseudo)vertical divergence
!   PSVD0L  - zonal derivative of (pseudo)vertical divergence
!   PSVD0M  - meridional derivative of (pseudo)vertical divergence
!   PGMVNHX0   - auxiliary quantity for NVDVAR=4 NH formulation
!   PGMVNHX0L  - zonal derivative of aux quantity for NVDVAR=4 NH formulation
!   PGMVNHX0M  - merid derivative of aux quantity for NVDVAR=4 NH formulation


! Externals
! ---------

! Method
! ------
!   Temperature and U, V components of wind are relaxed
!   to horizontaly homogeneous background state, determined
!   by profiles RT_SPNG, RU_SPNG, RV_SPNG. Other quantities
!   including horizontal gradients are relaxed to zero.
!   For NH case sponge is applied to vertical velocity w
!   rather than (pseudo)vertical divergence vd.

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS

! Author
! ------
!   15-May-1999 J. Vivoda (SHMI)

! Modifications
! -------------
!   11-Oct-2002 J. Masek      addition of new sponge (correct diagnostics
!                             of w), comments, cleaning
!   31-Jan-2003 P. Smolikova  changed call to GNHX
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!   03-Oct-2003 A. Bogatchev  removing of passive scalar, partly introducing
!                             the GFL
!   08-Jun-2004 J. Masek      removing of old sponge and unused arguments
!   20-Feb-2005 J. Vivoda     3TL Eul PC scheme, GWADV scheme for PC_FULL 
!   25-Nov-2004 Y. Seity      new arguments to GNHX to compute R and Cp
!   18-Jul-2005 R. Brozkova   VDAUX => "X" term cleaning.
!   03-Dec-2007 K. Yessad     ND4SYS=2
! End Modifications
! -----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LNHDYN
USE YOMDIM   , ONLY : NFLEVG   ,NFTHER   ,NPROMA   ,LUVDER   , &
 &                    LVOR     ,NSPEC2
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS   ,LNHX     ,LNHXDER
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMPONG  , ONLY : REPONGF  ,REPONGH  ,RT_SPNG  ,RU_SPNG  ,RV_SPNG
USE YOMCVER  , ONLY : LVERTFE  ,LVFE_GW
USE YOM_YGFL , ONLY : YQ       ,YL       ,YI       ,YO3      ,YA

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0  (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M (NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIVT0 (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVORT0 (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0M  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQT0M  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3T0  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3T0L (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3T0M (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLT0M  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PIT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PIT0L  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PIT0M  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PST0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAT0   (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPD0  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPD0L (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPD0M (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVD0  (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVD0L (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVD0M (NPROMA, NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVNHX0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVNHX0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVNHX0M(NPROMA,NFLEVG) 


! -----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV, JROF
LOGICAL :: LLVFE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZGW (NPROMA, 0:NFLEVG)
REAL(KIND=JPRB) :: ZNHX(NPROMA,   NFLEVG)
REAL(KIND=JPRB) :: ZRM   (NPROMA, 1, 1)
REAL(KIND=JPRB) :: ZRMOUT(NPROMA, 3, 1)
REAL(KIND=JPRB) :: ZSPM(1, NSPEC2)

! -----------------------------------------------------------------------------

INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE

#include "gnhgw2svd.intfb.h"
#include "gnhsvd2gw.intfb.h"
#include "gnhx.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSPNG',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

LLVFE=LVERTFE.AND.LVFE_GW

! -----------------------------------------------------------------------------

! -----
! transform vd ---> gw (g times vertical velocity w)
! -----

IF ( LNHDYN ) THEN

  ! compute X-term (needed for d_4)
  IF ( NVDVAR == 4 ) THEN

    IF (ND4SYS == 1) THEN
      CALL GNHX( &
       & NPROMA   ,KSTART   ,KEND     ,POROGL   ,POROGM   , &
       & PSPT0    ,PSPT0L   , &
       & PSPT0M   ,PTT0     ,PTT0L    ,PTT0M    ,PQT0     , &
       & PQT0L    ,PQT0M    ,PLT0     ,PLT0L    ,PLT0M    , &
       & PIT0     ,PIT0L    ,PIT0M    ,PRT0     ,PST0     , &
       & PGT0     ,PUT0     ,PVT0     , &
       & PSPD0    ,PSPD0L   ,PSPD0M   , &
       & ZNHX                                               &
       & )  
    ELSEIF (ND4SYS == 2) THEN
      ZNHX(KSTART:KEND,1:NFLEVG)=PGMVNHX0(KSTART:KEND,1:NFLEVG)
    ENDIF

  ELSE

    ! X-term will not be used, but initialize it with zeros
    ZNHX(:, :) = 0.0_JPRB

  ENDIF

  ! transform vd ---> gw (g times verical velocity w)
  CALL GNHSVD2GW( &
   & KSTART   ,KEND     ,&
   & NVDVAR   ,&
   & PSPT0    ,PTT0           ,PSPD0    , &
   & POROGL   ,POROGM   ,PUT0(:, NFLEVG),PVT0(:, NFLEVG),ZNHX     , &
   & PSVD0    ,ZGW                                                  &
   & )  

ENDIF

! -----------------------------------------------------------------------------

! -----
! perform sponge calculation for GMV variables
! -----

! top level for vertical velocity
IF ( LNHDYN.AND.(.NOT.LLVFE) ) THEN

  DO JROF = KSTART, KEND
    ZGW(JROF, 0) = REPONGH(0)*ZGW(JROF, 0)
  ENDDO

ENDIF

! loop through levels
DO JLEV = 1, NFLEVG

  ! U and V wind
  DO JROF = KSTART, KEND
    PUT0(JROF, JLEV) = &
     & REPONGF(JLEV)*(PUT0(JROF, JLEV) - RU_SPNG(JLEV)) + RU_SPNG(JLEV)  
    PVT0(JROF, JLEV) = &
     & REPONGF(JLEV)*(PVT0(JROF, JLEV) - RV_SPNG(JLEV)) + RV_SPNG(JLEV)  
  ENDDO

  ! divergence
  DO JROF = KSTART, KEND
    PDIVT0(JROF, JLEV) = REPONGF(JLEV)*PDIVT0(JROF, JLEV)
  ENDDO

  ! vorticity
  IF ( LVOR ) THEN

    DO JROF = KSTART, KEND
      PVORT0(JROF, JLEV) = REPONGF(JLEV)*PVORT0(JROF, JLEV)
    ENDDO

  ENDIF

  ! zonal derivatives of U, V
  IF ( LUVDER ) THEN

    DO JROF = KSTART, KEND
      PUT0L(JROF, JLEV) = REPONGF(JLEV)*PUT0L(JROF, JLEV)
      PVT0L(JROF, JLEV) = REPONGF(JLEV)*PVT0L(JROF, JLEV)
    ENDDO

  ENDIF

  ! temperature
  IF ( NFTHER >= 1 ) THEN

    DO JROF = KSTART, KEND
      PTT0 (JROF, JLEV) = &
       & REPONGF(JLEV)*(PTT0(JROF, JLEV) - RT_SPNG(JLEV)) + RT_SPNG(JLEV)  
      PTT0L(JROF, JLEV) = REPONGF(JLEV)*PTT0L(JROF, JLEV)
      PTT0M(JROF, JLEV) = REPONGF(JLEV)*PTT0M(JROF, JLEV)
    ENDDO

  ENDIF

  ! NH variables
  IF ( LNHDYN ) THEN

    ! NH pressure departure variable
    DO JROF = KSTART, KEND
      PSPD0 (JROF, JLEV) = REPONGF(JLEV)*PSPD0 (JROF, JLEV)
      PSPD0L(JROF, JLEV) = REPONGF(JLEV)*PSPD0L(JROF, JLEV)
      PSPD0M(JROF, JLEV) = REPONGF(JLEV)*PSPD0M(JROF, JLEV)
    ENDDO

    ! gw (g times vertical velocity w)
    IF (LLVFE) THEN
      DO JROF = KSTART, KEND
        ZGW(JROF, JLEV) = REPONGF(JLEV)*ZGW(JROF, JLEV)
      ENDDO
    ELSE
      DO JROF = KSTART, KEND
        ZGW(JROF, JLEV) = REPONGH(JLEV)*ZGW(JROF, JLEV)
      ENDDO
    ENDIF

  ENDIF

ENDDO

! -----------------------------------------------------------------------------

! -----
! perform sponge calculation for GFL variables
! -----

! !!! Remark: this part of the code has to be updated later to use
!     PGFLT0, PGFLT0L, PGFLT0M in one block (no detail field by
!     field) to become valid for any number of GFL variables.
!     Currently the sponge is applied only to q,ql,qi,qa,O3.
!     The new structure will be:
!      for each GFL field present in the model and each layer:
!      - multiply PGFLT0 by REPONGF.
!      - if the horizontal derivatives are present,
!        multiply PGFLT0L and PGFLT0M by REPONGF.

! loop through levels
DO JLEV = 1, NFLEVG

  ! specific humidity
  IF ( YQ%LSP.OR.YQ%LGP ) THEN

    DO JROF = KSTART, KEND
      PQT0(JROF, JLEV) = REPONGF(JLEV)*PQT0(JROF, JLEV)
    ENDDO

    IF(YQ%LCDERS) THEN

      DO JROF = KSTART, KEND
        PQT0L(JROF, JLEV) = REPONGF(JLEV)*PQT0L(JROF, JLEV)
        PQT0M(JROF, JLEV) = REPONGF(JLEV)*PQT0M(JROF, JLEV)
      ENDDO

    ENDIF

  ENDIF

  ! liquid water
  IF ( YL%LSP.OR.YL%LGP ) THEN

    DO JROF = KSTART, KEND
      PLT0(JROF, JLEV) = REPONGF(JLEV)*PLT0(JROF, JLEV)
    ENDDO

    IF ( YL%LCDERS ) THEN

      DO JROF = KSTART, KEND
        PLT0L(JROF, JLEV) = REPONGF(JLEV)*PLT0L(JROF, JLEV)
        PLT0M(JROF, JLEV) = REPONGF(JLEV)*PLT0M(JROF, JLEV)
      ENDDO

    ENDIF
  ENDIF
 
  ! ice
  IF ( YI%LSP.OR.YI%LGP ) THEN

    DO JROF = KSTART, KEND
      PIT0(JROF, JLEV) = REPONGF(JLEV)*PIT0(JROF, JLEV)
    ENDDO

    IF ( YI%LCDERS ) THEN

      DO JROF = KSTART, KEND
        PIT0L(JROF, JLEV) = REPONGF(JLEV)*PIT0L(JROF, JLEV)
        PIT0M(JROF, JLEV) = REPONGF(JLEV)*PIT0M(JROF, JLEV)
      ENDDO

    ENDIF

  ENDIF

  ! ozone
  IF ( YO3%LSP.OR.YO3%LGP ) THEN

    DO JROF = KSTART, KEND
      PO3T0 (JROF, JLEV) = REPONGF(JLEV)*PO3T0 (JROF, JLEV)
      PO3T0L(JROF, JLEV) = REPONGF(JLEV)*PO3T0L(JROF, JLEV)
      PO3T0M(JROF, JLEV) = REPONGF(JLEV)*PO3T0M(JROF, JLEV)
    ENDDO

  ENDIF

  ! cloud fraction
  IF ( YA%LSP.OR.YA%LGP ) THEN

    DO JROF = KSTART, KEND
      PAT0(JROF, JLEV) = REPONGF(JLEV)*PAT0(JROF, JLEV)
    ENDDO

  ENDIF

ENDDO

! -----------------------------------------------------------------------------

! -----
! transform gw ---> vd, compute derivatives of vd
! -----

IF ( LNHDYN ) THEN

  ! compute X-term (needed for d_4)
  IF ( NVDVAR == 4 .AND. ND4SYS == 1 ) THEN

    CALL GNHX( &
     & NPROMA   ,KSTART   ,KEND     ,POROGL   ,POROGM   , &
     & PSPT0    ,PSPT0L   , &
     & PSPT0M   ,PTT0     ,PTT0L    ,PTT0M    ,PQT0     , &
     & PQT0L    ,PQT0M    ,PLT0     ,PLT0L    ,PLT0M    , &
     & PIT0     ,PIT0L    ,PIT0M    ,PRT0     ,PST0     , &
     & PGT0     ,PUT0     ,PVT0     , &
     & PSPD0    ,PSPD0L   ,PSPD0M   , &
     & ZNHX                                               &
     & )  

  ENDIF

  ! transform gw ---> vd
  CALL GNHGW2SVD( &
   & KSTART   ,KEND     ,NVDVAR   ,&
   & PSPT0    ,PTT0     ,PSPD0    ,&
   & ZNHX     ,ZGW      ,PSVD0     &
   & )  

  ! compute grad(vd) - dirty part using spectral transforms
  DO JLEV = 1, NFLEVG

    ZRM(1:NPROMA, 1, 1) = PSVD0(1:NPROMA, JLEV)

    CALL EDIR_TRANS(PGP = ZRM   , PSPSCALAR = ZSPM, KPROMA = NPROMA)
    CALL EINV_TRANS(PGP = ZRMOUT, PSPSCALAR = ZSPM, KPROMA = NPROMA, &
     & LDSCDERS = .TRUE.)  

    PSVD0L(1:NPROMA, JLEV) = ZRMOUT(1:NPROMA, 3, 1)
    PSVD0M(1:NPROMA, JLEV) = ZRMOUT(1:NPROMA, 2, 1)

    ! this is for consistency between vd and grad(vd)
    PSVD0 (1:NPROMA, JLEV) = ZRMOUT(1:NPROMA, 1, 1)

  ENDDO

  ! compute grad(X) (continuation of dirty staff) 
  IF(LNHX .AND. ND4SYS == 1)THEN

    DO JLEV = 1, NFLEVG

      PGMVNHX0(1:NPROMA,JLEV)=ZNHX(1:NPROMA,JLEV)

      ZRM(1:NPROMA,1,1)=PGMVNHX0(1:NPROMA,JLEV)

      CALL EDIR_TRANS(PGP = ZRM   , PSPSCALAR = ZSPM, KPROMA = NPROMA)
      CALL EINV_TRANS(PGP = ZRMOUT, PSPSCALAR = ZSPM, KPROMA = NPROMA, &
       & LDSCDERS = LNHXDER)  

      IF (LNHXDER) THEN
        PGMVNHX0L(1:NPROMA,JLEV)=ZRMOUT(1:NPROMA,3,1)
        PGMVNHX0M(1:NPROMA,JLEV)=ZRMOUT(1:NPROMA,2,1)
      ENDIF

      ! this is for consistency between vd and grad(vd)
!     PGMVNHX0 (1:NPROMA,JLEV)=ZRMOUT(1:NPROMA,1,1)

    ENDDO

  ENDIF

ENDIF

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPSPNG',1,ZHOOK_HANDLE)

END SUBROUTINE GPSPNG

