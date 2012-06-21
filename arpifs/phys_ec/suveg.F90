SUBROUTINE SUVEG

!     ------------------------------------------------------------------

!**   *SUVEG* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEVEG*

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEVEG*

!     INTERFACE.
!     ----------

!          CALL *SUVEG* FROM *SUPHEC*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     NONE.

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE  ECMWF      91/07/14
!     A. BELJAARS      ECMWF      99/01/05    SURFACE TILES
!     M. HAMRUD        ECMWF      10/11/00    FIX FOR POT. OVERWRITE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Viterbo     24-May-2004 surf library
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDPHY  , ONLY : NCSS     ,NTILES
USE YOMCST   , ONLY : RETV

USE YOEVEG   , ONLY : NVTYPES  ,RCVA     ,RCVB     ,RCVC     ,&
 & RCVBC    ,&
 & RVLT     ,RVXPKLT  ,RVXMKLT  ,RVKC     ,RVABC    ,&
 & RVRAD    ,RVZ0SN   ,RCEPSW   ,REPSR    ,&
 & RVROOTSA ,RVLAMSK  ,RVTRSR   ,RVRSMIN  ,&
 & RVHSTR   ,RVLAI    ,RVCOV    ,RLHAERO  ,RVLAMSKS ,&
 & RLHAEROS  

IMPLICIT NONE

INTERFACE
#include "surf_inq.h"
END INTERFACE

REAL(KIND=JPRB) :: Z_RCVKLT, ZCONV, ZLARGE, ZSNOW, ZVK
INTEGER(KIND=JPIM) :: ITILES
INTEGER(KIND=JPIM) :: IVTYPES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------

IF (LHOOK) CALL DR_HOOK('SUVEG',0,ZHOOK_HANDLE)

ITILES = MAX(NTILES,8)
IF(.NOT.ALLOCATED(RVLAMSK)) ALLOCATE (RVLAMSK(ITILES))
IF(.NOT.ALLOCATED(RVLAMSKS)) ALLOCATE (RVLAMSKS(ITILES))
IF(.NOT.ALLOCATED(RVTRSR)) ALLOCATE (RVTRSR(ITILES))

CALL SURF_INQ(KNVTYPES=NVTYPES)

! 0 value acts as default for vegetation type, simplifying code ...
IVTYPES = MAX(NVTYPES,20)
ALLOCATE (RVRSMIN(0:IVTYPES))
ALLOCATE (RVHSTR(0:IVTYPES))
IF(.NOT.ALLOCATED(RVLAI)) ALLOCATE (RVLAI(0:NVTYPES))
IF(.NOT.ALLOCATED(RVCOV)) ALLOCATE (RVCOV(0:NVTYPES))
IF(.NOT.ALLOCATED(RVROOTSA)) ALLOCATE (RVROOTSA(NCSS,0:NVTYPES))

CALL SURF_INQ(PRVCOV=RVCOV,PRVLAI=RVLAI,PRVROOTSA=RVROOTSA,&
 & PRVLAMSK=RVLAMSK,PRVLAMSKS=RVLAMSKS,PRVTRSR=RVTRSR)

RVRAD  =0.5_JPRB

RCVA    =5000._JPRB
RCVB    =10._JPRB
RCVC    =240._JPRB
ZVK    =0.9_JPRB
RVLT   =4._JPRB

RCVBC   =RCVB*RCVC
Z_RCVKLT  =ZVK*RVLT
RVXPKLT=EXP(Z_RCVKLT)
RVXMKLT=EXP(-Z_RCVKLT)
RVKC   =ZVK*RCVC
RVABC  =(RCVA+RCVBC)/RCVC

RVZ0SN = 1._JPRB
!     ------------------------------------------------------------------

!*         2.     SET OTHER CONSTANTS
!                 -------------------

RCEPSW  =1.E-3_JPRB
REPSR  =1.E-10_JPRB

!     ------------------------------------------------------------------

!*         3.1    SKIN LAYER CONDUCTIVITY FOR EACH TILE
!                 -------------------------------------

ZLARGE=1.E10_JPRB
ZSNOW=7._JPRB

RLHAERO=15._JPRB                       !  Unstable Aerodyn. lambda between high canopy and surface
RLHAEROS=10._JPRB                      !  Stable Aerodyn. lambda between high canopy and surface

!                   Unstable skin layer conductivity

!                   Stable skin layer conductivity

!*         3.2    TRANSMISSION OF NET SOLAR RAD. THROUGH VEGETATION
!                 -------------------------------------------------

!*         4.1    MINIMUM STOMATAL RESITANCE FOR EACH VEGETATION TYPE (S/M)
!                 ---------------------------------------------------------

!                 The additinal correction coefficient (1.30 etc.) accounts
!                 for the decreased radiation stress function at full 
!                 light saturation. 

RVRSMIN(1)=180._JPRB    ! Crops, Mixed Farming
RVRSMIN(2)=110._JPRB    ! Short Grass
RVRSMIN(3)=500._JPRB    ! Evergreen Needleleaf Trees
RVRSMIN(4)=500._JPRB    ! Deciduous Needleleaf Trees
RVRSMIN(5)=175._JPRB    ! Deciduous Broadleaf Trees
RVRSMIN(6)=240._JPRB    ! Evergreen Broadleaf Trees
RVRSMIN(7)=100._JPRB    ! Tall Grass
RVRSMIN(8)=250._JPRB    ! Desert
RVRSMIN(9)=80._JPRB     ! Tundra
RVRSMIN(10)=180._JPRB   ! Irrigated Crops
RVRSMIN(11)=150._JPRB   ! Semidesert
RVRSMIN(12)=0.0_JPRB      ! Ice Caps and Glaciers
RVRSMIN(13)=240._JPRB   ! Bogs and Marshes
RVRSMIN(14)=0.0_JPRB      ! Inland Water
RVRSMIN(15)=0.0_JPRB      ! Ocean
RVRSMIN(16)=225._JPRB   ! Evergreen Shrubs
RVRSMIN(17)=225._JPRB   ! Deciduous Shrubs
RVRSMIN(18)=250._JPRB   ! Mixed Forest/woodland
RVRSMIN(19)=175._JPRB   ! Interrupted Forest
RVRSMIN(20)=150._JPRB   ! Water and Land Mixtures
RVRSMIN(0)=RVRSMIN(8)

!*         4.2    PARAMETER IN HUMIDITY STRESS FUNCTION (M/S MBAR,
!                 converted to M/S kgkg-1)
!                 ------------------------------------------------
ZCONV=1013.25_JPRB*(RETV+1)
RVHSTR(1)=0.0_JPRB     ! Crops, Mixed Farming
RVHSTR(2)=0.0_JPRB     ! Short Grass
RVHSTR(3)=0.03_JPRB  ! Evergreen Needleleaf Trees
RVHSTR(4)=0.03_JPRB  ! Deciduous Needleleaf Trees
RVHSTR(5)=0.03_JPRB  ! Deciduous Broadleaf Trees
RVHSTR(6)=0.03_JPRB  ! Evergreen Broadleaf Trees
RVHSTR(7)=0.0_JPRB     ! Tall Grass
RVHSTR(8)=0.0_JPRB     ! Desert
RVHSTR(9)=0.0_JPRB     ! Tundra
RVHSTR(10)=0.0_JPRB    ! Irrigated Crops
RVHSTR(11)=0.0_JPRB    ! Semidesert
RVHSTR(12)=0.0_JPRB    ! Ice Caps and Glaciers
RVHSTR(13)=0.0_JPRB    ! Bogs and Marshes
RVHSTR(14)=0.0_JPRB    ! Inland Water
RVHSTR(15)=0.0_JPRB    ! Ocean
RVHSTR(16)=0.0_JPRB    ! Evergreen Shrubs
RVHSTR(17)=0.0_JPRB    ! Deciduous Shrubs
RVHSTR(18)=0.03_JPRB ! Mixed Forest/woodland
RVHSTR(19)=0.03_JPRB ! Interrupted Forest
RVHSTR(20)=0.0_JPRB    ! Water and Land Mixtures
RVHSTR(0)=RVHSTR(8)
RVHSTR(:)=ZCONV*RVHSTR(:)

!*         4.3    LEAF AREA INDEX
!                 ---------------

!*         4.4    VEGETATION COVER
!                 ----------------

IF (LHOOK) CALL DR_HOOK('SUVEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUVEG
