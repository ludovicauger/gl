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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDPHY  , ONLY : NCSS     ,NTILES
USE YOESOIL  , ONLY : RDAW
USE YOMCST   , ONLY : RETV

USE YOEVEG   , ONLY : NVTYPES  ,RCVA     ,RCVB     ,RCVC     ,&
 & RCVBC    ,&
 & RVLT     ,RVXPKLT  ,RVXMKLT  ,RVKC     ,RVABC    ,&
 & RVRAD    ,RVINTER  ,RVZ0SN   ,RCEPSW   ,REPSR    ,&
 & REPEVAP  ,RVROOTSA ,RVLAMSK  ,RVTRSR   ,RVRSMIN  ,&
 & RVHSTR   ,RVLAI    ,RVCOV    ,RLHAERO  ,RVLAMSKS ,&
 & RLHAEROS  

IMPLICIT NONE

REAL(KIND=JPRB) :: Z_RCVKLT, ZCONV, ZLARGE, ZSNOW, ZVK
INTEGER(KIND=JPIB) :: ITILES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "srfrootfr.intfb.h"

!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------

IF (LHOOK) CALL DR_HOOK('SUVEG',0,ZHOOK_HANDLE)
ITILES = MAX(NTILES,8)
ALLOCATE (RVLAMSK(ITILES))
ALLOCATE (RVLAMSKS(ITILES))
ALLOCATE (RVTRSR(ITILES))

NVTYPES=20

! 0 value acts as default for vegetation type, simplifying code ...
ALLOCATE (RVRSMIN(0:NVTYPES))
ALLOCATE (RVHSTR(0:NVTYPES))
ALLOCATE (RVLAI(0:NVTYPES))
ALLOCATE (RVCOV(0:NVTYPES))
ALLOCATE (RVROOTSA(NCSS,0:NVTYPES))

CALL SRFROOTFR(NCSS,NVTYPES,RDAW,RVROOTSA(:,1:NVTYPES))
RVROOTSA(1:NCSS,0)=RVROOTSA(1:NCSS,8)

RVRAD  =0.5_JPRB
RVINTER=0.5_JPRB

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
REPEVAP=1.E-10_JPRB

!     ------------------------------------------------------------------

!*         3.1    SKIN LAYER CONDUCTIVITY FOR EACH TILE
!                 -------------------------------------

ZLARGE=1.E10_JPRB
ZSNOW=7._JPRB

RLHAERO=15._JPRB                       !  Unstable Aerodyn. lambda between high canopy and surface
RLHAEROS=10._JPRB                      !  Stable Aerodyn. lambda between high canopy and surface

!                   Unstable skin layer conductivity
RVLAMSK(1)=ZLARGE                     !  Water
RVLAMSK(2)=58._JPRB                   !  Sea ice
RVLAMSK(3)=10._JPRB                   !  Wet skin
RVLAMSK(4)=10._JPRB                   !  Low veg. (Aerodyn.+Rad.+Soil)
RVLAMSK(5)=ZSNOW                      !  Snow
RVLAMSK(6)=RLHAERO+5._JPRB            !  High veg. (Aerodyn.+Rad.)
RVLAMSK(7)=RLHAERO+5._JPRB            !  Snow under veg (Aerodyn.+Rad.)
RVLAMSK(8)=15._JPRB                   !  Bare soil

!                   Stable skin layer conductivity
RVLAMSKS(1)=ZLARGE                     !  Water
RVLAMSKS(2)=58._JPRB                   !  Sea ice
RVLAMSKS(3)=10._JPRB                   !  Wet skin
RVLAMSKS(4)=10._JPRB                   !  Low veg. (Aerodyn.+Rad.+Soil)
RVLAMSKS(5)=ZSNOW                      !  Snow
RVLAMSKS(6)=RLHAEROS+5._JPRB           !  High veg. (Aerodyn.+Rad.)
RVLAMSKS(7)=RLHAEROS+5._JPRB           !  Snow under veg (Aerodyn.+Rad.+Snow
RVLAMSKS(8)=15._JPRB                   !  Bare soil

!*         3.2    TRANSMISSION OF NET SOLAR RAD. THROUGH VEGETATION
!                 -------------------------------------------------

RVTRSR(1)=0.00_JPRB     ! Ocean (SSR transmission does not apply)
RVTRSR(2)=0.00_JPRB     ! Ice   (SSR transmission does not apply)
RVTRSR(3)=0.05_JPRB     ! Wet skin (this is a compromise)
RVTRSR(4)=0.05_JPRB     ! Low vegetation
RVTRSR(5)=0.00_JPRB     ! Snow on vegetation (SSR transmission does not apply)
RVTRSR(6)=0.03_JPRB     ! High veg.
RVTRSR(7)=0.03_JPRB     ! Snow under veg.
RVTRSR(8)=0.00_JPRB     ! Bare soil (SSR transmission does not apply)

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
RVLAI(1)=3._JPRB     ! Crops, Mixed Farming
RVLAI(2)=2._JPRB     ! Short Grass
RVLAI(3)=5._JPRB     ! Evergreen Needleleaf Trees
RVLAI(4)=5._JPRB     ! Deciduous Needleleaf Trees
RVLAI(5)=5._JPRB     ! Deciduous Broadleaf Trees
RVLAI(6)=6._JPRB     ! Evergreen Broadleaf Trees
RVLAI(7)=2._JPRB     ! Tall Grass
RVLAI(8)=0.5_JPRB      ! Desert
RVLAI(9)=1.0_JPRB       ! Tundra
RVLAI(10)=3._JPRB    ! Irrigated Crops
RVLAI(11)=0.5_JPRB     ! Semidesert
RVLAI(12)=0.0_JPRB     ! Ice Caps and Glaciers
RVLAI(13)=4._JPRB    ! Bogs and Marshes
RVLAI(14)=0.0_JPRB     ! Inland Water
RVLAI(15)=0.0_JPRB     ! Ocean
RVLAI(16)=3._JPRB    ! Evergreen Shrubs
RVLAI(17)=1.5_JPRB   ! Deciduous Shrubs
RVLAI(18)=5._JPRB    ! Mixed Forest/woodland
RVLAI(19)=2.5_JPRB   ! Interrupted Forest
RVLAI(20)=4._JPRB    ! Water and Land Mixtures
RVLAI(0)=RVLAI(8)

!*         4.4    VEGETATION COVER
!                 ----------------
RVCOV(1)=0.9_JPRB     ! Crops, Mixed Farming
RVCOV(2)=0.85_JPRB    ! Short Grass
RVCOV(3)=0.9_JPRB     ! Evergreen Needleleaf Trees
RVCOV(4)=0.9_JPRB     ! Deciduous Needleleaf Trees
RVCOV(5)=0.9_JPRB     ! Deciduous Broadleaf Trees
RVCOV(6)=0.99_JPRB    ! Evergreen Broadleaf Trees
RVCOV(7)=0.7_JPRB     ! Tall Grass
RVCOV(8)=0.0_JPRB       ! Desert
RVCOV(9)=0.5_JPRB       ! Tundra
RVCOV(10)=0.9_JPRB    ! Irrigated Crops
RVCOV(11)=0.1_JPRB    ! Semidesert
RVCOV(12)=0.0_JPRB      ! Ice Caps and Glaciers
RVCOV(13)=0.6_JPRB    ! Bogs and Marshes
RVCOV(14)=0.0_JPRB      ! Inland Water
RVCOV(15)=0.0_JPRB      ! Ocean
RVCOV(16)=0.5_JPRB      ! Evergreen Shrubs
RVCOV(17)=0.5_JPRB      ! Deciduous Shrubs
RVCOV(18)=0.9_JPRB    ! Mixed Forest/woodland
RVCOV(19)=0.9_JPRB    ! Interrupted Forest
RVCOV(20)=0.6_JPRB    ! Water and Land Mixtures
RVCOV(0)=RVCOV(8)

IF (LHOOK) CALL DR_HOOK('SUVEG',1,ZHOOK_HANDLE)
END SUBROUTINE SUVEG
