MODULE SUSVEG_MOD
CONTAINS
SUBROUTINE SUSVEG

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOS_DIM   , ONLY : NCSS, NTILES
USE YOS_CST   , ONLY : RETV
USE YOS_SOIL  , ONLY : RDAW
USE YOS_VEG   , ONLY : NVTYPES, RVCOV, RVLAI, RVROOTSA, RVLAMSK &
 & , RVLAMSKS, RVTRSR, REPEVAP, RVINTER, RCEPSW, RVRSMIN, RVHSTR &
 & , RLHAERO, RLHAEROS, RCVC, RVLT, RVRAD, REPSR

USE SRFROOTFR_MOD

#ifdef DOC
!**   *SUSVEG* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOSVEG*

!     PURPOSE
!     -------
!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOSVEG*

!     INTERFACE.
!     ----------
!     CALLLED FRPM *SUSURF*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE  ECMWF      91/07/14
!     A. BELJAARS      ECMWF      99/01/05    SURFACE TILES
!     M. HAMRUD        ECMWF      10/11/00    FIX FOR POT. OVERWRITE
!     M.Hamrud                    01/10/2003  CY28 Cleaning
!     P.Viterbo                   24/10/2004  surf library
!     P. Viterbo       ECMWF      09/06/2005  move in surf vob
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ITILES, IVTYPES
REAL(KIND=JPRB)    :: ZLARGE, ZSNOW, ZCONV, JS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSVEG_MOD:SUSVEG',0,ZHOOK_HANDLE)

! Number of vegetation types
NVTYPES=20

ITILES = MAX(NTILES,8)

IVTYPES = MAX(NVTYPES,20)

! Other constants
REPEVAP=1.E-10_JPRB
RVINTER=0.5_JPRB

! Vegetation cover
 
! 0 value acts as default for vegetation type, simplifying code ...
IF(.NOT.ALLOCATED(RVCOV)) ALLOCATE(RVCOV(0:IVTYPES))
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

! Leaf area index

IF(.NOT.ALLOCATED(RVLAI)) ALLOCATE(RVLAI(0:IVTYPES))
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

! Skin layer conductivity

ZSNOW=7._JPRB
ZLARGE=1.E10_JPRB
RLHAERO=15._JPRB
RLHAEROS=10._JPRB

! Unstable skin layer conductivity

IF(.NOT.ALLOCATED(RVLAMSK)) ALLOCATE(RVLAMSK(ITILES))
RVLAMSK(1)=ZLARGE                     !  Water
RVLAMSK(2)=58._JPRB                   !  Sea ice
RVLAMSK(3)=10._JPRB                   !  Wet skin
RVLAMSK(4)=10._JPRB                   !  Low veg. (Aerodyn.+Rad.+Soil)
RVLAMSK(5)=ZSNOW                      !  Snow
RVLAMSK(6)=RLHAERO+5._JPRB            !  High veg. (Aerodyn.+Rad.)
RVLAMSK(7)=RLHAERO+5._JPRB            !  Snow under veg (Aerodyn.+Rad.)
RVLAMSK(8)=15._JPRB                   !  Bare soil

! Stable skin layer conductivity

IF(.NOT.ALLOCATED(RVLAMSKS)) ALLOCATE(RVLAMSKS(ITILES))
RVLAMSKS(1)=ZLARGE                     !  Water
RVLAMSKS(2)=58._JPRB                   !  Sea ice
RVLAMSKS(3)=10._JPRB                   !  Wet skin
RVLAMSKS(4)=10._JPRB                   !  Low veg. (Aerodyn.+Rad.+Soil)
RVLAMSKS(5)=ZSNOW                      !  Snow
RVLAMSKS(6)=RLHAEROS+5._JPRB           !  High veg. (Aerodyn.+Rad.)
RVLAMSKS(7)=RLHAEROS+5._JPRB           !  Snow under veg (Aerodyn.+Rad.+Snow
RVLAMSKS(8)=15._JPRB                   !  Bare soil

! Transmission of net solar rad. through vegetation

IF(.NOT.ALLOCATED(RVTRSR)) ALLOCATE(RVTRSR(ITILES))
RVTRSR(1)=0.00_JPRB     ! Ocean (SSR transmission does not apply)
RVTRSR(2)=0.00_JPRB     ! Ice   (SSR transmission does not apply)
RVTRSR(3)=0.05_JPRB     ! Wet skin (this is a compromise)
RVTRSR(4)=0.05_JPRB     ! Low vegetation
RVTRSR(5)=0.00_JPRB     ! Snow on vegetation (SSR transmission does not apply)
RVTRSR(6)=0.03_JPRB     ! High veg.
RVTRSR(7)=0.03_JPRB     ! Snow under veg.
RVTRSR(8)=0.00_JPRB     ! Bare soil (SSR transmission does not apply)

! Root fraction

IF(.NOT.ALLOCATED(RVROOTSA)) ALLOCATE(RVROOTSA(NCSS,0:NVTYPES))
CALL SRFROOTFR(NCSS,NVTYPES,RDAW,RVROOTSA(:,1:NVTYPES))
DO JS=1,NCSS
  RVROOTSA(JS,0)=RVROOTSA(JS,8)
ENDDO

! Set other constants

RCEPSW  =1.E-3_JPRB

! Minimum stomatal resitance for each vegetation type (s/m)

!                 The additinal correction coefficient (1.30 etc.) accounts
!                 for the decreased radiation stress function at full 
!                 light saturation.

IF(.NOT.ALLOCATED(RVRSMIN)) ALLOCATE (RVRSMIN(0:IVTYPES))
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

! Parameter in humidity stress function (m/s mbar, converted to M/S kgkg-1)
IF(.NOT.ALLOCATED(RVHSTR)) ALLOCATE (RVHSTR(0:IVTYPES))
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

! Simplified physics constants

RCVC=240._JPRB
RVLT=4._JPRB
RVRAD  =0.5_JPRB
REPSR  =1.E-10_JPRB

IF (LHOOK) CALL DR_HOOK('SUSVEG_MOD:SUSVEG',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE SUSVEG
END MODULE SUSVEG_MOD
