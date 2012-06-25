!     #####################
MODULE MODE_READ_GRIB
!     #####################
!-------------------------------------------------------------------
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
CONTAINS
!-------------------------------------------------------------------
!     ####################
      SUBROUTINE READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,PMASK)
!     ####################
!
USE MODD_GRID_GRIB, ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PMASK     ! Land mask
!
INTEGER                           :: IRET      ! return code
INTEGER                           :: ILEV      ! level
INTEGER                           :: ILTYPE    ! leveltype
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_LAND_MASK',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading land mask from ',HINMODEL
SELECT CASE (HINMODEL)
  CASE ('ECMWF ')
    CALL READ_GRIB(HGRIB,KLUOUT,172,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('ARPEGE','ALADIN','MOCAGE')
    CALL READ_GRIB(HGRIB,KLUOUT, 81,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('HIRLAM')
    ILTYPE=105
    ILEV  =0
    CALL READ_GRIB(HGRIB,KLUOUT,81,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV)
  CASE DEFAULT
    CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: LAND SEA MASK MISSING (READ_GRIB_LAND_MASK)')
END IF
!
ALLOCATE (PMASK(NNI))
WHERE (ZFIELD>0.5)
  PMASK = 1.
ELSEWHERE
  PMASK = 0.
END WHERE
DEALLOCATE (ZFIELD)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_LAND_MASK',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_LAND_MASK
!-------------------------------------------------------------------
!     ############################
      SUBROUTINE READ_GRIB_ZS_LAND(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     ############################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XG
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PFIELD    ! 
!
INTEGER                           :: IRET      ! return code
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL, DIMENSION(:), POINTER       :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
!* Read orography
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_ZS_LAND',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading orography from ',HINMODEL
SELECT CASE (HINMODEL)
  CASE ('ECMWF ')
    CALL READ_GRIB(HGRIB,KLUOUT,129,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('ARPEGE','MOCAGE')
    CALL READ_GRIB(HGRIB,KLUOUT,8,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('HIRLAM','ALADIN')
    CALL READ_GRIB(HGRIB,KLUOUT,6,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE DEFAULT
    CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT
!
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: OROGRAPHY MISSING (READ_GRIB_ZS_LAND)')
END IF
!
! Datas given in archives are multiplied by the gravity acceleration
ZFIELD = ZFIELD / XG
!
!* Read land mask
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
ALLOCATE (PFIELD(NNI))
PFIELD(:) = XUNDEF
WHERE (ZMASK(:)==1.) PFIELD = ZFIELD
!
DEALLOCATE (ZFIELD)
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_ZS_LAND',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_ZS_LAND
!-------------------------------------------------------------------
!     ############################
      SUBROUTINE READ_GRIB_ZS_SEA(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     ############################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_CSTS,       ONLY : XG
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PFIELD    ! 
!
INTEGER                           :: IRET      ! return code
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL, DIMENSION(:), POINTER       :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
!* Read orography
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_ZS_SEA',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading orography'
SELECT CASE (HINMODEL)
  CASE ('ECMWF ')
    CALL READ_GRIB(HGRIB,KLUOUT,129,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('ARPEGE','MOCAGE')
    CALL READ_GRIB(HGRIB,KLUOUT,8,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('ALADIN')
    CALL READ_GRIB(HGRIB,KLUOUT,6,IRET,KNI=NNI,PDOUT=ZFIELD)
END SELECT
!
! Datas given in archives are multiplied by the gravity acceleration
ZFIELD = ZFIELD / XG
!
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: OROGRAPHY MISSING (READ_GRIB_ZS_SEA)')
END IF
!
!
!* Read land mask
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
ALLOCATE (PFIELD(NNI))
PFIELD(:) = XUNDEF
WHERE (ZMASK(:)==0.) PFIELD = ZFIELD
!
DEALLOCATE (ZFIELD)
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_ZS_SEA',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_ZS_SEA
!
!-------------------------------------------------------------------
!     ###########################
      SUBROUTINE READ_GRIB_TS(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     ###########################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PFIELD    ! 
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: IRET      ! return code
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL, DIMENSION(:), POINTER       :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
!* Read surface temperature
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TS',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading surface temperature'
SELECT CASE (HINMODEL)
CASE ('ECMWF ')
   CALL READ_GRIB(HGRIB,KLUOUT,139,IRET,KNI=NNI,PDOUT=ZFIELD)
CASE ('ARPEGE','ALADIN','MOCAGE')
   ILTYPE=111
   ILEV1=0
   CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1)
!
   IF (IRET/=0) THEN
      ILTYPE=1
      CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE)
   END IF
!
   IF (IRET/=0) THEN
      ILTYPE=105
      ILEV1 =0
      CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1)
   END IF
CASE ('HIRLAM ')
   WRITE (KLUOUT,'(A)') ' | Reading surface temperature tile 4'
   ILTYPE=105
   ILEV1 =904
   CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1)
CASE DEFAULT
   CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT

IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SURFACE TEMPERATURE MISSING (READ_GRIB_TS)')
END IF
!
!* Read land mask
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
ALLOCATE (PFIELD(NNI))
PFIELD(:) = XUNDEF
WHERE (ZMASK(:)==1.) PFIELD = ZFIELD
!
DEALLOCATE (ZFIELD)
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TS',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_TS
!
!-------------------------------------------------------------------
!     ###########################
      SUBROUTINE READ_GRIB_SST(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     ###########################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PFIELD    ! 
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: IRET      ! return code
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL, DIMENSION(:), POINTER       :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
!* Read surface temperature
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SST',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading surface temperature'
SELECT CASE (HINMODEL)
CASE ('ECMWF ')
   CALL READ_GRIB(HGRIB,KLUOUT,139,IRET,KNI=NNI,PDOUT=ZFIELD)
CASE ('ARPEGE','ALADIN','MOCAGE')
   ILTYPE=111
   ILEV1=0
   CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1)
!
   IF (IRET/=0) THEN
      ILTYPE=1
      CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE)
   END IF
!
   IF (IRET/=0) THEN
      ILTYPE=105
      ILEV1=0
      CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1)
   END IF
CASE DEFAULT
   CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT

IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SEA SURFACE TEMPERATURE MISSING (READ_GRIB_SST)')
END IF
!
!* Read land mask
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
!* Field defined on the correct mask
!
ALLOCATE (PFIELD(NNI))
PFIELD(:) = XUNDEF
WHERE (ZMASK(:)==0.) PFIELD = ZFIELD
!
DEALLOCATE (ZFIELD)
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SST',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_SST
!
!-------------------------------------------------------------------
!     ###########################
      SUBROUTINE READ_GRIB_T2(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     ###########################
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
CHARACTER(LEN=*),   INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,            INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),   INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:), POINTER       :: PFIELD    ! 
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: IRET      ! return code
REAL, DIMENSION(:), POINTER       :: ZFIELD    ! field read
REAL, DIMENSION(:), POINTER       :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------
!
!* Read surface temperature
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_T2',0,ZHOOK_HANDLE)
WRITE (KLUOUT,'(A)') ' | Reading deep soil temperature'
SELECT CASE (HINMODEL)
  CASE ('ECMWF ')
     CALL READ_GRIB(HGRIB,KLUOUT,170,IRET,KNI=NNI,PDOUT=ZFIELD)
  CASE ('ARPEGE','ALADIN','MOCAGE')
     ILTYPE=111
     CALL READ_GRIB(HGRIB,KLUOUT,11,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE)
  CASE DEFAULT
   CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT

IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: DEEP SOIL TEMPERATURE MISSING (READ_GRIB_T2)')
END IF
!
!* Read land mask
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
!* Field defined on the correct mask
!
ALLOCATE (PFIELD(NNI))
PFIELD(:) = XUNDEF
WHERE (ZMASK(:)==1.) PFIELD = ZFIELD
!
DEALLOCATE (ZFIELD)
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_T2',1,ZHOOK_HANDLE)
!
END SUBROUTINE READ_GRIB_T2
!
!
!     #######################
      SUBROUTINE READ_GRIB_WG_HIRLAM(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
! This tasks is divided in the following steps :
!  - computing the MesoNH constants
!  - reading the grib datas according to the type of file (ECMWF/Arpege/Aladin)
!  - converting from specific humidity to relative humidity
!  - interpolation with land mask
!  - converting back from relative humidity to specific humidity with MesoNH constants
! Five different models are supported :
!  - ECMWF with 2 layers (untested)
!  - ECMWF with 3 layers (archive before 1991 - Blondin model)
!  - ECMWF with 4 layers (archive after 1991 - Viterbo model)
!  - Arpege/Aladin before ISBA (I don't know the name of this model)
!  - Arpege/Aladin with ISBA model
! The available model is detect according to the fields which are presents :
!  - ECMWF archive : loads as many layers as possible
!  - Arpege/Aladin archive : ISBA model needs Clay and Sans fraction fields, if they
!    are present, they are used and the model is declared to be ISBA.
! To detect the height of the layers, two methods are used :
!  - if level type is not 112, a default value is assumed and a warning message is
!    displayed
!  - if level type is ID 112, then the position of the top and bottom surface may be
!    given. If they are present, they are used, if not the default value is taken and
!    a warning message is issued.
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
INTEGER, DIMENSION (1024)         :: ISEC2     ! Grib section 2 : grid definition
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG1      ! first water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG2      ! second water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG3      ! third water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG4      ! fourth water reservoir
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZWG       ! profile of soil water contents
INTEGER                           :: INLAYERDEEP! number of deep moisture layers
REAL                              :: ZD1,ZD2    ! Height of each layer
REAL                              :: ZD3,ZD4    !  |
REAL                              :: ZWWILT     ! ECMWF wilting point
REAL                              :: ZWFC       ! ECMWF field capacity
REAL                              :: ZWSAT      ! ECMWF saturation
INTEGER                           :: JL         ! loop counter on layers
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_HIRLAM',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading soil moisture'
WRITE  (KLUOUT,'(A)') ' | WARNING READING LOW VEGETATION TILE (NR 4) ONLY'
!
! 1.  Search and read level 1 (and its depth)
!     -----------------------
!
ILEV1  = 904
ILEV2  = -1
IPAR   = 086
ILTYPE = 105
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 1 MISSING (READ_GRIB_WG_HIRLAM)')
END IF

  WRITE (KLUOUT,'(A)') ' | Level 1 height set to 0.01 m '
  ZD1 = 0.01
!
ALLOCATE (ZWG1(NNI))
ZWG1(:) = ZFIELD(:) / ZD1      ! convert units to m3/m3 
DEALLOCATE (ZFIELD)    
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 2 (and its depth) This level is optionnal
!     -----------------------
!
ILEV1  = 954
ILEV2  = -1
IPAR   = 086
ILTYPE = 105
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)

IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 2 MISSING (READ_GRIB_WG_HIRLAM)')
END IF

ALLOCATE (ZWG2(NNI))
ZWG2(:) = ZFIELD(:)            ! already units m3/m3 
DEALLOCATE (ZFIELD)
INLAYERDEEP = 2
ZD2 = 0.42
!
WRITE  (KLUOUT,'(A)') 'WARNING MODE_READ_GRIB: ZWG3 AND ZWG4 SET TO 0.'
ALLOCATE (ZWG3(NNI))
ALLOCATE (ZWG4(NNI))
ZD3 = 0.
ZD4 = 0.
ZWG3(:) = 0.
ZWG4(:) = 0.
!
!--------------------------------------------------------------------------------
!
! 5.  Display the number of layer found
!     -----------------------
!
IF (INLAYERDEEP == 4) THEN
  WRITE (KLUOUT,'(A,4F5.2)') ' | 4 deep layers, heights are : ',ZD1,ZD2,ZD3,ZD4
ELSE IF (INLAYERDEEP == 3) THEN
  WRITE (KLUOUT,'(A,3F5.2)') ' | 3 deep layers, heights are : ',ZD1,ZD2,ZD3
ELSE IF (INLAYERDEEP == 2) THEN
  WRITE (KLUOUT,'(A,2F5.2)') ' | 2 deep layers, heights are : ',ZD1,ZD2
ENDIF
!
!--------------------------------------------------------------------------------
!
! 6.  Set water content profile and layer thicknesses
!     -----------------------------------------------
!
ALLOCATE(ZWG(NNI,INLAYERDEEP))
IF (INLAYERDEEP>=4) ZWG(:,4) = ZWG4(:)
IF (INLAYERDEEP>=3) ZWG(:,3) = ZWG3(:)
IF (INLAYERDEEP>=2) ZWG(:,2) = ZWG2(:)
IF (INLAYERDEEP>=1) ZWG(:,1) = ZWG1(:)

DEALLOCATE(ZWG2)
DEALLOCATE(ZWG1)
!
ALLOCATE(PD(NNI,INLAYERDEEP))
IF (INLAYERDEEP>=4) PD(:,4) = ZD1 + ZD2 + ZD3 + ZD4
IF (INLAYERDEEP>=3) PD(:,3) = ZD1 + ZD2 + ZD3
IF (INLAYERDEEP>=2) PD(:,2) = ZD1 + ZD2
IF (INLAYERDEEP>=1) PD(:,1) = ZD1
!
!--------------------------------------------------------------------------------
!
! 7.  Convert from specific humidity to relative humidity
!     ---------------------------------------------------
!
! Compute model's constants
ZWFC   = 0.171
ZWWILT = 0.086
ZWSAT  = 0.286
!
! Then perform conversion
ALLOCATE (PFIELD(NNI,INLAYERDEEP))
PFIELD(:,:) = (ZWG(:,:) - ZWWILT) / (ZWFC - ZWWILT)
!
DEALLOCATE(ZWG)
!
!--------------------------------------------------------------------------------
!
! 8.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_HIRLAM',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WG_HIRLAM
!
!
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_WG_ECMWF(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
! This tasks is divided in the following steps :
!  - computing the MesoNH constants
!  - reading the grib datas according to the type of file (ECMWF/Arpege/Aladin)
!  - converting from specific humidity to relative humidity
!  - interpolation with land mask
!  - converting back from relative humidity to specific humidity with MesoNH constants
! Five different models are supported :
!  - ECMWF with 2 layers (untested)
!  - ECMWF with 3 layers (archive before 1991 - Blondin model)
!  - ECMWF with 4 layers (archive after 1991 - Viterbo model)
!  - Arpege/Aladin before ISBA (I don't know the name of this model)
!  - Arpege/Aladin with ISBA model
! The available model is detect according to the fields which are presents :
!  - ECMWF archive : loads as many layers as possible
!  - Arpege/Aladin archive : ISBA model needs Clay and Sans fraction fields, if they
!    are present, they are used and the model is declared to be ISBA.
! To detect the height of the layers, two methods are used :
!  - if level type is not 112, a default value is assumed and a warning message is
!    displayed
!  - if level type is ID 112, then the position of the top and bottom surface may be
!    given. If they are present, they are used, if not the default value is taken and
!    a warning message is issued.
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
INTEGER, DIMENSION (1024)         :: ISEC2     ! Grib section 2 : grid definition
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG1      ! first water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG2      ! second water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG3      ! third water reservoir
REAL,    DIMENSION(:), ALLOCATABLE:: ZWG4      ! fourth water reservoir
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZWG       ! profile of soil water contents
REAL,    DIMENSION(:), ALLOCATABLE:: ZSLT      ! soil type
REAL,    DIMENSION(:,:,:), ALLOCATABLE:: ZSWI  ! soil wetness index
INTEGER                           :: INLAYERDEEP! number of deep moisture layers
REAL                              :: ZD1,ZD2    ! Height of each layer
REAL                              :: ZD3,ZD4    !  |
REAL,    DIMENSION(:), ALLOCATABLE:: ZWWILT     ! ECMWF wilting point
REAL,    DIMENSION(:), ALLOCATABLE:: ZWFC       ! ECMWF field capacity
REAL                              :: ZWSAT      ! ECMWF saturation
INTEGER                           :: JL         ! loop counter on layers
INTEGER                           :: ISLT=6     ! number of soil types
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_ECMWF',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading soil moisture'
!
! 1.  Search and read level 1 (and its depth)
!     -----------------------
!
ILEV1 = -1
ILEV2 = -1
IPAR = 140
ILTYPE= -1
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  IPAR = 39
  ILTYPE= -1
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
END IF
IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 1 MISSING (READ_GRIB_WG_ECMWF)')
END IF

IF (ILEV2 == 255) ILTYPE = 0
IF (ILTYPE==112) THEN
  ZD1 = (ILEV2 - ILEV1) / 100.
ELSE
  WRITE (KLUOUT,'(A)') ' | Level 1 height not available, assuming 0.07 m'
  ZD1 = 0.07
END IF
!
ALLOCATE (ZWG1(NNI))
SELECT CASE (IPAR)
CASE (140)
  ZWG1(:) = ZFIELD(:) / ZD1      ! convert units to m3/m3 
CASE (39)
  ZWG1(:) = ZFIELD(:)            ! already units m3/m3 
END SELECT
DEALLOCATE (ZFIELD)    
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 4 (and its depth) This level is optionnal
!     -----------------------
!
ILEV1 = -1
ILEV2 = -1
IPAR = 237
ILTYPE= -1
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  IPAR = 42
  ILTYPE= -1
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
END IF

IF (IRET == 0) THEN
  ALLOCATE (ZWG4(NNI))
  SELECT CASE (IPAR)
  CASE (237)
    ZWG4(:) = ZFIELD(:) / ZD1      ! convert units to m3/m3 
  CASE (42)
    ZWG4(:) = ZFIELD(:)            ! already units m3/m3 
  END SELECT
  DEALLOCATE (ZFIELD)

  IF (ILEV2 == 255) ILTYPE = 0
  IF (ILTYPE==112) THEN
    ZD4 = (ILEV2 - ILEV1) / 100.
  ELSE
    WRITE (KLUOUT,'(A)') ' | Level 4 height not available, assuming 1.89 m'
    ZD4 = 1.89
  ENDIF
  INLAYERDEEP = 4
ELSE
  INLAYERDEEP = 3
  ZD4 = 0.
ENDIF
!
!--------------------------------------------------------------------------------
!
! 3.  Search and read level 3 (and its depth) This level is optionnal
!     -----------------------
!
ILEV1 = -1
ILEV2 = -1
IPAR = 184
ILTYPE= -1
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  IPAR = 41
  ILTYPE= -1
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
END IF

IF (IRET == 0) THEN
  ALLOCATE (ZWG3(NNI))
  SELECT CASE (IPAR)
  CASE (184)
    ZWG3(:) = ZFIELD(:) / ZD1      ! convert units to m3/m3 
  CASE (41)
    ZWG3(:) = ZFIELD(:)            ! already units m3/m3 
  END SELECT
  DEALLOCATE (ZFIELD)

  IF (ILEV2 == 255) ILTYPE = 0
  IF (ILTYPE==112) THEN
    ZD3 = (ILEV2 - ILEV1) / 100.
  ELSE
    IF (INLAYERDEEP == 3) THEN
      WRITE (KLUOUT,'(A)') ' | Level 3 height not available, assuming 0.42 m'
      ZD3 = 0.42
    ELSE
      WRITE (KLUOUT,'(A)') ' | Level 3 height not available, assuming 0.72 m'
      ZD3 = 0.72
    END IF
  END IF
ELSE
  INLAYERDEEP = 2
  ZD3 = 0.
ENDIF
!--------------------------------------------------------------------------------
!
! 4.  Search and read level 2 (and its depth)
!     -----------------------
!
ILEV1 = -1
ILEV2 = -1
IPAR = 171
ILTYPE= -1
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  IPAR = 40
  ILTYPE= -1
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLTYPE=ILTYPE,KLEV1=ILEV1,KLEV2=ILEV2)
END IF
IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 2 MISSING (READ_GRIB_WG_ECMWF)')
END IF

ALLOCATE (ZWG2(NNI))
SELECT CASE (IPAR)
CASE (171)
  ZWG2(:) = ZFIELD(:) / ZD1      ! convert units to m3/m3 
CASE (40)
  ZWG2(:) = ZFIELD(:)            ! already units m3/m3 
END SELECT
DEALLOCATE (ZFIELD)

IF (ILEV2 == 255) ILTYPE = 0
IF (ILTYPE==112) THEN
  ZD2 = (ILEV2 - ILEV1) / 100.
ELSE
  IF (INLAYERDEEP == 2 .OR. INLAYERDEEP == 3) THEN
    WRITE (KLUOUT,'(A)') ' | Level 2 height not available, assuming 0.42 m'
    ZD2 = 0.42
  ELSE IF (INLAYERDEEP == 4) THEN
    WRITE (KLUOUT,'(A)') ' | Level 2 height not available, assuming 0.21 m'
    ZD2 = 0.21
  END IF
ENDIF
!
!--------------------------------------------------------------------------------
!
! 5.  Display the number of layer found
!     -----------------------
!
IF (INLAYERDEEP == 4) THEN
  WRITE (KLUOUT,'(A,4F5.2)') ' | 4 deep layers, heights are : ',ZD1,ZD2,ZD3,ZD4
ELSE IF (INLAYERDEEP == 3) THEN
  WRITE (KLUOUT,'(A,3F5.2)') ' | 3 deep layers, heights are : ',ZD1,ZD2,ZD3
ELSE IF (INLAYERDEEP == 2) THEN
  WRITE (KLUOUT,'(A,2F5.2)') ' | 2 deep layers, heights are : ',ZD1,ZD2
ENDIF
!
!--------------------------------------------------------------------------------
!
! 6.  Set water content profile and layer thicknesses
!     -----------------------------------------------
!
ALLOCATE(ZWG(NNI,INLAYERDEEP))
IF (INLAYERDEEP>=4) ZWG(:,4) = ZWG4(:)
IF (INLAYERDEEP>=3) ZWG(:,3) = ZWG3(:)
IF (INLAYERDEEP>=2) ZWG(:,2) = ZWG2(:)
IF (INLAYERDEEP>=1) ZWG(:,1) = ZWG1(:)
DEALLOCATE(ZWG4)
DEALLOCATE(ZWG3)
DEALLOCATE(ZWG2)
DEALLOCATE(ZWG1)
!
ALLOCATE(PD(NNI,INLAYERDEEP))
IF (INLAYERDEEP>=4) PD(:,4) = ZD1 + ZD2 + ZD3 + ZD4
IF (INLAYERDEEP>=3) PD(:,3) = ZD1 + ZD2 + ZD3
IF (INLAYERDEEP>=2) PD(:,2) = ZD1 + ZD2
IF (INLAYERDEEP>=1) PD(:,1) = ZD1
!
!--------------------------------------------------------------------------------
!
! 7.  Get soil type to compute SWI
!     ----------------------------
!
CALL READ_GRIB(HGRIB,KLUOUT,43,IRET,KNI=NNI,PDOUT=ZFIELD)
!
!--------------------------------------------------------------------------------
ALLOCATE (ZWFC(NNI))
ALLOCATE (ZWWILT(NNI))
!
IF (IRET == 0) THEN
!        
! 7.1 Convert from specific humidity to relative humidity using soil types
!     --------------------------------------------------------------------
!
  ALLOCATE (ZSLT(NNI))
  ZSLT(:) = ZFIELD(:)
  DEALLOCATE(ZFIELD)
  !
  ZWFC  (:) = 0.
  ZWWILT(:) = 0.
  !
  ALLOCATE (PFIELD(NNI,INLAYERDEEP))
  ALLOCATE (ZSWI(NNI,INLAYERDEEP,ISLT))
  !
  ZSWI(:,:,:) = 0.
  !
  DO JL=1,SIZE(PFIELD,2)
     !
     WHERE (ZSLT(:)==1.) 
        ZWFC(:)         = 0.242
        ZWWILT(:)       = 0.059
        ZSWI(:,JL,1) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
     WHERE (ZSLT(:)==2.) 
        ZWFC(:)         = 0.346
        ZWWILT(:)       = 0.151
        ZSWI(:,JL,2) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
     WHERE (ZSLT(:)==3.) 
        ZWFC(:)         = 0.382
        ZWWILT(:)       = 0.133
        ZSWI(:,JL,3) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
     WHERE (ZSLT(:)==4.) 
        ZWFC(:)         = 0.448
        ZWWILT(:)       = 0.279
        ZSWI(:,JL,4) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
     WHERE (ZSLT(:)==5.) 
        ZWFC(:)         = 0.541
        ZWWILT(:)       = 0.335
        ZSWI(:,JL,5) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
     WHERE (ZSLT(:)==6.) 
        ZWFC(:)         = 0.662
        ZWWILT(:)       = 0.267
        ZSWI(:,JL,6) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
     ENDWHERE
     !
  ENDDO
  !
  PFIELD(:,:) = SUM(ZSWI(:,:,:),3)
  DEALLOCATE(ZSWI)
  !
ELSE
!
! 7.2 Convert from specific humidity to relative humidity single soil type
!     --------------------------------------------------------------------
!
  ! Compute model's constants
  IF (INLAYERDEEP==4) THEN
    ZWFC(:)   = 0.323
    ZWWILT(:) = 0.171
    ZWSAT  = 0.472
  ELSE
    ZWFC(:)   = 0.171
    ZWWILT(:) = 0.086
    ZWSAT  = 0.286
  END IF
  !
  ! Then perform conversion
  ALLOCATE (PFIELD(NNI,INLAYERDEEP))
  DO JL=1,INLAYERDEEP
      PFIELD(:,JL) = (ZWG(:,JL) - ZWWILT(:)) / (ZWFC(:) - ZWWILT(:))
  ENDDO
  !
ENDIF
!
DEALLOCATE(ZWG)
DEALLOCATE(ZWFC)
DEALLOCATE(ZWWILT)
!--------------------------------------------------------------------------------
!
! 9.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_ECMWF',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WG_ECMWF
!
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_WG_METEO_FRANCE(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
! This tasks is divided in the following steps :
!  - computing the MesoNH constants
!  - reading the grib datas according to the type of file (ECMWF/Arpege/Aladin)
!  - converting from specific humidity to relative humidity
!  - interpolation with land mask
!  - converting back from relative humidity to specific humidity with MesoNH constants
! Five different models are supported :
!  - ECMWF with 2 layers (untested)
!  - ECMWF with 3 layers (archive before 1991 - Blondin model)
!  - ECMWF with 4 layers (archive after 1991 - Viterbo model)
!  - Arpege/Aladin before ISBA (I don't know the name of this model)
!  - Arpege/Aladin with ISBA model
! The available model is detect according to the fields which are presents :
!  - ECMWF archive : loads as many layers as possible
!  - Arpege/Aladin archive : ISBA model needs Clay and Sans fraction fields, if they
!    are present, they are used and the model is declared to be ISBA.
! To detect the height of the layers, two methods are used :
!  - if level type is not 112, a default value is assumed and a warning message is
!    displayed
!  - if level type is ID 112, then the position of the top and bottom surface may be
!    given. If they are present, they are used, if not the default value is taken and
!    a warning message is issued.
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
LOGICAL                           :: GISBA     ! T: surface scheme in file is ISBA
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
INTEGER, DIMENSION (1024)         :: ISEC2     ! Grib section 2 : grid definition
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZWG       ! profile of soil water contents
REAL,  DIMENSION(:),   ALLOCATABLE:: ZCLAY     ! clay fraction
REAL,  DIMENSION(:),   ALLOCATABLE:: ZSAND     ! sand fraction
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWWILT     ! wilting point
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWFC       ! field capacity
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWSAT      ! saturation
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 1.  Search and read clay fraction if available
!     ------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_METEO_FRANCE',0,ZHOOK_HANDLE)
ILTYPE  = -1
ILEV1 = -1
ILEV2 = -1
IF (HINMODEL == 'ARPEGE') IPAR=171
IF (HINMODEL == 'ALADIN') IPAR=128
IF (HINMODEL == 'MOCAGE') IPAR=171
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
!
! if not available, the model is not ISBA (IWMODE=1)
IF (IRET /= 0) THEN
  GISBA = .FALSE.
ELSE
  GISBA = .TRUE.
  WRITE (KLUOUT,'(A)') ' | The soil model is ISBA'
  ALLOCATE (ZCLAY(NNI))
  ZCLAY(:) = ZFIELD(:) / 100. ! this field is given in percent
  DEALLOCATE (ZFIELD)
END IF
!
!-------------------------------------------------------------------------------
!
! 2.  Search and read sand fraction if available
!     ------------------------------------------
!
ILTYPE  = -1
ILEV1 = -1
ILEV2 = -1
IF (HINMODEL == 'ARPEGE') IPAR=172
IF (HINMODEL == 'ALADIN') IPAR=129
IF (HINMODEL == 'MOCAGE') IPAR=172
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
!
! if not available, the model is not ISBA (IWMODE=1)
IF (GISBA) THEN
  IF (IRET /= 0) THEN
    CALL ABOR1_SFX('MODE_READ_GRIB: SAND FRACTION MISSING (READ_GRIB_WG_METEO_FRANCE)')
  ELSE
    ALLOCATE (ZSAND(NNI))
    ZSAND(:) = ZFIELD(:) / 100. ! this field is given in percent
    DEALLOCATE (ZFIELD)
  END IF
END IF
!
!-------------------------------------------------------------------------------
!
! 3.  Read layer 1 moisture
!     ---------------------
!
IF (HINMODEL == 'ARPEGE' .OR. HINMODEL=='MOCAGE') THEN
  ILTYPE  = 112
  ILEV1   = 0
  ILEV2   = 1
  IPAR    = 153
ELSE
  ILTYPE  = 105
  ILEV1   = 0
  ILEV2   = 0
  IPAR    = 86
END IF
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 1 MISSING (READ_GRIB_WG_METEO_FRANCE)')
END IF
!
ALLOCATE(ZWG(NNI,2))
ZWG(:,1) = ZFIELD(:)
DEALLOCATE(ZFIELD)
!
!-------------------------------------------------------------------------------
!
! 4.  Read layer 2 moisture
!     ---------------------
!
IF (HINMODEL == 'ARPEGE' .OR. HINMODEL=='MOCAGE') THEN
  ILTYPE  = 112
  ILEV1   = 0
  ILEV2   = 250
  IPAR    = 153
ELSE
  ILTYPE  = 105
  ILEV1   = -1
  ILEV2   = -1
  IPAR    = 86
END IF
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 2 MISSING (READ_GRIB_WG_METEO_FRANCE)')
END IF
!
ZWG(:,2) = ZFIELD(:)
DEALLOCATE(ZFIELD)
!
!-------------------------------------------------------------------------------
!
! 5.  Read layer 2 depth (ISBA only)
!     ------------------
!
ALLOCATE(PD(NNI,3))
!
!* note that soil water reservoir is considered uniform between 0.2m and GRIB soil depth
IF (GISBA) THEN
  ILTYPE  = -1
  ILEV1   = -1
  ILEV2   = -1
  IF (HINMODEL == 'ARPEGE') IPAR=173
  IF (HINMODEL == 'ALADIN') IPAR=130
  IF (HINMODEL == 'MOCAGE') IPAR=173
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
  IF (IRET /= 0) THEN
    CALL ABOR1_SFX('MODE_READ_GRIB: SOIL MOISTURE LEVEL 2 DEPTH MISSING (READ_GRIB_WG_METEO_FRANCE)')
  END IF
  PD(:,1) = 0.
  PD(:,2) = 0.20
  PD(:,3) = ZFIELD(:)
  !
  !* updates Wg in m3/m3
  !
  ZWG(:,1) = ZWG(:,1) / 10.
  ZWG(:,2) = ZWG(:,2) /(1000. * ZFIELD(:))
  DEALLOCATE(ZFIELD)
ELSE
  PD(:,1) = 0.
  PD(:,2) = 0.2
  PD(:,3) = 2.
END IF
!
!
!-------------------------------------------------------------------------------
!
! 6.  Compute relative humidity from units kg/m^2
!     -------------------------------------------
!
ALLOCATE(PFIELD(NNI,3))
!
! Compute ISBA model constants (if needed)
!
IF (GISBA) THEN
  ALLOCATE (ZWFC  (NNI))
  ALLOCATE (ZWWILT(NNI))
  ALLOCATE (ZWSAT (NNI))
  !
  ZWSAT (:) = (-1.08*100. * ZSAND(:) + 494.305) * 0.001
  ZWWILT(:) = 37.1342E-3 * SQRT( 100. * ZCLAY(:) )
  ZWFC  (:) = 89.0467E-3 * (100. * ZCLAY(:) )**0.3496
  !
  DEALLOCATE (ZSAND)
  DEALLOCATE (ZCLAY)

  ZWG(:,1) = MAX(MIN(ZWG(:,1),ZWSAT),0.)
  ZWG(:,2) = MAX(MIN(ZWG(:,2),ZWSAT),0.)
  !
  PFIELD(:,1) = (ZWG(:,1) - ZWWILT) / (ZWFC - ZWWILT)
  PFIELD(:,2) = (ZWG(:,2) - ZWWILT) / (ZWFC - ZWWILT)
  PFIELD(:,3) = PFIELD(:,2)
  DEALLOCATE (ZWSAT)
  DEALLOCATE (ZWWILT)
  DEALLOCATE (ZWFC)
  !
ELSE ! Non ISBA
  PFIELD(:,1) =  ZWG(:,1)           /  20.
  PFIELD(:,2) = (ZWG(:,1)+ZWG(:,2)) / (20. + 100.)
  PFIELD(:,3) = PFIELD(:,2)
END IF
!
DEALLOCATE(ZWG)
!--------------------------------------------------------------------------------
!
! 8.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WG_METEO_FRANCE',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WG_METEO_FRANCE
!
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_WGI_ECMWF(HGRIB,KLUOUT,PFIELD,PD)
!     #######################
!
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!* local variables
!  ---------------
!
!--------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_ECMWF',0,ZHOOK_HANDLE)
ALLOCATE (PFIELD(NNI,2))
ALLOCATE (PD    (NNI,2))
PFIELD(:,:) = 0.
!
PD    (:,1) = 0.
PD    (:,2) = 1.
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_ECMWF',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WGI_ECMWF
!
!-------------------------------------------------------------------
!     #######################
      SUBROUTINE READ_GRIB_WGI_HIRLAM(HGRIB,KLUOUT,PFIELD,PD)
!     #######################
!
USE MODD_GRID_GRIB,  ONLY : NNI
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!* local variables
!  ---------------
!
!--------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_HIRLAM',0,ZHOOK_HANDLE)
ALLOCATE (PFIELD(NNI,2))
ALLOCATE (PD    (NNI,2))
PFIELD(:,:) = 0.
!
PD    (:,1) = 0.
PD    (:,2) = 1.
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_HIRLAM',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WGI_HIRLAM
!
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_WGI_METEO_FRANCE(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
! This tasks is divided in the following steps :
!  - computing the MesoNH constants
!  - reading the grib datas according to the type of file (ECMWF/Arpege/Aladin)
!  - converting from specific humidity to relative humidity
!  - interpolation with land mask
!  - converting back from relative humidity to specific humidity with MesoNH constants
! Five different models are supported :
!  - ECMWF with 2 layers (untested)
!  - ECMWF with 3 layers (archive before 1991 - Blondin model)
!  - ECMWF with 4 layers (archive after 1991 - Viterbo model)
!  - Arpege/Aladin before ISBA (I don't know the name of this model)
!  - Arpege/Aladin with ISBA model
! The available model is detect according to the fields which are presents :
!  - ECMWF archive : loads as many layers as possible
!  - Arpege/Aladin archive : ISBA model needs Clay and Sans fraction fields, if they
!    are present, they are used and the model is declared to be ISBA.
! To detect the height of the layers, two methods are used :
!  - if level type is not 112, a default value is assumed and a warning message is
!    displayed
!  - if level type is ID 112, then the position of the top and bottom surface may be
!    given. If they are present, they are used, if not the default value is taken and
!    a warning message is issued.
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
LOGICAL                           :: GISBA     ! T: surface scheme in file is ISBA
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
INTEGER, DIMENSION (1024)         :: ISEC2     ! Grib section 2 : grid definition
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZWGI      ! profile of soil ice contents
REAL,  DIMENSION(:),   ALLOCATABLE:: ZCLAY     ! clay fraction
REAL,  DIMENSION(:),   ALLOCATABLE:: ZSAND     ! sand fraction
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWWILT     ! wilting point
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWFC       ! field capacity
REAL,  DIMENSION(:),   ALLOCATABLE:: ZWSAT      ! saturation
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 1.  Search and read clay fraction if available
!     ------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_METEO_FRANCE',0,ZHOOK_HANDLE)
ILTYPE  = -1
ILEV1 = -1
ILEV2 = -1
IF (HINMODEL == 'ARPEGE') IPAR=171
IF (HINMODEL == 'ALADIN') IPAR=128
IF (HINMODEL == 'MOCAGE') IPAR=171
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
!
! if not available, the model is not ISBA (IWMODE=1)
IF (IRET /= 0) THEN
  GISBA = .FALSE.
ELSE
  GISBA = .TRUE.
  WRITE (KLUOUT,'(A)') ' | The soil model is ISBA'
  ALLOCATE (ZCLAY(NNI))
  ZCLAY(:) = ZFIELD(:) / 100. ! this field is given in percent
  DEALLOCATE (ZFIELD)
END IF
!
!-------------------------------------------------------------------------------
!
! 2.  Search and read sand fraction if available
!     ------------------------------------------
!
ILTYPE  = -1
ILEV1 = -1
ILEV2 = -1
IF (HINMODEL == 'ARPEGE') IPAR=172
IF (HINMODEL == 'ALADIN') IPAR=129
IF (HINMODEL == 'MOCAGE') IPAR=172
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
!
! if not available, the model is not ISBA (IWMODE=1)
IF (GISBA) THEN
  IF (IRET /= 0) THEN
    CALL ABOR1_SFX('MODE_READ_GRIB: SAND FRACTION MISSING (READ_GRIB_WGI_METEO_FRANCE)')
  ELSE
    ALLOCATE (ZSAND(NNI))
    ZSAND(:) = ZFIELD(:) / 100. ! this field is given in percent
    DEALLOCATE (ZFIELD)
  END IF
END IF
!
!-------------------------------------------------------------------------------
!
! 3.  Allocate soil ice reservoir
!     ---------------------------
!
ALLOCATE(ZWGI(NNI,2))
!
!-------------------------------------------------------------------------------
!
! 4.  Read layer 1 soil ice
!     ---------------------
!
IF (HINMODEL == 'ARPEGE' .OR. HINMODEL=='MOCAGE') THEN
  ILTYPE  = 112
  ILEV1   = 0
  ILEV2   = 1
  IPAR    = 152
ELSE
  ILTYPE  = 105
  ILEV1   = 0
  ILEV2   = 0
  IPAR    = 139
END IF
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET == 0) THEN
  WRITE (KLUOUT,'(A)') ' -> Soil ice level 1 is present'
  ZWGI(:,1) = ZFIELD(:)
  DEALLOCATE(ZFIELD)
ELSE
  ZWGI(:,1) = 0.
END IF
!
!
!-------------------------------------------------------------------------------
!
! 5.  Read layer 2 soil ice
!     ---------------------
!
IF (HINMODEL == 'ARPEGE' .OR. HINMODEL=='MOCAGE') THEN
  ILTYPE  = 112
  ILEV1   = 0
  ILEV2   = 250
  IPAR    = 152
ELSE
  ILTYPE  = 111
  ILEV1   = -1
  ILEV2   = -1
  IPAR    = 139
END IF
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET == 0) THEN
  WRITE (KLUOUT,'(A)') ' -> Soil ice level 2 is present'
  ZWGI(:,2) = ZFIELD(:)
  DEALLOCATE(ZFIELD)
ELSE
  ZWGI(:,2) = 0.
END IF
!
!
!-------------------------------------------------------------------------------
!
! 5.  Read layer 2 depth (ISBA only)
!     ------------------
!
ALLOCATE(PD(NNI,2))
!
IF (GISBA) THEN
  ILTYPE  = -1
  ILEV1   = -1
  ILEV2   = -1
  IF (HINMODEL == 'ARPEGE') IPAR=173
  IF (HINMODEL == 'ALADIN') IPAR=130
  IF (HINMODEL == 'MOCAGE') IPAR=173
  CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
  IF (IRET /= 0) THEN
    CALL ABOR1_SFX('MODE_READ_GRIB: SOIL ICE LEVEL 2 MISSING (READ_GRIB_WGI_METEO_FRANCE)')
  END IF
  PD(:,1) = 0.
  PD(:,2) = ZFIELD(:)
  DEALLOCATE(ZFIELD)
ELSE
  PD(:,1) = 0.
  PD(:,2) = 2.
END IF
!
!
!* updates Wgi in m3/m3
!
IF (GISBA) THEN
  ZWGI(:,1) = ZWGI(:,1) / 10.
  ZWGI(:,2) = ZWGI(:,2) /(1000. * PD(:,2))
END IF
!
!-------------------------------------------------------------------------------
!
! 6.  Compute relative humidity from units kg/m^2
!     -------------------------------------------
!
ALLOCATE(PFIELD(NNI,2))
!
! Compute ISBA model constants (if needed)
!
IF (GISBA) THEN
  ALLOCATE (ZWFC  (NNI))
  ALLOCATE (ZWWILT(NNI))
  ALLOCATE (ZWSAT (NNI))
  !
  ZWSAT (:) = (-1.08*100. * ZSAND(:) + 494.305) * 0.001
  ZWWILT(:) = 37.1342E-3 * SQRT( 100. * ZCLAY(:) )
  ZWFC  (:) = 89.0467E-3 * (100. * ZCLAY(:) )**0.3496
  !
  DEALLOCATE (ZSAND)
  DEALLOCATE (ZCLAY)

  PFIELD(:,1) = ZWGI(:,1) / ZWSAT
  PFIELD(:,2) = ZWGI(:,2) / ZWSAT
  DEALLOCATE (ZWSAT)
  DEALLOCATE (ZWWILT)
  DEALLOCATE (ZWFC)
  !
ELSE ! Non ISBA
  PFIELD(:,1) = 0.
  PFIELD(:,2) = 0.
END IF
!
DEALLOCATE(ZWGI)
!--------------------------------------------------------------------------------
!
! 8.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_WGI_METEO_FRANCE',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_WGI_METEO_FRANCE
!
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_TG_ECMWF(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZTG       ! profile of soil temperature
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_ECMWF',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading soil temperature'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI,3))
ALLOCATE(PD    (NNI,3))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1 (and its depth)
!     -----------------------
!
ILEV1 = -1
ILEV2 = -1
IPAR = 139
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL TEMPERATURE LEVEL 1 MISSING (READ_GRIB_TG_ECMWF)')
END IF
!
PFIELD(:,1) = ZFIELD(:)
PD    (:,1) = 0.
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 3.  Deep soil temperature
!     ---------------------
!
WRITE (KLUOUT,'(A)') ' | Reading deep soil temperature'
!
CALL READ_GRIB(HGRIB,KLUOUT,170,IRET,KNI=NNI,PDOUT=ZFIELD)

IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: DEEP SOIL TEMPERATURE MISSING (READ_GRIB_TG_ECMWF)')
END IF
!
PFIELD(:,2) = ZFIELD(:)
PD    (:,2) = 0.2         ! deep temperature depth assumed equal to 0.20m
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 4.  Assumes uniform temperature profile below
!     -----------------------------------------
!
PFIELD(:,3) = PFIELD(:,2)
PD    (:,3) = 3.          ! temperature profile down to 3m
!
!--------------------------------------------------------------------------------
!
! 5.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_ECMWF',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_TG_ECMWF
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!     #######################
      SUBROUTINE READ_GRIB_TG_HIRLAM(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZTG       ! profile of soil temperature
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_HIRLAM',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading soil temperature'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI,3))
ALLOCATE(PD    (NNI,3))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1 (and its depth)
!     -----------------------
!
ILEV1 = 904
ILEV2 = -1
IPAR  = 011
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD,KLEV1=ILEV1,KLEV2=ILEV2)
IF (IRET /= 0 ) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: SOIL TEMPERATURE LEVEL 1 MISSING (READ_GRIB_TG_HIRLAM)')
END IF
!
PFIELD(:,1) = ZFIELD(:)
PD    (:,1) = 0.
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 3.  Deep soil temperature
!     ---------------------
!
WRITE (KLUOUT,'(A)') ' | Reading deep soil temperature'
!
ILEV1 = 954
ILEV2 = -1
IPAR  = 011
CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=ZFIELD)

IF (IRET /= 0) THEN
  CALL ABOR1_SFX('MODE_READ_GRIB: DEEP SOIL TEMPERATURE MISSING (READ_GRIB_TG_HIRLAM)')
END IF
!
PFIELD(:,2) = ZFIELD(:)
PD    (:,2) = 0.2         ! deep temperature depth assumed equal to 0.20m
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 4.  Assumes uniform temperature profile below
!     -----------------------------------------
!
PFIELD(:,3) = PFIELD(:,2)
PD    (:,3) = 3.          ! temperature profile down to 3m
!
!--------------------------------------------------------------------------------
!
! 5.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_HIRLAM',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_TG_HIRLAM
!-------------------------------------------------------------------

!
!     #######################
      SUBROUTINE READ_GRIB_TG_METEO_FRANCE(HGRIB,KLUOUT,HINMODEL,PFIELD,PD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! thickness of each layer
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL,  DIMENSION(:,:), ALLOCATABLE:: ZTG       ! profile of soil temperature
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_METEO_FRANCE',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading soil temperature'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI,3))
ALLOCATE(PD    (NNI,3))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1 (and its depth)
!     -----------------------
!
CALL READ_GRIB_TS(HGRIB,KLUOUT,HINMODEL,ZFIELD)
!
PFIELD(:,1) = ZFIELD(:)
PD    (:,1) = 0.
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 3.  Deep soil temperature
!     ---------------------
!
CALL READ_GRIB_T2(HGRIB,KLUOUT,HINMODEL,ZFIELD)
!
PFIELD(:,2) = ZFIELD(:)
PD    (:,2) = 0.2         ! deep temperature depth assumed equal to 0.2m
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 4.  Assumes uniform temperature profile below
!     -----------------------------------------
!
PFIELD(:,3) = PFIELD(:,2)
PD    (:,3) = 3.          ! temperature profile down to 3m
!
!--------------------------------------------------------------------------------
!
! 5.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_TG_METEO_FRANCE',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_TG_METEO_FRANCE
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_SNOW_VEG_DEPTH(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : XRHOSMAX
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:),   POINTER       :: PFIELD    ! field to initialize
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SNOW_VEG_DEPTH',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading snow depth'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1 (and its depth)
!     -----------------------
!
ILTYPE  = -1
ILEV1   = -1
ILEV2   = -1

SELECT CASE(HINMODEL)
CASE('ECMWF ')
   IPAR=141
CASE('ARPEGE','ALADIN','MOCAGE','HIRLAM')
   IPAR=066
CASE DEFAULT
   CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT

CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=PFIELD,KLEV1=ILEV1,KLEV2=ILEV2)

! conversion to snow depth (meters)
IF (IPAR==66) THEN
  PFIELD = PFIELD / XRHOSMAX
ENDIF
!
!--------------------------------------------------------------------------------
!
! 3.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
WHERE (ZMASK(:)/=1.) PFIELD(:) = XUNDEF
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SNOW_VEG_DEPTH',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_SNOW_VEG_DEPTH
!-------------------------------------------------------------------
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_SNOW_VEG(HGRIB,KLUOUT,HINMODEL,PFIELD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : XRHOSMAX
!
USE MODI_READ_GRIB
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL, DIMENSION(:),   POINTER       :: PFIELD    ! field to initialize
!
!
!* local variables
!  ---------------
!
INTEGER                           :: ILTYPE    ! type of level (Grib code table 3)
INTEGER                           :: ILEV1     ! level definition
INTEGER                           :: ILEV2     ! level definition
INTEGER                           :: IRET      ! return code
INTEGER                           :: IPAR      ! parameter number for field reading
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SNOW_VEG',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading snow content'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1 (and its depth)
!     -----------------------
!
ILTYPE  = -1
ILEV1   = -1
ILEV2   = -1

SELECT CASE(HINMODEL)
CASE('ECMWF ')
   IPAR=141
CASE('ARPEGE','ALADIN','MOCAGE','HIRLAM')
   IPAR=066
CASE DEFAULT
   CALL ABOR1_SFX('MODE_READ_GRIB: OPTION NOT SUPPORTED '//HINMODEL)
END SELECT

CALL READ_GRIB(HGRIB,KLUOUT,IPAR,IRET,KNI=NNI,PDOUT=PFIELD,KLEV1=ILEV1,KLEV2=ILEV2)

! conversion to snow content (kg/m2)
IF (HINMODEL=='ECMWF ') THEN
  PFIELD = PFIELD * XRHOSMAX
ENDIF
!
!--------------------------------------------------------------------------------
!
! 3.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
WHERE (ZMASK(:)/=1.) PFIELD(:) = XUNDEF
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_SNOW_VEG',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_SNOW_VEG
!-------------------------------------------------------------------
!-------------------------------------------------------------------
!---------------------------------------------------------------------------------------
!
!     #######################
      SUBROUTINE READ_GRIB_T_TEB(HGRIB,KLUOUT,HINMODEL,PTI,PFIELD,PD)
!     #######################
!
!
USE MODD_GRID_GRIB,  ONLY : NNI
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!* dummy arguments
!  ---------------
!
CHARACTER(LEN=*),     INTENT(IN)    :: HGRIB     ! Grib file name
INTEGER,              INTENT(IN)    :: KLUOUT    ! logical unit of output listing
CHARACTER(LEN=6),     INTENT(IN)    :: HINMODEL  ! Grib originating model
REAL,                 INTENT(IN)    :: PTI       ! internal temperature
REAL, DIMENSION(:,:), POINTER       :: PFIELD    ! field to initialize
REAL, DIMENSION(:,:), POINTER       :: PD        ! normalized grid
!
!
!* local variables
!  ---------------
!
REAL,    DIMENSION(:), POINTER    :: ZFIELD    ! field to read
REAL,    DIMENSION(:), POINTER    :: ZMASK     ! land mask
INTEGER                           :: JL         ! layer loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!--------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_T_TEB',0,ZHOOK_HANDLE)
WRITE  (KLUOUT,'(A)') ' | Reading temperature for buildings'
!
!--------------------------------------------------------------------------------
!
! 1.  Allocate soil temperature profile
!     ---------------------------------
!
ALLOCATE(PFIELD(NNI,3))
ALLOCATE(PD    (NNI,3))
!
!--------------------------------------------------------------------------------
!
! 2.  Search and read level 1
!     -----------------------
!
CALL READ_GRIB_TS(HGRIB,KLUOUT,HINMODEL,ZFIELD)
!
PFIELD(:,1) = ZFIELD(:)
PD    (:,1) = 0.
DEALLOCATE(ZFIELD)
!
!--------------------------------------------------------------------------------
!
! 3.  Deep temperature
!     ----------------
!
PFIELD(:,2) = PTI
PD    (:,2) = 0.5         ! deep temperature depth assumed at half of wall or roof
!
!--------------------------------------------------------------------------------
!
! 4.  Assumes uniform temperature profile below
!     -----------------------------------------
!
PFIELD(:,3) = PTI
PD    (:,3) = 1.          ! temperature at building interior
!
!--------------------------------------------------------------------------------
!
! 5.  Apply land mask
!     ---------------
!
CALL READ_GRIB_LAND_MASK(HGRIB,KLUOUT,HINMODEL,ZMASK)
!
DO JL=1,SIZE(PFIELD,2)
  WHERE (ZMASK(:)/=1.) PFIELD(:,JL) = XUNDEF
END DO
DEALLOCATE (ZMASK)
IF (LHOOK) CALL DR_HOOK('MODE_READ_GRIB:READ_GRIB_T_TEB',1,ZHOOK_HANDLE)
!
!--------------------------------------------------------------------------------
!
END SUBROUTINE READ_GRIB_T_TEB

END MODULE MODE_READ_GRIB
