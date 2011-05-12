!   ############################
    MODULE MODI_PREP_ISBA
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_ISBA(HPROGRAM,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_ISBA
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_ISBA
!     #################################################################################
SUBROUTINE PREP_ISBA(HPROGRAM,HATMFILE,HATMFILETYPE)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################################################################################
!
!!****  *PREP_ISBA* - Prepares ISBA fields
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified by P. Le Moigne (11/2004): AGS fields
!!      Modified by B. Decharme   (2008)  : Floodplains
!!      Modified by B. Decharme  (01/2009): Consistency with Arpege deep soil
!!                                          temperature
!!      Modified by B. Decharme  (03/2009): Consistency with Arpege permanent
!!                                          snow/ice treatment
!!      Modified by S. Riette    (06/2009): PREP_ISBA_CANOPY has no more arg.
!!------------------------------------------------------------------
!
!
USE MODI_DEFAULT_PREP_ISBA
USE MODI_PREP_HOR_ISBA_FIELD
USE MODI_PREP_VER_ISBA
USE MODI_PREP_OUTPUT_GRID
USE MODI_GET_LUOUT
USE MODI_PREP_ISBA_CANOPY
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
!
USE MODD_SURF_ATM,       ONLY : LNOSOF
USE MODD_DATA_COVER_PAR, ONLY : NVT_SNOW
!
USE MODD_ISBA_n,      ONLY : TSNOW, XRESA, XLAI, CPHOTO,   &
                            XAN, XANFM, XANDAY, XLE,       &
                            XRESPBSTR, XRESPBSTR2,         &
                            XBIOMASSTR2_LAST,XBIOMASSTR2,  &
                            XBIOMASS_LAST,XBIOMASSTR_LAST, &
                            XBSL_INIT_NITRO,NPATCH, XWSAT, &
                            XWG, XWGI, CISBA, XTG, LCANOPY,&
                            LFLOOD, XZ0_FLOOD, XPATCH,     &
                            XVEGTYPE_PATCH
!
USE MODD_DEEPSOIL,    ONLY : LPHYSDOMC
USE MODD_CSTS,        ONLY : XTT
USE MODD_SNOW_PAR,    ONLY : XZ0SN
USE MODD_ISBA_PAR,    ONLY : XWGMIN
!
USE MODD_ISBA_GRID_n, ONLY : CGRID, XGRID_PAR, XLAT, XLON
USE MODD_CO2V_PAR,    ONLY : XANFMINIT
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_PREP,        ONLY : XZS_LS
!
USE MODN_PREP_ISBA
USE MODE_POS_SURF
!
USE MODI_VEGTYPE_TO_PATCH
USE MODI_PREP_PERM_SNOW
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
INTEGER :: ILUOUT
INTEGER :: JP
LOGICAL :: GFOUND         ! Return code when searching namelist
INTEGER :: ILUNAM         ! logical unit of namelist file
INTEGER :: ISNOW          ! patch number where permanent snow is
!
!-------------------------------------------------------------------------------------
!
!*      1.     Default of configuration
!
!*      1.1    Default
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PREP_ISBA',0,ZHOOK_HANDLE)
CALL DEFAULT_PREP_ISBA
!
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL PREP_OUTPUT_GRID(ILUOUT,CGRID,XGRID_PAR,XLAT,XLON)
!
!-------------------------------------------------------------------------------------
!
!*      2.     Reading and horizontal interpolations
!
!
!*      2.0    Large scale orography
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'ZS     ',HATMFILE,HATMFILETYPE)
!
!*      2.1    Soil Water reservoirs
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'WG     ',HATMFILE,HATMFILETYPE)
!
!*      2.2    Soil ice reservoirs
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'WGI    ',HATMFILE,HATMFILETYPE)
!
!*      2.3    Leaves interception water reservoir
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'WR     ',HATMFILE,HATMFILETYPE)
!
!*      2.4    Temperature profile
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'TG     ',HATMFILE,HATMFILETYPE)
!
!*      2.5    Snow variables
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'SN_VEG ',HATMFILE,HATMFILETYPE)
!
!*      2.6    LAI
!
CALL PREP_HOR_ISBA_FIELD(HPROGRAM,'LAI    ',HATMFILE,HATMFILETYPE)
!
!-------------------------------------------------------------------------------------
CALL CLEAN_PREP_OUTPUT_GRID
!-------------------------------------------------------------------------------------
!
!*      3.    Physical limitation: 
!
! If whole ice reservoir is empty (grib from ecmwf case) and surface temperature is
! lower than -10°C, then ice content is maximum and water content minimum
!
DO JP=1,NPATCH
   IF (ALL(XWGI(:,:,JP)==0.)) THEN
      WHERE(XTG(:,1:SIZE(XWG,2),JP) < XTT-10.)
         XWGI(:,:,JP) = XWSAT(:,:)-XWGMIN
         XWG (:,:,JP) = XWGMIN
      END WHERE
   ENDIF
ENDDO
!
! No ice for force restore third layer:
IF (CISBA == '3-L') THEN
   DO JP=1,NPATCH
      WHERE(XWG(:,3,JP) /= XUNDEF)
        XWG(:,3,JP)  = MIN(XWG(:,3,JP)+XWGI(:,3,JP),XWSAT(:,3))
        XWGI(:,3,JP) = 0.
      END WHERE
   ENDDO
ENDIF
!
! Total water content should not exceed saturation:
DO JP=1,NPATCH
   WHERE(XWG(:,:,JP) /= XUNDEF .AND. (XWG(:,:,JP) + XWGI(:,:,JP)) > XWSAT(:,:) )
      XWGI(:,:,JP) = XWSAT(:,:) - XWG(:,:,JP)
   END WHERE
ENDDO
!
!-------------------------------------------------------------------------------------
!
!*      3.     Vertical interpolations of all variables
!
IF(LNOSOF)THEN
  WRITE(ILUOUT,*)'No vertical interpolations of all variables for ISBA'
  WRITE(ILUOUT,*)'     from atmospheric orography to surface orography'
ELSE
  CALL PREP_VER_ISBA
ENDIF
!
DEALLOCATE(XZS_LS)
!-------------------------------------------------------------------------------------
!
!*      4.     Treatment of permanent snow
!
ISNOW = VEGTYPE_TO_PATCH(NVT_SNOW,NPATCH)
CALL PREP_PERM_SNOW(TSNOW,XTG(:,:,ISNOW),XVEGTYPE_PATCH(:,:,ISNOW),ISNOW)
!
IF (LPHYSDOMC) THEN
   TSNOW%WSNOW(:,:,:)=0.
ENDIF
!-------------------------------------------------------------------------------------
!
!*      5.     Half prognostic fields
!
ALLOCATE(XRESA(SIZE(XLAI,1),SIZE(XLAI,2)))
XRESA = 100.
!
!-------------------------------------------------------------------------------------
!
!*      6.     Isba-Ags prognostic fields
!
IF (CPHOTO /= 'NON') THEN
!
   ALLOCATE(XAN(SIZE(XLAI,1),SIZE(XLAI,2)))
   XAN = 0.
!
   ALLOCATE(XANDAY(SIZE(XLAI,1),SIZE(XLAI,2)))
   XANDAY = 0.
!
   ALLOCATE(XANFM(SIZE(XLAI,1),SIZE(XLAI,2)))
   XANFM = XANFMINIT
!
   ALLOCATE(XLE(SIZE(XLAI,1),SIZE(XLAI,2)))
   XLE = 0.
!
ENDIF
!
IF (CPHOTO == 'NIT') THEN
!
   ALLOCATE(XRESPBSTR(SIZE(XLAI,1),SIZE(XLAI,2)))
   XRESPBSTR(:,:) = 0.
!
   ALLOCATE(XRESPBSTR2(SIZE(XLAI,1),SIZE(XLAI,2)))
   XRESPBSTR2(:,:) = 0.
!
   ALLOCATE(XBIOMASSTR2(SIZE(XLAI,1),SIZE(XLAI,2)))
   XBIOMASSTR2(:,:) = 0.
!
   ALLOCATE(XBIOMASSTR2_LAST(SIZE(XLAI,1),SIZE(XLAI,2)))
   XBIOMASSTR2_LAST(:,:) = 0.
!
   ALLOCATE(XBIOMASS_LAST(SIZE(XLAI,1),SIZE(XLAI,2)))
   XBIOMASS_LAST(:,:) = XLAI(:,:) * XBSL_INIT_NITRO(:,:)
!
   ALLOCATE(XBIOMASSTR_LAST(SIZE(XLAI,1),SIZE(XLAI,2)))
   XBIOMASSTR_LAST(:,:) = 0.
!
ENDIF
!
!-------------------------------------------------------------------------------------
!
!*      7.     Floodplains scheme
!
IF(LFLOOD)THEN
  ALLOCATE(XZ0_FLOOD(SIZE(XLAI,1),SIZE(XLAI,2)))
  XZ0_FLOOD(:,:) = XZ0SN
ENDIF
!
!-------------------------------------------------------------------------------------
!
!*      8.     Preparation of canopy air variables
!
!
LISBA_CANOPY = .FALSE.
CALL OPEN_NAMELIST(HPROGRAM,'ISBA   ',ILUNAM)
CALL POSNAM(ILUNAM,'NAM_PREP_ISBA',GFOUND,ILUOUT)
IF (GFOUND) READ(UNIT=ILUNAM,NML=NAM_PREP_ISBA)
CALL CLOSE_NAMELIST(HPROGRAM,ILUNAM)
!
LCANOPY = LISBA_CANOPY
IF (LCANOPY) CALL PREP_ISBA_CANOPY()
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PREP_ISBA',1,ZHOOK_HANDLE)
END SUBROUTINE PREP_ISBA
