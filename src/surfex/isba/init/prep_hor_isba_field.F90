!   ############################
    MODULE MODI_PREP_HOR_ISBA_FIELD
!   ############################
!
INTERFACE
!
SUBROUTINE PREP_HOR_ISBA_FIELD(HPROGRAM,HSURF,HATMFILE,HATMFILETYPE)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
END SUBROUTINE PREP_HOR_ISBA_FIELD
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_HOR_ISBA_FIELD
!     #################################################################################
SUBROUTINE PREP_HOR_ISBA_FIELD(HPROGRAM,HSURF,HATMFILE,HATMFILETYPE)
!     #################################################################################
!
!!****  *PREP_HOR_ISBA_FIELD* - reads, interpolates and prepares an ISBA field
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
!!      P. Le Moigne 10/2005, Phasage Arome
!!      P. Le Moigne 03/2007, Ajout initialisation par ascllv
!!      B. Decharme  01/2009, Optional Arpege deep soil temperature initialization
!!------------------------------------------------------------------
!
!
!
USE MODD_PREP,     ONLY : CINGRID_TYPE, CINTERP_TYPE, XZS_LS, &
                           XLAT_OUT, XLON_OUT, XX_OUT, XY_OUT, &
                           LINTERP, CMASK 

USE MODD_PREP_ISBA, ONLY : XGRID_SOIL, NGRID_LEVEL,           &
                            XWSNOW, XRSNOW, XTSNOW, XASNOW 
USE MODD_ISBA_n,     ONLY : XWG, XWGI, XTG, XWR, XLAI,               &
                            NGROUND_LAYER, NPATCH,                    &
                            XVEGTYPE_PATCH, XDG, XWWILT, XWFC, XPATCH,&
                            CISBA, XROOTFRAC, XWSAT, TSNOW, XVEGTYPE, &
                            LTEMP_ARP, NTEMPLAYER_ARP, XSODELX 

USE MODD_ISBA_GRID_n,     ONLY : XLAT, XLON
USE MODD_ISBA_PAR,       ONLY : XWGMIN
USE MODD_DATA_COVER_PAR, ONLY : NVEGTYPE
USE MODD_SURF_PAR,       ONLY : XUNDEF
!
USE MODI_READ_PREP_ISBA_CONF
USE MODI_READ_PREP_ISBA_SNOW
USE MODI_PREP_ISBA_ASCLLV
USE MODI_PREP_ISBA_GRIB
USE MODI_PREP_ISBA_UNIF
USE MODI_PREP_ISBA_BUFFER
USE MODI_HOR_INTERPOL
USE MODI_VEGTYPE_GRID_TO_PATCH_GRID
USE MODI_PREP_HOR_SNOW_FIELDS
USE MODI_GET_LUOUT
USE MODI_PREP_ISBA_EXTERN
USE MODI_GET_GRID_COORD
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),   INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=7),   INTENT(IN)  :: HSURF     ! type of field
CHARACTER(LEN=28),  INTENT(IN)  :: HATMFILE    ! name of the Atmospheric file
CHARACTER(LEN=6),   INTENT(IN)  :: HATMFILETYPE! type of the Atmospheric file
!
!
!*      0.2    declarations of local variables
!
CHARACTER(LEN=6)              :: YFILETYPE ! type of input file
CHARACTER(LEN=28)             :: YFILE     ! name of file
REAL, POINTER, DIMENSION(:,:,:)     :: ZFIELDIN  ! field to interpolate horizontally
REAL, POINTER, DIMENSION(:,:)       :: ZFIELD ! field to interpolate horizontally
REAL, ALLOCATABLE, DIMENSION(:,:,:) :: ZFIELDOUT ! field interpolated   horizontally
REAL, ALLOCATABLE, DIMENSION(:,:,:) :: ZW        ! work array (x, fine   soil grid, npatch)
REAL, ALLOCATABLE, DIMENSION(:,:,:) :: ZF        ! work array (x, output soil grid, npatch)
REAL, ALLOCATABLE, DIMENSION(:,:,:) :: ZDG       ! out T grid (x, output soil grid, npatch)
INTEGER                       :: ILUOUT    ! output listing logical unit
!
LOGICAL                       :: GUNIF     ! flag for prescribed uniform field
INTEGER                       :: JPATCH    ! loop on patches
INTEGER                       :: JVEGTYPE  ! loop on vegtypes
INTEGER                       :: JJ, IWORK ! Work integer
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------------
!
!
!*      1.     Reading of input file name and type
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:PREP_HOR_ISBA_FIELD',0,ZHOOK_HANDLE)
CALL GET_LUOUT(HPROGRAM,ILUOUT)
!
CALL READ_PREP_ISBA_CONF(HPROGRAM,HSURF,YFILE,YFILETYPE,HATMFILE,HATMFILETYPE,ILUOUT,GUNIF)
!
CMASK = 'NATURE'
!
IF (YFILETYPE/='GRIB  ' .AND. YFILETYPE/='MESONH' .AND. &
     YFILETYPE/='BUFFER' .AND. YFILETYPE/='ASCLLV' .AND. YFILETYPE/='LFI   '      ) THEN 
  IF (HSURF(1:2)/='ZS') WRITE(ILUOUT,*) 'NO FILE FOR FIELD ',HSURF, &
                                         ': UNIFORM DEFAULT FIELD IS PRESCRIBED' 
  GUNIF = .TRUE.
END IF
!-------------------------------------------------------------------------------------
!
!*      2.     Snow variables case?
!
IF (HSURF=='SN_VEG ') THEN
  CALL READ_PREP_ISBA_SNOW(HPROGRAM,TSNOW%SCHEME,TSNOW%NLAYER)
  CALL PREP_HOR_SNOW_FIELDS(HPROGRAM,HSURF,                 &
                             YFILE,YFILETYPE,ILUOUT,GUNIF,   &
                             NPATCH,                         &
                             SIZE(XLAT),TSNOW,               &
                             XWSNOW, XRSNOW, XTSNOW, XASNOW, &
                             XPATCH                       ) 
  IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:PREP_HOR_ISBA_FIELD',1,ZHOOK_HANDLE)
  RETURN
END IF
!
!-------------------------------------------------------------------------------------
!
!*      3.     Reading of input  configuration (Grid and interpolation type)
!
IF (GUNIF) THEN
  CALL PREP_ISBA_UNIF(ILUOUT,HSURF,ZFIELDIN)
ELSE IF (YFILETYPE=='ASCLLV') THEN
  CALL PREP_ISBA_ASCLLV(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
ELSE IF (YFILETYPE=='GRIB  ') THEN
  CALL PREP_ISBA_GRIB(HPROGRAM,HSURF,YFILE,ILUOUT,ZFIELDIN)
ELSE IF (YFILETYPE=='MESONH' .OR. YFILETYPE=='ASCII ' .OR. YFILETYPE=='LFI   ') THEN
   CALL PREP_ISBA_EXTERN(HPROGRAM,HSURF,YFILE,YFILETYPE,ILUOUT,ZFIELDIN)
ELSE IF (YFILETYPE=='BUFFER') THEN
   CALL PREP_ISBA_BUFFER(HPROGRAM,HSURF,ILUOUT,ZFIELDIN)
END IF
!
!-------------------------------------------------------------------------------------
!
!*      5.     Horizontal interpolation
!
ALLOCATE(ZFIELDOUT(SIZE(XLAT),SIZE(ZFIELDIN,2),SIZE(ZFIELDIN,3)))
ALLOCATE(ZFIELD(SIZE(ZFIELDIN,1),SIZE(ZFIELDIN,2)))
!
DO JVEGTYPE = 1, SIZE(ZFIELDIN,3)
  ZFIELD=ZFIELDIN(:,:,JVEGTYPE)
  IF (SIZE(ZFIELDIN,3)==NVEGTYPE) LINTERP = (XVEGTYPE(:,JVEGTYPE) > 0.)
  CALL HOR_INTERPOL(ILUOUT,ZFIELD,ZFIELDOUT(:,:,JVEGTYPE))
  LINTERP = .TRUE.
END DO
!
DEALLOCATE(ZFIELD)

!-------------------------------------------------------------------------------------
!
!*      6.     Transformation from vegtype grid to patch grid
!
ALLOCATE(ZW (SIZE(ZFIELDOUT,1),SIZE(ZFIELDOUT,2),NPATCH))
!
ZW = 0.
IF (SIZE(ZFIELDOUT,3)==NVEGTYPE) THEN
  CALL VEGTYPE_GRID_TO_PATCH_GRID(ZFIELDOUT,ZW)
END IF
!
!-------------------------------------------------------------------------------------
!
!*      7.     Return to historical variable
!
!
SELECT CASE (HSURF)
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('ZS     ') 
  ALLOCATE(XZS_LS(SIZE(ZFIELDOUT,1)))
  XZS_LS(:) = ZFIELDOUT(:,1,1)
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('WG     ') 
  ALLOCATE(ZF (SIZE(ZFIELDOUT,1),NGROUND_LAYER,NPATCH))
  !
  !* interpolates on output levels
  CALL INIT_FROM_REF_GRID(XGRID_SOIL,ZW,XDG,ZF)
  !
  !* retrieves soil water content from soil relative humidity
  ALLOCATE(XWG(SIZE(ZFIELDOUT,1),NGROUND_LAYER,NPATCH))
  DO JPATCH=1,NPATCH
    XWG(:,:,JPATCH) = XWWILT + ZF(:,:,JPATCH) * (XWFC-XWWILT)
    XWG(:,:,JPATCH) = MAX(MIN(XWG(:,:,JPATCH),XWSAT),XWGMIN)
  END DO
  !
  WHERE(ZF(:,:,:)==XUNDEF)XWG(:,:,:)=XUNDEF
  !
  DEALLOCATE(ZF)
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('WGI    ')
  ALLOCATE(ZF (SIZE(ZFIELDOUT,1),NGROUND_LAYER,NPATCH))
  !
  !* interpolates on output levels
  CALL INIT_FROM_REF_GRID(XGRID_SOIL,ZW,XDG,ZF)
  !
  !* retrieves soil ice content from soil relative humidity
  ALLOCATE(XWGI(SIZE(ZFIELDOUT,1),NGROUND_LAYER,NPATCH))
  DO JPATCH=1,NPATCH
    XWGI(:,:,JPATCH) = ZF(:,:,JPATCH) * XWSAT
    XWGI(:,:,JPATCH) = MAX(MIN(XWGI(:,:,JPATCH),XWSAT),0.)
  END DO
  !
  WHERE(ZF(:,:,:)==XUNDEF)XWGI(:,:,:)=XUNDEF
  !
  DEALLOCATE(ZF)
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('TG     ') 
  IF(LTEMP_ARP)THEN
    IWORK=NTEMPLAYER_ARP
  ELSE
    IWORK=NGROUND_LAYER
  ENDIF
  ALLOCATE(XTG(SIZE(ZFIELDOUT,1),IWORK,NPATCH))
  ALLOCATE(ZDG(SIZE(XDG,1),IWORK,SIZE(XDG,3)))
  IF (CISBA=='2-L'.OR.CISBA=='3-L') THEN
     IF(LTEMP_ARP)THEN
       DO JPATCH=1,NPATCH
          DO JJ=1,IWORK
             ZDG(:,JJ,JPATCH) = XSODELX(JJ)-XSODELX(1)
          ENDDO
       ENDDO
     ELSE
       DO JPATCH=1,NPATCH
          ZDG(:,1,JPATCH) = 0.
          ZDG(:,2,JPATCH) = 0.40   ! deep temperature for force-restore taken at 20cm
          IF(CISBA=='3-L') ZDG(:,3,JPATCH) = 5.60   ! climatological temperature, usually not used
       ENDDO
     ENDIF
  ELSE
    !* diffusion method, the soil grid is the same as for humidity
    ZDG(:,:,:) = XDG(:,:,:)
  END IF
  CALL INIT_FROM_REF_GRID(XGRID_SOIL,ZW,ZDG,XTG)
  DEALLOCATE(ZDG)
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('WR     ') 
  ALLOCATE(XWR(SIZE(ZFIELDOUT,1),NPATCH))
  DO JPATCH=1,NPATCH
    XWR(:,JPATCH) = ZW(:,1,JPATCH)
  END DO
  !
  !- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  !
 CASE('LAI    ') 
  !* LAI is updated only if present and pertinent (evolutive LAI) in input file
  IF (ANY(ZW(:,:,:)/=XUNDEF)) THEN
    DO JPATCH=1,NPATCH
      XLAI(:,JPATCH) = ZW(:,1,JPATCH)
    END DO
  END IF
  !
END SELECT
!
DEALLOCATE(ZW)
!-------------------------------------------------------------------------------------
!
!*      8.     Deallocations
!
DEALLOCATE(ZFIELDIN )
DEALLOCATE(ZFIELDOUT)
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:PREP_HOR_ISBA_FIELD',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!-------------------------------------------------------------------------------------
!
CONTAINS
!
!-------------------------------------------------------------------------------------
!-------------------------------------------------------------------------------------
!
SUBROUTINE INIT_FROM_REF_GRID(PGRID1,PT1,PD2,PT2)
!
USE MODI_INTERP_GRID
!
REAL, DIMENSION(:,:,:), INTENT(IN)  :: PT1    ! variable profile
REAL, DIMENSION(:),     INTENT(IN)  :: PGRID1 ! normalized grid
REAL, DIMENSION(:,:,:), INTENT(IN)  :: PD2    ! output layer thickness
REAL, DIMENSION(:,:,:), INTENT(OUT) :: PT2    ! variable profile
!
INTEGER                                  :: JL  ! loop counter
REAL, DIMENSION(SIZE(PT1,1),SIZE(PT1,2)) :: ZD1 ! input grid
REAL, DIMENSION(SIZE(PD2,1),SIZE(PD2,2)) :: ZD2 ! output grid
!
INTEGER :: ILAYER1, ILAYER2
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:INIT_FROM_REF_GRID',0,ZHOOK_HANDLE)
IF (SIZE(PT1,2)==3) THEN
!
!* 1. case with only 3 input levels (typically coming from 'UNIF')
!     -----------------------------
!
  IF (CISBA=='2-L' .OR. CISBA=='3-L') THEN
    !* Possible LTEMP_ARP case
    IF(SIZE(PT2,2)>3)THEN
       ILAYER1=3
       ILAYER2=SIZE(PT2,2)
    ELSE
       ILAYER1=SIZE(PT2,2)
       ILAYER2=0
    ENDIF
    !* historical 2L or 3L ISBA version
    DO JPATCH=1,NPATCH
      PT2(:,1:ILAYER1,JPATCH) = PT1(:,1:ILAYER1,JPATCH) 
      !* Possible LTEMP_ARP case
      IF(ILAYER2>0)THEN
         DO JL=ILAYER1+1,ILAYER2
           PT2(:,JL,JPATCH) = PT2(:,ILAYER1,JPATCH)
         ENDDO
      ENDIF
    END DO
    IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:INIT_FROM_REF_GRID',1,ZHOOK_HANDLE)
    RETURN
  END IF
END IF
!
!- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
!* 2. case with fine grid as input (general case)
!     ----------------------------
!
DO JPATCH=1,NPATCH
  ZD2(:,:) = 0.
  !
  ZD2(:,1) = PD2(:,1,JPATCH)/2.
  DO JL=2,SIZE(ZD2,2)
    ZD2(:,JL) = (PD2(:,JL-1,JPATCH)+PD2(:,JL,JPATCH)) /2.
  END DO
  !
  DO JL=1,SIZE(PT1,2)
    ZD1(:,JL) = PGRID1(JL)
  END DO
  !
  !* particular case for uniform initialization (case 'UNIF')
  !
  IF (CISBA=='DIF' .AND. SIZE(PT1,2)==3) THEN
    !* Warning, particular case: input grid is defined from output soil characteristics
    ZD1(:,1) = 0.
    ZD1(:,3) = ZD2(:,SIZE(ZD2,2))
    DO JL=1,NGROUND_LAYER
      WHERE (XROOTFRAC(:,JL,JPATCH)>0.) ZD1(:,2) = ZD2(:,JL)
    END DO
    ZD1(:,2) = MIN(0.99*ZD2(:,SIZE(ZD2,2)),ZD1(:,2))
  END IF
  !
  CALL INTERP_GRID(ZD1,PT1(:,:,JPATCH),ZD2,PT2(:,:,JPATCH))
END DO
IF (LHOOK) CALL DR_HOOK('MODI_PREP_HOR_ISBA_FIELD:INIT_FROM_REF_GRID',1,ZHOOK_HANDLE)
!
!- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
END SUBROUTINE INIT_FROM_REF_GRID
!-------------------------------------------------------------------------------------
!
END SUBROUTINE PREP_HOR_ISBA_FIELD
