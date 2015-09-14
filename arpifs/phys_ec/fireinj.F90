SUBROUTINE FIREINJ(YDGEOMETRY,YDSURF,KIDIA  , KFDIA , KLON, KLEV, KSTGLO, KTRAC, KCHEM, KFLDX, KLEVX, PDELP, PAPHIF, &
      & PFLUX ,PTENC,PINJF, PBLH, PCO2F, PCH4F, PEXTRA) 

!* DESCRIPTION 
!     ----------
!   Injection of raised emissions for biomass burning emissions 
!   For reactive and greenhouse gases
!   change tendency at prescribed level, set flux to zero (GRG) or 
!   take away fire contribution to surface flux (GHG)
!
!* INTERFACE.
!  ----------
!     *FIREINJ* is called from callpar *.
! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! KTRAC  :  Number of GFL tracer fields
! PAPHIF(KLON,KLEV)            : Geopotential on full levels 
! PCEN(KLON,KLEV,KTRAC)        : Mass mixing ratio   (kg/kg)
! PFLUX(KLON)                  : Surface emissions in kg/m2 
! PINJF(KLON)         : Height of maximum injection for biomass burning sources (m)
! PBLH(KLON)          : Boundary layer Height

! OUTPUTS:
! -------
! PTENC  (KLON,KLEV,NCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS BECAUSE OF EMISSION(kg/kg s-1)
! PFLUX(KLON)                  : Surface emissions in kg/m2 
!
!
!     AUTHOR.
!     -------
!        SAMUEL REMY  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2013-09-26
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL  , ONLY : YGFL
USE YOMGRIB   , ONLY : NGRBGHG
USE YOMRIP   , ONLY : YRRIP
USE YOMCST   , ONLY : RG, RDAY , RPI, RA
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMCHEM  , ONLY : YRCHEM, IEXTR_EM
USE YOMPHY2  , ONLY : YRPHY2
USE YOMLEG    ,ONLY : YRCSGLEG



IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV, KTRAC, KFLDX, KLEVX
INTEGER(KIND=JPIM),INTENT(IN) :: KCHEM(YGFL%NCHEM)
INTEGER(KIND=JPIM),INTENT(IN) :: KSTGLO
REAL(KIND=JPRB) ,INTENT(IN)   :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PAPHIF(KLON,KLEV) 
REAL(KIND=JPRB),INTENT(IN)    :: PINJF(KLON) 
REAL(KIND=JPRB),INTENT(IN)    :: PBLH(KLON) 
REAL(KIND=JPRB),INTENT(IN)    :: PCO2F(KLON) 
REAL(KIND=JPRB),INTENT(IN)    :: PCH4F(KLON) 
REAL(KIND=JPRB),INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC) 
REAL(KIND=JPRB),INTENT(INOUT) :: PFLUX(KLON,KTRAC) 
REAL(KIND=JPRB),INTENT(INOUT) :: PEXTRA(KLON,KLEVX,KFLDX)
!
!*       0.5   LOCAL VARIABLES
!              ---------------
INTEGER(KIND=JPIM) :: JK, JL, JT 
INTEGER(KIND=JPIM) :: ILINJ1, ILINJ2, IX(1)
INTEGER(KIND=JPIM) :: ITRAC, ICO2, ICH4
INTEGER(KIND=JPIM) :: INDLAT(KLON)
REAL(KIND=JPRB) :: ZDELP  
REAL(KIND=JPRB) :: ZHOOK_HANDLE  
INTEGER(KIND=JPIM) :: IGLGLO
REAL(KIND=JPRB)    :: ZDIST(KLON), ZGDLAT(KLON), ZGDLON(KLON)
REAL(KIND=JPRB)    :: ZRAD2DEG, Z1GP, ZGRDLON(KLON),ZDLAT
REAL(KIND=JPRB)    :: ZLOCALTIM   , ZDIURN(KLON), ZDLON, ZA, ZC, ZDEGRAD
REAL(KIND=JPRB)    :: ZGLAT(KLON), ZGLON(KLON), ZLAT, Z_PGELAM(KLON)





!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('FIREINJ',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NGHG=>YGFL%NGHG, YCHEM=>YGFL%YCHEM, &
 & YGHG=>YGFL%YGHG, &
 & LCHEM_DIA=>YRCHEM%LCHEM_DIA, &
 & NDGLG=>YDDIM%NDGLG, &
 & NLOENG=>YDGEM%NLOENG, &
 & NGLOBALAT=>YDMP%NGLOBALAT, &
 & RHGMT=>YRRIP%RHGMT, &
 & YSD_VF=>YDSURF%YSD_VF, &
 & TSPHY=>YRPHY2%TSPHY)

! Diurnal cycle

ZRAD2DEG= 180._JPRB/RPI

DO JL=KIDIA,KFDIA
  IGLGLO=NGLOBALAT(KSTGLO+JL-1)
  INDLAT(JL)=IGLGLO
  Z1GP=1.0_JPRB/REAL(NLOENG(IGLGLO),JPRB)
  ZDLON=Z1GP*2.0_JPRB*RPI      ! distance in radians between longitude points on a given latitude line
  ZGRDLON(JL)=ZDLON
  ZLAT=ASIN(YRCSGLEG%RMU(IGLGLO))             ! latitude in radians
  ZA=COS(ZLAT)*SIN(ZDLON/2.0_JPRB)
  ZC=2.0_JPRB * ASIN( MIN(1.0_JPRB,ZA) )
  ZDIST(JL)=RA * ZC /1000.0_JPRB      ! distance in km between longitude points on a given latitude line

  ZGLON(JL)=Z_PGELAM(JL)*ZDEGRAD
  ZGLAT(JL)=ZLAT*ZDEGRAD
  ZGDLAT(JL)=ZDLAT
  ZGDLON(JL)=360._JPRB*Z1GP

  ZLOCALTIM =RHGMT + ZGLON(JL)/360._JPRB*RDAY
  ZDIURN(JL)=COS( ((ZLOCALTIM-54000._JPRB)/RDAY) * 2._JPRB*RPI)+1._JPRB
ENDDO



! for a list of species with biomass burning emissions
JT = -999_JPIM

!-----------------------------------------------------------------------
!----------------For Reactive Gases-------------------------------------
!-----------------------------------------------------------------------

!WRITE(NULERR,*) 'MAXINJ=',MAXVAL(PINJF(KIDIA:KFDIA)),'MAXPBL=',MAXVAL(PBLH(KIDIA:KFDIA))
IF (NCHEM > 0) THEN
 DO JT = 1, NCHEM
  IF ((TRIM(YCHEM(JT)%CNAME) == 'CO' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'NO' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'SO2' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'CH3OH' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'ETHOH' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'C3H6' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'C3H8' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'TERP' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'ISOP' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'CH2O' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'NH3' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'DMS' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'C2H6' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'PAR' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'OLE' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'ETH' ) .OR. &
    &   (TRIM(YCHEM(JT)%CNAME) == 'ALD2' )) THEN
    !WRITE(NULERR,*)' FIREINJGRG JT=',JT
    DO JL=KIDIA,KFDIA
      IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
        IX=MINLOC( ABS( (PAPHIF(JL,1:KLEV)-PAPHIF(JL,KLEV))/RG - PINJF(JL)))
        ILINJ1=IX(1)-1
        ILINJ2=ILINJ1
        ! calculate total detltap over injected levels 
        ZDELP=0.0_JPRB
        DO JK = ILINJ1, ILINJ2
             ZDELP = ZDELP + PDELP(JL,JK)
        ENDDO
        DO JK = ILINJ1, ILINJ2
           PTENC(JL,JK,KCHEM(JT)) = PTENC(JL,JK,KCHEM(JT)) - PFLUX(JL,KCHEM(JT)) * RG * ZDIURN(JL) / ZDELP
        ENDDO
        ! CHEM diagnostic
        IF (LCHEM_DIA) THEN
          PEXTRA(JL,JT,IEXTR_EM)= PEXTRA(JL,JT,IEXTR_EM) - PFLUX(JL,KCHEM(JT)) * TSPHY
        ENDIF
        ! set surface fluc to zero 
        PFLUX(JL,KCHEM(JT)) = 0.0_JPRB
      ENDIF
    ENDDO
  ENDIF
 ENDDO
ENDIF


!-----------------------------------------------------------------------
!----------------For Greenhouse Gases-----------------------------------
!-----------------------------------------------------------------------

IF (NGHG > 0) THEN
 ITRAC=0
 ICO2=0
 ICH4=0

 DO JT=1,NGHG
  ITRAC=ITRAC+1
  IF(YGHG(JT)%IGRBCODE == NGRBGHG(1)) ICO2=ITRAC
  IF(YGHG(JT)%IGRBCODE == NGRBGHG(2)) ICH4=ITRAC
 ENDDO

!----------------CO2-----------------------------------

 IF (YSD_VF%YCO2F%LSET) THEN
  DO JL=KIDIA,KFDIA
    IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
      IX=MINLOC( ABS( (PAPHIF(JL,1:KLEV)-PAPHIF(JL,KLEV))/RG - PINJF(JL)))
      ILINJ1=IX(1)-1
      ILINJ2=ILINJ1
      ! calculate total detltap over injected levels 
      ZDELP=0.0_JPRB
      DO JK = ILINJ1, ILINJ2
           ZDELP = ZDELP + PDELP(JL,JK)
      ENDDO
      DO JK = ILINJ1, ILINJ2
         PTENC(JL,JK,ICO2) = PTENC(JL,JK,ICO2) - PCO2F(JL) * RG * ZDIURN(JL) / ZDELP
      ENDDO
     ELSE
       ZDELP=0.0_JPRB
       DO JK = KLEV-3, KLEV-2
          ZDELP = ZDELP + PDELP(JL,JK)
       ENDDO
       DO JK = KLEV-3, KLEV-2
         PTENC(JL,JK,ICH4) = PTENC(JL,JK,ICH4) - PCH4F(JL) * RG *ZDIURN(JL) / ZDELP
       ENDDO
     ENDIF
     ! withdraw fire contribution to surface flux
      PFLUX(JL,ICO2)=PFLUX(JL,ICO2) + PCO2F(JL)
  ENDDO
 ENDIF

!----------------CH4-----------------------------------

 IF (YSD_VF%YCH4F%LSET) THEN
  DO JL=KIDIA,KFDIA
    IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
      IX=MINLOC( ABS( (PAPHIF(JL,1:KLEV)-PAPHIF(JL,KLEV))/RG - PINJF(JL)))
      ILINJ1=IX(1)-1
      ILINJ2=ILINJ1
      ! calculate total detltap over injected levels 
      ZDELP=0.0_JPRB
      DO JK = ILINJ1, ILINJ2
           ZDELP = ZDELP + PDELP(JL,JK)
      ENDDO
      DO JK = ILINJ1, ILINJ2
         PTENC(JL,JK,ICH4) = PTENC(JL,JK,ICH4) - PCH4F(JL) * RG * ZDIURN(JL) / ZDELP
      ENDDO
    ELSE
       ZDELP=0.0_JPRB
       DO JK = KLEV-3, KLEV-2
          ZDELP = ZDELP + PDELP(JL,JK)
       ENDDO
       DO JK = KLEV-3, KLEV-2
         PTENC(JL,JK,ICH4) = PTENC(JL,JK,ICH4) - PCH4F(JL) * RG * ZDIURN(JL)/ ZDELP
       ENDDO
    ENDIF
    ! withdraw fire contribution to surface flux
    PFLUX(JL,ICH4)=PFLUX(JL,ICH4) + PCH4F(JL)
  ENDDO
 ENDIF
ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('FIREINJ',1,ZHOOK_HANDLE )
END SUBROUTINE FIREINJ

