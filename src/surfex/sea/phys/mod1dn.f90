MODULE MODI_MOD1D_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
  INTERFACE 
    SUBROUTINE MOD1D_n(PTIME,PLW,PSCA_SW,PDIR_SW,&
         &PSFTH,PSFTQ,PSFU,PSFV,PRAIN,PSST)
!
REAL                ,INTENT(IN)       :: PTIME   ! current time since midnight in second
REAL, DIMENSION(:)  ,INTENT(IN)       :: PLW     ! longwave radiation on horizontal surface (W/m2)
REAL, DIMENSION(:,:),INTENT(IN)       :: PSCA_SW ! diffuse solar radiation on horizontal surface (W/m2)
REAL, DIMENSION(:,:),INTENT(IN)       :: PDIR_SW ! direct solar radiation on horizontal surface (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTH   ! flux of heat (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTQ   ! flux of water vapor (kg/m2/s)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFU    ! zonal stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFV    ! meridian stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PRAIN   ! liquid precipitation (kg/s/m2)
!
REAL, DIMENSION(:)  ,INTENT(INOUT)    :: PSST    ! sea surface temperature (K)
!
    END SUBROUTINE MOD1D_n
  END INTERFACE 
END MODULE MODI_MOD1D_n
!############################################################################
    SUBROUTINE MOD1D_n(PTIME,PLW,PSCA_SW,PDIR_SW,&
         &PSFTH,PSFTQ,PSFU,PSFV,PRAIN,PSST)
    USE PARKIND1, ONLY : JPRB
    USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################################
!
!!****  *MOD1D_n*  
!!
!!    PURPOSE
!!    -------
!     Source that exchanges Fluxes and SST between SURFEX (coupling_seaflux) 
!     and the oceanic 1D model in TKE eqations (mixtl_n) 
!     
!!**  METHOD
!!    ------
!     Change turbulent fluxes in solar, non solar, and fresh water fluxes 
!     with the oceanic convention for orientation of fluxes
!     The stress of wind is exchange between SURFEX and TKE model
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!     C. Lebeaupin  *Météo-France* 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original     02/2008
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS
USE MODD_OCEAN_CSTS
USE MODD_OCEAN_n, ONLY : XSEATEND, LPROGSST, NOCTCOUNT, XSEAHMO
USE MODD_SEAFLUX_n
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODI_MIXTL_n
USE MODI_DIAG_INLINE_OCEAN_n
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL                ,INTENT(IN)       :: PTIME   ! current time since midnight in second
REAL, DIMENSION(:)  ,INTENT(IN)       :: PLW     ! longwave radiation on horizontal surface (W/m2)
REAL, DIMENSION(:,:),INTENT(IN)       :: PSCA_SW ! diffuse solar radiation on horizontal surface (W/m2)
REAL, DIMENSION(:,:),INTENT(IN)       :: PDIR_SW ! direct solar radiation on horizontal surface (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTH   ! flux of heat (W/m2)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFTQ   ! flux of water vapor (kg/m2/s)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFU    ! zonal stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PSFV    ! meridian stress (Pa)
REAL, DIMENSION(:)  ,INTENT(IN)       :: PRAIN   ! liquid precipitation (kg/s/m2)
!
REAL, DIMENSION(:)  ,INTENT(INOUT)    :: PSST    ! sea surface temperature (K)
!
!*      0.2    declarations of local variables
!
INTEGER :: JPT
INTEGER :: ITIME,NOCEAN_STEP
REAL, DIMENSION(SIZE(PSFTH)) :: ZFSOL,ZFNSOL !total solar and non-solar fluxes (W/m2)
REAL, DIMENSION(SIZE(PSFTH)) :: ZSFTEAU      !fresh water flux(kg/m2/s)
REAL, DIMENSION(SIZE(PSFTH)) :: ZLV          !latent heat
!
REAL, ALLOCATABLE, DIMENSION(:) :: ZSEATEMP     !surface temperature (K)
!
LOGICAL :: GCALLMIXT, GTIMEOK
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MOD1D_N',0,ZHOOK_HANDLE)
ALLOCATE(ZSEATEMP(SIZE(PSFTH)))
!
ITIME=INT(PTIME)
NOCEAN_STEP=INT(XOCEAN_TSTEP)
!
GTIMEOK=(MOD(ITIME,NOCEAN_STEP)==0)
GCALLMIXT=((MOD(ITIME,NOCEAN_STEP)==0).AND.(NOCTCOUNT>0))
!
!Call 1D model if ptime proportional to the oceanic model time step
!
IF (GCALLMIXT) THEN
!
!       1.     Initializations
!________________________________________________________________________
!Computation of solar, non solar and fresh water fluxes
  DO JPT=1,SIZE(PSFTH)
    ZFSOL(JPT)=(SUM(PDIR_SW(JPT,:))+SUM(PSCA_SW(JPT,:)))/(XRHOSW*XCPSW)
    IF (PSST(JPT)<=(XTT-2)) THEN
      ZFNSOL(JPT)=(-PLW(JPT)-PSFTH(JPT)-(XLSTT*PSFTQ(JPT)))/(XRHOSW*XCPSW)
      ZSFTEAU(JPT)=PSFTQ(JPT)/XRHOSWREF
    ELSE
      ZLV(JPT)=XLVTT+(XCPV-XCL)*(PSST(JPT)-XTT)
      ZFNSOL(JPT)=(-PLW(JPT)-PSFTH(JPT)-(ZLV(JPT)*PSFTQ(JPT)))/(XRHOSW*XCPSW)
      ZSFTEAU(JPT)=(PSFTQ(JPT)-PRAIN(JPT))/XRHOSWREF
    ENDIF
  ENDDO
!__________________________________________________________________________
!
!        2. Call oceanic TKE model
!           ----------------------
!
  CALL MIXTL_n(ZFSOL,ZFNSOL,ZSFTEAU,PSFU,PSFV,ZSEATEMP)
!
ENDIF 
!---------------------------------------------------------------------------
!        3. Coupling with SURFEX by SST (and relative wind) evolution
!
IF ((GCALLMIXT).AND.(LPROGSST)) THEN 
  PSST(:)=ZSEATEMP(:)
  !WRITE(0,*) '**SST CHANGED FOR THE ',NOCTCOUNT,'TIME BY FIRST LEVEL OCEANIC MODEL TEMPERATURE AT ', ITIME,' s **'
ENDIF
!
IF (GTIMEOK) THEN
  CALL DIAG_INLINE_OCEAN_n
  NOCTCOUNT=NOCTCOUNT+1
ENDIF
!
DEALLOCATE(ZSEATEMP)
!!-------------------------------------------------------------------------------
!!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MOD1D_N',1,ZHOOK_HANDLE)
END SUBROUTINE MOD1D_n
