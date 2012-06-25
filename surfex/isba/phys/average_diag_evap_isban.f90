!#############################
SUBROUTINE AVERAGE_DIAG_EVAP_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#############################
!
!
!!****  *AVERAGE_DIAG_EVAP_ISBA_n*  
!!
!!    PURPOSE
!!    -------
!      Average the cumulated diagnostics from all ISBA tiles
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	P. Le Moigne           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    11/03
!!      B. Decharme 2008  New diag for the water budget
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE MODD_ISBA_n,         ONLY : XPATCH
USE MODD_DIAG_EVAP_ISBA_n, ONLY : XRNC, XAVG_RNC, XHC, XAVG_HC,                &
                                XLEC, XAVG_LEC, XGFLUXC, XAVG_GFLUXC,          &
                                XLEG, XLEGC, XAVG_LEG, XAVG_LEGC,              &
                                XLEGI, XLEGIC, XAVG_LEGI, XAVG_LEGIC,          &
                                XLEV, XLEVC, XAVG_LEV, XAVG_LEVC,              &
                                XLES, XLESC, XAVG_LES, XAVG_LESC,              &
                                XLER, XLERC, XAVG_LER, XAVG_LERC,              &
                                XLETR, XLETRC, XAVG_LETR, XAVG_LETRC,          &
                                XEVAP, XEVAPC, XAVG_EVAP, XAVG_EVAPC,          &
                                XDRAIN, XDRAINC, XAVG_DRAIN, XAVG_DRAINC,      &
                                XRUNOFF, XRUNOFFC, XAVG_RUNOFF, XAVG_RUNOFFC,  &
                                XMELT, XMELTC, XAVG_MELT, XAVG_MELTC,          &
                                LSURF_EVAP_BUDGET, LSURF_BUDGETC,              &
                                XHORT, XHORTC, XAVG_HORT, XAVG_HORTC,          &
                                XDRIP, XDRIPC, XAVG_DRIP, XAVG_DRIPC,          &
                                XIFLOOD, XIFLOODC, XAVG_IFLOOD, XAVG_IFLOODC,  & 
                                XPFLOOD, XPFLOODC, XAVG_PFLOOD, XAVG_PFLOODC,  &                                
                                XLE_FLOOD, XLE_FLOODC, XAVG_LE_FLOOD,          &
                                XAVG_LE_FLOODC
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
!*      0.2    declarations of local variables
!
INTEGER :: JPATCH ! tile loop counter
REAL, DIMENSION(:), ALLOCATABLE :: ZSUMPATCH
!-------------------------------------------------------------------------------
!
!       0.     Initialization
!              --------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_EVAP_ISBA_N',0,ZHOOK_HANDLE)
ALLOCATE(ZSUMPATCH(SIZE(XPATCH,1)))
ZSUMPATCH(:) = 0.
DO JPATCH=1,SIZE(XPATCH,2)
  ZSUMPATCH(:) = ZSUMPATCH(:) + XPATCH(:,JPATCH)
END DO
!
!       1.     Surface Energy fluxes
!              -----------------------
!
IF (LSURF_EVAP_BUDGET) THEN
   XAVG_LEG(:)   = 0.
   XAVG_LEGI(:)  = 0.
   XAVG_LEV(:)   = 0.
   XAVG_LES(:)   = 0.
   XAVG_LER(:)   = 0.
   XAVG_LETR(:)  = 0.
   XAVG_EVAP(:)  = 0.
   XAVG_DRAIN(:) = 0.
   XAVG_RUNOFF(:)= 0.
   XAVG_HORT(:)  = 0.
   XAVG_DRIP(:)  = 0.
   XAVG_MELT(:)  = 0.
   XAVG_IFLOOD(:)= 0.
   XAVG_PFLOOD(:)= 0.
   XAVG_LE_FLOOD(:)= 0.

  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
! Latent heat of evaporation over the ground
!
      XAVG_LEG(:)  = XAVG_LEG(:) + XPATCH(:,JPATCH) * XLEG(:,JPATCH)
!
! Surface soil ice sublimation
!
      XAVG_LEGI(:) = XAVG_LEGI(:) + XPATCH(:,JPATCH) * XLEGI(:,JPATCH)
!
! Latent heat of evaporation over vegetation
!
      XAVG_LEV(:)  = XAVG_LEV(:) + XPATCH(:,JPATCH) * XLEV(:,JPATCH)
!
! Latent heat of evaporation over snow
!
      XAVG_LES(:)  = XAVG_LES(:) + XPATCH(:,JPATCH) * XLES(:,JPATCH)
!
! Evaporation from canopy water interception
!
      XAVG_LER(:)  = XAVG_LER(:) + XPATCH(:,JPATCH) * XLER(:,JPATCH)
!
! Evapotranspiration of the vegetation
!
      XAVG_LETR(:)  = XAVG_LETR(:) + XPATCH(:,JPATCH) * XLETR(:,JPATCH)
!
! Evapotranspiration
!
      XAVG_EVAP(:)  = XAVG_EVAP(:) + XPATCH(:,JPATCH) * XEVAP(:,JPATCH)
!
! Soil drainage flux
!
      XAVG_DRAIN(:)  = XAVG_DRAIN(:) + XPATCH(:,JPATCH) * XDRAIN(:,JPATCH)
!
! Supersaturation runoff
!
      XAVG_RUNOFF(:) = XAVG_RUNOFF(:) + XPATCH(:,JPATCH) * XRUNOFF(:,JPATCH)
!
! Horton runoff
!
      XAVG_HORT(:)  = XAVG_HORT(:) + XPATCH(:,JPATCH) * XHORT(:,JPATCH)
!
! Vegetation dripping
!
      XAVG_DRIP(:)  = XAVG_DRIP(:) + XPATCH(:,JPATCH) * XDRIP(:,JPATCH)
!      
! Snow melt
!
      XAVG_MELT(:)  = XAVG_MELT(:) + XPATCH(:,JPATCH) * XMELT(:,JPATCH)
!      
! Flood infiltartion
!
     XAVG_IFLOOD(:) = XAVG_IFLOOD(:) + XPATCH(:,JPATCH) * XIFLOOD(:,JPATCH)
!      
! Precipitation intercepted by the floodplains
!     
     XAVG_PFLOOD(:) = XAVG_PFLOOD(:) + XPATCH(:,JPATCH) * XPFLOOD(:,JPATCH)
!      
! Floodplains evaporation
!     
     XAVG_LE_FLOOD(:) = XAVG_LE_FLOOD(:) + XPATCH(:,JPATCH) * XLE_FLOOD(:,JPATCH)
!
    END WHERE
  END DO
END IF
!
!
!       2.     Surface Cumulated Energy fluxes
!              -------------------------------
!
IF (LSURF_BUDGETC) THEN
   XAVG_RNC(:)     = 0.
   XAVG_HC(:)      = 0.
   XAVG_LEC(:)     = 0.
   XAVG_GFLUXC(:)  = 0.
   XAVG_LEGC(:)    = 0.
   XAVG_LEGIC(:)   = 0.
   XAVG_LEVC(:)    = 0.
   XAVG_LESC(:)    = 0.
   XAVG_LERC(:)    = 0.
   XAVG_LETRC(:)   = 0.
   XAVG_EVAPC(:)   = 0.
   XAVG_DRAINC(:)  = 0.
   XAVG_RUNOFFC(:) = 0.
   XAVG_HORTC(:)   = 0.
   XAVG_DRIPC(:)   = 0.
   XAVG_MELTC(:)   = 0.  
   XAVG_IFLOODC(:) = 0.
   XAVG_PFLOODC(:) = 0.
   XAVG_LE_FLOODC(:)= 0.

  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
! Net radiation
!
      XAVG_RNC(:)  = XAVG_RNC(:) + XPATCH(:,JPATCH) * XRNC(:,JPATCH)
!
! Sensible heat flux
!
      XAVG_HC(:)  = XAVG_HC(:) + XPATCH(:,JPATCH) * XHC(:,JPATCH)
!
! Latent heat flux
!
      XAVG_LEC(:)  = XAVG_LEC(:) + XPATCH(:,JPATCH) * XLEC(:,JPATCH)
!
! Storage flux
!
      XAVG_GFLUXC(:)  = XAVG_GFLUXC(:) + XPATCH(:,JPATCH) * XGFLUXC(:,JPATCH)
!
! Latent heat of evaporation over the ground
!
      XAVG_LEGC(:)  = XAVG_LEGC(:) + XPATCH(:,JPATCH) * XLEGC(:,JPATCH)
!
! Surface soil ice sublimation
!
      XAVG_LEGIC(:)  = XAVG_LEGIC(:) + XPATCH(:,JPATCH) * XLEGIC(:,JPATCH)
!
! Latent heat of evaporation over vegetation
!
      XAVG_LEVC(:)  = XAVG_LEVC(:) + XPATCH(:,JPATCH) * XLEVC(:,JPATCH)
!
! Latent heat of evaporation over snow
!
      XAVG_LESC(:)  = XAVG_LESC(:) + XPATCH(:,JPATCH) * XLESC(:,JPATCH)
!
! Evaporation from canopy water interception
!
      XAVG_LERC(:)  = XAVG_LERC(:) + XPATCH(:,JPATCH) * XLERC(:,JPATCH)
!
! Evapotranspiration of the vegetation
!
      XAVG_LETRC(:)  = XAVG_LETRC(:) + XPATCH(:,JPATCH) * XLETRC(:,JPATCH)
!
! Evapotranspiration
!
      XAVG_EVAPC(:)  = XAVG_EVAPC(:) + XPATCH(:,JPATCH) * XEVAPC(:,JPATCH)
!
! Soil drainage flux
!
      XAVG_DRAINC(:)  = XAVG_DRAINC(:) + XPATCH(:,JPATCH) * XDRAINC(:,JPATCH)
!
! Supersaturation runoff
!
      XAVG_RUNOFFC(:)  = XAVG_RUNOFFC(:) + XPATCH(:,JPATCH) * XRUNOFFC(:,JPATCH)
!
! Horton runoff
!
      XAVG_HORTC(:)  = XAVG_HORTC(:) + XPATCH(:,JPATCH) * XHORTC(:,JPATCH)
!
! Vegetation dripping
!
      XAVG_DRIPC(:)  = XAVG_DRIPC(:) + XPATCH(:,JPATCH) * XDRIPC(:,JPATCH)
!      
! Snow melt
!
      XAVG_MELTC(:)  = XAVG_MELTC(:) + XPATCH(:,JPATCH) * XMELTC(:,JPATCH)
!      
! Flood infiltartion
!
     XAVG_IFLOODC(:) = XAVG_IFLOODC(:) + XPATCH(:,JPATCH) * XIFLOODC(:,JPATCH)
!      
! Precipitation intercepted by the floodplains
!     
     XAVG_PFLOODC(:) = XAVG_PFLOODC(:) + XPATCH(:,JPATCH) * XPFLOODC(:,JPATCH)
!      
! Floodplains evaporation
!     
     XAVG_LE_FLOODC(:) = XAVG_LE_FLOODC(:) + XPATCH(:,JPATCH) * XLE_FLOODC(:,JPATCH)
!      
    END WHERE
  END DO
END IF
!
DEALLOCATE(ZSUMPATCH)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_EVAP_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE AVERAGE_DIAG_EVAP_ISBA_n
