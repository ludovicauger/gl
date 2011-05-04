MODULE MODI_ISBA_FLOOD_PROPERTIES
!
!
!
INTERFACE
!
!
      SUBROUTINE ISBA_FLOOD_PROPERTIES(PTA,PEXNA,PRHOA,PTG,PEXNS,PQA,PVMOD,      &
                                        PZREF,PUREF,PPS,PDIRCOSZW,PVEG,PLAI,      &
                                        PFFLOOD,PFFROZEN,PZ0_FLOOD,PFFG_NOSNOW,   &
                                        PFFV_NOSNOW) 
!                       
REAL, DIMENSION(:), INTENT(IN)       :: PTA   ! air temperature at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PQA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNA ! Exner function at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PRHOA ! air density at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PVMOD ! module of wind at atm. wind level
REAL, DIMENSION(:), INTENT(IN)       :: PZREF ! atm. level for temp. and humidity
REAL, DIMENSION(:), INTENT(IN)       :: PUREF ! atm. level for wind
REAL, DIMENSION(:), INTENT(IN)       :: PTG   ! Composite Temperature
REAL, DIMENSION(:), INTENT(IN)       :: PEXNS ! Exner function at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PPS   ! air pressure at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PDIRCOSZW ! orography slope cosine
REAL, DIMENSION(:), INTENT(IN)       :: PVEG  ! vegetation fraction
REAL, DIMENSION(:), INTENT(IN)       :: PLAI  ! leaf area index
REAL, DIMENSION(:), INTENT(IN)       :: PFFLOOD
REAL, DIMENSION(:), INTENT(IN)       :: PFFROZEN
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0_FLOOD! roughness length over floodplains
!
REAL, DIMENSION(:), INTENT(OUT)      :: PFFG_NOSNOW
REAL, DIMENSION(:), INTENT(OUT)      :: PFFV_NOSNOW
!
END SUBROUTINE ISBA_FLOOD_PROPERTIES
!
!
END INTERFACE
!
!
!
END MODULE MODI_ISBA_FLOOD_PROPERTIES
!
!
!     ############################################################################
      SUBROUTINE ISBA_FLOOD_PROPERTIES(PTA,PEXNA,PRHOA,PTG,PEXNS,PQA,PVMOD,      &
                                        PZREF,PUREF,PPS,PDIRCOSZW,PVEG,PLAI,      &
                                        PFFLOOD,PFFROZEN,PZ0_FLOOD,PFFG_NOSNOW,   &
                                        PFFV_NOSNOW) 
!     ############################################################################
!
!
!!****  *ISBA_FLOOD_PROPERTIES*  
!!
!!    PURPOSE
!!    -------
!      Calculate the Flood fractions, roughness length and albedo.  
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
!!	B. Decharme           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original      25/05/08 
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XTT, XG, XCPD
USE MODD_SNOW_PAR,   ONLY : XZ0SN, XZ0HSN
USE MODD_WATER_PAR,  ONLY : XALBSCA_WAT, XEMISWAT, XALBWATICE, XEMISWATICE 
!
USE MODI_SURFACE_RI
USE MODI_SURFACE_AERO_COND
USE MODI_SURFACE_CD
USE MODI_SURFACE_CDCH_1DARP
USE MODI_WIND_THRESHOLD
!
USE MODE_SURF_FLOOD_FRAC
USE MODE_THERMOS
!
USE MODD_SURF_ATM,    ONLY : LDRAG_COEF_ARP, XVCHRNK, XVZ0CM, XRIMAX
!
USE MODI_ALBEDO_TA96
USE MODI_PACK_SAME_RANK
USE MODI_UNPACK_SAME_RANK
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!                                        
REAL, DIMENSION(:), INTENT(IN)       :: PTA   ! air temperature at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PQA   ! air humidity at atm. level (kg/kg)
REAL, DIMENSION(:), INTENT(IN)       :: PEXNA ! Exner function at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PRHOA ! air density at atm. level
REAL, DIMENSION(:), INTENT(IN)       :: PVMOD ! module of wind at atm. wind level
REAL, DIMENSION(:), INTENT(IN)       :: PZREF ! atm. level for temp. and humidity
REAL, DIMENSION(:), INTENT(IN)       :: PUREF ! atm. level for wind
REAL, DIMENSION(:), INTENT(IN)       :: PTG   ! Composite Temperature
REAL, DIMENSION(:), INTENT(IN)       :: PEXNS ! Exner function at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PPS   ! air pressure at sea surface
REAL, DIMENSION(:), INTENT(IN)       :: PDIRCOSZW ! orography slope cosine
REAL, DIMENSION(:), INTENT(IN)       :: PVEG  ! vegetation fraction
REAL, DIMENSION(:), INTENT(IN)       :: PLAI  ! leaf area index
REAL, DIMENSION(:), INTENT(IN)       :: PFFLOOD
REAL, DIMENSION(:), INTENT(IN)       :: PFFROZEN
!
REAL, DIMENSION(:), INTENT(INOUT)    :: PZ0_FLOOD! roughness length over floodplains
!
REAL, DIMENSION(:), INTENT(OUT)      :: PFFG_NOSNOW
REAL, DIMENSION(:), INTENT(OUT)      :: PFFV_NOSNOW
!
!*      0.2    declarations of local variables
!
REAL, PARAMETER :: ZMISS = 0.0
!
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASK  ! mask to pack/unpack each variable
!
REAL, DIMENSION(:), ALLOCATABLE :: ZUSTAR2   ! square of friction velocity
REAL, DIMENSION(:), ALLOCATABLE :: ZAC       ! Aerodynamical conductance
REAL, DIMENSION(:), ALLOCATABLE :: ZRA       ! Aerodynamical resistance
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0HF     ! heat roughness length over floodplains
REAL, DIMENSION(:), ALLOCATABLE :: ZRI       ! Richardson number
REAL, DIMENSION(:), ALLOCATABLE :: ZQSAT     ! humidity at saturation
REAL, DIMENSION(:), ALLOCATABLE :: ZCD       ! heat drag coefficient
REAL, DIMENSION(:), ALLOCATABLE :: ZCDN      ! momentum drag coefficient
REAL, DIMENSION(:), ALLOCATABLE :: ZCH       ! neutral momentum drag coefficient
!
!*      0.3    declarations of local pack/unpack variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0_FLOOD
REAL, DIMENSION(:), ALLOCATABLE :: ZFFG_NOSNOW
REAL, DIMENSION(:), ALLOCATABLE :: ZFFV_NOSNOW
!
!*      0.4    declarations of local packing variables
!
REAL, DIMENSION(:), ALLOCATABLE :: ZVMOD     ! wind modulus
REAL, DIMENSION(:), ALLOCATABLE :: ZFFLOOD
REAL, DIMENSION(:), ALLOCATABLE :: ZFFROZEN
REAL, DIMENSION(:), ALLOCATABLE :: ZVEG
REAL, DIMENSION(:), ALLOCATABLE :: ZLAI
REAL, DIMENSION(:), ALLOCATABLE :: ZTG
REAL, DIMENSION(:), ALLOCATABLE :: ZPS
REAL, DIMENSION(:), ALLOCATABLE :: ZEXNS
REAL, DIMENSION(:), ALLOCATABLE :: ZEXNA
REAL, DIMENSION(:), ALLOCATABLE :: ZTA
REAL, DIMENSION(:), ALLOCATABLE :: ZQA
REAL, DIMENSION(:), ALLOCATABLE :: ZZREF
REAL, DIMENSION(:), ALLOCATABLE :: ZUREF
REAL, DIMENSION(:), ALLOCATABLE :: ZDIRCOSZW
REAL, DIMENSION(:), ALLOCATABLE :: ZPSNG
REAL, DIMENSION(:), ALLOCATABLE :: ZPSNV
!
INTEGER :: INI
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!       0.     Initializations
!              ---------------
!
IF (LHOOK) CALL DR_HOOK('MODI_ISBA_FLOOD_PROPERTIES:ISBA_FLOOD_PROPERTIES',0,ZHOOK_HANDLE)
WHERE(PFFLOOD(:)==0.0)PZ0_FLOOD(:) = XZ0SN
!
INI=COUNT(PFFLOOD(:)>0.0)
!
IF(INI>0)THEN
!        
  ALLOCATE(IMASK  (INI))
!  
  ALLOCATE(ZUSTAR2(INI))   
  ALLOCATE(ZAC    (INI))   
  ALLOCATE(ZRA    (INI)) 
  ALLOCATE(ZZ0HF  (INI))  
  ALLOCATE(ZRI    (INI))
  ALLOCATE(ZQSAT  (INI))
  ALLOCATE(ZCD    (INI))
  ALLOCATE(ZCDN   (INI))
  ALLOCATE(ZCH    (INI))
  ALLOCATE(ZPSNG  (INI))
  ALLOCATE(ZPSNV  (INI))
!
  ALLOCATE(ZZ0_FLOOD(INI))
  ALLOCATE(ZFFG_NOSNOW  (INI))
  ALLOCATE(ZFFV_NOSNOW  (INI))
!
  ALLOCATE(ZFFLOOD  (INI))
  ALLOCATE(ZFFROZEN (INI))
  ALLOCATE(ZVEG     (INI))
  ALLOCATE(ZLAI     (INI))
  ALLOCATE(ZVMOD    (INI))   
  ALLOCATE(ZTG      (INI))
  ALLOCATE(ZPS      (INI))
  ALLOCATE(ZEXNS    (INI))
  ALLOCATE(ZEXNA    (INI))
  ALLOCATE(ZTA      (INI))
  ALLOCATE(ZQA      (INI))
  ALLOCATE(ZZREF    (INI))
  ALLOCATE(ZUREF    (INI))
  ALLOCATE(ZDIRCOSZW(INI))
!
  CALL GET_1D_MASK(INI,SIZE(PFFLOOD(:)),PFFLOOD(:),IMASK(:))
!
  CALL PACK_SAME_RANK(IMASK(:),PZ0_FLOOD(:),ZZ0_FLOOD(:))
  CALL PACK_SAME_RANK(IMASK(:),PFFLOOD  (:),ZFFLOOD  (:))
  CALL PACK_SAME_RANK(IMASK(:),PFFROZEN (:),ZFFROZEN (:))
  CALL PACK_SAME_RANK(IMASK(:),PVEG     (:),ZVEG     (:))
  CALL PACK_SAME_RANK(IMASK(:),PLAI     (:),ZLAI     (:))
  CALL PACK_SAME_RANK(IMASK(:),PVMOD    (:),ZVMOD    (:))
  CALL PACK_SAME_RANK(IMASK(:),PTG      (:),ZTG      (:))
  CALL PACK_SAME_RANK(IMASK(:),PPS      (:),ZPS      (:))
  CALL PACK_SAME_RANK(IMASK(:),PEXNS    (:),ZEXNS    (:))
  CALL PACK_SAME_RANK(IMASK(:),PEXNA    (:),ZEXNA    (:))
  CALL PACK_SAME_RANK(IMASK(:),PTA      (:),ZTA      (:))
  CALL PACK_SAME_RANK(IMASK(:),PQA      (:),ZQA      (:))
  CALL PACK_SAME_RANK(IMASK(:),PZREF    (:),ZZREF    (:))
  CALL PACK_SAME_RANK(IMASK(:),PUREF    (:),ZUREF    (:))
  CALL PACK_SAME_RANK(IMASK(:),PDIRCOSZW(:),ZDIRCOSZW(:)) 
!
!-------------------------------------------------------------------------------
!
!       1.     Flood fractions without snow
!              ----------------------------
!
  ZPSNG(:)=0.0
  ZPSNV(:)=0.0
  ZFFG_NOSNOW(:) = FLOOD_FRAC_GROUND(ZPSNG,ZFFLOOD)
  ZFFV_NOSNOW(:) = FLOOD_FRAC_VEG(ZLAI,ZPSNV,ZFFLOOD)
!
!-------------------------------------------------------------------------------
!
!       2.     roughness length
!              ----------------
!
! * Wind threshold
!
  ZVMOD(:)=WIND_THRESHOLD(ZVMOD(:),ZUREF(:))
!
! * Saturated specified humidity near the water surface
!
  ZQSAT(:) = QSAT(ZTG(:),ZPS(:))
!
! * Richardson number (and possible limitation)
!
  CALL SURFACE_RI(ZTG,ZQSAT,ZEXNS,ZEXNA,ZTA,ZQA,  &
                   ZZREF,ZUREF,ZDIRCOSZW,ZVMOD,ZRI) 
!
  ZRI(:) = MIN(ZRI(:),XRIMAX)
!
! * Detection of flood ice
!
  WHERE(ZFFROZEN(:)==0.0)
        ZZ0HF(:) = ZZ0_FLOOD(:)
  ELSEWHERE
        ZZ0HF(:) = XZ0HSN
  END WHERE
!
! * Drag coefficient
!
  IF (LDRAG_COEF_ARP) THEN
 
     CALL SURFACE_CDCH_1DARP(ZZREF, ZZ0_FLOOD, ZZ0HF, ZVMOD, ZTA, ZTG, &
                              ZQA, ZQSAT, ZCD, ZCDN, ZCH                ) 
!
! * Calculate the roughness length over floodplains according to Charnock's expression.
!
     ZUSTAR2(:) = ZCD(:)*ZVMOD(:)*ZVMOD(:)
     WHERE(ZFFROZEN(:)==0.0)
           ZZ0_FLOOD(:) = XVCHRNK * ZUSTAR2(:) / XG + XVZ0CM * ZCD(:) / ZCDN(:)
     ELSEWHERE
           ZZ0_FLOOD(:) = XZ0SN
     END WHERE

  ELSE
!
     CALL SURFACE_CD(ZRI, ZZREF, ZUREF, ZZ0_FLOOD, ZZ0HF, ZCD, ZCDN)
!
! * Calculate the roughness length over floodplains according to Charnock's expression.
!
     ZUSTAR2(:) = ZCD(:)*ZVMOD(:)*ZVMOD(:)
!
     WHERE(ZFFROZEN(:)==0.0)
           ZZ0_FLOOD(:) = XVCHRNK * ZUSTAR2(:) / XG + XVZ0CM * ZCD(:) / ZCDN(:)
     ELSEWHERE
           ZZ0_FLOOD(:) = XZ0SN
     END WHERE
!
  ENDIF
!
  CALL UNPACK_SAME_RANK(IMASK(:),ZZ0_FLOOD(:),PZ0_FLOOD(:),XZ0SN)
!
  CALL UNPACK_SAME_RANK(IMASK(:),ZFFG_NOSNOW(:),PFFG_NOSNOW(:),ZMISS)
  CALL UNPACK_SAME_RANK(IMASK(:),ZFFV_NOSNOW(:),PFFV_NOSNOW(:),ZMISS)
!  
  DEALLOCATE(ZVMOD  )   
  DEALLOCATE(ZUSTAR2)   
  DEALLOCATE(ZAC    )   
  DEALLOCATE(ZRA    ) 
  DEALLOCATE(ZZ0HF  )  
  DEALLOCATE(ZRI    )
  DEALLOCATE(ZQSAT  )
  DEALLOCATE(ZCD    )
  DEALLOCATE(ZCDN   )
  DEALLOCATE(ZCH    )
  DEALLOCATE(ZPSNG  )
  DEALLOCATE(ZPSNV  )
!
  DEALLOCATE(ZZ0_FLOOD)
  DEALLOCATE(ZFFG_NOSNOW     )
  DEALLOCATE(ZFFV_NOSNOW     )
!
  DEALLOCATE(ZFFLOOD  )
  DEALLOCATE(ZVEG     )
  DEALLOCATE(ZTG      )
  DEALLOCATE(ZPS      )
  DEALLOCATE(ZEXNS    )
  DEALLOCATE(ZEXNA    )
  DEALLOCATE(ZTA      )
  DEALLOCATE(ZQA      )
  DEALLOCATE(ZZREF    )
  DEALLOCATE(ZUREF    )
  DEALLOCATE(ZDIRCOSZW)
!
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_ISBA_FLOOD_PROPERTIES:ISBA_FLOOD_PROPERTIES',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE ISBA_FLOOD_PROPERTIES
