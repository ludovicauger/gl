!     ######spl
    MODULE MODI_UPDATE_RAD_ISBA_n
!   #############################
!
INTERFACE
!
SUBROUTINE UPDATE_RAD_ISBA_n(HSNOW,PZENITH,PSW_BANDS,PVEG,PLAI,PZ0,      &
                              PALBNIR,PALBVIS,PALBUV,PEMIS,               &
                              PDIR_ALB_WITH_SNOW,PSCA_ALB_WITH_SNOW,PEMIST) 
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=3),       INTENT(IN)   :: HSNOW
!
REAL, DIMENSION(:),     INTENT(IN)   :: PZENITH   ! Zenithal angle at t+1
REAL, DIMENSION(:),     INTENT(IN)   :: PSW_BANDS ! mean wavelength of each shortwave band (m)
REAL, DIMENSION(:,:),   INTENT(IN)   :: PVEG      ! Vegetation fraction at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PLAI      ! leaf area index at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PZ0       ! roughness length at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR   ! near-infra-red albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS   ! visible albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV    ! UV albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PEMIS     ! emissivity (soil+vegetation) at t+1
!
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PDIR_ALB_WITH_SNOW ! Total direct albedo at t+1
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PSCA_ALB_WITH_SNOW ! Total diffuse albedo at t+1
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PEMIST             ! Total emissivity at t+1
!
END SUBROUTINE UPDATE_RAD_ISBA_n
!
!
END INTERFACE
!
!
END MODULE MODI_UPDATE_RAD_ISBA_n
!     ####################################################################
SUBROUTINE UPDATE_RAD_ISBA_n(HSNOW,PZENITH,PSW_BANDS,PVEG,PLAI,PZ0,      &
                              PALBNIR,PALBVIS,PALBUV,PEMIS,               &
                              PDIR_ALB_WITH_SNOW,PSCA_ALB_WITH_SNOW,PEMIST) 
!     ####################################################################
!
!!****  *UPDATE_RAD_ISBA_n * - Calculate snow/flood fraction, dir/dif albedo
!!                             and emissivity at t+1 in order to close the 
!!                             energy budget between the atmospheric model 
!!                             and surfex  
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
!!     B. Decharme 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    09/2009
!!------------------------------------------------------------------
!
USE MODD_TYPE_SNOW
!
USE MODD_ISBA_n,    ONLY : NSIZE_NATURE_P,NR_NATURE_P,      &
                            NPATCH,                          &
                            LFLOOD,XTG,TSNOW,XPSNG,XPSNV_A,  &
                            XPSNV,XPSN,XFFLOOD,XFF,XFFG,XFFV,&
                            XALBF,XEMISF,XDIR_ALB_WITH_SNOW, &
                            XSCA_ALB_WITH_SNOW,XFFROZEN 
!
USE MODD_CSTS,      ONLY : XTT
USE MODD_SURF_PAR,  ONLY : XUNDEF
USE MODD_SNOW_PAR,  ONLY : XRHOSMIN_ES,XRHOSMAX_ES,XSNOWDMIN,XEMISSN
USE MODD_WATER_PAR, ONLY : XALBSCA_WAT, XEMISWAT, XALBWATICE, XEMISWATICE 
!
USE MODE_SURF_FLOOD_FRAC
USE MODE_SURF_SNOW_FRAC      
!
USE MODI_ALBEDO_TA96
USE MODI_ALBEDO_FROM_NIR_VIS
USE MODI_PACK_SAME_RANK
USE MODI_UNPACK_SAME_RANK
USE MODI_ISBA_SNOW_FRAC
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=3),       INTENT(IN)   :: HSNOW
!
REAL, DIMENSION(:),     INTENT(IN)   :: PZENITH   ! Zenithal angle at t+1
REAL, DIMENSION(:),     INTENT(IN)   :: PSW_BANDS ! mean wavelength of each shortwave band (m)
REAL, DIMENSION(:,:),   INTENT(IN)   :: PVEG      ! Vegetation fraction at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PLAI      ! leaf area index at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PZ0       ! roughness length at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBNIR   ! near-infra-red albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBVIS   ! visible albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PALBUV    ! UV albedo (soil+vegetation) at t+1
REAL, DIMENSION(:,:),   INTENT(IN)   :: PEMIS     ! emissivity (soil+vegetation) at t+1
!
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PDIR_ALB_WITH_SNOW ! Total direct albedo at t+1
REAL, DIMENSION(:,:,:), INTENT(OUT)  :: PSCA_ALB_WITH_SNOW ! Total diffuse albedo at t+1
REAL, DIMENSION(:,:),   INTENT(OUT)  :: PEMIST             ! Total emissivity at t+1
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZLAYERSWE
REAL, DIMENSION(:,:), ALLOCATABLE :: ZLAYERRHO
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDIR_ALB_WITH_SNOW
REAL, DIMENSION(:,:), ALLOCATABLE :: ZSCA_ALB_WITH_SNOW
!
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWSWE
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWD
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWRHO
REAL, DIMENSION(:), ALLOCATABLE :: ZALBNIR_WITH_SNOW
REAL, DIMENSION(:), ALLOCATABLE :: ZALBVIS_WITH_SNOW
REAL, DIMENSION(:), ALLOCATABLE :: ZALBUV_WITH_SNOW
REAL, DIMENSION(:), ALLOCATABLE :: ZALBF_DIR
REAL, DIMENSION(:), ALLOCATABLE :: ZALBF_SCA
REAL, DIMENSION(:), ALLOCATABLE :: ZALBF
REAL, DIMENSION(:), ALLOCATABLE :: ZEMISF
REAL, DIMENSION(:), ALLOCATABLE :: ZSNOWALB          
REAL, DIMENSION(:), ALLOCATABLE :: ZLAI             
REAL, DIMENSION(:), ALLOCATABLE :: ZZ0               
REAL, DIMENSION(:), ALLOCATABLE :: ZVEG              
REAL, DIMENSION(:), ALLOCATABLE :: ZTG               
REAL, DIMENSION(:), ALLOCATABLE :: ZALBNIR           
REAL, DIMENSION(:), ALLOCATABLE :: ZALBVIS           
REAL, DIMENSION(:), ALLOCATABLE :: ZALBUV            
REAL, DIMENSION(:), ALLOCATABLE :: ZEMIS             
!
REAL, DIMENSION(:), ALLOCATABLE :: ZPSNG             
REAL, DIMENSION(:), ALLOCATABLE :: ZPSNV             
REAL, DIMENSION(:), ALLOCATABLE :: ZPSN              
REAL, DIMENSION(:), ALLOCATABLE :: ZFF               
REAL, DIMENSION(:), ALLOCATABLE :: ZEMIST            
REAL, DIMENSION(:), ALLOCATABLE :: ZPSNV_A
REAL, DIMENSION(:), ALLOCATABLE :: ZZENITH
REAL, DIMENSION(:), ALLOCATABLE :: ZFFLOOD
REAL, DIMENSION(:), ALLOCATABLE :: ZFFG   
REAL, DIMENSION(:), ALLOCATABLE :: ZFFV   
REAL, DIMENSION(:), ALLOCATABLE :: ZFFROZEN 
!
INTEGER, DIMENSION(:), ALLOCATABLE :: IMASK  ! mask to pack/unpack each variable
!
REAL, PARAMETER :: ZPUT0 = 0.0
!
INTEGER :: JLAYER, JPATCH, JSWB, INI, ISWB
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
! Initialization
!-------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MODI_UPDATE_RAD_ISBA_N:UPDATE_RAD_ISBA_N',0,ZHOOK_HANDLE)
ISWB   = SIZE(PSW_BANDS)
!
!-------------------------------------------------------------------------------------
!Patch loop
!
DO JPATCH=1,NPATCH

  INI=NSIZE_NATURE_P(JPATCH)
!
!-------------------------------------------------------------------------------------
!
  IF(INI>0)THEN
!
   ALLOCATE(IMASK(INI))
   IMASK(:)=NR_NATURE_P(1:INI,JPATCH)
!           
!-------------------------------------------------------------------------------------
!   
   ALLOCATE(ZLAYERSWE(INI,SIZE(TSNOW%WSNOW,2)))
   ALLOCATE(ZLAYERRHO(INI,SIZE(TSNOW%WSNOW,2)))
!
   ALLOCATE(ZSNOWSWE          (INI))
   ALLOCATE(ZSNOWD            (INI))
   ALLOCATE(ZSNOWRHO          (INI))
   ALLOCATE(ZALBNIR_WITH_SNOW (INI))
   ALLOCATE(ZALBVIS_WITH_SNOW (INI))
   ALLOCATE(ZALBUV_WITH_SNOW  (INI))
   ALLOCATE(ZALBF_DIR         (INI))
   ALLOCATE(ZALBF_SCA         (INI))
   ALLOCATE(ZEMISF            (INI))
   ALLOCATE(ZSNOWALB          (INI))
   ALLOCATE(ZLAI              (INI))
   ALLOCATE(ZZ0               (INI))
   ALLOCATE(ZVEG              (INI))
   ALLOCATE(ZTG               (INI))
   ALLOCATE(ZALBNIR           (INI))
   ALLOCATE(ZALBVIS           (INI))
   ALLOCATE(ZALBUV            (INI))
   ALLOCATE(ZEMIS             (INI))
!
   ALLOCATE(ZDIR_ALB_WITH_SNOW(INI,ISWB))
   ALLOCATE(ZSCA_ALB_WITH_SNOW(INI,ISWB))
!
   ALLOCATE(ZPSNG             (INI))
   ALLOCATE(ZPSNV             (INI))
   ALLOCATE(ZPSN              (INI))
   ALLOCATE(ZPSNV_A           (INI))
   ALLOCATE(ZFF               (INI))
   ALLOCATE(ZEMIST            (INI))
!   
   CALL PACK_SAME_RANK(IMASK(:),TSNOW%WSNOW(:,:,JPATCH),ZLAYERSWE(:,:))
   CALL PACK_SAME_RANK(IMASK(:),TSNOW%RHO  (:,:,JPATCH),ZLAYERRHO(:,:))
!  
   CALL PACK_SAME_RANK(IMASK(:),TSNOW%ALB  (:,JPATCH),ZSNOWALB(:))
   CALL PACK_SAME_RANK(IMASK(:),PLAI       (:,JPATCH),ZLAI    (:))
   CALL PACK_SAME_RANK(IMASK(:),PZ0        (:,JPATCH),ZZ0     (:))
   CALL PACK_SAME_RANK(IMASK(:),PVEG       (:,JPATCH),ZVEG    (:))
   CALL PACK_SAME_RANK(IMASK(:),PEMIS      (:,JPATCH),ZEMIS   (:))
   CALL PACK_SAME_RANK(IMASK(:),PALBNIR    (:,JPATCH),ZALBNIR (:))
   CALL PACK_SAME_RANK(IMASK(:),PALBVIS    (:,JPATCH),ZALBVIS (:))
   CALL PACK_SAME_RANK(IMASK(:),PALBUV     (:,JPATCH),ZALBUV  (:))
!   
   CALL PACK_SAME_RANK(IMASK(:),XTG        (:,1,JPATCH),ZTG   (:))
!
!-------------------------------------------------------------------------------
!
  CALL ISBA_SNOW_FRAC(HSNOW,              &
        ZLAYERSWE, ZLAYERRHO, ZSNOWALB,    &
        ZVEG, ZLAI, ZZ0,      &
        ZPSN(:), ZPSNV_A(:), ZPSNG(:), ZPSNV(:) ) 
  IF ( HSNOW=='EBA ' )   &
     CALL UNPACK_SAME_RANK(IMASK(:),ZPSNV_A(:),XPSNV_A(:,JPATCH),ZPUT0) 
!
!-------------------------------------------------------------------------------

! Flood fractions and properties

   IF(LFLOOD)THEN
!           
     ALLOCATE(ZZENITH (INI))
     ALLOCATE(ZFFLOOD (INI))
     ALLOCATE(ZFFG    (INI))
     ALLOCATE(ZFFV    (INI))
     ALLOCATE(ZALBF   (INI))
     ALLOCATE(ZFFROZEN(INI))
     CALL PACK_SAME_RANK(IMASK(:),PZENITH(:),ZZENITH (:))
     CALL PACK_SAME_RANK(IMASK(:),XFFLOOD(:),ZFFLOOD (:))
!      
     ZFFG(:) = FLOOD_FRAC_GROUND(ZPSNG,ZFFLOOD)
     ZFFV(:) = FLOOD_FRAC_VEG(ZLAI,ZPSNV,ZFFLOOD)
     ZFF (:) = FLOOD_FRAC_NAT(ZVEG,ZFFG,ZFFV,ZFFLOOD)
!
     WHERE(ZFFLOOD==0.0)
           ZALBF_DIR (:) = XUNDEF
           ZALBF_SCA (:) = XUNDEF
           ZALBF     (:) = XUNDEF
           ZEMISF    (:) = XUNDEF
           ZFFROZEN  (:) = 0.0
     ELSEWHERE
           WHERE(ZTG(:)>=XTT)
                 ZALBF_DIR (:) = ALBEDO_TA96(ZZENITH(:))
                 ZALBF_SCA (:) = XALBSCA_WAT
                 ZEMISF    (:) = XEMISWAT
                 ZFFROZEN  (:) = 0.0
           ELSEWHERE
                 ZALBF_DIR (:) = XALBWATICE
                 ZALBF_SCA (:) = XALBWATICE
                 ZEMISF    (:) = XEMISWATICE
                 ZFFROZEN  (:) = 1.0
           END WHERE
           ZALBF(:)=0.5*(ZALBF_DIR(:)+ZALBF_SCA(:))
     ENDWHERE
!
     CALL UNPACK_SAME_RANK(IMASK(:),ZFFG    (:),XFFG    (:,JPATCH),ZPUT0)     
     CALL UNPACK_SAME_RANK(IMASK(:),ZFFV    (:),XFFV    (:,JPATCH),ZPUT0)     
     CALL UNPACK_SAME_RANK(IMASK(:),ZFFROZEN(:),XFFROZEN(:,JPATCH),ZPUT0)     
     CALL UNPACK_SAME_RANK(IMASK(:),ZFF     (:),XFF     (:,JPATCH),ZPUT0) 
     CALL UNPACK_SAME_RANK(IMASK(:),ZEMISF  (:),XEMISF  (:,JPATCH),XUNDEF)
     CALL UNPACK_SAME_RANK(IMASK(:),ZALBF   (:),XALBF   (:,JPATCH),XUNDEF)     
     DEALLOCATE(ZZENITH )
     DEALLOCATE(ZFFLOOD )
     DEALLOCATE(ZFFG    )
     DEALLOCATE(ZFFV    )     
     DEALLOCATE(ZFFROZEN)     
     DEALLOCATE(ZALBF   )     
!
   ELSE
!
     ZALBF_DIR (:)=0.0
     ZALBF_SCA (:)=0.0
     ZEMISF    (:)=0.0
     ZFF       (:)=0.0
!
   ENDIF        
!
!-------------------------------------------------------------------------------

!* albedo for near-infra-red and visible over snow-covered and snow-flood-free surface

   ZALBNIR_WITH_SNOW(:) = ZALBNIR  (:) * (1.-ZPSN(:)-ZFF(:))&
                         + ZSNOWALB (:) *     ZPSN(:)  
   ZALBVIS_WITH_SNOW(:) = ZALBVIS  (:) * (1.-ZPSN(:)-ZFF(:))&
                         + ZSNOWALB (:) *     ZPSN(:) 
   ZALBUV_WITH_SNOW (:) = ZALBUV   (:) * (1.-ZPSN(:)-ZFF(:))&
                         + ZSNOWALB (:) *     ZPSN(:) 
!
!* snow-flood-covered surface albedo for each wavelength (needed for outputs)
!
   CALL ALBEDO_FROM_NIR_VIS(PSW_BANDS,                                              &
                             ZALBNIR_WITH_SNOW,  ZALBVIS_WITH_SNOW, ZALBUV_WITH_SNOW,&
                             ZDIR_ALB_WITH_SNOW, ZSCA_ALB_WITH_SNOW                  ) 
!
   DO JSWB=1,ISWB
      ZDIR_ALB_WITH_SNOW(:,JSWB)=ZDIR_ALB_WITH_SNOW(:,JSWB) + ZFF(:)*ZALBF_DIR(:)
      ZSCA_ALB_WITH_SNOW(:,JSWB)=ZSCA_ALB_WITH_SNOW(:,JSWB) + ZFF(:)*ZALBF_SCA(:)
   ENDDO
!
!-------------------------------------------------------------------------------
!
! longwave computations for outputs (emissivity for radiative scheme)
!
   ZEMIST(:) = (1.-ZPSN(:)-ZFF(:))*ZEMIS(:) + ZPSN(:) * XEMISSN + ZFF(:)*ZEMISF(:)
!
!-------------------------------------------------------------------------------
!
! Unpack variable
!
   CALL UNPACK_SAME_RANK(IMASK(:),ZPSNG (:),XPSNG  (:,JPATCH),ZPUT0)     
   CALL UNPACK_SAME_RANK(IMASK(:),ZPSNV (:),XPSNV  (:,JPATCH),ZPUT0)     
   CALL UNPACK_SAME_RANK(IMASK(:),ZPSN  (:),XPSN   (:,JPATCH),ZPUT0)  
   CALL UNPACK_SAME_RANK(IMASK(:),ZEMIST(:),PEMIST (:,JPATCH),ZPUT0)  
   CALL UNPACK_SAME_RANK(IMASK(:),ZDIR_ALB_WITH_SNOW (:,:),XDIR_ALB_WITH_SNOW (:,:,JPATCH),ZPUT0)  
   CALL UNPACK_SAME_RANK(IMASK(:),ZSCA_ALB_WITH_SNOW (:,:),XSCA_ALB_WITH_SNOW (:,:,JPATCH),ZPUT0)

!-------------------------------------------------------------------------------

! dealloc

   DEALLOCATE(IMASK             )
   DEALLOCATE(ZLAYERSWE         )
   DEALLOCATE(ZLAYERRHO         )   
   DEALLOCATE(ZSNOWSWE          )
   DEALLOCATE(ZSNOWD            )
   DEALLOCATE(ZSNOWRHO          )
   DEALLOCATE(ZALBNIR_WITH_SNOW )
   DEALLOCATE(ZALBVIS_WITH_SNOW )
   DEALLOCATE(ZALBUV_WITH_SNOW  )
   DEALLOCATE(ZALBF_DIR         )
   DEALLOCATE(ZALBF_SCA         )
   DEALLOCATE(ZEMISF            )
   DEALLOCATE(ZSNOWALB          )
   DEALLOCATE(ZLAI              )
   DEALLOCATE(ZZ0               )
   DEALLOCATE(ZVEG              )
   DEALLOCATE(ZTG               )
   DEALLOCATE(ZALBNIR           )
   DEALLOCATE(ZALBVIS           )
   DEALLOCATE(ZALBUV            )
   DEALLOCATE(ZEMIS             )
   DEALLOCATE(ZPSNG             )
   DEALLOCATE(ZPSNV             )
   DEALLOCATE(ZPSN              )
   DEALLOCATE(ZPSNV_A           )
   DEALLOCATE(ZFF               )
   DEALLOCATE(ZDIR_ALB_WITH_SNOW)
   DEALLOCATE(ZSCA_ALB_WITH_SNOW)
   DEALLOCATE(ZEMIST            )

!-------------------------------------------------------------------------------------
   ENDIF
!-------------------------------------------------------------------------------------
!
!End patch loop
!
ENDDO
!-------------------------------------------------------------------------------
!
!Update albedo with snow for the next time step
!
PDIR_ALB_WITH_SNOW(:,:,:)=XDIR_ALB_WITH_SNOW (:,:,:)
PSCA_ALB_WITH_SNOW(:,:,:)=XSCA_ALB_WITH_SNOW (:,:,:)
IF (LHOOK) CALL DR_HOOK('MODI_UPDATE_RAD_ISBA_N:UPDATE_RAD_ISBA_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE UPDATE_RAD_ISBA_n
