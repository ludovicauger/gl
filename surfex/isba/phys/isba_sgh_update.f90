!     #################
      MODULE MODI_ISBA_SGH_UPDATE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE ISBA_SGH_UPDATE(HISBA,HRUNOFF,HRAIN,PRAIN,PMUF,PFSAT,PFWET,PWATERTABLED)
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*), INTENT(IN)     :: HISBA  ! type of ISBA version:
!                                          ! '2-L' (default)
!                                          ! '3-L'
!                                          ! 'DIF'
!
CHARACTER(LEN=*), INTENT(IN)     :: HRUNOFF! surface runoff formulation
!                                          ! 'WSAT'
!                                          ! 'DT92'
!                                          ! 'SGH ' Topmodel
!                                                     
!
CHARACTER(LEN=*), INTENT(IN)     :: HRAIN  ! Rainfall spatial distribution
                                           ! 'DEF' = No rainfall spatial distribution
                                           ! 'SGH' = Rainfall exponential spatial distribution
! 
REAL, DIMENSION(:), INTENT(IN)   :: PRAIN
!                                   PRAIN   = rain rate (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)  :: PMUF
!                                   PMUF = fraction of the grid cell reached by the precipitation
!
REAL, DIMENSION(:), INTENT(OUT)  :: PFSAT
REAL, DIMENSION(:), INTENT(OUT)  :: PFWET
REAL, DIMENSION(:), INTENT(OUT)  :: PWATERTABLED
!                                   PFSAT   = Topmodel satured fraction
!                                   PFWET   = Diagnostic wetland fraction
!                                   PWATERTABLED  = Diagnostic water table depth (m)
!
!
END SUBROUTINE ISBA_SGH_UPDATE
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_ISBA_SGH_UPDATE
!
!
!     #####################################################################
      SUBROUTINE ISBA_SGH_UPDATE(HISBA,HRUNOFF,HRAIN,PRAIN,PMUF,PFSAT,PFWET,PWATERTABLED)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################################################################
!
!!****  *SGH_UPDATE*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the evolution of the fraction, mu, of the grid cell
!     reached by the rain, the Topmodel saturated fraction and the diagnostic
!     wetland fraction.
!         
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	B. Decharme           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!
!-------------------------------------------------------------------------------
!
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_ISBA_n,      ONLY : NGROUND_LAYER, NPATCH, XPATCH, XWG, XWWILT, &
                             XWSAT, XDG, XTAB_FSAT, XTAB_WTOP, XTAB_FWET
!
USE MODD_ISBA_GRID_n, ONLY : XMESH_SIZE
!
USE MODD_SGH_PAR,     ONLY : NDIMTAB, XMTOKM, XSTOHR, X001,      &
                             XMUREGP, XMUREGA
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*), INTENT(IN)     :: HISBA  ! type of ISBA version:
!                                          ! '2-L' (default)
!                                          ! '3-L'
!                                          ! 'DIF'
!
CHARACTER(LEN=*), INTENT(IN)     :: HRUNOFF! surface runoff formulation
!                                          ! 'WSAT'
!                                          ! 'DT92'
!                                          ! 'SGH ' Topmodel
!                                                     
!
CHARACTER(LEN=*), INTENT(IN)     :: HRAIN  ! Rainfall spatial distribution
                                           ! 'DEF' = No rainfall spatial distribution
                                           ! 'SGH' = Rainfall exponential spatial distribution
! 
REAL, DIMENSION(:), INTENT(IN)   :: PRAIN
!                                   PRAIN   = rain rate (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)  :: PMUF
!                                   PMUF = fraction of the grid cell reached by the precipitation
!
REAL, DIMENSION(:), INTENT(OUT)  :: PFSAT
REAL, DIMENSION(:), INTENT(OUT)  :: PFWET
REAL, DIMENSION(:), INTENT(OUT)  :: PWATERTABLED
!                                   PFSAT   = Topmodel satured fraction
!                                   PFWET   = Diagnostic wetland fraction
!                                   PWATERTABLED  = Diagnostic water table depth (m)
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(:), ALLOCATABLE       :: ZDIST, ZBETA
!                                        ZDIST  = the cell scale (in km)
!                                        ZBETA  = cell scale dependency parameter
!
REAL, DIMENSION(:), ALLOCATABLE       :: ZW_TOP, ZD_TOP
!                                        ZW_TOP = ative TOPMODEL-soil moisture at 't' (m3 m-3)
!                                        ZD_TOP = Depth of the ative layer (m)
!
REAL, DIMENSION(:,:), ALLOCATABLE     :: ZW_PATCH
!                                        ZW_PATCH = used for the calculation of ZW_TOP
!
REAL, DIMENSION(:,:), ALLOCATABLE     :: ZCOMP
!                                        ZCOMP = array for wt comparaison with wt_array
!
INTEGER, DIMENSION(:), ALLOCATABLE    :: I_IND
!                                        I_IND = change in xsat (or fsat) index
!
INTEGER                               :: INI, I 
!                                        INI      = nombre de mailles        
!
!-------------------------------------------------------------------------------
!
!initialisation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_SGH_UPDATE',0,ZHOOK_HANDLE)
INI=SIZE(PRAIN)
!
!*   1.0 Spatial distribution of precipitation
!    ---------------------------------------------
!
IF(HRAIN=='SGH')THEN
!
  PMUF (:) =0.0
!  
  ALLOCATE(ZDIST(INI))
  ALLOCATE(ZBETA(INI))
!
! calculate the cell scale (in km)
!
  ZDIST(:) = SQRT(XMESH_SIZE(:))/XMTOKM
!
! calculate beta for the mu calculation
!         
  ZBETA (:) = XMUREGA + XMUREGP * EXP(-X001*ZDIST(:))
!
! calculate mu, precip is in mm/hr
!         
  PMUF (:) = 1.0 - EXP(-ZBETA(:)*(PRAIN(:)*XSTOHR))
!
  WHERE(ZDIST(:)<10.0)PMUF(:)=1.0
!
  DEALLOCATE(ZDIST)
  DEALLOCATE(ZBETA)
!
ENDIF
!
!*   2.0 Computation of the saturated fraction given by TOPMODEL
!    -----------------------------------------------------------
!
IF(HRUNOFF=='SGH')THEN
!
  PFSAT (:) =0.0
  PFWET (:) =0.0
!
  ALLOCATE(I_IND(INI))
  ALLOCATE(ZW_TOP(INI))
  ALLOCATE(ZD_TOP(INI))
  ALLOCATE(ZW_PATCH(INI,NPATCH))
  ALLOCATE(ZCOMP(INI,NDIMTAB))
!  
! Calculation of the ative TOPMODEL-soil moisture at 't' (m3 m-3)
!
  IF(HISBA=='DIF')THEN
!
    ZW_PATCH(:,:) = XWG(:,1,:)*XDG(:,1,:)
    DO I=2,NGROUND_LAYER-1
       ZW_PATCH(:,:) = ZW_PATCH(:,:) + XWG(:,I,:)*(XDG(:,I,:)-XDG(:,I-1,:))
    ENDDO
!
    ZW_PATCH(:,:) = ZW_PATCH(:,:)/XDG(:,NGROUND_LAYER-1,:)

    ZD_TOP(:) = SUM(XDG(:,NGROUND_LAYER-1,1:NPATCH)*XPATCH(:,1:NPATCH),2)
!
  ELSE
!          
    ZW_PATCH(:,:) = XWG(:,2,:)*XDG(:,2,:)
!    
    ZD_TOP(:) = SUM(XDG(:,2,1:NPATCH)*XPATCH(:,1:NPATCH),2)
!       
  ENDIF
!
  ZW_TOP(:) = SUM(ZW_PATCH(:,1:NPATCH)*XPATCH(:,1:NPATCH),2)/ZD_TOP(:)
!
! Diagnostic water table depth (m)
!
  PWATERTABLED(:)=ZD_TOP(:)*(XWSAT(:,1)-ZW_TOP(:))/(XWSAT(:,1)-XWWILT(:,1)) 
!
! compare wt_array and WT
!
  ZCOMP(:,:) = XUNDEF
!
  DO I=1,NDIMTAB
     WHERE(XTAB_WTOP(:,I)/=XUNDEF)ZCOMP(:,I)=ABS(XTAB_WTOP(:,I)-ZW_TOP(:))
  ENDDO
!
! calculate array index where tab_wt = WT
!
  I_IND(:)=INT(MINLOC(ZCOMP(:,:),2))          
!
  DO I=1,INI
!    calculate fsat
     PFSAT(I) = XTAB_FSAT (I,I_IND(I)) 
!    calculate fwet
     PFWET(I) = XTAB_FWET (I,I_IND(I)) 
  ENDDO
!
! Suppress numerical artefact
!
  WHERE(ZW_TOP(:)<=XWWILT(:,1))PFSAT(:) = 0.0
!
  DEALLOCATE(I_IND)
  DEALLOCATE(ZW_TOP)
  DEALLOCATE(ZD_TOP)
  DEALLOCATE(ZW_PATCH)
  DEALLOCATE(ZCOMP)
!
ENDIF
!
!-------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ISBA_SGH_UPDATE',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_SGH_UPDATE
