!     ######################
      MODULE MODI_INIT_TOP
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
!
!
!
INTERFACE
!
!
      SUBROUTINE INIT_TOP (HISBA, HTOPREG, KLUOUT, PPATCH, PDG, &
                           PWWILT, PWSAT,PTI_MIN, PTI_MAX,      &
                           PTI_MOY, PTI_STD, PTI_SKEW,          &
                           PTAB_FSAT, PTAB_WTOP, PTAB_FWET, PM  )  
!
!
!*       DECLARATIONS
!
CHARACTER(LEN=*), INTENT(IN)         :: HISBA   ! type of ISBA version:
!                                               ! '2-L' (default)
!                                               ! '3-L'
!                                               ! 'DIF'
!
CHARACTER(LEN=*), INTENT(IN)         :: HTOPREG ! Wolock and McCabe (2000) linear regression for Topmodel
                                                ! 'DEF' = Reg
                                                ! 'NON'
!
INTEGER, INTENT(IN)                  :: KLUOUT
!
REAL,    DIMENSION(:,:), INTENT(IN)  :: PPATCH
!
REAL,    DIMENSION(:,:,:), INTENT(IN):: PDG
!
REAL,    DIMENSION(:), INTENT(IN)    :: PWWILT, PWSAT
!                                       PWWILT = the wilting point volumetric 
!                                                water content (m3 m-3)
!                                       PWSAT  = saturation volumetric water content
!                                                of the soil (m3 m-3)
!
REAL,    DIMENSION(:), INTENT(IN)    :: PTI_MIN, PTI_MAX, PTI_STD, &
                                        PTI_SKEW, PTI_MOY
!                                       PTI_MOY  = ti mean
!                                       PTI_MIN  = ti min
!                                       PTI_MAX  = ti max
!                                       PTI_STD  = ti standard deviation
!                                       PTI_SKEW = ti skewness
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PTAB_FWET,PTAB_FSAT, PTAB_WTOP
!                                       PTAB_FWET = Wetland fraction array
!                                       PTAB_FSAT = Satured fraction array
!                                       PTAB_WTOP = Active TOPMODEL-layer array
!
REAL,    DIMENSION(:), INTENT(INOUT) :: PM
!                                       PM = exponential decay factor of the local deficit
!
END SUBROUTINE INIT_TOP
!
!
!
END INTERFACE
!
!
!
END MODULE MODI_INIT_TOP
!
!
!     ######spl
      SUBROUTINE INIT_TOP (HISBA, HTOPREG, KLUOUT, PPATCH, PDG, &
                           PWWILT, PWSAT,PTI_MIN, PTI_MAX,      &
                           PTI_MOY, PTI_STD, PTI_SKEW,          &
                           PTAB_FSAT, PTAB_WTOP, PTAB_FWET, PM  )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
!     #####################################################################
!
!!****  *INIT_TOP*  
!!
!!    PURPOSE
!!    =======
!
!     Calculates the new array of the Datin-Saulnier TOPMODEL framework fonction for xsat and compute each 
!     satured fraction for each xsat value of the grids cells but also the active TOPMODEL-layer array, the 
!     driest fraction array and the normalized mean deficit array.
!     For calculate new array, we use the incomplete gamma function. (see gamma_inc.f for more detail)
!         
!     
!-------------------------------------------------------------------------------
!
USE MODD_SURF_PAR,ONLY : XUNDEF
USE MODD_ISBA_n,  ONLY : NPATCH, NGROUND_LAYER
!
USE MODD_SGH_PAR, ONLY : X2, X4, XREGP, XREGA
!
USE MODI_DGAM
USE MODI_GAMMAS
!
!*       0.     DECLARATIONS
!        ===================
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*), INTENT(IN)         :: HISBA   ! type of ISBA version:
!                                               ! '2-L' (default)
!                                               ! '3-L'
!                                               ! 'DIF'
!
CHARACTER(LEN=*), INTENT(IN)         :: HTOPREG ! Wolock and McCabe (2000) linear regression for Topmodel
                                                ! 'DEF' = Reg
                                                ! 'NON'
!
INTEGER, INTENT(IN)                  :: KLUOUT
!
REAL,    DIMENSION(:,:), INTENT(IN)  :: PPATCH
!
REAL,    DIMENSION(:,:,:), INTENT(IN):: PDG
!
REAL,    DIMENSION(:), INTENT(IN)    :: PWWILT, PWSAT
!                                       PWWILT = the wilting point volumetric 
!                                                water content (m3 m-3)
!                                       PWSAT  = saturation volumetric water content
!                                                of the soil (m3 m-3)
!
REAL,    DIMENSION(:), INTENT(IN)    :: PTI_MIN, PTI_MAX, PTI_STD, &
                                        PTI_SKEW, PTI_MOY
!                                       PTI_MOY  = ti mean
!                                       PTI_MIN  = ti min
!                                       PTI_MAX  = ti max
!                                       PTI_STD  = ti standard deviation
!                                       PTI_SKEW = ti skewness
!
REAL, DIMENSION(:,:), INTENT(INOUT)  :: PTAB_FWET,PTAB_FSAT, PTAB_WTOP
!                                       PTAB_FWET = Wetland fraction array
!                                       PTAB_FSAT = Satured fraction array
!                                       PTAB_WTOP = Active TOPMODEL-layer array
!
REAL,    DIMENSION(:), INTENT(INOUT) :: PM
!                                       PM = exponential decay factor of the local deficit
!
!*      0.2    declarations of local variables
!
INTEGER, DIMENSION(:), ALLOCATABLE :: ILIM
!
REAL, DIMENSION(:), ALLOCATABLE    :: ZD_TOP_PATCH
!
REAL                  :: ZXI, ZPHI, ZNU, ZTI_MOY, ZD_TOP
!                        ZTI_MOY = ti mean after regression
!                        ZXI     = ti pdf parameter
!                        ZPHI    = ti pdf parameter
!                        ZNU     = ti pdf parameter
!                        ZD_TOP  = Topmodel active layer
!
REAL                  :: ZFTOT, ZYMAX, ZYMIN
REAL                  :: ZGYMAX, ZGYMIN
!                        ZFTOT   = total fraction of a grid cell
!                        ZYMAX   = yi maximum variable
!                        ZYMIN   = yi minimum variable
!                        ZGYMAX  = incomplete gamma function for ymax (GAMSTAR result)
!                        ZGYMIN  = incomplete gamma function for ymin (GAMSTAR result)
!
REAL                  :: ZXSAT_IND, ZYSAT, ZY0, ZDMOY, ZXMOY, ZFMED, ZF0
!                        ZXSAT_IND = Satured index for all index 
!                        ZYSAT     = changing variable of satured index
!                        ZY0       = changing variable of dry index
!                        ZDMOY     = grid cell average deficit (= Dbar/M)
!                        ZXMOY     = ti mean value on wet (1-fsat-f0) fraction
!                        ZF0       = dry fraction
!                        ZFMED     = wet (1-fsat-f0) fraction
!
REAL                  :: ZG, ZGYSAT, ZGY0
!                        ZG     = GAM result 
!                        ZGYSAT = the incomplete gamma function for ysat (GAMSTAR result)
!                        ZGY0   = the incomplete gamma function for y0 (GAMSTAR result)
!
REAL                  :: ZD0, ZPAS
!                        ZD0  = Normalized TOPMODEL maximum deficit D0/M coefficient
!                        ZPAS = pas for calculate the new xsat values array
!
REAL                  :: ZDLIM, ZWLIM
!                        ZDLIM = soil depth limit for wetland 
!                        ZWLIM = soil moisture limit for wetland relative to ZDLIM
!
INTEGER               :: IFLG, IFLGST
!                        IFLG   = incomplete gamma function error flag (GAM result)
!                        IFLGST = incomplete gamma function error flag (GAMSTAR result)
!                                 (see gamma_inc.f for more detail)
!
REAL                  :: ZNO, ZAR, ZTOT
!
INTEGER               :: INI, I, IND, JSI_MIN, JSI_MAX, IPAS, IL
!
!-------------------------------------------------------------------------------
!
!       1 TOPMODEL SURFACE RUNOFF SCHEME
!       ================================
!
!  1.1     initialisation of local variable
!  ----------------------------------------
!
! Grid cells number
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('INIT_TOP',0,ZHOOK_HANDLE)
INI = SIZE(PM(:))
IPAS = SIZE(PTAB_FSAT,2)
!
ALLOCATE(ILIM(IPAS))
ALLOCATE(ZD_TOP_PATCH(NPATCH))
!
! GAM result (not use here !)
!
ZG  = 0.0
!
!  1.2     Algorithme
!  ------------------
!
!grid cells loops 
!
ZAR = 0.0
ZTOT= 0.0
ZNO = 0.0
!
DO I=1,INI
!
!  1.2.0 Case where the Topographics index are not defined.
!  --------------------------------------------------------
!   
   IF(PTI_MOY(I)>=XUNDEF)THEN
     ZNO=ZNO+1.0
     PTAB_FSAT(I,:)=0.0     
     PTAB_FWET(I,:)=0.0     
     PTAB_WTOP(I,:)=XUNDEF  
   ELSE 
!
   ZTOT = ZTOT + 1.0
!
!  1.2.0 first initialisation
!  --------------------------
!
   ZXI       = 0.0        
   ZPHI      = 0.0
   ZNU       = 0.0
!
!  Wolock and McCabe (2000) linear regression equation between the mean
!  topographic index computed with a 1000 meter DEM and a 100 meter DEM.
!
   ZTI_MOY=PTI_MOY(I)
   IF(HTOPREG=="DEF")ZTI_MOY=XREGP*PTI_MOY(I)-XREGA
!
!  Calculate topographic index pdf parameters 
!
   IF(PTI_SKEW(I)<=0.2)THEN
!           
     WRITE(KLUOUT,*)'TI_SKEW is too low or negatif (=',PTI_SKEW(I),'),' 
     WRITE(KLUOUT,*)'then PHI is too big for the grid-cell',I,'So,GAMMA(PHI) -> +inf.'
     WRITE(KLUOUT,*)'The applied solution is to put TI_SKEW = 0.2'
!
     ZAR  = ZAR +1.0
!     
     ZXI  = 0.2*PTI_STD(I)/X2 
     ZPHI = (PTI_STD(I)/ZXI)**X2
!
   ELSE
!
     ZXI  = PTI_SKEW(I)*PTI_STD(I)/X2 
     ZPHI = (PTI_STD(I)/ZXI)**X2
!
   ENDIF
!
   ZNU  = ZTI_MOY-ZPHI*ZXI
!   
!  Active TOPMODEL-soil depth (m)
!
   ZD_TOP_PATCH (:) = PDG  (I,2,:)
   IF(HISBA=='DIF')ZD_TOP_PATCH (:) = PDG(I,NGROUND_LAYER-1,:)
!
   ZD_TOP=SUM((ZD_TOP_PATCH(1:NPATCH)*PPATCH(I,1:NPATCH)),ZD_TOP_PATCH(1:NPATCH)/=XUNDEF)
!
!  Exponential decay factor of the local deficit
!
   PM(I) =(PWSAT(I)-PWWILT(I))*ZD_TOP/X4  
!
!  1.2.1 Calculate grid cell pdf total density FTOT = F(ymin --> ymax)
!  -------------------------------------------------------------------
!
!  Wetland limit depth
!
   ZDLIM = 1.
   IF(ZD_TOP<ZDLIM)ZDLIM=ZD_TOP
!
!  Normalized TOPMODEL maximum deficit D0/M coefficient
!
   ZD0 = (PWSAT(I)-PWWILT(I))*ZD_TOP/PM(I)
!
!  Wetland limit wetness
!
   ZWLIM=PWSAT(I)-((PWSAT(I)-PWWILT(I))/ZD_TOP)*ZDLIM
!
!  Initialise
!
   ZGYMAX = 0.0
   ZGYMIN = 0.0
   ZFTOT  = 0.0
   ZYMIN  = 0.0
   ZYMAX  = 0.0
!
!  variable changing yi ---> (ti-nu)/xi
!
   ZYMIN = (PTI_MIN(I)-ZNU)/ZXI
   ZYMAX = (PTI_MAX(I)-ZNU)/ZXI
!  
!  Supress numerical artifact
!
   ZYMIN = MAX(0.0,ZYMIN)
!
!  Errors flags indicating a number of error condition in G and GSTAR
!  (see gamma_inc.f for more detail)
!
   IFLG        =0
   IFLGST      =0
!
!  Computation of F(0 --> ymin)
!
   CALL DGAM(ZPHI,ZYMIN,X2,ZG,ZGYMIN,IFLG,IFLGST)
!      
!  if the incomplete gamma function don't work, print why
!
   IF (IFLGST/=0)THEN
      WRITE(KLUOUT,*)'GRID-CELL =',I,'FLGST= ',IFLGST,'PHI= ',ZPHI,'YMIN= ',ZYMIN 
      CALL ABOR1_SFX('INIT_TOP: (1) PROBLEM WITH DGAM FUNCTION')
   ENDIF      
!
!  Computation of F(0 --> ymax)
!
   CALL DGAM(ZPHI,ZYMAX,X2,ZG,ZGYMAX,IFLG,IFLGST)
!      
!  if the incomplete gamma function don't work, print why
!
   IF (IFLGST/=0)THEN
      WRITE(KLUOUT,*)'GRID-CELL =',I,'FLGST= ',IFLGST,'PHI= ',ZPHI,'YMAX= ',ZYMAX
      CALL ABOR1_SFX('INIT_TOP: (2) PROBLEM WITH DGAM FUNCTION')
   ENDIF      
!
!  FTOT = F(0 --> ymax) - F(0 --> ymin)
!
   ZFTOT=ZGYMAX-ZGYMIN   
!
!  initialization of loop control variables
!
   JSI_MAX = 0
!
!  Define the new limits for the satured index loop
!
   JSI_MIN = 1
   JSI_MAX = IPAS
   ZPAS    = (PTI_MAX(I)-PTI_MIN(I))/(IPAS-1)
!
!  1.2.2 Calculate all topmodel arrays
!  -----------------------------------
!
!  Satured index loop
!
   DO IND=JSI_MIN,JSI_MAX
!
!     initialize of loops variables
!
      ZXSAT_IND = 0.0 
      ZYSAT     = 0.0
      ZY0       = 0.0
      ZDMOY     = 0.0
      ZXMOY     = 0.0
      ZFMED     = 0.0
!
!     Initialize of incomplete gamma function flags and variables
!
      IFLG   = 0
      IFLGST = 0
      ZGYSAT = 0.0
      ZGY0   = 0.0
!
!     calculate xsat for all new index
!
      ZXSAT_IND=PTI_MIN(I)+(IND-1)*ZPAS
!
!     Changing variable to compute incomplete gamma function 
!
      ZYSAT=(ZXSAT_IND-ZNU)/ZXI
      ZY0  =((ZXSAT_IND-ZD0)-ZNU)/ZXI
!      
!     Calculate Y0 and ysat and assume ymin < y0 < ymax !

      ZYSAT=MAX(ZYMIN,MIN(ZYSAT,ZYMAX))
      ZY0  =MAX(ZYMIN,MIN(ZY0,ZYMAX))
!
!     call incomplete gamma function for xsat
!
      CALL DGAM(ZPHI,ZYSAT,X2,ZG,ZGYSAT,IFLG,IFLGST)
!
!     if the incomplete gamma function don't works, print why
!
      IF (IFLGST/=0)THEN
         WRITE(KLUOUT,*)'GRID-CELL= ',I,'FLGST= ',IFLGST,'PHI= ',ZPHI,'YSAT= ',ZYSAT
         CALL ABOR1_SFX('INIT_TOP: (3) PROBLEM WITH DGAM FUNCTION')
      ENDIF 
!
!     call incomplete gamma function for xsat
!
      CALL DGAM(ZPHI,ZY0,2.,ZG,ZGY0,IFLG,IFLGST)
!
!     if the incomplete gamma function don't works, print why
!
      IF (IFLGST/=0)THEN
         WRITE(KLUOUT,*)'GRID-CELL= ',I,'FLGST= ',IFLGST,'PHI= ',ZPHI,'Y0= ',ZY0
         CALL ABOR1_SFX('INIT_TOP: (4) PROBLEM WITH DGAM FUNCTION')
      ENDIF 
!
!     compute satured fraction as FSAT = F(0 --> ymax) - F(0 --> ysat)
!
!          
      PTAB_FSAT(I,IND)=(ZGYMAX-ZGYSAT)/ZFTOT
!
!     Calculate FMED =  F(0 --> ysat) - F(0 --> y0)
!
      ZFMED=MAX(0.0,((ZGYSAT-ZGY0)/ZFTOT))
!
!     compute driest fraction as F0 = 1-Fsat-Fwet
!
      ZF0=MAX(0.0,(1.0-PTAB_FSAT(I,IND)-ZFMED))     
!
      IF (ZFMED/=0.0) THEN
!
!        Compute the new x mean, xmoy', over the wet fraction Fwet
!
         ZXMOY = ZNU+ZXI*(ZPHI+(EXP(-ZY0)*(ZY0**(ZPHI/X2))*(ZY0**(ZPHI/X2))     &
                 -EXP(-ZYSAT)*(ZYSAT**(ZPHI/X2))*(ZYSAT**(ZPHI/X2)))/(ZFMED*GAMMAS(ZPHI)))
!
!        supress numerical artifacs
!
         ZXMOY =MAX((ZXSAT_IND-ZD0),MIN(ZXSAT_IND,ZXMOY))
!
!        Calculate the mean normalysed deficit as Dbar/M = (1-fsat-f0)*(xsat-xmoy')+f0*D0/M
!
         ZDMOY = ZFMED*(ZXSAT_IND-ZXMOY)+ZF0*ZD0
!
      ENDIF
!
!     supress numerical artifacs
!
      ZDMOY = MAX(0.0,MIN(ZDMOY,ZD0))
!
!     Solves Dbar = (Wsat-WT)*d_top with Dbar/M (=ZDMOY) = (Wsat-WT)*d_top/M
!
      PTAB_WTOP(I,IND) = PWSAT(I)-(PM(I)*ZDMOY/ZD_TOP) 
!
!     supress numerical artifacs for boundaries conditions
!
      IF ( PTAB_WTOP(I,IND) <= PWWILT(I) ) PTAB_FSAT(I,IND) = 0.0
! 
      IF ( PTAB_WTOP(I,IND) > PWSAT(I) ) PTAB_FSAT(I,IND) = 1.0
!
      ILIM(IND)=IND
      IF(ZWLIM>PTAB_WTOP(I,IND))THEN
        ILIM(IND)=0
      ENDIF
!
    ENDDO
!
    IL=MAXVAL(ILIM(:))
!
    DO IND=JSI_MIN,JSI_MAX
       PTAB_FWET(I,IND)=MAX(PTAB_FSAT(I,IND)-PTAB_FSAT(I,IL),0.0)
    ENDDO
!
    ENDIF
!
ENDDO
!
WRITE(KLUOUT,*)'-------------------TOPMODEL SUM-UP-------------------------'
WRITE(KLUOUT,*)'Percentage of non TOPMODEL grid-cells',(100.*ZNO/FLOAT(INI))
WRITE(KLUOUT,*)'Percentage of arranged (TI-SKE=0.2) grid-cells',(100.*ZAR/ZTOT)
WRITE(KLUOUT,*)'-----------------------------------------------------------'
!
DEALLOCATE(ILIM)
DEALLOCATE(ZD_TOP_PATCH)
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('INIT_TOP',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_TOP
