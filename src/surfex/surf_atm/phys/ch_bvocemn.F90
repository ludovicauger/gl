!! #######################
   MODULE MODI_CH_BVOCEM_n
!! #######################
!
!
 INTERFACE
  !
  SUBROUTINE CH_BVOCEM_n(PSW_FORBIO,PRHOA,PSFTS)
  !
!!
  IMPLICIT NONE

  REAL, DIMENSION(:,:), INTENT(IN)    :: PSW_FORBIO
  REAL, DIMENSION(:),   INTENT(IN)    :: PRHOA
  REAL, DIMENSION(:,:), INTENT(INOUT) :: PSFTS
  !            
  END SUBROUTINE  CH_BVOCEM_n
  !
 END INTERFACE
!
END MODULE MODI_CH_BVOCEM_n
!
!!   ###############################
     SUBROUTINE CH_BVOCEM_n(PSW_FORBIO,PRHOA,PSFTS)
!!   ###############################
!!
!!***  *BVOCEM*
!! 
!!    PURPOSE
!!    -------
!!    Calculate the biogenic emission fluxes according to the 
!!    subgrid vegetation given by the soil interface
!!
!!    METHOD
!!    ------
!!
!!
!!    AUTHOR
!!    ------
!!    F. Solmon (LA) & V. Masson (CNRM)
!!    
!!    MODIFICATIONS
!!    -------------
!!    Original: 25/10/00
!!    P. Tulet  30/07/03 externalisation of biogenics fluxes (2D => 1D)
!!
!!
!!    EXTERNAL
!!    --------
USE MODI_VEGTYPE_TO_PATCH
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
USE MODD_GR_BIOG_n 
USE MODD_BVOC_PAR
USE MODD_CSTS,ONLY : XMD, XAVOGADRO
USE MODD_CO2V_PAR
USE MODD_ISBA_n
USE MODD_ISBA_PAR
USE MODD_DATA_COVER_PAR
USE MODD_CH_ISBA_n,ONLY : NSV_CHSBEG, NSV_CHSEND, NBEQ, CSV
!!
!!
!------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!        -----------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE

REAL, DIMENSION(:,:), INTENT(IN)    :: PSW_FORBIO
REAL, DIMENSION(:),   INTENT(IN)    :: PRHOA
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSFTS
!
!*       0.1  declaration of arguments
!
!*   0.1 Declaration of local variables
!
REAL, DIMENSION(SIZE(PSW_FORBIO,1)) :: ZRAD_PAR 
!                            PAR radiation in case of ISBA-STD use
!
REAL, DIMENSION(SIZE(PSW_FORBIO,1)) :: ZFISO_FOR,ZFMONO_FOR,          &
                                             ZFISO_GRASS,ZFMONO_GRASS,&
                                             ZFISO_CROP,ZFMONO_CROP    
!                                Fluxes coming from different landuse
REAL, DIMENSION(SIZE(PSW_FORBIO,1)) :: ZTCOR_TREE,ZTCOR_EVER,ZTCOR_CONI,    &
                                        ZTCORM_TREE,ZTCORM_EVER,ZTCORM_CONI, &
                                        ZLCOR_RAD 
!                                           
REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZBVOCPAR 
!                                PAR at gauss level in micromolphot/m2/s
REAL, DIMENSION(:,:), ALLOCATABLE :: ZBVOCSG
!                                Gauss Integration factor     
!
INTEGER:: KNGAUSS     
!                        nbre of gauss level in integration
!                        index of patch corresponding to forest(+ligneaous)
INTEGER:: IPATCH_TREE, IPATCH_EVER, IPATCH_CONI,    &
      IPATCH_GRAS, IPATCH_TROG, IPATCH_PARK,  &!crops and grasslands
      IPATCH_C3,   IPATCH_C4, IPATCH_IRR       ! 
INTEGER:: JLAYER, JPATCH, JSV
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:CH_BVOCEM_N',0,ZHOOK_HANDLE)
ALLOCATE(ZBVOCPAR(SIZE(PSW_FORBIO,1),SIZE(XABC),NPATCH) )
ALLOCATE(ZBVOCSG (SIZE(PSW_FORBIO,1),NPATCH) )
!
!* 1. Contribution of forest and ligneous vegetation 
!   from ISOPOT and MONOPOT maps 
!   ------------------------------------------------
!
!* 1.0 Preliminary : patch index corresponding to forest
!
IF (.NOT.ASSOCIATED(XFISO))  ALLOCATE(XFISO(SIZE(PSW_FORBIO,1)))
IF (.NOT.ASSOCIATED(XFMONO))  ALLOCATE(XFMONO(SIZE(PSW_FORBIO,1)))

ZFISO_FOR=0.
ZFMONO_FOR=0.
!
!
IPATCH_TREE=VEGTYPE_TO_PATCH(NVT_TREE, NPATCH)
IPATCH_EVER=VEGTYPE_TO_PATCH(NVT_EVER, NPATCH)
IPATCH_CONI=VEGTYPE_TO_PATCH(NVT_CONI, NPATCH)
!
ZTCOR_TREE(:) =  ZTCOR_FUNC(XTG(:,1,IPATCH_TREE))
ZTCOR_EVER(:) =  ZTCOR_FUNC(XTG(:,1,IPATCH_EVER))
ZTCOR_CONI(:) =  ZTCOR_FUNC(XTG(:,1,IPATCH_CONI))
ZTCORM_TREE(:) =  ZTCORM_FUNC(XTG(:,1,IPATCH_TREE))
ZTCORM_EVER(:) =  ZTCORM_FUNC(XTG(:,1,IPATCH_EVER))
ZTCORM_CONI(:) =  ZTCORM_FUNC(XTG(:,1,IPATCH_CONI))
!
!* 1.1 Light and temperature dependant algorithm (ioprene + special case of monoterpenes) 
!
!1.1.1 Using ISBA_Ags explicit light attenuation 
IF (CPHOTO=='AGS') THEN
  ! number of g Gauss level for the integration 
  KNGAUSS= SIZE(XABC)  
  !
  !PAR over Forest canopies, in micro-molE.m-2.s-1 
  ZBVOCPAR(:,:,IPATCH_TREE)= XIACAN(:,:,IPATCH_TREE)*4.7
  ZBVOCPAR(:,:,IPATCH_EVER)= XIACAN(:,:,IPATCH_EVER)*4.7
  ZBVOCPAR(:,:,IPATCH_CONI)= XIACAN(:,:,IPATCH_CONI)*4.7
  !Calculation of radiative attenuation effect in the canopy on correction factor
  !
  ZBVOCSG(:,:) = 0.
  DO JLAYER=1,KNGAUSS
    ZBVOCSG(:,IPATCH_TREE) = ZBVOCSG(:,IPATCH_TREE) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_TREE)) 
    ZBVOCSG(:,IPATCH_EVER) = ZBVOCSG(:,IPATCH_EVER) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_EVER)) 
    ZBVOCSG(:,IPATCH_CONI) = ZBVOCSG(:,IPATCH_CONI) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_CONI)) 
  END DO
  !!
  !isoprene flux from forest (using G95)
  !!
  !! warning, XISOPOT external map accounts for the total forest fraction
  WHERE ( XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER) >0. )
    ZFISO_FOR(:)= XISOPOT(:) *                                                           &
      ( ZTCOR_TREE(:)* ZBVOCSG(:,IPATCH_TREE) * XVEGTYPE(:,NVT_TREE) &
       +ZTCOR_EVER(:)* ZBVOCSG(:,IPATCH_EVER) * XVEGTYPE(:,NVT_EVER) &
       +ZTCOR_CONI(:)* ZBVOCSG(:,IPATCH_CONI) * XVEGTYPE(:,NVT_CONI))&
     /(XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER)) 
  ENDWHERE
  !     
  !cas du monoterpens du sud ??
END IF
!
!1.1.2 using isba std version 
!
IF (CPHOTO=='NON') THEN

  ZRAD_PAR (:)= 0.
  DO JPATCH=1,NPATCH
    ZRAD_PAR (:)= ZRAD_PAR (:) +(PSW_FORBIO(:,JPATCH)*XVEGTYPE(:,JPATCH) ) * XPARCF * 4.7 
  END DO
  ZLCOR_RAD (:) = ZLCOR_FUNC(ZRAD_PAR(:))

  !! warning, XISOPOT external map accounts for the total forest fraction
  WHERE ( XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER) >0. )
    ZFISO_FOR(:)= XISOPOT(:) * ZLCOR_RAD(:)* XCANFAC * &
      ( ZTCOR_TREE(:)* XVEGTYPE(:,NVT_TREE)       &
       +ZTCOR_EVER(:)* XVEGTYPE(:,NVT_EVER)       &
       +ZTCOR_CONI(:)* XVEGTYPE(:,NVT_CONI))      &
     /(XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER)) 
  ENDWHERE

  ! cas quercus du sud ??
END IF
!
! *1.2 Temperature dependant algorithm (monoterpenes general case) 
!
!! warning, XMONOPOT external map accounts for the total forest fraction
WHERE ( XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER) >0. )
  ZFMONO_FOR(:)= XMONOPOT(:) *                                     &
    ( ZTCORM_TREE(:)* XVEGTYPE(:,NVT_TREE)       &
     +ZTCORM_EVER(:)* XVEGTYPE(:,NVT_EVER)       &
     +ZTCORM_CONI(:)* XVEGTYPE(:,NVT_CONI))      &
   /(XVEGTYPE(:,NVT_TREE) + XVEGTYPE(:,NVT_CONI) + XVEGTYPE(:,NVT_EVER)) 
ENDWHERE
!
!---------------------------------------------------------------------------------------
!------------------------------------------------------------------------------------------
!
!2.Contribution of other types of vegetation than forest, consider the vegtype fraction in the pixel 
!------------------------------------------------------------------------------------------
!
!* 2.0 Preliminary : patch index corresponding to grassland, crops (C3+C4)
!
ZFISO_GRASS=0.
ZFMONO_GRASS=0.
ZFISO_CROP=0.
ZFMONO_CROP=0.
!
!
IPATCH_GRAS=VEGTYPE_TO_PATCH(NVT_GRAS, NPATCH)
IPATCH_TROG=VEGTYPE_TO_PATCH(NVT_TROG, NPATCH)
IPATCH_PARK=VEGTYPE_TO_PATCH(NVT_PARK, NPATCH)
IPATCH_C3  =VEGTYPE_TO_PATCH(NVT_C3,   NPATCH)
IPATCH_C4  =VEGTYPE_TO_PATCH(NVT_C4,   NPATCH)
IPATCH_IRR =VEGTYPE_TO_PATCH(NVT_IRR,  NPATCH)
!
!
!* 2.1 Light and temperature dependant algorithm (ioprene + special case of monoterpenes) 
!
!  2.1.1 Using ISBA_Ags explicit light attenuation 
IF (CPHOTO=='AGS') THEN
!IF (CGROUND=='ISBA' .AND. CPHOTO=='AGS') THEN

  KNGAUSS= SIZE(XABC)  
  !
  !PAR over Gassland  canopies, in micro-molE.m-2.s-1 
  ZBVOCPAR(:,:,IPATCH_GRAS)= XIACAN(:,:,IPATCH_GRAS)*4.7
  ZBVOCPAR(:,:,IPATCH_TROG)= XIACAN(:,:,IPATCH_TROG)*4.7
  ZBVOCPAR(:,:,IPATCH_PARK)= XIACAN(:,:,IPATCH_PARK)*4.7
  ZBVOCPAR(:,:,IPATCH_C3  ) = XIACAN(:,:,IPATCH_C3  )*4.7
  ZBVOCPAR(:,:,IPATCH_C4  ) = XIACAN(:,:,IPATCH_C4  )*4.7
  ZBVOCPAR(:,:,IPATCH_IRR ) = XIACAN(:,:,IPATCH_IRR )*4.7
  !
  !Calculation of radiative attenuation effect in the canopy on correction factor
  !
  !
  ZBVOCSG(:,IPATCH_GRAS)=0.
  ZBVOCSG(:,IPATCH_TROG)=0.
  ZBVOCSG(:,IPATCH_PARK)=0.
  !
  !
  DO JLAYER=1,KNGAUSS
    ZBVOCSG(:,IPATCH_GRAS) = ZBVOCSG(:,IPATCH_GRAS) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_GRAS))   
    ZBVOCSG(:,IPATCH_TROG) = ZBVOCSG(:,IPATCH_TROG) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_TROG))   
    ZBVOCSG(:,IPATCH_PARK) = ZBVOCSG(:,IPATCH_PARK) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_PARK))   
  END DO
  !
  ZBVOCSG(:,IPATCH_C3  )=0.
  ZBVOCSG(:,IPATCH_C4  )=0.
  ZBVOCSG(:,IPATCH_IRR )=0.
  DO JLAYER=1,KNGAUSS 
    ZBVOCSG(:,IPATCH_C3  ) = ZBVOCSG(:,IPATCH_C3  ) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_C3  ))   
    ZBVOCSG(:,IPATCH_C4  ) = ZBVOCSG(:,IPATCH_C4  ) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_C4  ))   
    ZBVOCSG(:,IPATCH_IRR ) = ZBVOCSG(:,IPATCH_IRR ) + XPOI(JLAYER) * &
          ZLCOR_FUNC(ZBVOCPAR(:,JLAYER,IPATCH_IRR ))   
  END DO
  !!
  !isoprene flux from Grassland  (using simpson + G95)
  !!
  !! warning, XISOPOT_GRASS DOES NOT account for the total grass fraction
  ZFISO_GRASS(:)= XISOPOT_GRASS * XVEGTYPE (:,NVT_GRAS) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_GRAS))*                   &
        ZBVOCSG(:,IPATCH_GRAS)                              &
                   + XISOPOT_GRASS * XVEGTYPE (:,NVT_TROG) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_TROG))*                   &
        ZBVOCSG(:,IPATCH_TROG)                              &
                   + XISOPOT_GRASS * XVEGTYPE (:,NVT_PARK) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_PARK))*                   &
        ZBVOCSG(:,IPATCH_PARK) 

  !! warning, XISOPOT_CROP DOES NOT account for the total crop fraction
  ZFISO_CROP(:)= XISOPOT_CROP  * XVEGTYPE (:,NVT_C3)*           &
        ZTCOR_FUNC(XTG(:,1,IPATCH_C3  ))* ZBVOCSG(:,IPATCH_C3  )  &
                  + XISOPOT_CROP  * XVEGTYPE (:,NVT_C4)*           &
        ZTCOR_FUNC(XTG(:,1,IPATCH_C4  ))* ZBVOCSG(:,IPATCH_C4  ) &
                  + XISOPOT_CROP  * XVEGTYPE (:,NVT_IRR)*          &
        ZTCOR_FUNC(XTG(:,1,IPATCH_IRR ))* ZBVOCSG(:,IPATCH_IRR ) 

END IF
!
! 2 .2.2 using isba std version 
!
!IF (CGROUND=='ISBA' .AND. CPHOTO=='NON') THEN
IF (CPHOTO=='NON') THEN

!UPG
  ZRAD_PAR (:)= 0.
  DO JPATCH=1,NPATCH
  ZRAD_PAR (:)= ZRAD_PAR (:) +(PSW_FORBIO(:,JPATCH)*XVEGTYPE(:,JPATCH)) * XPARCF * 4.7 
  END DO
!UPG
  !ZRAD_PAR (:)= (PSW_FORBIO(:) + XSCASRFSWD) * XPARCF * 4.7 

  ZFISO_GRASS(:)= XISOPOT_GRASS * XVEGTYPE(:,NVT_GRAS) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_GRAS))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC                   &
                   + XISOPOT_GRASS * XVEGTYPE(:,NVT_TROG) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_TROG))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC                   &
                   + XISOPOT_GRASS * XVEGTYPE(:,NVT_PARK) *&
        ZTCOR_FUNC(XTG(:,1,IPATCH_PARK))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC 

  ZFISO_CROP(:)= XISOPOT_CROP * XVEGTYPE(:,NVT_C3) *    &
        ZTCOR_FUNC(XTG(:,1,IPATCH_C3  ))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC                   &
                  + XISOPOT_CROP * XVEGTYPE(:,NVT_C4) *    &
        ZTCOR_FUNC(XTG(:,1,IPATCH_C4  ))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC                   &
                  + XISOPOT_CROP * XVEGTYPE(:,NVT_IRR)*    &
        ZTCOR_FUNC(XTG(:,1,IPATCH_IRR ))*                  &
        ZLCOR_FUNC(ZRAD_PAR(:))* XCANFAC 
END IF
!
! *2.2 Temperature dependant algorithm (monoterpenes general case) 
!

ZFMONO_GRASS(:)= XMONOPOT_GRASS*XVEGTYPE(:,NVT_GRAS)*ZTCORM_FUNC(XTG(:,1,IPATCH_GRAS))&
                  + XMONOPOT_GRASS*XVEGTYPE(:,NVT_TROG)*ZTCORM_FUNC(XTG(:,1,IPATCH_TROG))&
                  + XMONOPOT_GRASS*XVEGTYPE(:,NVT_PARK)*ZTCORM_FUNC(XTG(:,1,IPATCH_PARK)) 
ZFMONO_CROP (:)= XMONOPOT_CROP *XVEGTYPE(:,NVT_C3  )*ZTCORM_FUNC(XTG(:,1,IPATCH_C3  ))&
                  + XMONOPOT_CROP *XVEGTYPE(:,NVT_C4  )*ZTCORM_FUNC(XTG(:,1,IPATCH_C4  ))&
                  + XMONOPOT_CROP *XVEGTYPE(:,NVT_IRR )*ZTCORM_FUNC(XTG(:,1,IPATCH_IRR )) 
!
!
!3.Summation of different contribution for fluxes 
!------------------------------------------------
!
!isoprene in ppp.m.s-1
XFISO (:)=(3.0012E-10/3600.) * ( ZFISO_FOR(:)+ ZFISO_GRASS(:)+ ZFISO_CROP(:))+ 1E-17
!
!monoterpenes
XFMONO(:)=(1.5006E-10/3600.) * ( ZFMONO_FOR(:)+ ZFMONO_GRASS(:)+ZFMONO_CROP(:))+ 1E-17
!
! conversion in molecules/m2/s
!
XFISO(:)  = XFISO(:)  * XAVOGADRO * PRHOA(:) / XMD
XFMONO(:) = XFMONO(:) * XAVOGADRO * PRHOA(:) / XMD
!
DO JSV=NSV_CHSBEG,NSV_CHSEND
   IF (CSV(JSV) == "BIO") THEN
   ! RELACS CASE
   PSFTS(:,JSV) = PSFTS(:,JSV) + (XFISO(:) + XFMONO(:)) 
   ELSE IF (CSV(JSV) == "ISO") THEN
   ! RACM CASE
   PSFTS(:,JSV) = PSFTS(:,JSV) + XFISO(:) 
   ELSE IF (CSV(JSV) == "API") THEN
   ! RACM CASE
   PSFTS(:,JSV) = PSFTS(:,JSV) + 0.5 * XFMONO(:) 
   ELSE IF (CSV(JSV) == "LIM") THEN
   ! RACM CASE
   PSFTS(:,JSV) = PSFTS(:,JSV) + 0.5 * XFMONO(:)
   ! CACM or RELACS 2 CASE
   ELSE IF (CSV(JSV) == "ISOP") THEN
   PSFTS(:,JSV) = PSFTS(:,JSV) + XFISO(:)
   ELSE IF (CSV(JSV) == "BIOL") THEN
   PSFTS(:,JSV) = PSFTS(:,JSV) + 0.5 * XFMONO(:)
   ELSE IF (CSV(JSV) == "BIOM") THEN
   PSFTS(:,JSV) = PSFTS(:,JSV) + 0.5 * XFMONO(:)
   ENDIF
END DO
!
DEALLOCATE(ZBVOCPAR)
DEALLOCATE(ZBVOCSG)
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:CH_BVOCEM_N',1,ZHOOK_HANDLE)
!
!
!**********************************************************************************
CONTAINS
!
!--------------------------------------------------------------------------
FUNCTION ZLCOR_FUNC(ZX)

REAL, DIMENSION(:)          :: ZX
REAL, DIMENSION(SIZE(ZX))   :: ZLCOR_FUNC
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZLCOR_FUNC',0,ZHOOK_HANDLE)
ZLCOR_FUNC(:)=0.
ZLCOR_FUNC(:) = ZX(:)*XISO_CL*XISO_ALF/(1+(XISO_ALF**2)*(ZX(:)**2))**0.5
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZLCOR_FUNC',1,ZHOOK_HANDLE)
!
END FUNCTION ZLCOR_FUNC
!---------------------------------------------------------------------------
!
FUNCTION ZTCOR_FUNC(ZX)

REAL, PARAMETER             :: R   = 8.314
REAL, DIMENSION(:)          :: ZX
REAL, DIMENSION(SIZE(ZX))   :: ZTCOR_FUNC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZTCOR_FUNC',0,ZHOOK_HANDLE)
ZTCOR_FUNC(:)=0.
ZTCOR_FUNC(:) = EXP(XISO_CT1*(ZX(:)-XISO_BTS)/(R*XISO_BTS*ZX))     &
        /(1+EXP(XISO_CT2*(ZX(:)-XISO_BTM)/(R*XISO_BTS*ZX(:))))     
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZTCOR_FUNC',1,ZHOOK_HANDLE)
!
END FUNCTION ZTCOR_FUNC
!---------------------------------------------------------------------------
!
FUNCTION ZTCORM_FUNC(ZX)

REAL, DIMENSION(:)          :: ZX
REAL, DIMENSION(SIZE(ZX))   :: ZTCORM_FUNC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZTCORM_FUNC',0,ZHOOK_HANDLE)
ZTCORM_FUNC(:)=0.
ZTCORM_FUNC(:) = EXP(XMONO_BETA*(ZX(:)-XMONO_T3))   
IF (LHOOK) CALL DR_HOOK('MODI_CH_BVOCEM_N:ZTCORM_FUNC',1,ZHOOK_HANDLE)
!
END FUNCTION ZTCORM_FUNC
!---------------------------------------------------------------------------
!
!---------------------------------------------------------------------------
!
END SUBROUTINE CH_BVOCEM_n
