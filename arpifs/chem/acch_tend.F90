!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACCH_TEND(KIDIA,KFDIA,KLON,KNCHEM,PHNM,PK,PQM,LDAY,PART_HNO3,PART_H2O,PART_HCl,PART_HBr,ZPROD,ZLOSS)

!     Sujet.
!     ------
!     - CALCUL DES TENDANCES CHIMIQUES POUR LES ESPECES A
!       LONGUE DUREE DE VIE, BASE SUR LE CODE MOCAGE
!     - PHOTOCHEMICAL TENDANCIES FOR LONG-LIVED SPECIES,
!       BASED UPON MOCAGE SOURCE CODE

!**   Interface.
!     ----------
!        *CALL* *ACCH_TEND*

!     Externes.
!     ---------

!     Methode.
!     --------

!     Auteur.
!     -------
!        00-08, H. Teyssedre, V.-H. Peuch, code MOCAGE

!     Modifications.
!     --------------
!        10-04, H. Teyssedre, D. Saint-Martin, version ARPEGE-Climat
!        12-03, H. Teyssedre, suppression des CDLOCK
!        16-03  M. Michou optimization
!        16-11  D. St-Martin introduce geo-chemical CO2 (JPCO2g)
!        18-09, M. Michou, routine adapted from ARPEGE-Climat 6.3 to ARPIFS cy 46
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE ARPCLIM_CHEM_MODULE,  ONLY : CHEM_LONLYSTRAT, JPCHEM_NK,                     &
! CHEMICAL LONG-LIVED SPECIES (TRANSPORTED)
&  JPN2O       ,JPCH4       ,JPH2O       ,JPHNO3      ,JPN2O5        &
& ,JPCO        ,JPOClO      ,JPHCl       ,JPClONO2    ,JPHOCl        &
& ,JPCl2       ,JPH2O2      ,JPClNO2     ,JPHBr       ,JPBrONO2      &
& ,JPHNO4      ,JPCl2O2     ,JPHOBr      ,JPBrCl      ,JPHCHO        &
& ,JPMO2       ,JPOP1       ,JPCFC11     ,JPCFC12     ,JPCFC113      &
& ,JPCCl4      ,JPCH3CCl3   ,JPCH3Cl     ,JPHCFC22    ,JPCH3Br       &
& ,JPH1211     ,JPH1301     ,JPH2SO4     ,JPPSC       ,JPCO2         &
! CHEMICAL SPECIES USED FOR TROPOSPHERIC CHEMISTRY ONLY
& ,JPHONO      ,JPSO2       ,JPETH       ,JPALKANEbis ,JPALKENEbis   &
& ,JPISOTOT    ,JPAROMATIC  ,JPALD       ,JPKET       ,JPMACR        &
& ,JPONIT      ,JPPAN       ,JPOP2       ,JPHC8P      ,JPOLIP        &
& ,JPISOP      ,JPPHO       ,JPTOLP      ,JPACO3      ,JPOLNN        &
& ,JPXO2       ,JPSULF      ,JPNIGHTNO                               &
! CHEMICAL FAMILIES
& ,JPOx        ,JPNOx       ,JPClOx      ,JPBrOx      ,JPNOy         &
& ,JPCly       ,JPBry                                                &
! SPECIFIC TRACERS
& ,JPLINO3     ,JPTRFROID   ,JPLIN_AOA   ,JPCO2g                     &
! CHEMICAL SHORT-LIVED SPECIES (AT EQUILIBRIUM)
& ,JPO3P       ,JPO1D       ,JPO3        ,JPN         ,JPNO          &
& ,JPNO2       ,JPNO3       ,JPClO       ,JPCl        ,JPBrO         &
& ,JPBr        ,JPH         ,JPOH        ,JPHO2       ,JPCH3         &
& ,JPCH3O      ,JPADDT                                               &
! PHOTOLYSIS
& ,JPJ_NO2     ,JPJ_O3a     ,JPJ_O3b     ,JPJ_HONO    ,JPJ_HNO3      &
& ,JPJ_HNO4    ,JPJ_NO3a    ,JPJ_NO3b    ,JPJ_H2O2    ,JPJ_HCHOa     &
& ,JPJ_HCHOb   ,JPJ_ALD     ,JPJ_OP1     ,JPJ_OP2     ,JPJ_KET       &
& ,JPJ_MACR    ,JPJ_ONIT    ,JPJ_O2      ,JPJ_N2O5    ,JPJ_H2O       &
& ,JPJ_N2O     ,JPJ_HOCl    ,JPJ_ClONO2a ,JPJ_ClONO2b ,JPJ_Cl2O2     &
& ,JPJ_HCl     ,JPJ_Cl2     ,JPJ_ClNO2   ,JPJ_BrO     ,JPJ_BrONO2    &
& ,JPJ_HOBr    ,JPJ_OClO    ,JPJ_BrCl    ,JPJ_CFC11   ,JPJ_CFC12     &
& ,JPJ_CFC113  ,JPJ_CCl4    ,JPJ_CH3CCl3 ,JPJ_CH3Cl   ,JPJ_HCFC22    &
& ,JPJ_CH3Br   ,JPJ_H1211   ,JPJ_H1301   ,JPJ_NO      ,JPJ_CO2       &
! CHEMICAL REACTIONS (INCLUDING PHOTOLYSIS)
& ,JPK_JNO2         ,JPK_JO3a         ,JPK_JO3b         ,JPK_JHONO        ,JPK_JHNO3        &
& ,JPK_JHNO4a       ,JPK_JHNO4b       ,JPK_JNO3a        ,JPK_JNO3b        ,JPK_JH2O2        &
& ,JPK_JHCHOa       ,JPK_JHCHOb       ,JPK_JALD         ,JPK_JOP1         ,JPK_JOP2a        &
& ,JPK_JOP2b        ,JPK_JKET         ,JPK_JMACR        ,JPK_JONITa       ,JPK_JONITb       &
& ,JPK_JO2          ,JPK_JN2O5        ,JPK_JH2O         ,JPK_JN2O         ,JPK_JHOCl        &
& ,JPK_JClONO2a     ,JPK_JClONO2b     ,JPK_JCl2O2       ,JPK_JHCl         ,JPK_JCl2         &
& ,JPK_JClNO2       ,JPK_JBrO         ,JPK_JBrONO2      ,JPK_JHOBr        ,JPK_JOClO        &
& ,JPK_JBrCl        ,JPK_JCFC11       ,JPK_JCFC12       ,JPK_JCFC113      ,JPK_JCCl4        &
& ,JPK_JCH3CCl3     ,JPK_JCH3Cl       ,JPK_JHCFC22      ,JPK_JCH3Br       ,JPK_JH1211       &
& ,JPK_JH1301       ,JPK_JNO          ,JPK_JCO2                                             &
& ,JPK_O3P_O2       ,JPK_O3P_O3       ,JPK_O1D_N2a      ,JPK_O1D_O2       ,JPK_O1D_H2O      &
& ,JPK_O3_OH        ,JPK_O3_HO2       ,JPK_OH_HO2       ,JPK_H2O2_OH      ,JPK_HO2_HO2a     &
& ,JPK_HO2_HO2b     ,JPK_O3P_NO       ,JPK_O3P_NO2a     ,JPK_O3P_NO2b     ,JPK_OH_NO        &
& ,JPK_OH_NO2       ,JPK_OH_NO3       ,JPK_HO2_NO       ,JPK_HO2_NO2      ,JPK_HNO4         &
& ,JPK_HO2_NO3a     ,JPK_HO2_NO3b     ,JPK_OH_HONO      ,JPK_OH_HNO3      ,JPK_OH_HNO4      &
& ,JPK_O3_NO        ,JPK_O3_NO2       ,JPK_NO_NO        ,JPK_NO3_NO       ,JPK_NO3_NO2a     &
& ,JPK_NO3_NO2b     ,JPK_N2O5         ,JPK_NO3_NO3      ,JPK_OH_H2        ,JPK_OH_SO2       &
& ,JPK_CO_OHa       ,JPK_ISOTOT_O3P   ,JPK_CH4_OH       ,JPK_ETH_OH       ,JPK_ALKANEbis_OHa&
& ,JPK_ALKENEbis_OHb,JPK_ISOTOT_OH    ,JPK_AROMATIC_OH  ,JPK_HCHO_OH      ,JPK_ALD_OH       &
& ,JPK_KET_OH       ,JPK_MACR_OH      ,JPK_OP1_OHa      ,JPK_OP1_OHb      ,JPK_OP2_OH       &
& ,JPK_PAN_OH       ,JPK_ONIT_OH      ,JPK_HCHO_NO3     ,JPK_ALD_NO3      ,JPK_MACR_NO3     &
& ,JPK_AROMATIC_NO3 ,JPK_ALKENEbis_NO3,JPK_ISOTOT_NO3   ,JPK_PAN_NO3      ,JPK_ALKENEbis_O3 &
& ,JPK_ISOTOT_O3    ,JPK_MACR_O3      ,JPK_PAN_O3       ,JPK_PHO_NO2      ,JPK_PHO_HO2      &
& ,JPK_ADDT_NO2     ,JPK_ADDT_O2a     ,JPK_ADDT_O2b     ,JPK_ADDT_O3      ,JPK_ACO3_NO2     &
& ,JPK_PAN          ,JPK_MO2_NO       ,JPK_HC8P_NO      ,JPK_OLIP_NO      ,JPK_ISOP_NO      &
& ,JPK_TOLP_NO      ,JPK_ACO3_NO      ,JPK_OLNN_NO      ,JPK_MO2_HO2      ,JPK_HC8P_HO2     &
& ,JPK_OLIP_HO2     ,JPK_ISOP_HO2     ,JPK_TOLP_HO2     ,JPK_ACO3_HO2     ,JPK_OLNN_HO2     &
& ,JPK_MO2_MO2      ,JPK_HC8P_MO2     ,JPK_OLIP_MO2     ,JPK_ISOP_MO2     ,JPK_TOLP_MO2     &
& ,JPK_ACO3_MO2     ,JPK_OLNN_MO2     ,JPK_HC8P_ACO3    ,JPK_OLIP_ACO3    ,JPK_ISOP_ACO3    &
& ,JPK_TOLP_ACO3    ,JPK_ACO3_ACO3    ,JPK_OLNN_ACO3    ,JPK_OLNN_OLNNa   ,JPK_OLNN_OLNNb   &
& ,JPK_MO2_NO3      ,JPK_HC8P_NO3     ,JPK_OLIP_NO3     ,JPK_ISOP_NO3     ,JPK_TOLP_NO3     &
& ,JPK_ACO3_NO3     ,JPK_OLNN_NO3     ,JPK_XO2_HO2      ,JPK_XO2_MO2      ,JPK_XO2_ACO3     &
& ,JPK_XO2_XO2      ,JPK_XO2_NO       ,JPK_XO2_NO3      ,JPK_H_O2         ,JPK_O3_H         &
& ,JPK_O1D_H2       ,JPK_O3P_OH       ,JPK_O3P_HO2      ,JPK_H_HO2a       ,JPK_H_HO2b       &
& ,JPK_H_HO2c       ,JPK_H2_O3P       ,JPK_OH_OHa       ,JPK_OH_OHb       ,JPK_N_NO         &
& ,JPK_N_O2         ,JPK_O1D_N2Oa     ,JPK_O1D_N2Ob     ,JPK_O1D_CH4a     ,JPK_O1D_CH4b     &
& ,JPK_O1D_CH4c     ,JPK_CH3_O3P      ,JPK_CH3_O2       ,JPK_HCHO_O3P     ,JPK_HCHO_Cl      &
& ,JPK_CH3O_O2      ,JPK_MO2_ClO      ,JPK_HCHO_Br      ,JPK_Cl_O3        ,JPK_ClO_O3P      &
& ,JPK_ClO_NO       ,JPK_Cl_CH4       ,JPK_Cl_H2        ,JPK_Cl_HO2a      ,JPK_Cl_HO2b      &
& ,JPK_ClO_OHa      ,JPK_ClO_OHb      ,JPK_OH_HCl       ,JPK_ClO_NO2      ,JPK_O3P_ClONO2   &
& ,JPK_ClO_HO2      ,JPK_OH_HOCl      ,JPK_O3P_HOCl     ,JPK_Cl_NO2       ,JPK_Cl_HOCl      &
& ,JPK_ClO_ClOa     ,JPK_Cl2O2        ,JPK_ClO_ClOb     ,JPK_ClO_ClOc     ,JPK_O1D_CFC11    &
& ,JPK_O1D_CFC12    ,JPK_O1D_CFC113   ,JPK_O1D_CCl4     ,JPK_OH_CH3CCl3   ,JPK_OH_CH3Cl     &
& ,JPK_O1D_HCFC22   ,JPK_OH_HCFC22    ,JPK_Br_O3        ,JPK_BrO_O3P      ,JPK_BrO_NO       &
& ,JPK_BrO_ClOa     ,JPK_BrO_ClOb     ,JPK_BrO_ClOc     ,JPK_BrO_BrO      ,JPK_Br_HO2       &
& ,JPK_O1D_HBr      ,JPK_BrO_OH       ,JPK_OH_HBr       ,JPK_BrO_NO2      ,JPK_BrO_HO2      &
& ,JPK_HOBr_O3P     ,JPK_O1D_CH3Br    ,JPK_OH_CH3Br     ,JPK_O1D_H1211    ,JPK_O1D_H1301    &
& ,JPK_O3P_O3P      ,JPK_ClONO2_H2O   ,JPK_ClONO2_HCl   ,JPK_N2O5_H2O     ,JPK_N2O5_HCl     &
& ,JPK_HOCl_HCl     ,JPK_BrONO2_H2O   ,JPK_HOBr_HCl     ,JPK_HOBr_HBr     ,JPK_HOCl_HBr     &
& ,JPK_CO_OHb       ,JPK_O1D_N2b      ,JPK_O1D_O3a      ,JPK_O1D_O3b      
 
 IMPLICIT NONE

! -- ARGUMENTS
INTEGER(KIND=JPIM), INTENT(IN) :: KIDIA               ! START OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN) :: KFDIA               ! END OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN) :: KLON                ! HORIZONTAL DIMENSION
INTEGER(KIND=JPIM), INTENT(IN) :: KNCHEM              ! NUMBER OF CHEMICAL SPECIES 
REAL(KIND=JPRB), INTENT(IN)    :: PHNM(KLON)          ! NUMBER OF AIR MOLECULES (MOLEC./CM**2)
REAL(KIND=JPRB), INTENT(IN)    :: PK(KLON,JPCHEM_NK)  ! CHEMICAL REACTION RATES (SEE JPL-PUBLICATIONS FOR UNITS)
LOGICAL, INTENT(IN)            :: LDAY(KLON)          ! .TRUE. IF DAY; NIGHT IF NOT
REAL(KIND=JPRB), INTENT(IN)    :: PQM(KLON,KNCHEM)     ! 3D-FIELDS OF CHEMICAL SPECIES (VOLUMIC MIXING RATIOS)
REAL(KIND=JPRB), INTENT(IN)    :: PART_HNO3(KLON)     ! FRACTION OF GASEOUS HNO3 (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_H2O(KLON)      ! FRACTION OF GASEOUS H2O (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_HCl(KLON)      ! FRACTION OF GASEOUS HCl (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_HBr(KLON)      ! FRACTION OF GASEOUS HBr (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(OUT)   :: ZPROD(KLON,KNCHEM)   ! CHEMICAL TENDANCY FOR PRODUCTION
REAL(KIND=JPRB), INTENT(OUT)   :: ZLOSS(KLON,KNCHEM)   ! CHEMICAL TENDANCY FOR DESTRUCTION


! -- LOCAL VARIABLES
INTEGER(KIND=JPIM) :: JX, JY
REAL(KIND=JPRB) :: ZDAY(KLON)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! CHECK RELIABILITY OF INPUT ARGUMENTS.
IF (LHOOK) CALL DR_HOOK('ACCH_TEND',0,ZHOOK_HANDLE)

DO JX=KIDIA,KFDIA
  IF (LDAY(JX)) THEN
    ZDAY(JX) = 1.0
  ELSE
    ZDAY(JX) = 0.0
  ENDIF
ENDDO

DO JY=1, KNCHEM
  ZPROD(:,JY) = 0.0d0
  ZLOSS(:,JY) = 0.0d0
ENDDO

DO JX=KIDIA,KFDIA

  ZPROD(JX,JPN2O) =  + PK(JX,JPK_O1D_N2b)*PQM(JX,JPO1D)*0.78*PHNM(JX)

  ZLOSS(JX,JPN2O) =  + PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_N2Oa) + PK(JX,JPK_O1D_N2Ob) ) +   &
 &  PK(JX,JPK_JN2O)

  ZPROD(JX,JPCH4) =  + 0.03912*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis)*PQM(JX,JPO3)

  ZLOSS(JX,JPCH4) =  + PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_CH4a) + PK(JX,JPK_O1D_CH4b) +     &
 &  PK(JX,JPK_O1D_CH4c) ) + PK(JX,JPK_CH4_OH)*PQM(JX,JPOH) + PK(JX,JPK_Cl_CH4)*PQM(JX,JPCl)

  ZPROD(JX,JPH2O) =  + PQM(JX,JPOH)*( + PK(JX,JPK_OH_HO2)*PQM(JX,JPHO2) +                &
 &  PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) + PK(JX,JPK_OH_HONO)*PQM(JX,JPHONO) +              &
 &  PK(JX,JPK_OH_HNO3)*PQM(JX,JPHNO3)*PART_HNO3(JX) + PK(JX,JPK_OH_HNO4)*PQM(JX,JPHNO4) + &
 &  PK(JX,JPK_OH_H2)*5.e-7*PHNM(JX) + PK(JX,JPK_CH4_OH)*PQM(JX,JPCH4) +                  &
 &  PK(JX,JPK_ETH_OH)*PQM(JX,JPETH) + PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +     &
 &  PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) + PK(JX,JPK_ALD_OH)*PQM(JX,JPALD) +                &
 &  PK(JX,JPK_KET_OH)*PQM(JX,JPKET) + 0.76844*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) +        &
 &  PK(JX,JPK_OP1_OHa)*PQM(JX,JPOP1) + PK(JX,JPK_OP1_OHb)*PQM(JX,JPOP1) +                &
 &  0.23046*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) + PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) +        &
 &  PK(JX,JPK_OH_OHa)*PQM(JX,JPOH) + PK(JX,JPK_OH_HCl)*PQM(JX,JPHCl)*PART_HCl(JX) +      &
 &  PK(JX,JPK_OH_HOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPCH3CCl3) +        &
 &  PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPCH3Cl) + PK(JX,JPK_OH_HCFC22)*PQM(JX,JPHCFC22) +        &
 &  PK(JX,JPK_OH_HBr)*PQM(JX,JPHBr)*PART_HBr(JX) + PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br) ) + &
 &  PK(JX,JPK_H_HO2c)*PQM(JX,JPH)*PQM(JX,JPHO2) + PQM(JX,JPHOCl)*( +                     &
 &  PK(JX,JPK_HOCl_HCl)*PQM(JX,JPHCl) + PK(JX,JPK_HOCl_HBr)*PQM(JX,JPHBr) ) +            &
 &  PQM(JX,JPHOBr)*( + PK(JX,JPK_HOBr_HCl)*PQM(JX,JPHCl) +                               &
 &  PK(JX,JPK_HOBr_HBr)*PQM(JX,JPHBr) )

  ZLOSS(JX,JPH2O) = ( + PK(JX,JPK_JH2O) +                                                &
 &  PK(JX,JPK_O1D_H2O)*PQM(JX,JPO1D) )*PART_H2O(JX) + (                                  &
 &  PK(JX,JPK_ClONO2_H2O)*PQM(JX,JPClONO2) + PK(JX,JPK_N2O5_H2O)*PQM(JX,JPN2O5) +        &
 &  PK(JX,JPK_BrONO2_H2O)*PQM(JX,JPBrONO2) )*( 1. - PART_H2O(JX) )

  ZPROD(JX,JPHNO3) =  + PQM(JX,JPNO3)*( + PK(JX,JPK_HO2_NO3a)*PQM(JX,JPHO2) +            &
 &  PK(JX,JPK_HCHO_NO3)*PQM(JX,JPHCHO) + PK(JX,JPK_ALD_NO3)*PQM(JX,JPALD) +              &
 &  0.90869*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +                                         &
 &  PK(JX,JPK_AROMATIC_NO3)*PQM(JX,JPAROMATIC) ) +                                       &
 &  PQM(JX,JPH2O)*( + PK(JX,JPK_ClONO2_H2O)*PQM(JX,JPClONO2) +                           &
 &  2.0*PK(JX,JPK_N2O5_H2O)*PQM(JX,JPN2O5) + PK(JX,JPK_BrONO2_H2O)*PQM(JX,JPBrONO2) ) +  &
 &  PQM(JX,JPHCl)*( + PK(JX,JPK_ClONO2_HCl)*PQM(JX,JPClONO2) +                           &
 &  PK(JX,JPK_N2O5_HCl)*PQM(JX,JPN2O5) ) + PK(JX,JPK_OH_NO2)*PQM(JX,JPOH)*PQM(JX,JPNO2)

  ZLOSS(JX,JPHNO3) = ( + PK(JX,JPK_JHNO3) + PK(JX,JPK_OH_HNO3)*PQM(JX,JPOH) )*PART_HNO3(JX)

  ZPROD(JX,JPN2O5) =  + PK(JX,JPK_NO3_NO2b)*PQM(JX,JPNO3)*PQM(JX,JPNO2)

  ZLOSS(JX,JPN2O5) =  + PK(JX,JPK_JN2O5) + PK(JX,JPK_N2O5) +                             &
 &  PK(JX,JPK_N2O5_H2O)*PQM(JX,JPH2O) + PK(JX,JPK_N2O5_HCl)*PQM(JX,JPHCl)

  ZPROD(JX,JPCO) =  + PQM(JX,JPHCHO)*( + PK(JX,JPK_JHCHOa) + PK(JX,JPK_JHCHOb) +         &
 &  PK(JX,JPK_HCHO_OH)*PQM(JX,JPOH) + PK(JX,JPK_HCHO_NO3)*PQM(JX,JPNO3) +                &
 &  PK(JX,JPK_HCHO_O3P)*PQM(JX,JPO3P) + PK(JX,JPK_HCHO_Cl)*PQM(JX,JPCl) +                &
 &  PK(JX,JPK_HCHO_Br)*PQM(JX,JPBr) ) + PQM(JX,JPMACR)*( + 0.9118*PK(JX,JPK_JMACR) +     &
 &  1.03417*PK(JX,JPK_MACR_OH)*PQM(JX,JPOH) + 1.28646*PK(JX,JPK_MACR_NO3)*PQM(JX,JPNO3) + &
 &  0.65571*PK(JX,JPK_MACR_O3)*PQM(JX,JPO3) ) + PQM(JX,JPO3)*( +                         &
 &  0.36475*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                                &
 &  0.36*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) + 0.13*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) + &
 &  PK(JX,JPK_JALD)*PQM(JX,JPALD) +                                                      &
 &  0.01*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT)*PQM(JX,JPO3P) +                          &
 &  PK(JX,JPK_JCO2)*PQM(JX,JPCO2) +                                                      &
 &  0.02327*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis)*PQM(JX,JPOH)

  ZLOSS(JX,JPCO) = ( + PK(JX,JPK_CO_OHa) + PK(JX,JPK_CO_OHb) )*PQM(JX,JPOH)

  ZPROD(JX,JPCO2) = ( + PK(JX,JPK_CO_OHa) + PK(JX,JPK_CO_OHb) )*PQM(JX,JPCO)*PQM(JX,JPOH)

  ZLOSS(JX,JPCO2) = + PK(JX,JPK_JCO2)

  ZPROD(JX,JPCO2g) = ZPROD(JX,JPCO2)

  ZLOSS(JX,JPCO2g) = ZLOSS(JX,JPCO2)

  ZPROD(JX,JPOClO) =  + PQM(JX,JPClO)*( + PK(JX,JPK_ClO_ClOc)*PQM(JX,JPClO) +            &
 &  PK(JX,JPK_BrO_ClOa)*PQM(JX,JPBrO) )

  ZLOSS(JX,JPOClO) =  + PK(JX,JPK_JOClO)

  ZPROD(JX,JPHCl) =  + PQM(JX,JPCl)*( + PK(JX,JPK_HCHO_Cl)*PQM(JX,JPHCHO) +              &
 &  PK(JX,JPK_Cl_CH4)*PQM(JX,JPCH4) + PK(JX,JPK_Cl_H2)*5.e-7*PHNM(JX) +                  &
 &  PK(JX,JPK_Cl_HO2a)*PQM(JX,JPHO2) ) + PK(JX,JPK_ClO_OHb)*PQM(JX,JPClO)*PQM(JX,JPOH)

  ZLOSS(JX,JPHCl) = ( + PK(JX,JPK_JHCl) + PK(JX,JPK_OH_HCl)*PQM(JX,JPOH) )*PART_HCl(JX) + &
 &  PK(JX,JPK_ClONO2_HCl)*PQM(JX,JPClONO2) + PK(JX,JPK_N2O5_HCl)*PQM(JX,JPN2O5) +        &
 &  PK(JX,JPK_HOCl_HCl)*PQM(JX,JPHOCl) + PK(JX,JPK_HOBr_HCl)*PQM(JX,JPHOBr)

  ZPROD(JX,JPClONO2) =  + PK(JX,JPK_ClO_NO2)*PQM(JX,JPClO)*PQM(JX,JPNO2)

  ZLOSS(JX,JPClONO2) =  + PK(JX,JPK_JClONO2a) + PK(JX,JPK_JClONO2b) +                    &
 &  PK(JX,JPK_O3P_ClONO2)*PQM(JX,JPO3P) + PK(JX,JPK_ClONO2_H2O)*PQM(JX,JPH2O) +          &
 &  PK(JX,JPK_ClONO2_HCl)*PQM(JX,JPHCl)

  ZPROD(JX,JPHOCl) =  + PK(JX,JPK_ClO_HO2)*PQM(JX,JPClO)*PQM(JX,JPHO2) +                 &
 &  PK(JX,JPK_ClONO2_H2O)*PQM(JX,JPClONO2)*PQM(JX,JPH2O)

  ZLOSS(JX,JPHOCl) =  + PK(JX,JPK_JHOCl) + PK(JX,JPK_OH_HOCl)*PQM(JX,JPOH) +             &
 &  PK(JX,JPK_O3P_HOCl)*PQM(JX,JPO3P) + PK(JX,JPK_Cl_HOCl)*PQM(JX,JPCl) +                &
 &  PK(JX,JPK_HOCl_HCl)*PQM(JX,JPHCl) + PK(JX,JPK_HOCl_HBr)*PQM(JX,JPHBr)

  ZPROD(JX,JPCl2) =  + PQM(JX,JPHOCl)*( + PK(JX,JPK_Cl_HOCl)*PQM(JX,JPCl) +              &
 &  PK(JX,JPK_HOCl_HCl)*PQM(JX,JPHCl) ) +                                                &
 &  PK(JX,JPK_ClO_ClOb)*PQM(JX,JPClO)*PQM(JX,JPClO) +                                    &
 &  PK(JX,JPK_ClONO2_HCl)*PQM(JX,JPClONO2)*PQM(JX,JPHCl)

  ZLOSS(JX,JPCl2) =  + PK(JX,JPK_JCl2)

  ZPROD(JX,JPH2O2) =  + PQM(JX,JPHO2)*( + PK(JX,JPK_HO2_HO2a)*PQM(JX,JPHO2) +            &
 &  PK(JX,JPK_HO2_HO2b)*PQM(JX,JPHO2)*PQM(JX,JPH2O)*PART_H2O(JX) ) + PQM(JX,JPO3)*( +    &
 &  0.01643*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                                &
 &  0.001*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) ) +                                      &
 &  PK(JX,JPK_OH_OHb)*PQM(JX,JPOH)*PQM(JX,JPOH)

  ZLOSS(JX,JPH2O2) =  + PK(JX,JPK_JH2O2) + PK(JX,JPK_H2O2_OH)*PQM(JX,JPOH)

  ZPROD(JX,JPClNO2) =  + PK(JX,JPK_Cl_NO2)*PQM(JX,JPCl)*PQM(JX,JPNO2) +                  &
 &  PK(JX,JPK_N2O5_HCl)*PQM(JX,JPN2O5)*PQM(JX,JPHCl)

  ZLOSS(JX,JPClNO2) =  + PK(JX,JPK_JClNO2)

  ZPROD(JX,JPHBr) =  + PQM(JX,JPBr)*( + PK(JX,JPK_HCHO_Br)*PQM(JX,JPHCHO) +              &
 &  PK(JX,JPK_Br_HO2)*PQM(JX,JPHO2) )

  ZLOSS(JX,JPHBr) = ( + PK(JX,JPK_O1D_HBr)*PQM(JX,JPO1D) +                               &
 &  PK(JX,JPK_OH_HBr)*PQM(JX,JPOH) )*PART_HBr(JX) + PK(JX,JPK_HOBr_HBr)*PQM(JX,JPHOBr) + &
 &  PK(JX,JPK_HOCl_HBr)*PQM(JX,JPHOCl)

  ZPROD(JX,JPBrONO2) =  + PK(JX,JPK_BrO_NO2)*PQM(JX,JPBrO)*PQM(JX,JPNO2)

  ZLOSS(JX,JPBrONO2) =  + PK(JX,JPK_JBrONO2) + PK(JX,JPK_BrONO2_H2O)*PQM(JX,JPH2O)

  ZPROD(JX,JPHNO4) =  + PK(JX,JPK_HO2_NO2)*PQM(JX,JPHO2)*PQM(JX,JPNO2)

  ZLOSS(JX,JPHNO4) =  + PK(JX,JPK_JHNO4a) + PK(JX,JPK_JHNO4b) + PK(JX,JPK_HNO4) +        &
 &   PK(JX,JPK_OH_HNO4)*PQM(JX,JPOH)

  ZPROD(JX,JPCl2O2) =  + PK(JX,JPK_ClO_ClOa)*PQM(JX,JPClO)*PQM(JX,JPClO)

  ZLOSS(JX,JPCl2O2) =  + PK(JX,JPK_JCl2O2) + PK(JX,JPK_Cl2O2)

  ZPROD(JX,JPHOBr) =  + PK(JX,JPK_BrO_HO2)*PQM(JX,JPBrO)*PQM(JX,JPHO2) +                 &
 &  PK(JX,JPK_BrONO2_H2O)*PQM(JX,JPBrONO2)*PQM(JX,JPH2O)

  ZLOSS(JX,JPHOBr) =  + PK(JX,JPK_JHOBr) + PK(JX,JPK_HOBr_O3P)*PQM(JX,JPO3P) +           &
 &  PK(JX,JPK_HOBr_HCl)*PQM(JX,JPHCl) + PK(JX,JPK_HOBr_HBr)*PQM(JX,JPHBr)

  ZPROD(JX,JPBrCl) =  + PK(JX,JPK_BrO_ClOc)*PQM(JX,JPBrO)*PQM(JX,JPClO) +                &
 &  PK(JX,JPK_HOBr_HCl)*PQM(JX,JPHOBr)*PQM(JX,JPHCl) +                                   &
 &  PK(JX,JPK_HOCl_HBr)*PQM(JX,JPHOCl)*PQM(JX,JPHBr)

  ZLOSS(JX,JPBrCl) =  + PK(JX,JPK_JBrCl)

  ZLOSS(JX,JPHCHO) =  + PK(JX,JPK_JHCHOa) + PK(JX,JPK_JHCHOb) +                          &
 &  PK(JX,JPK_HCHO_OH)*PQM(JX,JPOH) + PK(JX,JPK_HCHO_NO3)*PQM(JX,JPNO3) +                &
 &  PK(JX,JPK_HCHO_O3P)*PQM(JX,JPO3P) + PK(JX,JPK_HCHO_Cl)*PQM(JX,JPCl) +                &
 &  PK(JX,JPK_HCHO_Br)*PQM(JX,JPBr)

  ZPROD(JX,JPHCHO) =  + PQM(JX,JPMO2)*( + 0.66*PK(JX,JPK_MO2_MO2)*PQM(JX,JPMO2) +        &
 &  0.80572*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) +                                         &
 &  1.42733*PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) + 1.09*PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) + &
 &  PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) + 0.96426*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPACO3) +    &
 &  0.88103*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) + PK(JX,JPK_MO2_NO3)*PQM(JX,JPNO3) +      &
 &  PK(JX,JPK_XO2_MO2)*PQM(JX,JPXO2) ) + PQM(JX,JPACO3)*( +                              &
 &  0.06891*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +                                            &
 &  0.07663*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                        &
 &  0.6812*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) +                                         &
 &  0.34*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) +                                           &
 &  0.04453*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.12889*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) +                                        &
 &  0.04229*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) ) + PQM(JX,JPNO3)*( +                      &
 &  0.4*PK(JX,JPK_PAN_NO3)*PQM(JX,JPPAN) + 0.03209*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +  &
 &  1.45792*PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) + 0.686*PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) + &
 &  0.19943*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) +                                       &
 &  PQM(JX,JPOH)*( + 0.00238*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +              &
 &  PK(JX,JPK_OP1_OHb)*PQM(JX,JPOP1) + 0.03679*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) +         &
 &  0.53828*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) ) + PQM(JX,JPNO)*( +                         &
 &  0.03065*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) + 1.40361*PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) + &
 &  0.606*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) + 0.23919*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) + &
 &  PQM(JX,JPO3)*( + 0.54280*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +               &
 &  0.9*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) + 0.7*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) +  &
 &  PQM(JX,JPO3P)*( + 0.05*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT) +                      &
 &  PK(JX,JPK_CH3_O3P)*PQM(JX,JPCH3) ) + 0.0605*PK(JX,JPK_JMACR)*PQM(JX,JPMACR) +        &
 &  PK(JX,JPK_O1D_CH4c)*PQM(JX,JPO1D)*PQM(JX,JPCH4) +                                    &
 &  PK(JX,JPK_CH3O_O2)*PQM(JX,JPCH3O)*0.21*PHNM(JX)

  ZPROD(JX,JPMO2) =  + PQM(JX,JPACO3)*( + 0.77298*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +      &
 &  0.58551*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.51431*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                        &
 &  0.5008*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) +                                         &
 &  0.506*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) +    &
 &  1.61972*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.50996*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) +                                        &
 &  0.89016*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_XO2_ACO3)*PQM(JX,JPXO2) ) +    &
 &  PQM(JX,JPHC8P)*( + 0.09255*PK(JX,JPK_HC8P_NO)*PQM(JX,JPNO) +                         &
 &  0.01346*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.09954*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPNO3) ) +                                        &
 &  PQM(JX,JPO3)*( + 0.12708*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +               &
 &  0.03*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) ) + PK(JX,JPK_JALD)*PQM(JX,JPALD) +       &
 &  PK(JX,JPK_JOP2b)*PQM(JX,JPOP2) + PK(JX,JPK_OP1_OHa)*PQM(JX,JPOP1)*PQM(JX,JPOH) +     &
 &  PK(JX,JPK_CH3_O2)*PQM(JX,JPCH3)*0.21*PHNM(JX)

  ZLOSS(JX,JPMO2) =  + PK(JX,JPK_MO2_NO)*PQM(JX,JPNO) + PK(JX,JPK_MO2_HO2)*PQM(JX,JPHO2) + &
 &  2.0*PK(JX,JPK_MO2_MO2)*PQM(JX,JPMO2) + PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) +          &
 &  PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) +            &
 &  PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) + PK(JX,JPK_ACO3_MO2)*PQM(JX,JPACO3) +            &
 &  PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) + PK(JX,JPK_MO2_NO3)*PQM(JX,JPNO3) +              &
 &  PK(JX,JPK_XO2_MO2)*PQM(JX,JPXO2) + PK(JX,JPK_MO2_ClO)*PQM(JX,JPClO)

  ZPROD(JX,JPOP1) =  + PK(JX,JPK_MO2_HO2)*PQM(JX,JPMO2)*PQM(JX,JPHO2)

  ZLOSS(JX,JPOP1) =  + PQM(JX,JPOH)*( + PK(JX,JPK_OP1_OHa) + PK(JX,JPK_OP1_OHb) ) +      &
 &  PK(JX,JPK_JOP1)

  ZLOSS(JX,JPCFC11) =  + PK(JX,JPK_JCFC11) + PK(JX,JPK_O1D_CFC11)*PQM(JX,JPO1D)

  ZLOSS(JX,JPCFC12) =  + PK(JX,JPK_JCFC12) + PK(JX,JPK_O1D_CFC12)*PQM(JX,JPO1D)

  ZLOSS(JX,JPCFC113) =  + PK(JX,JPK_JCFC113) + PK(JX,JPK_O1D_CFC113)*PQM(JX,JPO1D)

  ZLOSS(JX,JPCCl4) =  + PK(JX,JPK_JCCl4) + PK(JX,JPK_O1D_CCl4)*PQM(JX,JPO1D)

  ZLOSS(JX,JPCH3CCl3) =  + PK(JX,JPK_JCH3CCl3) + PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPOH)

  ZLOSS(JX,JPCH3Cl) =  + PK(JX,JPK_JCH3Cl) + PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPOH)

  ZLOSS(JX,JPHCFC22) =  + PK(JX,JPK_JHCFC22) + PK(JX,JPK_O1D_HCFC22)*PQM(JX,JPO1D) +     &
 &  PK(JX,JPK_OH_HCFC22)*PQM(JX,JPOH)

  ZLOSS(JX,JPCH3Br) =  + PK(JX,JPK_JCH3Br) + PK(JX,JPK_O1D_CH3Br)*PQM(JX,JPO1D) +        &
 &  PK(JX,JPK_OH_CH3Br)*PQM(JX,JPOH)

  ZLOSS(JX,JPH1211) =  + PK(JX,JPK_JH1211) + PK(JX,JPK_O1D_H1211)*PQM(JX,JPO1D)

  ZLOSS(JX,JPH1301) =  + PK(JX,JPK_JH1301) + PK(JX,JPK_O1D_H1301)*PQM(JX,JPO1D)

  ZPROD(JX,JPOx) = + 0.21*PHNM(JX)*( +                                                   &
 &  2.0*PK(JX,JPK_JO2) + PK(JX,JPK_N_O2)*PQM(JX,JPN) ) +                                 &
 &  PQM(JX,JPNO)*( + PK(JX,JPK_JNO) + PK(JX,JPK_N_NO)*PQM(JX,JPN) ) + PQM(JX,JPHO2)*( +  &
 &  PK(JX,JPK_H_HO2c)*PQM(JX,JPH) + 0.13345*PK(JX,JPK_ACO3_HO2)*PQM(JX,JPACO3) ) +       &
 &  PK(JX,JPK_JNO2)*PQM(JX,JPNO2) + PK(JX,JPK_JNO3b)*PQM(JX,JPNO3) +                     &
 &  PK(JX,JPK_JBrO)*PQM(JX,JPBrO) + PK(JX,JPK_JCO2)*PQM(JX,JPCO2) +                      &
 &  PK(JX,JPK_JOClO)*PQM(JX,JPOClO) + PK(JX,JPK_OH_OHa)*PQM(JX,JPOH)*PQM(JX,JPOH) +      &
 &  PK(JX,JPK_JN2O)*PQM(JX,JPN2O)

!  ZLOSS(JX,JPOx) =  + PK(JX,JPK_ClO_O3P)*PQM(JX,JPClO)*PQM(JX,JPO3P) +                   &
! &  2.0*PK(JX,JPK_ClO_ClOa)*PQM(JX,JPClO)*PQM(JX,JPClO)*PK(JX,JPK_JCl2O2)/               &
! &  (PK(JX,JPK_JCl2O2) +  PK(JX,JPK_Cl2O2)) +                                            &
! &  MIN(PK(JX,JPK_JHOCl)*PQM(JX,JPHOCl),PK(JX,JPK_ClO_HO2)*PQM(JX,JPHO2)*PQM(JX,JPClO)) +  &
! &  2.0*MIN(PK(JX,JPK_JBrCl)*PQM(JX,JPBrCl),                                             &
! &  PK(JX,JPK_BrO_ClOc)*PQM(JX,JPBrO)*PQM(JX,JPClO)) +                                   &
! &  2.0*PK(JX,JPK_BrO_ClOb)*PQM(JX,JPBrO)*PQM(JX,JPClO)*ZDAY(JX) +                       &
! &  MIN(PK(JX,JPK_JHOBr)*PQM(JX,JPHOBr),                                                 &
! &  PK(JX,JPK_BrO_HO2)*PQM(JX,JPHO2)*PQM(JX,JPBrO)) +                                    &
! &  2.0*PK(JX,JPK_BrO_BrO)*PQM(JX,JPBrO)*PQM(JX,JPBrO)*ZDAY(JX) +                        &
! &  2.0*(PK(JX,JPK_JClONO2b) + PK(JX,JPK_JClONO2a))*PQM(JX,JPClONO2)

  ZLOSS(JX,JPOx) = ZLOSS(JX,JPOx) + PQM(JX,JPO3P)*( +                                    &
 &  2.0*PK(JX,JPK_O3P_O3)*PQM(JX,JPO3) + PK(JX,JPK_O3P_NO)*PQM(JX,JPNO) +                &
 &  PK(JX,JPK_O3P_NO2a)*PQM(JX,JPNO2) + PK(JX,JPK_O3P_NO2b)*PQM(JX,JPNO2) +              &
 &  PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT) + PK(JX,JPK_O3P_OH)*PQM(JX,JPOH) +            &
 &  PK(JX,JPK_O3P_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_H2_O3P)*5.e-7*PHNM(JX) +                &
 &  PK(JX,JPK_CH3_O3P)*PQM(JX,JPCH3) + PK(JX,JPK_HCHO_O3P)*PQM(JX,JPHCHO) +              &
 &  PK(JX,JPK_ClO_O3P)*PQM(JX,JPClO) + PK(JX,JPK_O3P_ClONO2)*PQM(JX,JPClONO2) +          &
 &  PK(JX,JPK_O3P_HOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_BrO_O3P)*PQM(JX,JPBrO) +              &
 &  PK(JX,JPK_HOBr_O3P)*PQM(JX,JPHOBr) + 2.0*PK(JX,JPK_O3P_O3P)*PQM(JX,JPO3P) ) +        &
 &  PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_H2O)*PQM(JX,JPH2O) +                                 &
 &  PK(JX,JPK_O1D_H2)*5.e-7*PHNM(JX) + PK(JX,JPK_O1D_N2Oa)*PQM(JX,JPN2O) +               &
 &  PK(JX,JPK_O1D_N2Ob)*PQM(JX,JPN2O) + PK(JX,JPK_O1D_CH4a)*PQM(JX,JPCH4) +              &
 &  PK(JX,JPK_O1D_CH4b)*PQM(JX,JPCH4) + PK(JX,JPK_O1D_CH4c)*PQM(JX,JPCH4) +              &
 &  PK(JX,JPK_O1D_CFC11)*PQM(JX,JPCFC11) + PK(JX,JPK_O1D_CFC12)*PQM(JX,JPCFC12) +        &
 &  PK(JX,JPK_O1D_CFC113)*PQM(JX,JPCFC113) + PK(JX,JPK_O1D_CCl4)*PQM(JX,JPCCl4) +        &
 &  PK(JX,JPK_O1D_HCFC22)*PQM(JX,JPHCFC22) + PK(JX,JPK_O1D_HBr)*PQM(JX,JPHBr) +          &
 &  PK(JX,JPK_O1D_CH3Br)*PQM(JX,JPCH3Br) + PK(JX,JPK_O1D_H1211)*PQM(JX,JPH1211) +        &
 &  PK(JX,JPK_O1D_H1301)*PQM(JX,JPH1301) + PK(JX,JPK_O1D_N2b)*0.78*PHNM(JX) ) +          &
 &  PQM(JX,JPO3)*( + 0.910000*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +                    &
 &  PK(JX,JPK_O3_OH)*PQM(JX,JPOH) + PK(JX,JPK_O3_HO2)*PQM(JX,JPHO2) +                    &
 &  PK(JX,JPK_O3_NO)*PQM(JX,JPNO) + PK(JX,JPK_O3_NO2)*PQM(JX,JPNO2) +                    &
 &  PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) + PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) +    &
 &  PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) + PK(JX,JPK_ADDT_O3)*PQM(JX,JPADDT) +                &
 &  PK(JX,JPK_O3_H)*PQM(JX,JPH) + PK(JX,JPK_Cl_O3)*PQM(JX,JPCl) +                        &
 &  PK(JX,JPK_Br_O3)*PQM(JX,JPBr) ) + 2.0*PK(JX,JPK_O1D_O3a)*PQM(JX,JPO1D)*PQM(JX,JPO3)

  ZLOSS(JX,JPOx) = ZLOSS(JX,JPOx) / PQM(JX,JPOx)

  ZPROD(JX,JPNOx) =  + 2.0*PK(JX,JPK_JN2O5)*PQM(JX,JPN2O5) +                             &
 &  PK(JX,JPK_O3P_ClONO2)*PQM(JX,JPO3P)*PQM(JX,JPClONO2) + PQM(JX,JPOH)*( +              &
 &  PK(JX,JPK_OH_HONO)*PQM(JX,JPHONO) + PK(JX,JPK_OH_HNO4)*PQM(JX,JPHNO4) +              &
 &  PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) + PK(JX,JPK_OH_HNO3)*PQM(JX,JPHNO3)*PART_HNO3(JX) + &
 &  0.69128*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) ) + PQM(JX,JPHNO4)*( + PK(JX,JPK_JHNO4a) +   &
 &  PK(JX,JPK_HNO4) + PK(JX,JPK_JHNO4b) ) + PQM(JX,JPPAN)*( +                            &
 &  0.7*PK(JX,JPK_PAN_O3)*PQM(JX,JPO3) + PK(JX,JPK_PAN) ) +                              &
 &  PQM(JX,JPOLNN)*( + 0.833420*PK(JX,JPK_OLNN_NO)*PQM(JX,JPNO) +                        &
 &  0.31199*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.712250*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPNO3) ) +                                       &
 &  2.0*( + PK(JX,JPK_O1D_N2Ob)*PQM(JX,JPO1D)*PQM(JX,JPN2O) +                            &
 &  PK(JX,JPK_N2O5)*PQM(JX,JPN2O5) ) + PQM(JX,JPONIT)*( + PK(JX,JPK_JONITa) +            &
 &  PK(JX,JPK_JONITb) ) + PQM(JX,JPClONO2)*( + PK(JX,JPK_JClONO2b) +                     &
 &  PK(JX,JPK_JClONO2a) ) + PK(JX,JPK_JHONO)*PQM(JX,JPHONO) +                            &
 &  PK(JX,JPK_JHNO3)*PQM(JX,JPHNO3)*PART_HNO3(JX) +                                      &
 &  PK(JX,JPK_JClNO2)*PQM(JX,JPClNO2) + PK(JX,JPK_JBrONO2)*PQM(JX,JPBrONO2)

  ZLOSS(JX,JPNOx) = + PQM(JX,JPNO2)*( + PK(JX,JPK_OH_NO2)*PQM(JX,JPOH) +                 &
 &  PK(JX,JPK_HO2_NO2)*PQM(JX,JPHO2) + 2.0*PK(JX,JPK_NO3_NO2b)*PQM(JX,JPNO3) +           &
 &  PK(JX,JPK_PHO_NO2)*PQM(JX,JPPHO) + PK(JX,JPK_ADDT_NO2)*PQM(JX,JPADDT) +              &
 &  PK(JX,JPK_ACO3_NO2)*PQM(JX,JPACO3) + PK(JX,JPK_ClO_NO2)*PQM(JX,JPClO) +              &
 &  PK(JX,JPK_Cl_NO2)*PQM(JX,JPCl) + PK(JX,JPK_BrO_NO2)*PQM(JX,JPBrO) ) +                &
 &  PQM(JX,JPNO3)*( + 0.899010*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +                      &
 &  PK(JX,JPK_HO2_NO3a)*PQM(JX,JPHO2) + PK(JX,JPK_HCHO_NO3)*PQM(JX,JPHCHO) +             &
 &  PK(JX,JPK_ALD_NO3)*PQM(JX,JPALD) + PK(JX,JPK_AROMATIC_NO3)*PQM(JX,JPAROMATIC) +      &
 &  PK(JX,JPK_ALKENEbis_NO3)*PQM(JX,JPALKENEbis) +                                       &
 &  PK(JX,JPK_ISOTOT_NO3)*PQM(JX,JPISOTOT) ) +                                           &
 &  PQM(JX,JPNO)*( + 2.0*PK(JX,JPK_N_NO)*PQM(JX,JPN) + PK(JX,JPK_OH_NO)*PQM(JX,JPOH) +   &
 &  0.081160*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +                                         &
 &  0.153000*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) +                                         &
 &  0.048780*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) )

  ZLOSS(JX,JPNOx) = ZLOSS(JX,JPNOx) / PQM(JX,JPNOx)

  ZPROD(JX,JPClOx) =  + 3.0*( + PK(JX,JPK_JCFC11)*PQM(JX,JPCFC11) +                      &
 &  PK(JX,JPK_JCFC113)*PQM(JX,JPCFC113) + PK(JX,JPK_JCH3CCl3)*PQM(JX,JPCH3CCl3) +        &
 &  PK(JX,JPK_O1D_CFC11)*PQM(JX,JPO1D)*PQM(JX,JPCFC11) +                                 &
 &  PK(JX,JPK_O1D_CFC113)*PQM(JX,JPO1D)*PQM(JX,JPCFC113) +                               &
 &  PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPOH)*PQM(JX,JPCH3CCl3) ) +                             &
 &  PQM(JX,JPHCFC22)*( + PK(JX,JPK_JHCFC22) + PK(JX,JPK_O1D_HCFC22)*PQM(JX,JPO1D) +      &
 &  PK(JX,JPK_OH_HCFC22)*PQM(JX,JPOH) ) +                                                &
 &  2.0*( + PK(JX,JPK_JCFC12)*PQM(JX,JPCFC12) +                                          &
 &  PK(JX,JPK_O1D_CFC12)*PQM(JX,JPO1D)*PQM(JX,JPCFC12) ) + 4.0*( +                       &
 &  PK(JX,JPK_JCCl4)*PQM(JX,JPCCl4) + PK(JX,JPK_O1D_CCl4)*PQM(JX,JPO1D)*PQM(JX,JPCCl4) ) + &
 &  PQM(JX,JPCH3Cl)*( +  PK(JX,JPK_JCH3Cl) + PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPOH) ) +        &
 &  PK(JX,JPK_O3P_ClONO2)*PQM(JX,JPO3P)*PQM(JX,JPClONO2)

  ZPROD(JX,JPClOx) = ZPROD(JX,JPClOx) + 2.0*( + PK(JX,JPK_JCl2)*PQM(JX,JPCl2) +          &
 &  PK(JX,JPK_JCl2O2)*PQM(JX,JPCl2O2) + PK(JX,JPK_Cl2O2)*PQM(JX,JPCl2O2) ) +             &
 &  PQM(JX,JPHOCl)*( + PK(JX,JPK_JHOCl) + PK(JX,JPK_OH_HOCl)*PQM(JX,JPOH) +              &
 &  PK(JX,JPK_O3P_HOCl)*PQM(JX,JPO3P) ) + PQM(JX,JPHCl)*( +                              &
 &  PK(JX,JPK_JHCl)*PART_HCl(JX) + PK(JX,JPK_OH_HCl)*PQM(JX,JPOH)*PART_HCl(JX) ) +       &
 &  PQM(JX,JPClONO2)*( + PK(JX,JPK_JClONO2a) + PK(JX,JPK_JClONO2b) ) +                   &
 &  PK(JX,JPK_JOClO)*PQM(JX,JPOClO) + PK(JX,JPK_JClNO2)*PQM(JX,JPClNO2) +                &
 &  PK(JX,JPK_JBrCl)*PQM(JX,JPBrCl) + PK(JX,JPK_O1D_H1211)*PQM(JX,JPH1211)*PQM(JX,JPO1D)

  ZLOSS(JX,JPClOx) = + PQM(JX,JPClO)*( + PK(JX,JPK_ClO_OHb)*PQM(JX,JPOH) +               &
 &  2.0*PK(JX,JPK_ClO_ClOb)*PQM(JX,JPClO) + PK(JX,JPK_ClO_ClOc)*PQM(JX,JPClO) +          &
 &  PK(JX,JPK_BrO_ClOa)*PQM(JX,JPBrO) + PK(JX,JPK_ClO_NO2)*PQM(JX,JPNO2) +               &
 &  PK(JX,JPK_ClO_HO2)*PQM(JX,JPHO2) + 2.0*PK(JX,JPK_ClO_ClOa)*PQM(JX,JPClO) +           &
 &  PK(JX,JPK_BrO_ClOc)*PQM(JX,JPBrO) ) + PQM(JX,JPCl)*( +                               &
 &  PK(JX,JPK_HCHO_Cl)*PQM(JX,JPHCHO) + PK(JX,JPK_Cl_CH4)*PQM(JX,JPCH4) +                &
 &  PK(JX,JPK_Cl_H2)*5.e-7*PHNM(JX) + PK(JX,JPK_Cl_HO2a)*PQM(JX,JPHO2) +                 &
 &  PK(JX,JPK_Cl_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_Cl_HOCl)*PQM(JX,JPHOCl) )

  ZLOSS(JX,JPClOx) = ZLOSS(JX,JPClOx) / PQM(JX,JPClOx)

  ZPROD(JX,JPBrOx) =  + PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_CH3Br)*PQM(JX,JPCH3Br) +         &
 &  PK(JX,JPK_O1D_H1211)*PQM(JX,JPH1211) + PK(JX,JPK_O1D_H1301)*PQM(JX,JPH1301) ) +      &
 &  PK(JX,JPK_JCH3Br)*PQM(JX,JPCH3Br) + PK(JX,JPK_JH1211)*PQM(JX,JPH1211) +              &
 &  PK(JX,JPK_JH1301)*PQM(JX,JPH1301) + 2.0*PK(JX,JPK_HOBr_HBr)*PQM(JX,JPHOBr)*PQM(JX,JPHBr)
  ZPROD(JX,JPBrOx) = ZPROD(JX,JPBrOx) + PQM(JX,JPHBr)*( +                                &
 &  PK(JX,JPK_O1D_HBr)*PQM(JX,JPO1D)*PART_HBr(JX) +                                      &
 &  PK(JX,JPK_OH_HBr)*PQM(JX,JPOH)*PART_HBr(JX) ) +                                      &
 &  PQM(JX,JPHOBr)*( + PK(JX,JPK_JHOBr) +  PK(JX,JPK_HOBr_O3P)*PQM(JX,JPO3P) ) +         &
 &  PK(JX,JPK_JBrONO2)*PQM(JX,JPBrONO2) + PK(JX,JPK_JBrCl)*PQM(JX,JPBrCl) +              &
 &  PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br)*PQM(JX,JPOH)

  ZLOSS(JX,JPBrOx) = + PQM(JX,JPBrO)*( + PK(JX,JPK_BrO_NO2)*PQM(JX,JPNO2) +              &
 &  PK(JX,JPK_BrO_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_BrO_ClOc)*PQM(JX,JPClO) ) +             &
 &  PQM(JX,JPBr)*( + PK(JX,JPK_HCHO_Br)*PQM(JX,JPHCHO) + PK(JX,JPK_Br_HO2)*PQM(JX,JPHO2) )

  ZLOSS(JX,JPBrOx) = ZLOSS(JX,JPBrOx) / PQM(JX,JPBrOx)

  ZPROD(JX,JPNOy) = + 2.0*PK(JX,JPK_O1D_N2Ob)*PQM(JX,JPO1D)*PQM(JX,JPN2O)

  ZLOSS(JX,JPNOy) = + 2.0*PK(JX,JPK_N_NO)*PQM(JX,JPN)*PQM(JX,JPNO)

  ZLOSS(JX,JPNOy) = ZLOSS(JX,JPNOy) / PQM(JX,JPNOy)

  ZPROD(JX,JPCly) =                                                                      &
 &  3.0*( + PK(JX,JPK_JCFC11) + PK(JX,JPK_O1D_CFC11)*PQM(JX,JPO1D) )*PQM(JX,JPCFC11) +   &
 &  2.0*( + PK(JX,JPK_JCFC12) + PK(JX,JPK_O1D_CFC12)*PQM(JX,JPO1D) )*PQM(JX,JPCFC12) +   &
 &  3.0*( + PK(JX,JPK_JCFC113) + PK(JX,JPK_O1D_CFC113)*PQM(JX,JPO1D) )*PQM(JX,JPCFC113) + &
 &  4.0*( + PK(JX,JPK_JCCl4) + PK(JX,JPK_O1D_CCl4)*PQM(JX,JPO1D) )*PQM(JX,JPCCl4) +      &
 &  3.0*( + PK(JX,JPK_JCH3CCl3) + PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPOH) )*PQM(JX,JPCH3CCl3) + &
 &      ( + PK(JX,JPK_JCH3Cl) + PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPOH) )*PQM(JX,JPCH3Cl) +     &
 &      ( + PK(JX,JPK_JHCFC22) + PK(JX,JPK_O1D_HCFC22)*PQM(JX,JPO1D) +                   &
 &          PK(JX,JPK_OH_HCFC22)*PQM(JX,JPOH) )*PQM(JX,JPHCFC22) +                       &
 &          PK(JX,JPK_O1D_H1211)*PQM(JX,JPH1211)*PQM(JX,JPO1D)

  ZPROD(JX,JPBry) =                                                                      &
 &  PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_CH3Br)*PQM(JX,JPCH3Br) +                             &
 &  PK(JX,JPK_O1D_H1211)*PQM(JX,JPH1211) + PK(JX,JPK_O1D_H1301)*PQM(JX,JPH1301) ) +      &
 &  PK(JX,JPK_JCH3Br)*PQM(JX,JPCH3Br) + PK(JX,JPK_JH1211)*PQM(JX,JPH1211) +              &
 &  PK(JX,JPK_JH1301)*PQM(JX,JPH1301) + PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br)*PQM(JX,JPOH)

ENDDO ! END OF LOOP UPON THE HORIZONTAL DIRECTION

IF (.NOT. CHEM_LONLYSTRAT) THEN

DO JX=KIDIA,KFDIA

  ZPROD(JX,JPHONO) =  + PK(JX,JPK_OH_NO)*PQM(JX,JPOH)*PQM(JX,JPNO) +                     &
 &  PK(JX,JPK_ADDT_NO2)*PQM(JX,JPADDT)*PQM(JX,JPNO2)

  ZLOSS(JX,JPHONO) =  + PK(JX,JPK_JHONO) + PK(JX,JPK_OH_HONO)*PQM(JX,JPOH)

  ZLOSS(JX,JPSO2) =  + PK(JX,JPK_OH_SO2)*PQM(JX,JPOH)

  ZPROD(JX,JPETH) =  + 0.02918*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis)*PQM(JX,JPO3)

  ZLOSS(JX,JPETH) =  + PK(JX,JPK_ETH_OH)*PQM(JX,JPOH)

  ZLOSS(JX,JPALKANEbis) =  + PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPOH)

  ZLOSS(JX,JPALKENEbis) =  + PK(JX,JPK_ALKENEbis_OHb)*PQM(JX,JPOH) +                     &
 &  PK(JX,JPK_ALKENEbis_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPO3)

  ZLOSS(JX,JPISOTOT) =  + PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPO3P) +                          &
 &  PK(JX,JPK_ISOTOT_OH)*PQM(JX,JPOH) + PK(JX,JPK_ISOTOT_NO3)*PQM(JX,JPNO3) +            &
 &  PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPO3)

  ZPROD(JX,JPAROMATIC) =  + PQM(JX,JPADDT)*( + PK(JX,JPK_ADDT_NO2)*PQM(JX,JPNO2) +       &
 &  PK(JX,JPK_ADDT_O2b)*0.21*PHNM(JX) + PK(JX,JPK_ADDT_O3)*PQM(JX,JPO3) ) +              &
 &  PQM(JX,JPPHO)*( + 0.10391*PK(JX,JPK_PHO_NO2)*PQM(JX,JPNO2) +                         &
 &  1.03908*PK(JX,JPK_PHO_HO2)*PQM(JX,JPHO2) )

  ZLOSS(JX,JPAROMATIC) =  + PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPOH) +                        &
 &  PK(JX,JPK_AROMATIC_NO3)*PQM(JX,JPNO3)

  ZLOSS(JX,JPALD) =  + PK(JX,JPK_JALD) + PK(JX,JPK_ALD_OH)*PQM(JX,JPOH) +                &
 &  PK(JX,JPK_ALD_NO3)*PQM(JX,JPNO3)

  ZLOSS(JX,JPKET) =  + PK(JX,JPK_JKET) + PK(JX,JPK_KET_OH)*PQM(JX,JPOH)

  ZLOSS(JX,JPMACR) =  + PK(JX,JPK_JMACR) + PK(JX,JPK_MACR_OH)*PQM(JX,JPOH) +             &
 &  PK(JX,JPK_MACR_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_MACR_O3)*PQM(JX,JPO3)

  ZLOSS(JX,JPONIT) =  + PK(JX,JPK_JONITa) + PK(JX,JPK_JONITb) +                          &
 &  PK(JX,JPK_ONIT_OH)*PQM(JX,JPOH)

  ZPROD(JX,JPPAN) =  + PQM(JX,JPPAN)*( + 0.30781*PK(JX,JPK_PAN_OH)*PQM(JX,JPOH) +        &
 &  0.4*PK(JX,JPK_PAN_NO3)*PQM(JX,JPNO3) + 0.3*PK(JX,JPK_PAN_O3)*PQM(JX,JPO3) ) +        &
 &  PK(JX,JPK_ACO3_NO2)*PQM(JX,JPACO3)*PQM(JX,JPNO2)

  ZLOSS(JX,JPPAN) =  + PK(JX,JPK_PAN_OH)*PQM(JX,JPOH) +                                  &
 &  PK(JX,JPK_PAN_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_PAN_O3)*PQM(JX,JPO3) + PK(JX,JPK_PAN)

  ZLOSS(JX,JPOP2) =  + PK(JX,JPK_JOP2a) + PK(JX,JPK_JOP2b) + PK(JX,JPK_OP2_OH)*PQM(JX,JPOH)

  ZLOSS(JX,JPHC8P) =  + PK(JX,JPK_HC8P_NO)*PQM(JX,JPNO) +                                &
 &  PK(JX,JPK_HC8P_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_HC8P_MO2)*PQM(JX,JPMO2) +              &
 &  PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPACO3) + PK(JX,JPK_HC8P_NO3)*PQM(JX,JPNO3)

  ZPROD(JX,JPOLIP) =  + 1.01963*PK(JX,JPK_ALKENEbis_OHb)*PQM(JX,JPALKENEbis)*PQM(JX,JPOH)

  ZLOSS(JX,JPOLIP) =  + PK(JX,JPK_OLIP_NO)*PQM(JX,JPNO) +                                &
 &  PK(JX,JPK_OLIP_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_OLIP_MO2)*PQM(JX,JPMO2) +              &
 &  PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPACO3) + PK(JX,JPK_OLIP_NO3)*PQM(JX,JPNO3)

  ZPROD(JX,JPISOP) =  + PK(JX,JPK_ISOTOT_OH)*PQM(JX,JPISOTOT)*PQM(JX,JPOH)

  ZLOSS(JX,JPISOP) =  + PK(JX,JPK_ISOP_NO)*PQM(JX,JPNO) +                                &
 &  PK(JX,JPK_ISOP_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_ISOP_MO2)*PQM(JX,JPMO2) +              &
 &  PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPACO3) + PK(JX,JPK_ISOP_NO3)*PQM(JX,JPNO3)

  ZPROD(JX,JPPHO) =  + PQM(JX,JPAROMATIC)*( +                                            &
 &  0.00285*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPOH) + PK(JX,JPK_AROMATIC_NO3)*PQM(JX,JPNO3) )

  ZLOSS(JX,JPPHO) =  + PK(JX,JPK_PHO_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_PHO_HO2)*PQM(JX,JPHO2)

  ZPROD(JX,JPTOLP) =  + PK(JX,JPK_ADDT_O2a)*PQM(JX,JPADDT)*0.21*PHNM(JX)

  ZLOSS(JX,JPTOLP) =  + PK(JX,JPK_TOLP_NO)*PQM(JX,JPNO) +                                &
 &  PK(JX,JPK_TOLP_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_TOLP_MO2)*PQM(JX,JPMO2) +              &
 &  PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPACO3) + PK(JX,JPK_TOLP_NO3)*PQM(JX,JPNO3)

  ZPROD(JX,JPOLNN) =  + PQM(JX,JPNO3)*( +                                                &
 &  0.96421*PK(JX,JPK_ALKENEbis_NO3)*PQM(JX,JPALKENEbis) +                               &
 &  PK(JX,JPK_ISOTOT_NO3)*PQM(JX,JPISOTOT) )

  ZPROD(JX,JPSULF) =  + PK(JX,JPK_OH_SO2)*PQM(JX,JPOH)*PQM(JX,JPSO2)

  ZPROD(JX,JPALKENEbis) =  + PQM(JX,JPISOP)*( + 0.3682*PK(JX,JPK_ISOP_NO)*PQM(JX,JPNO) + &
 &  0.46806*PK(JX,JPK_ISOP_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.23819*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.41604*PK(JX,JPK_ISOP_NO3)*PQM(JX,JPNO3) ) + PQM(JX,JPISOTOT)*( +                   &
 &  0.89449*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPO3P) +                                        &
 &  0.36404*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPO3) )

  ZPROD(JX,JPOP2) =  + PQM(JX,JPHO2)*( + 1.00522*PK(JX,JPK_HC8P_HO2)*PQM(JX,JPHC8P) +    &
 &  1.00522*PK(JX,JPK_OLIP_HO2)*PQM(JX,JPOLIP) +                                         &
 &  1.00522*PK(JX,JPK_ISOP_HO2)*PQM(JX,JPISOP) +                                         &
 &  1.00522*PK(JX,JPK_TOLP_HO2)*PQM(JX,JPTOLP) +                                         &
 &  0.85175*PK(JX,JPK_ACO3_HO2)*PQM(JX,JPACO3) +                                         &
 &  1.00522*PK(JX,JPK_XO2_HO2)*PQM(JX,JPXO2) ) +                                         &
 &  0.10423*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR)*PQM(JX,JPO3)

  ZPROD(JX,JPHC8P) =  + PQM(JX,JPOH)*( + PK(JX,JPK_ETH_OH)*PQM(JX,JPETH) +               &
 &  0.68285*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                               &
 &  0.39383*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) + PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) ) +      &
 &  PQM(JX,JPHC8P)*( + 0.07839*PK(JX,JPK_HC8P_NO)*PQM(JX,JPNO) +                         &
 &  0.00359*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.00809*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.09067*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPNO3) ) + PK(JX,JPK_JKET)*PQM(JX,JPKET) +        &
 &  0.08956*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis)*PQM(JX,JPO3)

  ZLOSS(JX,JPOLNN) =  + 2.0*( + PK(JX,JPK_OLNN_OLNNa)*PQM(JX,JPOLNN) +                   &
 &  PK(JX,JPK_OLNN_OLNNb)*PQM(JX,JPOLNN) ) + PK(JX,JPK_OLNN_NO)*PQM(JX,JPNO) +           &
 &  PK(JX,JPK_OLNN_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_OLNN_MO2)*PQM(JX,JPMO2) +              &
 &  PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPACO3) + PK(JX,JPK_OLNN_NO3)*PQM(JX,JPNO3)

  ZLOSS(JX,JPXO2) =  + PK(JX,JPK_XO2_HO2)*PQM(JX,JPHO2) +                                &
 &  PK(JX,JPK_XO2_MO2)*PQM(JX,JPMO2) + PK(JX,JPK_XO2_ACO3)*PQM(JX,JPACO3) +              &
 &  2.0*PK(JX,JPK_XO2_XO2)*PQM(JX,JPXO2) + PK(JX,JPK_XO2_NO)*PQM(JX,JPNO) +              &
 &  PK(JX,JPK_XO2_NO3)*PQM(JX,JPNO3)

  ZPROD(JX,JPALD) =  + PQM(JX,JPACO3)*( + 0.07273*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +      &
 &  0.08696*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.71704*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                        &
 &  0.68371*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) +                                        &
 &  0.07834*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.40474*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) +                                        &
 &  0.04036*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) ) +                                        &
 &  PQM(JX,JPNO3)*( + 0.05049*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +                       &
 &  0.32478*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +                                         &
 &  0.37131*PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) +                                         &
 &  0.88319*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) + PQM(JX,JPOH)*( +                      &
 &  0.21989*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                               &
 &  0.05649*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) +                                          &
 &  0.07161*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) ) + PQM(JX,JPNO)*( +                         &
 &  0.33628*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +                                          &
 &  0.41431*PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +                                          &
 &  1.03345*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) + PQM(JX,JPMO2)*( +                      &
 &  0.56293*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) +                                         &
 &  0.46518*PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) +                                         &
 &  0.39935*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) ) + PQM(JX,JPO3)*( +                      &
 &  0.47021*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                                &
 &  0.15896*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) ) +                                        &
 &  PK(JX,JPK_JOP2a)*PQM(JX,JPOP2) + PK(JX,JPK_JONITb)*PQM(JX,JPONIT)

  ZPROD(JX,JPKET) =  + PQM(JX,JPNO3)*( + 0.00606*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +    &
 &  0.6412*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +                                          &
 &  0.01531*PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) +                                         &
 &  0.33405*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) + PQM(JX,JPACO3)*( +                    &
 &  0.18281*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                        &
 &  0.06648*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) +                                        &
 &  0.02462*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.10399*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) ) +                                      &
 &  PQM(JX,JPOH)*( + 0.05953*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +              &
 &  0.0077*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + 0.36698*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) ) + &
 &  PQM(JX,JPNO)*( + 0.54089*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +                         &
 &  0.04833*PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +                                          &
 &  0.38671*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) +                                        &
 &  PQM(JX,JPMO2)*( + 0.09095*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) +                       &
 &  0.03882*PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) +                                         &
 &  0.09297*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) ) +                                       &
 &  PK(JX,JPK_JONITa)*PQM(JX,JPONIT) +                                                   &
 &  0.06764*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis)*PQM(JX,JPO3)

  ZPROD(JX,JPMACR) =  + PQM(JX,JPACO3)*( + 0.0855*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +      &
 &  0.16878*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.0729*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                         &
 &  0.77601*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) +                                        &
 &  1.99453*PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) +                                        &
 &  0.12104*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.04744*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) ) +                                        &
 &  PQM(JX,JPNO3)*( + 0.10099*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +                       &
 &  0.90585*PK(JX,JPK_ISOTOT_NO3)*PQM(JX,JPISOTOT) +                                     &
 &  0.03717*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +                                         &
 &  0.60390*PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) +                                         &
 &  2.83695*PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) ) +                                       &
 &  PQM(JX,JPOH)*( + 0.02466*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +              &
 &  0.14812*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) +                                          &
 &  0.27962*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) ) +                                          &
 &  PQM(JX,JPNO)*( + 0.03609*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +                         &
 &  0.4489*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) +                                           &
 &  2.08075*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) ) +                                        &
 &  PQM(JX,JPMO2)*( + 0.08396*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) +                       &
 &  0.55357*PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) +                                         &
 &  1.99456*PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) ) +                                       &
 &  PQM(JX,JPISOTOT)*( + 0.13085*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPO3P) +                   &
 &  0.39253*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPO3) ) +                                        &
 &  1.1017*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR)*PQM(JX,JPO3)

  ZPROD(JX,JPONIT) =  + PQM(JX,JPOLNN)*( + 0.16657*PK(JX,JPK_OLNN_NO)*PQM(JX,JPNO) +     &
 &  PK(JX,JPK_OLNN_HO2)*PQM(JX,JPHO2) + 0.68801*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPMO2) +      &
 &  0.6787*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPACO3) +                                         &
 &  2.0*PK(JX,JPK_OLNN_OLNNa)*PQM(JX,JPOLNN) +                                           &
 &  0.28775*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPNO3) ) + PQM(JX,JPNO)*( +                       &
 &  0.08116*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) + 0.153*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) + &
 &  0.04878*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) ) +                                        &
 &  0.6*PK(JX,JPK_PAN_NO3)*PQM(JX,JPPAN)*PQM(JX,JPNO3) +                                 &
 &  PK(JX,JPK_PHO_NO2)*PQM(JX,JPPHO)*PQM(JX,JPNO2)

  ZPROD(JX,JPACO3) =  + PQM(JX,JPMACR)*( + 0.71757*PK(JX,JPK_JMACR) +                    &
 &  0.53660*PK(JX,JPK_MACR_OH)*PQM(JX,JPOH) + 0.42992*PK(JX,JPK_MACR_NO3)*PQM(JX,JPNO3) + &
 &  0.27818*PK(JX,JPK_MACR_O3)*PQM(JX,JPO3) ) + PQM(JX,JPACO3)*( +                       &
 &  0.10527*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) + 0.07152*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) + &
 &  0.07139*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.04229*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) ) +                                        &
 &  PQM(JX,JPOH)*( + PK(JX,JPK_ALD_OH)*PQM(JX,JPALD) + PK(JX,JPK_KET_OH)*PQM(JX,JPKET) + &
 &  0.06833*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) ) + PQM(JX,JPO3)*( +                         &
 &  0.05225*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                                &
 &  0.17*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +                                         &
 &  0.7*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) + PK(JX,JPK_JKET)*PQM(JX,JPKET) +              &
 &  PK(JX,JPK_ALD_NO3)*PQM(JX,JPALD)*PQM(JX,JPNO3) + PK(JX,JPK_PAN)*PQM(JX,JPPAN)

  ZLOSS(JX,JPACO3) =  + PK(JX,JPK_ACO3_NO2)*PQM(JX,JPNO2) +                              &
 &  PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) + PK(JX,JPK_ACO3_HO2)*PQM(JX,JPHO2) +                &
 &  PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) + PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +            &
 &  PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) +          &
 &  PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) + 2.0*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +      &
 &  PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) + PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) +            &
 &  PK(JX,JPK_XO2_ACO3)*PQM(JX,JPXO2)

  ZPROD(JX,JPXO2) =  + PQM(JX,JPACO3)*( + 0.02530*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +      &
 &  0.02319*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) +                                          &
 &  0.10953*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                        &
 &  0.01791*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                        &
 &  0.01404*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPNO3) ) +                                        &
 &  PQM(JX,JPOH)*( + 0.10260*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) +                 &
 &  0.09179*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + 0.09945*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) + &
 &  PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) ) + PQM(JX,JPNO3)*( +                                &
 &  0.10099*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) + PK(JX,JPK_PAN_NO3)*PQM(JX,JPPAN) +      &
 &  0.16478*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) ) + PQM(JX,JPISOTOT)*( +                  &
 &  0.15*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPO3P) + 0.13*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPO3) ) + &
 &  PQM(JX,JPHC8P)*( + 0.12222*PK(JX,JPK_HC8P_NO)*PQM(JX,JPNO) +                         &
 &  0.12985*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPMO2) )

  ZPROD(JX,JPNIGHTNO) =  (1.-ZDAY(JX))*PK(JX,JPK_NO3_NO2a)*PQM(JX,JPNO3)*PQM(JX,JPNO2)

  ZLOSS(JX,JPNIGHTNO) = (1.-ZDAY(JX))*(                                                  &
 &  PK(JX,JPK_O3P_NO2b)*PQM(JX,JPOH) + PK(JX,JPK_HO2_NO)*PQM(JX,JPHO2) +                 &
 &  PK(JX,JPK_O3_NO)*PQM(JX,JPO3) + PK(JX,JPK_NO3_NO)*PQM(JX,JPNO3) +                    &
 &  PK(JX,JPK_MO2_NO)*PQM(JX,JPMO2) + PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +                &
 &  PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) +              &
 &  PK(JX,JPK_ACO3_NO)*PQM(JX,JPACO3) + PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) )

ENDDO ! END OF LOOP UPON THE HORIZONTAL DIRECTION

ENDIF ! END OF CONDITION UPON STRATOSPHERIC CHEMISTRY ONLY

IF (LHOOK) CALL DR_HOOK('ACCH_TEND',1,ZHOOK_HANDLE)
END SUBROUTINE ACCH_TEND
