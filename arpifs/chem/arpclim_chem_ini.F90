SUBROUTINE ARPCLIM_CHEM_INI(YDGEOMETRY,YGFL,YDCHEM)

!**   DESCRIPTION 
!     ----------
!
!     ARPEGE-Climat routine for IFS chemistry : initialization of the chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!     *ARPCLIM_CHEM_INI* IS CALLED FROM *CHEM_INI*.

! INPUTS:
! -------
! 
!
! OUTPUTS:
! -------
!
!
! LOCAL:
! -------
!
!
!**    AUTHOR.
!      -------
!      D. Saint-Martin        *Meteo France*

! 
!      MODIFICATIONS.
!      --------------
!      Original : 2009-07-08 suchem.F90 in ARPEGE-Climat
!      09-09-22: M. Michou : units in relaxation values changed
!      09-12-03: H. Teyssedre : automatic indexing
!      2012-08 : H. Teyssedre : bug corrected in relaxation 
!      2016-11 : D. St-Martin/R. Seferian  : add keys for interactive carbon cycle
!      2016-11 : D. St-Martin  : introduce key for GFL species
!      2016-11 : D. St-Martin  : introduce key for physical tendencies   
!      2017-02 : D. St-Martin  : introduction of the max. of the age of the air (AOA)
!      2018-09 : M. Michou     : adaptation for use in ARPEGE/IFS cy46
!                                note: use of the CHEM_CNAME, CHEM_NREQIN, CHEM_LREQOUT, CHEM_LADV and CHEM_LSP should be adapted
!                                to the routine order of CY46; not done at this stage   
!                                
  
!-----------------------------------------------------------------------
  
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMLUN,   ONLY : NULOUT, NULNAM
USE YOM_YGFL, ONLY : TYPE_GFLD 
USE YOM_YGFL, ONLY : JPCHEM ! JPCHEM defined in PAR_GFL
USE PARFPOS,  ONLY : JPOSCHEM
USE GEOMETRY_MOD,         ONLY : GEOMETRY
USE ARPCLIM_CHEM_MODULE,  ONLY : JPCHEM_NK, JPCHEM_NJ, JPCHEM_NKH, JPCHEM_NRC,          &
 & LCHEM_GFL, CHEM_LPHYS, CHEM_LCOUPLINGCO2, CHEM_LSAMECO2,                              &
 & CHEM_LONLYSTRAT, CHEM_LONLYCO2, CHEM_LSOLIDP, CHEM_CNAME, CHEM_RAOA0,   &
 & CHEM_NREQIN, CHEM_LREQOUT, CHEM_LADV, CHEM_LSP, CHEM_JCNAME, CHEM_AOAMAX,             &
 & CHEM_NJDATA_NAM, CHEM_NJDATA_HEI, CHEM_NJDATA_ALB, CHEM_NJDATA_SZA, CHEM_NJDATA_TO3,  &
 & CHEM_NJDATA_RO3, CHEM_JDATA_NAM, CHEM_JDATA_HEI, CHEM_JDATA_ALB, CHEM_JDATA_SZA,      &
 & CHEM_JDATA_TO3, CHEM_JDATA_RO3, CHEM_JDATA, CHEM_LCHQ, CHEM_LNEBJ,  CHEM_LH2SO4UNIT,  &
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
& ,JPCH3O      ,JPADDT      ,JPNDROP                                 &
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
& ,JPK_CO_OHb       ,JPK_O1D_N2b      ,JPK_O1D_O3a      ,JPK_O1D_O3b      ,                 &
 & LRC_LW_O3, LRC_LW_CH4, LRC_LW_N2O, LRC_LW_CFC11, LRC_LW_CFC12, LRC_LW_CO2, LRC_LW_H2O,&
 & LRC_LW_HCFC22, LRC_LW_CCl4, LRC_SW_O3, LRC_SW_CO2, LRC_SW_H2O,                        &
 & CHEM_RELA_TRO, CHEM_RELA_NIV, CHEM_NO_NIV, JPRE_N2O,                                  &
 & JPRE_CH4, JPRE_CO, JPRE_CFC11, JPRE_CFC12, JPRE_CFC113, JPRE_CCl4, JPRE_CH3CCl3,      &
 & JPRE_CH3Cl, JPRE_HCFC22, JPRE_CH3Br, JPRE_H1211, JPRE_H1301, JPRE_Cly, JPRE_Bry,      &
 & JPRE_CO2,&
 & CHEM_RELA_TRO_N2O, CHEM_RELA_TRO_CH4, CHEM_RELA_TRO_CO, CHEM_RELA_TRO_CO2,            &
 & CHEM_RELA_TRO_CFC11, CHEM_RELA_TRO_CFC12, CHEM_RELA_TRO_CFC113, CHEM_RELA_TRO_CCl4,   &
 & CHEM_RELA_TRO_CH3CCl3, CHEM_RELA_TRO_CH3Cl, CHEM_RELA_TRO_HCFC22, CHEM_RELA_TRO_CH3Br,&
 & CHEM_RELA_TRO_H1211, CHEM_RELA_TRO_H1301, CHEM_RELA_TRO_Cly, CHEM_RELA_TRO_Bry,       & 
 & CHEM_TSTEP, CHEM_HPSC_LAT, CHEM_LPERTLINOZO, CHEM_TIMRELA
USE YOMCST,   ONLY : RG, RMD
USE YOMCHEM  , ONLY : TCHEM

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       ARGUMENTS
!        ---------
       
TYPE(TYPE_GFLD),INTENT(INOUT)   :: YGFL
TYPE(GEOMETRY) ,INTENT(IN)      :: YDGEOMETRY
TYPE(TCHEM),    INTENT(INOUT)   :: YDCHEM

!-----------------------------------------------------------------------
!*       LOCAL

INTEGER(KIND=JPIM) :: ICHS, JJ, JK, JN, JS, JLEV

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE :: Z_JDATA_ALL(:,:,:,:,:) ! PHOTOLYSIS RATES IN jdata FILE
LOGICAL :: LLFOUND

!-------------------------------------------------------------------------
#include "abor1.intfb.h"
!#include "posnam.intfb.h"
!#include "namchem.nam.h" !read in ARPEGE-CLimat 6.3 suchem.F90 

!-------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ARPCLIM_CHEM_INI',0,ZHOOK_HANDLE)

ASSOCIATE(NCHEM=>YGFL%NCHEM,NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,LCHEM_ARPCLIM=>YDCHEM%LCHEM_ARPCLIM)

ALLOCATE(CHEM_CNAME(NCHEM))
ALLOCATE(CHEM_NREQIN(NCHEM))
ALLOCATE(CHEM_LREQOUT(NCHEM))
ALLOCATE(CHEM_LADV(NCHEM))
ALLOCATE(CHEM_LSP(NCHEM))

!-------------------------------------------------------------------------
!*       1. Set default values
!-------------------------------------------------------------------------
! reprendre les instructions enlevees dans sugfl1?
! -----------------------------------------------------------------


LCHEM_GFL = LCHEM_ARPCLIM .OR. CHEM_LONLYCO2

IF (LCHEM_GFL) THEN

!NCHEM=JPCHEM ! done in ARPEGE-Climat 6.3

JS=0_JPIM
JS=JS+1 ; JPN2O      =JS
JS=JS+1 ; JPCH4      =JS
JS=JS+1 ; JPH2O      =JS
JS=JS+1 ; JPHNO3     =JS
JS=JS+1 ; JPN2O5     =JS
JS=JS+1 ; JPCO       =JS
JS=JS+1 ; JPCO2      =JS
JS=JS+1 ; JPOClO     =JS
JS=JS+1 ; JPHCl      =JS
JS=JS+1 ; JPClONO2   =JS
JS=JS+1 ; JPHOCl     =JS
JS=JS+1 ; JPCl2      =JS
JS=JS+1 ; JPH2O2     =JS
JS=JS+1 ; JPClNO2    =JS
JS=JS+1 ; JPHBr      =JS
JS=JS+1 ; JPBrONO2   =JS
JS=JS+1 ; JPHNO4     =JS
JS=JS+1 ; JPCl2O2    =JS
JS=JS+1 ; JPHOBr     =JS
JS=JS+1 ; JPBrCl     =JS
JS=JS+1 ; JPHCHO     =JS
JS=JS+1 ; JPMO2      =JS
JS=JS+1 ; JPOP1      =JS
JS=JS+1 ; JPCFC11    =JS
JS=JS+1 ; JPCFC12    =JS 
JS=JS+1 ; JPCFC113   =JS
JS=JS+1 ; JPCCl4     =JS
JS=JS+1 ; JPCH3CCl3  =JS
JS=JS+1 ; JPCH3Cl    =JS
JS=JS+1 ; JPHCFC22   =JS
JS=JS+1 ; JPCH3Br    =JS
JS=JS+1 ; JPH1211    =JS
JS=JS+1 ; JPH1301    =JS
JS=JS+1 ; JPH2SO4    =JS
JS=JS+1 ; JPPSC      =JS
JS=JS+1 ; JPHONO     =JS
JS=JS+1 ; JPSO2      =JS
JS=JS+1 ; JPETH      =JS
JS=JS+1 ; JPALKANEbis=JS
JS=JS+1 ; JPALKENEbis=JS
JS=JS+1 ; JPISOTOT   =JS
JS=JS+1 ; JPAROMATIC =JS
JS=JS+1 ; JPALD      =JS
JS=JS+1 ; JPKET      =JS
JS=JS+1 ; JPMACR     =JS
JS=JS+1 ; JPONIT     =JS
JS=JS+1 ; JPPAN      =JS
JS=JS+1 ; JPOP2      =JS
JS=JS+1 ; JPLINO3    =JS
JS=JS+1 ; JPHC8P     =JS
JS=JS+1 ; JPOLIP     =JS
JS=JS+1 ; JPISOP     =JS
JS=JS+1 ; JPPHO      =JS
JS=JS+1 ; JPTOLP     =JS
JS=JS+1 ; JPACO3     =JS
JS=JS+1 ; JPOLNN     =JS
JS=JS+1 ; JPXO2      =JS
JS=JS+1 ; JPSULF     =JS
JS=JS+1 ; JPOx       =JS
JS=JS+1 ; JPNOx      =JS
JS=JS+1 ; JPClOx     =JS
JS=JS+1 ; JPBrOx     =JS
JS=JS+1 ; JPNOy      =JS
JS=JS+1 ; JPCly      =JS
JS=JS+1 ; JPBry      =JS
JS=JS+1 ; JPTRFROID  =JS
JS=JS+1 ; JPLIN_AOA  =JS
JS=JS+1 ; JPNIGHTNO  =JS
JS=JS+1 ; JPO3P      =JS
JS=JS+1 ; JPO1D      =JS
JS=JS+1 ; JPO3       =JS
JS=JS+1 ; JPN        =JS
JS=JS+1 ; JPNO       =JS
JS=JS+1 ; JPNO2      =JS
JS=JS+1 ; JPNO3      =JS
JS=JS+1 ; JPClO      =JS
JS=JS+1 ; JPCl       =JS
JS=JS+1 ; JPBrO      =JS
JS=JS+1 ; JPBr       =JS
JS=JS+1 ; JPH        =JS
JS=JS+1 ; JPOH       =JS
JS=JS+1 ; JPHO2      =JS
JS=JS+1 ; JPCH3      =JS
JS=JS+1 ; JPCH3O     =JS
JS=JS+1 ; JPADDT     =JS
JS=JS+1 ; JPNDROP    =JS
JS=JS+1 ; JPCO2g     =JS
IF (JS /= JPCHEM) CALL ABOR1('ARPCLIM_CHEM_INI: REDEFINE JPCHEM')


CHEM_CNAME(JPN2O)      ="N_2O            "
CHEM_CNAME(JPCH4)      ="CH_4            "
CHEM_CNAME(JPH2O)      ="H_2O            "
CHEM_CNAME(JPHNO3)     ="HNO_3           "
CHEM_CNAME(JPN2O5)     ="N_2O_5          "
CHEM_CNAME(JPCO)       ="CO              "
CHEM_CNAME(JPCO2)      ="CO_2            "
CHEM_CNAME(JPOClO)     ="OClO            "
CHEM_CNAME(JPHCl)      ="HCl             "
CHEM_CNAME(JPClONO2)   ="ClONO_2         "
CHEM_CNAME(JPHOCl)     ="HOCl            "
CHEM_CNAME(JPCl2)      ="Cl_2            "
CHEM_CNAME(JPH2O2)     ="H_2O_2          "
CHEM_CNAME(JPClNO2)    ="ClNO_2          "
CHEM_CNAME(JPHBr)      ="HBr             "
CHEM_CNAME(JPBrONO2)   ="BrONO_2         "
CHEM_CNAME(JPHNO4)     ="HNO_4           "
CHEM_CNAME(JPCl2O2)    ="Cl_2O_2         "
CHEM_CNAME(JPHOBr)     ="HOBr            "
CHEM_CNAME(JPBrCl)     ="BrCl            "
CHEM_CNAME(JPHCHO)     ="HCHO            "
CHEM_CNAME(JPMO2)      ="MO2             "
CHEM_CNAME(JPOP1)      ="OP1             "
CHEM_CNAME(JPCFC11)    ="CFC11           "
CHEM_CNAME(JPCFC12)    ="CFC12           "
CHEM_CNAME(JPCFC113)   ="CFC113          "
CHEM_CNAME(JPCCl4)     ="CCl_4           "
CHEM_CNAME(JPCH3CCl3)  ="CH_3CCl_3       "
CHEM_CNAME(JPCH3Cl)    ="CH_3Cl          "
CHEM_CNAME(JPHCFC22)   ="HCFC22          "
CHEM_CNAME(JPCH3Br)    ="CH_3Br          "
CHEM_CNAME(JPH1211)    ="H1211           "
CHEM_CNAME(JPH1301)    ="H1301           "
CHEM_CNAME(JPH2SO4)    ="H_2SO_4         "
CHEM_CNAME(JPPSC)      ="PSC             "
CHEM_CNAME(JPHONO)     ="HONO            "
CHEM_CNAME(JPSO2)      ="SO_2            "
CHEM_CNAME(JPETH)      ="ETH             "
CHEM_CNAME(JPALKANEbis)="ALKANEbis       "
CHEM_CNAME(JPALKENEbis)="ALKENEbis       "
CHEM_CNAME(JPISOTOT)   ="ISOTOT          "
CHEM_CNAME(JPAROMATIC) ="AROMATIC        "
CHEM_CNAME(JPALD)      ="ALD             "
CHEM_CNAME(JPKET)      ="KET             "
CHEM_CNAME(JPMACR)     ="MACR            "
CHEM_CNAME(JPONIT)     ="ONIT            "
CHEM_CNAME(JPPAN)      ="PAN             "
CHEM_CNAME(JPOP2)      ="OP2             "
CHEM_CNAME(JPLINO3)    ="LINO_3          "
CHEM_CNAME(JPHC8P)     ="HC8P            "
CHEM_CNAME(JPOLIP)     ="OLIP            "
CHEM_CNAME(JPISOP)     ="ISOP            "
CHEM_CNAME(JPPHO)      ="PHO             "
CHEM_CNAME(JPTOLP)     ="TOLP            "
CHEM_CNAME(JPACO3)     ="ACO3            "
CHEM_CNAME(JPOLNN)     ="OLNN            "
CHEM_CNAME(JPXO2)      ="XO2             "
CHEM_CNAME(JPSULF)     ="SULF            "
CHEM_CNAME(JPOx)       ="O_x             "
CHEM_CNAME(JPNOx)      ="NO_x            "
CHEM_CNAME(JPClOx)     ="ClO_x           "
CHEM_CNAME(JPBrOx)     ="BrO_x           "
CHEM_CNAME(JPNOy)      ="NO_y            "
CHEM_CNAME(JPCly)      ="Cl_y            "
CHEM_CNAME(JPBry)      ="Br_y            "
CHEM_CNAME(JPTRFROID)  ="TRACEUR.FROID   "
CHEM_CNAME(JPLIN_AOA)  ="LIN_AOA         "
CHEM_CNAME(JPNIGHTNO)  ="nightNO         "
CHEM_CNAME(JPO3P)      ="O3P             "
CHEM_CNAME(JPO1D)      ="O1D             "
CHEM_CNAME(JPO3)       ="O_3             "
CHEM_CNAME(JPN)        ="N               "
CHEM_CNAME(JPNO)       ="NO              "
CHEM_CNAME(JPNO2)      ="NO_2            "
CHEM_CNAME(JPNO3)      ="NO_3            "
CHEM_CNAME(JPClO)      ="ClO             "
CHEM_CNAME(JPCl)       ="Cl              "
CHEM_CNAME(JPBrO)      ="BrO             "
CHEM_CNAME(JPBr)       ="Br              "
CHEM_CNAME(JPH)        ="H               "
CHEM_CNAME(JPOH)       ="OH              "
CHEM_CNAME(JPHO2)      ="HO_2            "
CHEM_CNAME(JPCH3)      ="CH_3            "
CHEM_CNAME(JPCH3O)     ="CH_3O           "
CHEM_CNAME(JPADDT)     ="ADDT            "
CHEM_CNAME(JPNDROP)    ="NDROP           "
CHEM_CNAME(JPCO2g)     ="CO_2g           "

! LECTURE OU NON en restart
DO ICHS=1,NCHEM
  CHEM_LSP    (ICHS) = .FALSE.
  CHEM_NREQIN (ICHS) = 1
  CHEM_LREQOUT(ICHS) = .TRUE.
ENDDO
CHEM_NREQIN(JPPSC    ) = 0  ! PSC ARE ONLY DIAGNOSED
CHEM_NREQIN(JPNIGHTNO) = 0  ! nightNO IS INITIALISED ACCORDING TO DISTRIBUTION OF NO

! Especes transportees ou pas
DO ICHS=1,NCHEM
  CHEM_LADV(ICHS) = .TRUE.
ENDDO
CHEM_LADV(JPPSC) = .FALSE.  ! PSC ARE ONLY DIAGNOSED
CHEM_LADV(JPO3P) = .FALSE.
CHEM_LADV(JPO1D) = .FALSE.
CHEM_LADV(JPO3)  = .FALSE.
CHEM_LADV(JPN)   = .FALSE.
CHEM_LADV(JPNO)  = .FALSE.
CHEM_LADV(JPNO2) = .FALSE.
CHEM_LADV(JPNO3) = .FALSE.
CHEM_LADV(JPClO) = .FALSE.
CHEM_LADV(JPCl)  = .FALSE.
CHEM_LADV(JPBrO) = .FALSE.
CHEM_LADV(JPBr)  = .FALSE.
CHEM_LADV(JPH)   = .FALSE.
CHEM_LADV(JPOH)  = .FALSE.
CHEM_LADV(JPHO2) = .FALSE.
CHEM_LADV(JPCH3) = .FALSE.
CHEM_LADV(JPCH3O)= .FALSE.
CHEM_LADV(JPADDT)= .FALSE.
CHEM_LADV(JPNDROP)= .FALSE. ! NDROP IS ONLY PRESCRIBED TO HETEROGENEOUS CHEMISTRY
! TEMPORARY : H2SO4 IS NOT ADVECTED
! NEXT LINE SHOULD BE REMOVED WHEN AEROSOLS SHOULD BE CONSIDERED
CHEM_LADV(JPH2SO4) = .FALSE.

!  Photolysis and chemical reaction indexing

JJ=0_JPIM
JJ=JJ+1 ; JPJ_NO2    =JJ
JJ=JJ+1 ; JPJ_O3a    =JJ ! -->  O1D + O2
JJ=JJ+1 ; JPJ_O3b    =JJ ! -->  O3P + O2
JJ=JJ+1 ; JPJ_HONO   =JJ
JJ=JJ+1 ; JPJ_HNO3   =JJ
JJ=JJ+1 ; JPJ_HNO4   =JJ
JJ=JJ+1 ; JPJ_NO3a   =JJ ! -->  NO + O2
JJ=JJ+1 ; JPJ_NO3b   =JJ ! -->  NO2 + O3P
JJ=JJ+1 ; JPJ_H2O2   =JJ
JJ=JJ+1 ; JPJ_HCHOa  =JJ ! -->  H2 + CO
JJ=JJ+1 ; JPJ_HCHOb  =JJ ! -->  H + HO2 + CO
JJ=JJ+1 ; JPJ_ALD    =JJ
JJ=JJ+1 ; JPJ_OP1    =JJ
JJ=JJ+1 ; JPJ_OP2    =JJ
JJ=JJ+1 ; JPJ_KET    =JJ
JJ=JJ+1 ; JPJ_MACR   =JJ
JJ=JJ+1 ; JPJ_ONIT   =JJ
JJ=JJ+1 ; JPJ_O2     =JJ
JJ=JJ+1 ; JPJ_N2O5   =JJ
JJ=JJ+1 ; JPJ_H2O    =JJ
JJ=JJ+1 ; JPJ_N2O    =JJ
JJ=JJ+1 ; JPJ_HOCl   =JJ
JJ=JJ+1 ; JPJ_ClONO2a=JJ ! -->  Cl + NO3
JJ=JJ+1 ; JPJ_ClONO2b=JJ ! -->  ClO + NO2
JJ=JJ+1 ; JPJ_Cl2O2  =JJ
JJ=JJ+1 ; JPJ_HCl    =JJ
JJ=JJ+1 ; JPJ_Cl2    =JJ
JJ=JJ+1 ; JPJ_ClNO2  =JJ
JJ=JJ+1 ; JPJ_BrO    =JJ
JJ=JJ+1 ; JPJ_BrONO2 =JJ
JJ=JJ+1 ; JPJ_HOBr   =JJ
JJ=JJ+1 ; JPJ_OClO   =JJ
JJ=JJ+1 ; JPJ_BrCl   =JJ
JJ=JJ+1 ; JPJ_CFC11  =JJ
JJ=JJ+1 ; JPJ_CFC12  =JJ
JJ=JJ+1 ; JPJ_CFC113 =JJ
JJ=JJ+1 ; JPJ_CCl4   =JJ
JJ=JJ+1 ; JPJ_CH3CCl3=JJ
JJ=JJ+1 ; JPJ_CH3Cl  =JJ
JJ=JJ+1 ; JPJ_HCFC22 =JJ
JJ=JJ+1 ; JPJ_CH3Br  =JJ
JJ=JJ+1 ; JPJ_H1211  =JJ
JJ=JJ+1 ; JPJ_H1301  =JJ
JJ=JJ+1 ; JPJ_NO     =JJ
JJ=JJ+1 ; JPJ_CO2    =JJ
IF (JJ /= JPCHEM_NJ) CALL ABOR1('ARPCLIM_CHEM_INI: REDEFINE JPCHEM_NJ')

!-- INDEXING CHEMICAL RATES (INCLUDING PHOTOLYSIS)
JK=0_JPIM
JK=JK+1 ; JPK_JNO2         =JK
JK=JK+1 ; JPK_JO3a         =JK ! -->  O1D + O2
JK=JK+1 ; JPK_JO3b         =JK ! -->  O3P + O2
JK=JK+1 ; JPK_JHONO        =JK
JK=JK+1 ; JPK_JHNO3        =JK
JK=JK+1 ; JPK_JHNO4a       =JK ! -->  HO2 + NO2
JK=JK+1 ; JPK_JHNO4b       =JK ! -->  OH + NO3
JK=JK+1 ; JPK_JNO3a        =JK ! -->  NO + O2
JK=JK+1 ; JPK_JNO3b        =JK ! -->  NO2 + O3P
JK=JK+1 ; JPK_JH2O2        =JK
JK=JK+1 ; JPK_JHCHOa       =JK ! -->  H2 + CO
JK=JK+1 ; JPK_JHCHOb       =JK ! -->  H + HO2 + CO
JK=JK+1 ; JPK_JALD         =JK
JK=JK+1 ; JPK_JOP1         =JK
JK=JK+1 ; JPK_JOP2a        =JK ! -->  ALD + HO2 + OH
JK=JK+1 ; JPK_JOP2b        =JK ! -->  MO2 + OH
JK=JK+1 ; JPK_JKET         =JK
JK=JK+1 ; JPK_JMACR        =JK
JK=JK+1 ; JPK_JONITa       =JK ! --> KET + HO2 + NO2
JK=JK+1 ; JPK_JONITb       =JK ! --> ALD + HO2 + NO2
JK=JK+1 ; JPK_JO2          =JK
JK=JK+1 ; JPK_JN2O5        =JK
JK=JK+1 ; JPK_JH2O         =JK
JK=JK+1 ; JPK_JN2O         =JK 
JK=JK+1 ; JPK_JHOCl        =JK
JK=JK+1 ; JPK_JClONO2a     =JK ! -->  Cl + NO3
JK=JK+1 ; JPK_JClONO2b     =JK ! -->  ClO + NO2
JK=JK+1 ; JPK_JCl2O2       =JK
JK=JK+1 ; JPK_JHCl         =JK
JK=JK+1 ; JPK_JCl2         =JK
JK=JK+1 ; JPK_JClNO2       =JK
JK=JK+1 ; JPK_JBrO         =JK
JK=JK+1 ; JPK_JBrONO2      =JK
JK=JK+1 ; JPK_JHOBr        =JK
JK=JK+1 ; JPK_JOClO        =JK
JK=JK+1 ; JPK_JBrCl        =JK
JK=JK+1 ; JPK_JCFC11       =JK
JK=JK+1 ; JPK_JCFC12       =JK
JK=JK+1 ; JPK_JCFC113      =JK
JK=JK+1 ; JPK_JCCl4        =JK
JK=JK+1 ; JPK_JCH3CCl3     =JK
JK=JK+1 ; JPK_JCH3Cl       =JK
JK=JK+1 ; JPK_JHCFC22      =JK
JK=JK+1 ; JPK_JCH3Br       =JK
JK=JK+1 ; JPK_JH1211       =JK
JK=JK+1 ; JPK_JH1301       =JK
JK=JK+1 ; JPK_JNO          =JK
JK=JK+1 ; JPK_JCO2         =JK
JK=JK+1 ; JPK_O3P_O2       =JK
JK=JK+1 ; JPK_O3P_O3       =JK
JK=JK+1 ; JPK_O1D_N2a      =JK ! --> O3P + N2
JK=JK+1 ; JPK_O1D_O2       =JK
JK=JK+1 ; JPK_O1D_H2O      =JK
JK=JK+1 ; JPK_O3_OH        =JK
JK=JK+1 ; JPK_O3_HO2       =JK
JK=JK+1 ; JPK_OH_HO2       =JK 
JK=JK+1 ; JPK_H2O2_OH      =JK 
JK=JK+1 ; JPK_HO2_HO2a     =JK ! -->  H2O2 + O2
JK=JK+1 ; JPK_HO2_HO2b     =JK ! + H2O -->  H2O2 + H2O + O2
JK=JK+1 ; JPK_O3P_NO       =JK
JK=JK+1 ; JPK_O3P_NO2a     =JK ! -->  NO + O2
JK=JK+1 ; JPK_O3P_NO2b     =JK ! -->  NO3
JK=JK+1 ; JPK_OH_NO        =JK
JK=JK+1 ; JPK_OH_NO2       =JK
JK=JK+1 ; JPK_OH_NO3       =JK
JK=JK+1 ; JPK_HO2_NO       =JK
JK=JK+1 ; JPK_HO2_NO2      =JK
JK=JK+1 ; JPK_HNO4         =JK
JK=JK+1 ; JPK_HO2_NO3a     =JK ! --> HNO3
JK=JK+1 ; JPK_HO2_NO3b     =JK ! --> NO2 + OH
JK=JK+1 ; JPK_OH_HONO      =JK
JK=JK+1 ; JPK_OH_HNO3      =JK
JK=JK+1 ; JPK_OH_HNO4      =JK
JK=JK+1 ; JPK_O3_NO        =JK
JK=JK+1 ; JPK_O3_NO2       =JK
JK=JK+1 ; JPK_NO_NO        =JK
JK=JK+1 ; JPK_NO3_NO       =JK
JK=JK+1 ; JPK_NO3_NO2a     =JK ! -->  NO + NO2 + O2
JK=JK+1 ; JPK_NO3_NO2b     =JK ! -->  N2O5
JK=JK+1 ; JPK_N2O5         =JK
JK=JK+1 ; JPK_NO3_NO3      =JK
JK=JK+1 ; JPK_OH_H2        =JK
JK=JK+1 ; JPK_OH_SO2       =JK
JK=JK+1 ; JPK_CO_OHa       =JK ! -->  H + CO2
JK=JK+1 ; JPK_ISOTOT_O3P   =JK 
JK=JK+1 ; JPK_CH4_OH       =JK
JK=JK+1 ; JPK_ETH_OH       =JK
JK=JK+1 ; JPK_ALKANEbis_OHa=JK ! --> 0.68285*HC8P + 0.31237*HO2 + 0.21989*ALD +
JK=JK+1 ; JPK_ALKENEbis_OHb=JK ! --> 1.01963*OLIP
JK=JK+1 ; JPK_ISOTOT_OH    =JK
JK=JK+1 ; JPK_AROMATIC_OH  =JK
JK=JK+1 ; JPK_HCHO_OH      =JK 
JK=JK+1 ; JPK_ALD_OH       =JK
JK=JK+1 ; JPK_KET_OH       =JK
JK=JK+1 ; JPK_MACR_OH      =JK
JK=JK+1 ; JPK_OP1_OHa      =JK ! --> MO2 + H2O
JK=JK+1 ; JPK_OP1_OHb      =JK ! --> HCHO + OH + H2O
JK=JK+1 ; JPK_OP2_OH       =JK
JK=JK+1 ; JPK_PAN_OH       =JK
JK=JK+1 ; JPK_ONIT_OH      =JK
JK=JK+1 ; JPK_HCHO_NO3     =JK
JK=JK+1 ; JPK_ALD_NO3      =JK
JK=JK+1 ; JPK_MACR_NO3     =JK
JK=JK+1 ; JPK_AROMATIC_NO3 =JK
JK=JK+1 ; JPK_ALKENEbis_NO3=JK
JK=JK+1 ; JPK_ISOTOT_NO3   =JK
JK=JK+1 ; JPK_PAN_NO3      =JK
JK=JK+1 ; JPK_ALKENEbis_O3 =JK
JK=JK+1 ; JPK_ISOTOT_O3    =JK
JK=JK+1 ; JPK_MACR_O3      =JK
JK=JK+1 ; JPK_PAN_O3       =JK
JK=JK+1 ; JPK_PHO_NO2      =JK
JK=JK+1 ; JPK_PHO_HO2      =JK
JK=JK+1 ; JPK_ADDT_NO2     =JK
JK=JK+1 ; JPK_ADDT_O2a     =JK ! --> TOLP
JK=JK+1 ; JPK_ADDT_O2b     =JK ! --> AROMATIC + HO2
JK=JK+1 ; JPK_ADDT_O3      =JK
JK=JK+1 ; JPK_ACO3_NO2     =JK
JK=JK+1 ; JPK_PAN          =JK
JK=JK+1 ; JPK_MO2_NO       =JK
JK=JK+1 ; JPK_HC8P_NO      =JK
JK=JK+1 ; JPK_OLIP_NO      =JK
JK=JK+1 ; JPK_ISOP_NO      =JK
JK=JK+1 ; JPK_TOLP_NO      =JK
JK=JK+1 ; JPK_ACO3_NO      =JK
JK=JK+1 ; JPK_OLNN_NO      =JK
JK=JK+1 ; JPK_MO2_HO2      =JK
JK=JK+1 ; JPK_HC8P_HO2     =JK
JK=JK+1 ; JPK_OLIP_HO2     =JK
JK=JK+1 ; JPK_ISOP_HO2     =JK
JK=JK+1 ; JPK_TOLP_HO2     =JK
JK=JK+1 ; JPK_ACO3_HO2     =JK
JK=JK+1 ; JPK_OLNN_HO2     =JK
JK=JK+1 ; JPK_MO2_MO2      =JK
JK=JK+1 ; JPK_HC8P_MO2     =JK
JK=JK+1 ; JPK_OLIP_MO2     =JK
JK=JK+1 ; JPK_ISOP_MO2     =JK
JK=JK+1 ; JPK_TOLP_MO2     =JK
JK=JK+1 ; JPK_ACO3_MO2     =JK
JK=JK+1 ; JPK_OLNN_MO2     =JK
JK=JK+1 ; JPK_HC8P_ACO3    =JK
JK=JK+1 ; JPK_OLIP_ACO3    =JK
JK=JK+1 ; JPK_ISOP_ACO3    =JK
JK=JK+1 ; JPK_TOLP_ACO3    =JK
JK=JK+1 ; JPK_ACO3_ACO3    =JK
JK=JK+1 ; JPK_OLNN_ACO3    =JK
JK=JK+1 ; JPK_OLNN_OLNNa   =JK ! --> ONIT + ONIT + HO2
JK=JK+1 ; JPK_OLNN_OLNNb   =JK ! --> O2
JK=JK+1 ; JPK_MO2_NO3      =JK
JK=JK+1 ; JPK_HC8P_NO3     =JK
JK=JK+1 ; JPK_OLIP_NO3     =JK
JK=JK+1 ; JPK_ISOP_NO3     =JK
JK=JK+1 ; JPK_TOLP_NO3     =JK
JK=JK+1 ; JPK_ACO3_NO3     =JK
JK=JK+1 ; JPK_OLNN_NO3     =JK
JK=JK+1 ; JPK_XO2_HO2      =JK
JK=JK+1 ; JPK_XO2_MO2      =JK
JK=JK+1 ; JPK_XO2_ACO3     =JK
JK=JK+1 ; JPK_XO2_XO2      =JK
JK=JK+1 ; JPK_XO2_NO       =JK
JK=JK+1 ; JPK_XO2_NO3      =JK
JK=JK+1 ; JPK_H_O2         =JK
JK=JK+1 ; JPK_O3_H         =JK
JK=JK+1 ; JPK_O1D_H2       =JK
JK=JK+1 ; JPK_O3P_OH       =JK
JK=JK+1 ; JPK_O3P_HO2      =JK
JK=JK+1 ; JPK_H_HO2a       =JK ! -->  OH + OH
JK=JK+1 ; JPK_H_HO2b       =JK ! -->  H2 + O2
JK=JK+1 ; JPK_H_HO2c       =JK ! -->  H2O + O3P
JK=JK+1 ; JPK_H2_O3P       =JK
JK=JK+1 ; JPK_OH_OHa       =JK ! -->  H2O + O3P
JK=JK+1 ; JPK_OH_OHb       =JK ! -->   H2O2
JK=JK+1 ; JPK_N_NO         =JK
JK=JK+1 ; JPK_N_O2         =JK
JK=JK+1 ; JPK_O1D_N2Oa     =JK ! -->  N2 + O2
JK=JK+1 ; JPK_O1D_N2Ob     =JK ! -->  NO + NO
JK=JK+1 ; JPK_O1D_CH4a     =JK ! -->  OH + CH3
JK=JK+1 ; JPK_O1D_CH4b     =JK ! -->  CH3O + H
JK=JK+1 ; JPK_O1D_CH4c     =JK ! -->  HCHO + H2
JK=JK+1 ; JPK_CH3_O3P      =JK
JK=JK+1 ; JPK_CH3_O2       =JK
JK=JK+1 ; JPK_HCHO_O3P     =JK
JK=JK+1 ; JPK_HCHO_Cl      =JK
JK=JK+1 ; JPK_CH3O_O2      =JK
JK=JK+1 ; JPK_MO2_ClO      =JK
JK=JK+1 ; JPK_HCHO_Br      =JK
JK=JK+1 ; JPK_Cl_O3        =JK
JK=JK+1 ; JPK_ClO_O3P      =JK
JK=JK+1 ; JPK_ClO_NO       =JK
JK=JK+1 ; JPK_Cl_CH4       =JK
JK=JK+1 ; JPK_Cl_H2        =JK
JK=JK+1 ; JPK_Cl_HO2a      =JK ! -->  HCl + O2
JK=JK+1 ; JPK_Cl_HO2b      =JK ! -->  OH + ClO
JK=JK+1 ; JPK_ClO_OHa      =JK ! -->  Cl + HO2
JK=JK+1 ; JPK_ClO_OHb      =JK ! -->  HCl + O2
JK=JK+1 ; JPK_OH_HCl       =JK
JK=JK+1 ; JPK_ClO_NO2      =JK
JK=JK+1 ; JPK_O3P_ClONO2   =JK
JK=JK+1 ; JPK_ClO_HO2      =JK
JK=JK+1 ; JPK_OH_HOCl      =JK
JK=JK+1 ; JPK_O3P_HOCl     =JK
JK=JK+1 ; JPK_Cl_NO2       =JK
JK=JK+1 ; JPK_Cl_HOCl      =JK
JK=JK+1 ; JPK_ClO_ClOa     =JK ! -->  Cl2O2
JK=JK+1 ; JPK_Cl2O2        =JK
JK=JK+1 ; JPK_ClO_ClOb     =JK ! -->  Cl2 + O2
JK=JK+1 ; JPK_ClO_ClOc     =JK ! -->  OClO + Cl
JK=JK+1 ; JPK_O1D_CFC11    =JK
JK=JK+1 ; JPK_O1D_CFC12    =JK
JK=JK+1 ; JPK_O1D_CFC113   =JK
JK=JK+1 ; JPK_O1D_CCl4     =JK
JK=JK+1 ; JPK_OH_CH3CCl3   =JK
JK=JK+1 ; JPK_OH_CH3Cl     =JK
JK=JK+1 ; JPK_O1D_HCFC22   =JK
JK=JK+1 ; JPK_OH_HCFC22    =JK
JK=JK+1 ; JPK_Br_O3        =JK
JK=JK+1 ; JPK_BrO_O3P      =JK
JK=JK+1 ; JPK_BrO_NO       =JK
JK=JK+1 ; JPK_BrO_ClOa     =JK ! -->  OClO + Br
JK=JK+1 ; JPK_BrO_ClOb     =JK ! -->  Br + Cl + O2
JK=JK+1 ; JPK_BrO_ClOc     =JK ! -->  BrCl + O2
JK=JK+1 ; JPK_BrO_BrO      =JK
JK=JK+1 ; JPK_Br_HO2       =JK
JK=JK+1 ; JPK_O1D_HBr      =JK
JK=JK+1 ; JPK_BrO_OH       =JK
JK=JK+1 ; JPK_OH_HBr       =JK
JK=JK+1 ; JPK_BrO_NO2      =JK
JK=JK+1 ; JPK_BrO_HO2      =JK
JK=JK+1 ; JPK_HOBr_O3P     =JK
JK=JK+1 ; JPK_O1D_CH3Br    =JK
JK=JK+1 ; JPK_OH_CH3Br     =JK
JK=JK+1 ; JPK_O1D_H1211    =JK
JK=JK+1 ; JPK_O1D_H1301    =JK
JK=JK+1 ; JPK_O3P_O3P      =JK
JK=JK+1 ; JPK_ClONO2_H2O   =JK
JK=JK+1 ; JPK_ClONO2_HCl   =JK
JK=JK+1 ; JPK_N2O5_H2O     =JK
JK=JK+1 ; JPK_N2O5_HCl     =JK
JK=JK+1 ; JPK_HOCl_HCl     =JK
JK=JK+1 ; JPK_BrONO2_H2O   =JK
JK=JK+1 ; JPK_HOBr_HCl     =JK
JK=JK+1 ; JPK_HOBr_HBr     =JK
JK=JK+1 ; JPK_HOCl_HBr     =JK
JK=JK+1 ; JPK_CO_OHb       =JK ! -->  CO2 + HO2
JK=JK+1 ; JPK_O1D_N2b      =JK ! -->  N2O
JK=JK+1 ; JPK_O1D_O3a      =JK ! -->  O2 + O2
JK=JK+1 ; JPK_O1D_O3b      =JK ! -->  O3P + O2
IF (JK /= JPCHEM_NK) CALL ABOR1('ARPCLIM_CHEM_INI: REDEFINE JPCHEM_NK')

CHEM_JCNAME(JPJ_NO2)    ="NO2 --> O3P + NO"
CHEM_JCNAME(JPJ_O3a)    ="O3 --> O1D + O2"
CHEM_JCNAME(JPJ_O3b)    ="O3 --> O3P + O2"
CHEM_JCNAME(JPJ_HONO)   ="HONO --> OH + NO"
CHEM_JCNAME(JPJ_HNO3)   ="HNO3 --> OH + NO2"
CHEM_JCNAME(JPJ_HNO4)   ="HNO4 --> x*HO2 + x*NO2 + (1-x)*OH + (1-x)*NO3"
CHEM_JCNAME(JPJ_NO3a)   ="NO3 --> NO + O2"
CHEM_JCNAME(JPJ_NO3b)   ="NO3 --> NO2 + O3P"
CHEM_JCNAME(JPJ_H2O2)   ="H2O2 --> OH + OH"
CHEM_JCNAME(JPJ_HCHOa)  ="HCHO --> H2 + CO"
CHEM_JCNAME(JPJ_HCHOb)  ="HCHO --> H + CO + HO2"
CHEM_JCNAME(JPJ_ALD)    ="ALD --> CH3 + HO2 + CO"
CHEM_JCNAME(JPJ_OP1)    ="OP1 -->  CH3O + OH"
CHEM_JCNAME(JPJ_OP2)    ="OP2 --> ALD + HO2 + OH"
CHEM_JCNAME(JPJ_KET)    ="KET --> ACO3 + ETHP"
CHEM_JCNAME(JPJ_MACR)   ="MACR --> HCHO + ACO3 + CO + HO2"
CHEM_JCNAME(JPJ_ONIT)   ="ONIT --> NO2 + 0.341*HO2 + 0.564*RO2R + 0.095*RO2N + 0.152*R2O2 + &
&0.134*HCHO + 0.431*CH3CHO + 0.147*RCHO + 0.02*ACET + 0.243*MEK + 0.435*PROD2 + 0.35*XC1"
CHEM_JCNAME(JPJ_O2)     ="O2 --> O3P + O3P"
CHEM_JCNAME(JPJ_N2O5)   ="N2O5 --> NOx + NOx + XX"
CHEM_JCNAME(JPJ_H2O)    ="H2O --> H + OH"
CHEM_JCNAME(JPJ_N2O)    ="N2O --> N2 + O1D"
CHEM_JCNAME(JPJ_HOCl)   ="HOCl --> Cl + OH"
CHEM_JCNAME(JPJ_ClONO2a)="ClONO2 --> Cl + NO3"
CHEM_JCNAME(JPJ_ClONO2b)="ClONO2 --> ClO + NO2"
CHEM_JCNAME(JPJ_Cl2O2)  ="Cl2O2 --> Cl + Cl + O2"
CHEM_JCNAME(JPJ_HCl)    ="HCl --> H + Cl"
CHEM_JCNAME(JPJ_Cl2)    ="Cl2 --> Cl + Cl"
CHEM_JCNAME(JPJ_ClNO2)  ="ClNO2 --> Cl + NO2"
CHEM_JCNAME(JPJ_BrO)    ="BrO --> Br + O3P"
CHEM_JCNAME(JPJ_BrONO2) ="BrONO2 --> Br + NO3"
CHEM_JCNAME(JPJ_HOBr)   ="HOBr --> Br + OH"
CHEM_JCNAME(JPJ_OClO)   ="OClO --> O3P + ClO"
CHEM_JCNAME(JPJ_BrCl)   ="BrCl --> Br + Cl"
CHEM_JCNAME(JPJ_CFC11)  ="CFC11 --> ClOx + ClOx + ClOx + XX"
CHEM_JCNAME(JPJ_CFC12)  ="CFC12 --> ClOx + ClOx + XX"
CHEM_JCNAME(JPJ_CFC113) ="CFC113 --> ClOx + ClOx + ClOx + XX"
CHEM_JCNAME(JPJ_CCl4)   ="CCl4 --> ClOx + ClOx + ClOx + ClOx + XX"
CHEM_JCNAME(JPJ_CH3CCl3)="CH3CCl3 --> ClOx + ClOx + ClOx + XX"
CHEM_JCNAME(JPJ_CH3Cl)  ="CH3Cl --> ClOx + XX"
CHEM_JCNAME(JPJ_HCFC22) ="HCFC22 --> ClOx + XX"
CHEM_JCNAME(JPJ_CH3Br)  ="CH3Br --> BrOx + XX"
CHEM_JCNAME(JPJ_H1211)  ="H1211 --> BrOx + XX"
CHEM_JCNAME(JPJ_H1301)  ="H1301 --> BrOx + XX"
CHEM_JCNAME(JPJ_NO)     ="NO --> N + O3P"
CHEM_JCNAME(JPJ_CO2)    ="CO_2 + hv -->  CO + O(3P)"

IF (CHEM_LONLYSTRAT) THEN
  CHEM_LADV(JPHONO)     = .FALSE.
  CHEM_LADV(JPSO2)      = .FALSE.
  CHEM_LADV(JPETH)      = .FALSE.
  CHEM_LADV(JPALKANEbis)= .FALSE.
  CHEM_LADV(JPALKENEbis)= .FALSE.
  CHEM_LADV(JPISOTOT)   = .FALSE.
  CHEM_LADV(JPAROMATIC) = .FALSE.
  CHEM_LADV(JPALD)      = .FALSE.
  CHEM_LADV(JPKET)      = .FALSE.
  CHEM_LADV(JPMACR)     = .FALSE.
  CHEM_LADV(JPONIT)     = .FALSE.
  CHEM_LADV(JPPAN)      = .FALSE.
  CHEM_LADV(JPOP2)      = .FALSE.
  CHEM_LADV(JPHC8P)     = .FALSE.
  CHEM_LADV(JPOLIP)     = .FALSE.
  CHEM_LADV(JPISOP)     = .FALSE.
  CHEM_LADV(JPPHO)      = .FALSE.
  CHEM_LADV(JPTOLP)     = .FALSE.
  CHEM_LADV(JPACO3)     = .FALSE.
  CHEM_LADV(JPOLNN)     = .FALSE.
  CHEM_LADV(JPXO2)      = .FALSE.
  CHEM_LADV(JPSULF)     = .FALSE.
  CHEM_LADV(JPNIGHTNO)  = .FALSE.
ENDIF

IF (CHEM_LONLYCO2) THEN
  IF (.NOT. LCHEM_ARPCLIM) THEN
    ! in this case, all chemical GFL species except CO2 are defined but :
    ! not advected
    ! not read/written in restart file
    DO ICHS=1,NCHEM
      CHEM_LADV(ICHS) = .FALSE.
      CHEM_NREQIN (ICHS) = 0
      CHEM_LREQOUT(ICHS) = .FALSE.
    ENDDO
  ENDIF
  CHEM_LADV(JPCO2g) = .TRUE.
  CHEM_NREQIN(JPCO2g) = 1
  CHEM_LREQOUT(JPCO2g) = .TRUE.
ELSE
  CHEM_LADV(JPCO2g)    = .FALSE.
  CHEM_NREQIN(JPCO2g)  = 0
  CHEM_LREQOUT(JPCO2g) = .FALSE.
ENDIF

CHEM_RELA_TRO(JPRE_N2O)     = CHEM_RELA_TRO_N2O
CHEM_RELA_TRO(JPRE_CH4)     = CHEM_RELA_TRO_CH4
CHEM_RELA_TRO(JPRE_CO)      = CHEM_RELA_TRO_CO
CHEM_RELA_TRO(JPRE_CO2)     = CHEM_RELA_TRO_CO2
CHEM_RELA_TRO(JPRE_CFC11)   = CHEM_RELA_TRO_CFC11
CHEM_RELA_TRO(JPRE_CFC12)   = CHEM_RELA_TRO_CFC12
CHEM_RELA_TRO(JPRE_CFC113)  = CHEM_RELA_TRO_CFC113
CHEM_RELA_TRO(JPRE_CCl4)    = CHEM_RELA_TRO_CCl4
CHEM_RELA_TRO(JPRE_CH3CCl3) = CHEM_RELA_TRO_CH3CCl3
CHEM_RELA_TRO(JPRE_CH3Cl)   = CHEM_RELA_TRO_CH3Cl
CHEM_RELA_TRO(JPRE_HCFC22)  = CHEM_RELA_TRO_HCFC22
CHEM_RELA_TRO(JPRE_CH3Br)   = CHEM_RELA_TRO_CH3Br
CHEM_RELA_TRO(JPRE_H1211)   = CHEM_RELA_TRO_H1211
CHEM_RELA_TRO(JPRE_H1301)   = CHEM_RELA_TRO_H1301
CHEM_RELA_TRO(JPRE_Cly)     = CHEM_RELA_TRO_Cly
CHEM_RELA_TRO(JPRE_Bry)     = CHEM_RELA_TRO_Bry

!-------------------------------------------------------------------------
!*       3. Read table for photolysis.
!-------------------------------------------------------------------------
IF (LCHEM_ARPCLIM) THEN

OPEN(unit = 99, file = 'jdata', form = 'unformatted')

READ(99) CHEM_NJDATA_NAM
ALLOCATE (CHEM_JDATA_NAM(CHEM_NJDATA_NAM))
READ(99) CHEM_JDATA_NAM

READ(99) CHEM_NJDATA_HEI
ALLOCATE (CHEM_JDATA_HEI(CHEM_NJDATA_HEI))
READ(99) CHEM_JDATA_HEI

READ(99) CHEM_NJDATA_ALB
ALLOCATE (CHEM_JDATA_ALB(CHEM_NJDATA_ALB))
READ(99) CHEM_JDATA_ALB

READ(99) CHEM_NJDATA_SZA
ALLOCATE (CHEM_JDATA_SZA(CHEM_NJDATA_SZA))
READ(99) CHEM_JDATA_SZA

READ(99) CHEM_NJDATA_TO3
ALLOCATE (CHEM_JDATA_TO3(CHEM_NJDATA_TO3))
READ(99) CHEM_JDATA_TO3

READ(99) CHEM_NJDATA_RO3
ALLOCATE (CHEM_JDATA_RO3(CHEM_NJDATA_RO3))
READ(99) CHEM_JDATA_RO3

ALLOCATE (Z_JDATA_ALL(CHEM_NJDATA_NAM,CHEM_NJDATA_HEI,CHEM_NJDATA_ALB,CHEM_NJDATA_SZA,CHEM_NJDATA_RO3))
ALLOCATE (CHEM_JDATA(JPCHEM_NJ,CHEM_NJDATA_HEI,CHEM_NJDATA_ALB,CHEM_NJDATA_SZA,CHEM_NJDATA_RO3))
READ(99) Z_JDATA_ALL

CLOSE(99)

DO JN=1,JPCHEM_NJ
  LLFOUND = .FALSE.
  DO JJ=1,CHEM_NJDATA_NAM
    IF (CHEM_JCNAME(JN) == CHEM_JDATA_NAM(JJ)) THEN
      CHEM_JDATA(JN,:,:,:,:) = Z_JDATA_ALL(JJ,:,:,:,:)
      LLFOUND = .TRUE.
      EXIT
    ENDIF
  ENDDO
  IF (.NOT. LLFOUND) THEN
    WRITE(UNIT=NULOUT,FMT='(''PHOTOLYSIS RATE NOT FOUND FOR '',A160)') CHEM_JCNAME(JN)
    CALL ABOR1('ARPCLIM_CHEM_INI: J NOT FOUND IN FILE JDATA')
  ENDIF 
ENDDO

ENDIF

!-------------------------------------------------------------------------
!*       4. Print final values (active chemistry)
!-------------------------------------------------------------------------

WRITE(UNIT=NULOUT,FMT='('' MODULE YOMCHEM '')')
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
!WRITE(UNIT=NULOUT,FMT='('' CHEMICAL SCHEME: CHEM_SCHEME = '',A10 )') CHEM_SCHEME
WRITE(UNIT=NULOUT,FMT='('' NUMBER OF CHEMICAL SPECIES: NCHEM = '',I3 )') NCHEM
WRITE(UNIT=NULOUT,FMT='('' NUMBER OF FULL-POS CHEMICAL SPECIES: JPOSCHEM = '',I3 )') JPOSCHEM
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
WRITE(UNIT=NULOUT,FMT='(''   ACTIVATION OF CHEMICAL SCHEME: LCHEM_ARPCLIM    = '',L2)') LCHEM_ARPCLIM
WRITE(UNIT=NULOUT,FMT='(''    STRATOSPHERIC CHEMISTRY ONLY: CHEM_LONLYSTRAT = '',L2)') CHEM_LONLYSTRAT
WRITE(UNIT=NULOUT,FMT='(''            HETEROGENEOUS PHASES: CHEM_LSOLIDP    = '',L2)') CHEM_LSOLIDP
WRITE(UNIT=NULOUT,FMT='(''       LATITUDINAL LIMIT FOR PSC: CHEM_HPSC_LAT   = '',F5.2)') CHEM_HPSC_LAT
WRITE(UNIT=NULOUT,FMT='(''     ACTIVATION OF H2O CHEMISTRY: CHEM_LCHQ       = '',L2)') CHEM_LCHQ
WRITE(UNIT=NULOUT,FMT='(''  CORR. OF PHOT. RATES BY NEBUL.: CHEM_LNEBJ      = '',L2)') CHEM_LNEBJ
WRITE(UNIT=NULOUT,FMT='(''  UNIT FOR H2SO4 MIXING RATIO  .: CHEM_LH2SO4UNIT = '',L2)') CHEM_LH2SO4UNIT
WRITE(UNIT=NULOUT,FMT='(''  CALC. LINEAR OZONE COEFFS     : CHEM_LPERTLINOZO= '',L2)') CHEM_LPERTLINOZO
WRITE(UNIT=NULOUT,FMT='(''  ACTIVATION OF PHYSICAL TEND.  : CHEM_LPHYS      = '',L2)') CHEM_LPHYS
WRITE(UNIT=NULOUT,FMT='(''  COMPUTE ONLY CO2 TRANSPORT    : CHEM_LONLYCO2   = '',L2)') CHEM_LONLYCO2
WRITE(UNIT=NULOUT,FMT='(''  SAME CHEMICAL AND GEOCHEM CO2 : CHEM_LSAMECO2   = '',L2)') CHEM_LSAMECO2
WRITE(UNIT=NULOUT,FMT='(''  CO2 COUPLING WITH SURFEX      : CHEM_LCOUPLINGCO2= '',L2)') CHEM_LCOUPLINGCO2

WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
WRITE(UNIT=NULOUT,FMT='(''   N2O_LW_RADIATIVE_COUPLING: LRC_LW_N2O    = '',L2)') LRC_LW_N2O
WRITE(UNIT=NULOUT,FMT='(''    O3_LW_RADIATIVE_COUPLING: LRC_LW_O3     = '',L2)') LRC_LW_O3
WRITE(UNIT=NULOUT,FMT='(''   CH4_LW_RADIATIVE_COUPLING: LRC_LW_CH4    = '',L2)') LRC_LW_CH4
WRITE(UNIT=NULOUT,FMT='('' CFC11_LW_RADIATIVE_COUPLING: LRC_LW_CFC11  = '',L2)') LRC_LW_CFC11
WRITE(UNIT=NULOUT,FMT='('' CFC12_LW_RADIATIVE_COUPLING: LRC_LW_CFC12  = '',L2)') LRC_LW_CFC12
WRITE(UNIT=NULOUT,FMT='(''   CO2_LW_RADIATIVE_COUPLING: LRC_LW_CO2    = '',L2)') LRC_LW_CO2
WRITE(UNIT=NULOUT,FMT='(''   H2O_LW_RADIATIVE_COUPLING: LRC_LW_H2O    = '',L2)') LRC_LW_H2O
WRITE(UNIT=NULOUT,FMT='(''HCFC22_LW_RADIATIVE_COUPLING: LRC_LW_HCFC22 = '',L2)') LRC_LW_HCFC22
WRITE(UNIT=NULOUT,FMT='(''  CCl4_LW_RADIATIVE_COUPLING: LRC_LW_CCl4   = '',L2)') LRC_LW_CCl4
WRITE(UNIT=NULOUT,FMT='(''    O3_SW_RADIATIVE_COUPLING: LRC_SW_O3     = '',L2)') LRC_SW_O3
WRITE(UNIT=NULOUT,FMT='(''   CO2_SW_RADIATIVE_COUPLING: LRC_SW_CO2    = '',L2)') LRC_SW_CO2
WRITE(UNIT=NULOUT,FMT='(''   H2O_SW_RADIATIVE_COUPLING: LRC_SW_H2O    = '',L2)') LRC_SW_H2O
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
WRITE(UNIT=NULOUT,FMT='(1X,''JLEV'',1X,5X,'' CHEMICAL SUBTSTEPS '')')
DO JLEV=1,NFLEVG
  WRITE(UNIT=NULOUT,FMT='(1X,I3,7X,F20.10)') JLEV,CHEM_TSTEP(JLEV)  
ENDDO
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
WRITE(UNIT=NULOUT,FMT='(''   AOA INITIAL DATE (DECIMAL YEAR) = '',F20.15)') CHEM_RAOA0
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')

ELSE  ! CONDITION UPON LCHEM_ARPCLIM

!-------------------------------------------------------------------------
!*       4. Print final values (no chemistry)
!-------------------------------------------------------------------------

WRITE(UNIT=NULOUT,FMT='('' MODULE YOMCHEM '')')
WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')
WRITE(UNIT=NULOUT,FMT='('' NO CHEMISTRY'' )')
WRITE(UNIT=NULOUT,FMT='('' NCHEM           = '',I3)') NCHEM
WRITE(UNIT=NULOUT,FMT='('' JPOSCHEM        = '',I3)') JPOSCHEM
WRITE(UNIT=NULOUT,FMT='('' LCHEM_ARPCLIM    = '',L2)') LCHEM_ARPCLIM
WRITE(UNIT=NULOUT,FMT='('' CHEM_LONLYSTRAT = '',L2)') CHEM_LONLYSTRAT
WRITE(UNIT=NULOUT,FMT='('' CHEM_LSOLIDP    = '',L2)') CHEM_LSOLIDP
WRITE(UNIT=NULOUT,FMT='('' CHEM_HPSC_LAT   = '',F5.2)') CHEM_HPSC_LAT
WRITE(UNIT=NULOUT,FMT='('' CHEM_LCHQ       = '',L2)') CHEM_LCHQ
WRITE(UNIT=NULOUT,FMT='('' CHEM_LNEBJ      = '',L2)') CHEM_LNEBJ
WRITE(UNIT=NULOUT,FMT='('' CHEM_LH2SO4UNIT = '',L2)') CHEM_LH2SO4UNIT
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_N2O      = '',L2)') LRC_LW_N2O
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_O3       = '',L2)') LRC_LW_O3
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_CH4      = '',L2)') LRC_LW_CH4
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_CFC11    = '',L2)') LRC_LW_CFC11
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_CFC12    = '',L2)') LRC_LW_CFC12
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_CO2      = '',L2)') LRC_LW_CO2
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_H2O      = '',L2)') LRC_LW_H2O
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_HCFC22   = '',L2)') LRC_LW_HCFC22
WRITE(UNIT=NULOUT,FMT='('' LRC_LW_CCl4     = '',L2)') LRC_LW_CCl4
WRITE(UNIT=NULOUT,FMT='('' LRC_SW_O3       = '',L2)') LRC_SW_O3
WRITE(UNIT=NULOUT,FMT='('' LRC_SW_CO2      = '',L2)') LRC_SW_CO2
WRITE(UNIT=NULOUT,FMT='('' LRC_SW_H2O      = '',L2)') LRC_SW_H2O
WRITE(UNIT=NULOUT,FMT='('' CHEM_LONLYCO2   = '',L2)') CHEM_LONLYCO2
WRITE(UNIT=NULOUT,FMT='('' CHEM_LSAMECO2   = '',L2)') CHEM_LSAMECO2
WRITE(UNIT=NULOUT,FMT='('' CHEM_LCOUPLINGCO2= '',L2)') CHEM_LCOUPLINGCO2

WRITE(UNIT=NULOUT,FMT='(''-------------------------------------------'')')

ENDIF  ! CONDITION UPON LCHEM_ARPCLIM

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ARPCLIM_CHEM_INI',1,ZHOOK_HANDLE)

END SUBROUTINE ARPCLIM_CHEM_INI
