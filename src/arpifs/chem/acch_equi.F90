!OPTIONS XOPT(NOEVAL)
SUBROUTINE ACCH_EQUI(KIDIA,KFDIA,KLON,KNCHEM,PHNM,PK,LDAY,GHOXFAM,PART_HNO3,PART_H2O,PART_HCl,PART_HBr,PQM)

!     Sujet.
!     ------
!     - CALCUL DE L'EQUILIBRE PHOTOCHIMIQUE POUR LES ESPECES A
!       COURTE DUREE DE VIE, BASE SUR LE CODE MOCAGE
!     - PHOTOCHEMICAL EQUILIBRIUM FOR SHORT-LIVED SPECIES,
!       BASED UPON MOCAGE SOURCE CODE

!**   Interface.
!     ----------
!        *CALL* *ACCH_EQUI*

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
!        16-03, M. Michou optimization
!        18-09, M. Michou, routine adapted from ARPEGE-Climat 6.3 to ARPIFS cy 46
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE ARPCLIM_CHEM_MODULE,  ONLY : JPCHEM_NK, CHEM_LSOLIDP, CHEM_LONLYSTRAT,       &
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
& ,JPLINO3     ,JPTRFROID   ,JPLIN_AOA                               &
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
INTEGER(KIND=JPIM), INTENT(IN) :: KIDIA              ! START OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN) :: KFDIA              ! END OF HORIZONTAL LOOP
INTEGER(KIND=JPIM), INTENT(IN) :: KLON               ! HORIZONTAL DIMENSION
INTEGER(KIND=JPIM), INTENT(IN) :: KNCHEM                   ! NUMBER OF CHEMICAL SPECIES 
REAL(KIND=JPRB), INTENT(IN)    :: PHNM(KLON)         ! NUMBER OF AIR MOLECULES (MOLEC./CM**2)
REAL(KIND=JPRB), INTENT(IN)    :: PK(KLON,JPCHEM_NK) ! CHEMICAL REACTION RATES (SEE JPL-PUBLICATIONS FOR UNITS)
LOGICAL, INTENT(IN)            :: LDAY(KLON)         ! .TRUE. IF DAY; NIGHT IF NOT
LOGICAL, INTENT(IN)            :: GHOXFAM            ! .TRUE. IF HOx ARE TREATED AS A FAMILY; OTHERWISE, EXPLICIT CALCULATIONS
REAL(KIND=JPRB), INTENT(IN)    :: PART_HNO3(KLON)    ! FRACTION OF GASEOUS HNO3 (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_H2O(KLON)     ! FRACTION OF GASEOUS H2O (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_HCl(KLON)     ! FRACTION OF GASEOUS HCl (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(IN)    :: PART_HBr(KLON)     ! FRACTION OF GASEOUS HBr (BETWEEN 0 AND 1)
REAL(KIND=JPRB), INTENT(INOUT) :: PQM(KLON,KNCHEM)    ! 3D-FIELDS OF CHEMICAL SPECIES (VOLUMIC MIXING RATIOS)

! -- LOCAL VARIABLES
INTEGER(KIND=JPIM) :: JX
! ZRXxY : RATIO BETWEEN SPECY Y AND FAMILY Xx THAT SPECY Y BELONGS TO
! ZAXxY : COEFFICIENT BETWEEN 0 AND 1 TO MODERATE SYSTEM RESOLUTION
REAL(KIND=JPRB) :: ZROxO3P,ZROxO1D,ZROx
REAL(KIND=JPRB) :: ZAOxO3P,ZAOxO1D,ZAOxO3
REAL(KIND=JPRB) :: ZRNOxN,ZRNOxNO,ZRNOxNO3,ZRNOx
REAL(KIND=JPRB) :: ZANOxN,ZANOxNO,ZANOxNO2,ZANOxNO3
REAL(KIND=JPRB) :: ZRClOxCl,ZRClOxClONO2,ZRCLOxHOCl,ZRClOxCl2O2,ZRClOxBrCl,ZRClOx
REAL(KIND=JPRB) :: ZAClOxCl,ZAClOxClO
REAL(KIND=JPRB) :: ZRBrOxBr,ZRBrOxBrONO2,ZRBrOxHOBr,ZRBrOxBrCl,ZRBrOx
REAL(KIND=JPRB) :: ZABrOxBr,ZABrOxBrO
REAL(KIND=JPRB) :: ZRHOxH,ZRHOxHO2
REAL(KIND=JPRB) :: ZAHOxH,ZAHOxOH,ZAHOxHO2

REAL(KIND=JPRB) :: ZPRHO2,ZPEHO2
REAL(KIND=JPRB) :: ZPHOx,ZL1HOx,ZL2HOx

REAL(KIND=JPRB) :: ZARGUM

REAL(KIND=JPRB) :: ZG_HNO3(KLON)
REAL(KIND=JPRB) :: ZG_H2O(KLON)
REAL(KIND=JPRB) :: ZG_HCl(KLON)
REAL(KIND=JPRB) :: ZG_HBr(KLON)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! CHECK RELIABILITY OF INPUT ARGUMENTS.
IF (LHOOK) CALL DR_HOOK('ACCH_EQUI',0,ZHOOK_HANDLE)

ZG_HNO3(KIDIA:KFDIA) = PART_HNO3(KIDIA:KFDIA)*PQM(KIDIA:KFDIA,JPHNO3)
ZG_H2O(KIDIA:KFDIA)  = PART_H2O(KIDIA:KFDIA)*PQM(KIDIA:KFDIA,JPH2O)
ZG_HCl(KIDIA:KFDIA)  = PART_HCl(KIDIA:KFDIA)*PQM(KIDIA:KFDIA,JPHCl)
ZG_HBr(KIDIA:KFDIA)  = PART_HBr(KIDIA:KFDIA)*PQM(KIDIA:KFDIA,JPHBr)


!  1. DAY-TIME CHEMISTRY (CHEMICAL STEADY STATE)

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN

    ZROxO3P    = PQM(JX,JPO3P) / PQM(JX,JPO3)
    ZROxO1D    = PQM(JX,JPO1D) / PQM(JX,JPO3)

!================================================================
!  FOR FAMILY Ox = O3P + O1D + O3
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT :
!
!  k002 :  O3  -->  O1D + O2
!  k003 :  O3  -->  O3P + O2
!  k048 :  O3P + O2  -->  O3
!  k050 :  O1D + N2  -->  O3P + N2
!  k051 :  O1D + O2  -->  O3P + O2
!  k108 : ISOTOT + O3 --> 0.9*HCHO + 0.39253*MACR + 0.36*CO +
!                0.36404*ALKENEbis + 0.17*ACO3 + 0.03*MO2 + 0.15*ORA1 + 0.28*OH
!                0.3*HO2 + 0.001*H2O2 + 0.05*H2 + 0.13*XO2 + 0.09*O3P
!  k246 :  O1D + O3  --> O3P + O3P + O2
!================================================================

!  O3P / O3
    ZROxO3P = ( + ZROxO1D*( + PK(JX,JPK_O1D_N2a)*0.78*PHNM(JX) +                         &
 &    PK(JX,JPK_O1D_O2)*0.21*PHNM(JX) ) + PK(JX,JPK_JO3b) +                              &
 &    0.09*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +                                       &
 &    2.0*PK(JX,JPK_O1D_O3b)*PQM(JX,JPO1D) ) / ( + PK(JX,JPK_O3P_O2)*0.21*PHNM(JX) )

    ZROxO3P = MAX( 0.d0 , ZROxO3P )

!  O1D / O3
    ZROxO1D = ( + PK(JX,JPK_JO3a) ) / ( + PK(JX,JPK_O1D_N2a)*0.78*PHNM(JX) +             &
 &                PK(JX,JPK_O1D_O2)*0.21*PHNM(JX) + PK(JX,JPK_O1D_O3b)*PQM(JX,JPO3) )

    ZROxO1D = MAX( 0.d0 , ZROxO1D )

!  TOTAL SUM OF RATIOS WITHIN FAMILY :

    ZROx = 1. + ZROxO3P + ZROxO1D

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS :

    ZAOxO3 = 0.0d0

    PQM(JX,JPO3) = ZAOxO3*PQM(JX,JPO3) + (1.-ZAOxO3)*PQM(JX,JPOx)/ZROx

    ZAOxO3P = 0.0d0

    PQM(JX,JPO3P) = ZAOxO3P*PQM(JX,JPO3P) + (1.-ZAOxO3P)*PQM(JX,JPO3)*ZROxO3P

    ZAOxO1D = 0.0d0

    PQM(JX,JPO1D) = ZAOxO1D*PQM(JX,JPO1D) + (1.-ZAOxO1D)*PQM(JX,JPO3)*ZROxO1D

    ZRNOxN     = PQM(JX,JPN) / PQM(JX,JPNO2)
    ZRNOxNO    = PQM(JX,JPNO) / PQM(JX,JPNO2)
    ZRNOxNO3   = PQM(JX,JPNO3) / PQM(JX,JPNO2)

!================================================================
!  FOR FAMILY NOx = N + NO + NO2 + NO3
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT :

!  k001 :  NO2  -->  O3P + NO
!  k008 :  NO3  -->  NO + O2
!  k009 :  NO3  -->  NO2 + O3P
!  k047 :  NO  -->  N + O3P
!  k059 :  O3P + NO  -->  NO2
!  k060 :  O3P + NO2  -->  NO + O2
!  k061 :  O3P + NO2  -->  NO3
!  k064 :  OH + NO3  -->  NO2 + HO2
!  k065 :  HO2 + NO  -->  NO2 + OH
!  k069 :  HO2 + NO3  --> NO2 + OH
!  k073 :  O3 + NO  -->  NO2 + O2
!  k074 :  O3 + NO2  -->  NO3 + O2
!  k075 :  NO + NO + O2  -->  NO2 + NO2
!  k076 :  NO3 + NO  -->  NO2 + NO2
!  k077 :  NO3 + NO2  -->  NO + NO2 + O2
!  k078 :  NO3 + NO2  -->  N2O5  (destruction for NO3)
!  k080 :  NO3 + NO3  -->  NO2 + NO2 + O2
!  k102 : MACR + NO3 --> 0.90869*HNO3 + 0.42992*ACO3 +
!                0.10099*MACR + 0.05049*ALD + 0.00606*KET + 0.10099*NO2 +
!                0.10099*XO2 + 0.57975*HO2 + 1.28646*CO
!  k104 : ALKENEbis + NO3  -->  0.96421*OLNN (destruction for NO3)
!  k105 : ISOTOT + NO3  -->  OLNN (destruction for NO3)
!  k106 :  PAN + NO3 --> 0.6*ONIT + 0.6*NO3 + 0.4*PAN + 0.4*HCHO + 0.4*NO2 + XO2
!  k119 :  MO2 + NO  -->  CH3O + NO2
!  k120 : HC8P + NO --> 0.33628*ALD + 0.03065*HCHO +
!                0.54089*KET + 0.03609*MACR + 0.74716*HO2 + 0.09255*MO2 +
!                0.07839*HC8P + 0.12222*XO2 + 0.08116*ONIT + 0.91884*NO2
!  k121 : OLIP + NO --> 1.40361*HCHO + 0.41431*ALD + 0.04833*KET + HO2 + NO2
!  k122 : ISOP + NO --> 0.4489*MACR + 0.606*HCHO +
!                0.3682*ALKENEbis + 0.847*HO2 + 0.847*NO2 + 0.153*ONIT
!  k123 : TOLP + NO --> 0.95122*NO2 + 0.95122*HO2 + 2.08075*MACR + 0.04878*ONIT
!  k124 : ACO3 + NO --> 0.77298*MO2 + 0.10527*ACO3 +
!                0.06891*HCHO + 0.07273*ALD + 0.0855*MACR + 0.12175*HO2 +
!                0.02530*XO2 + NO2
!  k125 : OLNN + NO --> 0.16657*ONIT + 1.83342*NO2 +
!                0.16657*HO2 + 0.23919*HCHO + 1.03345*ALD + 0.38671*KET
!  k148 :  MO2 + NO3  -->  HCHO + HO2 + NO2
!  k149 : HC8P + NO3 --> 0.32478*ALD + 0.80993*HO2 +
!                0.03209*HCHO + 0.6412*KET + 0.03717*MACR + 0.09954*MO2 +
!                0.09067*HC8P + 0.16478*XO2 + NO2
!  k150 : OLIP + NO3 --> 1.45792*HCHO + 0.37131*ALD + 0.01531*KET + HO2 + NO2
!  k151 : ISOP + NO3 --> 0.60390*MACR + 0.41604*ALKENEbis +
!                0.686*HCHO + HO2 + NO2
!  k152 : TOLP + NO3 --> 2.83695*MACR + HO2 + NO2
!  k153 : ACO3 + NO3 --> 0.89016*MO2 + 0.04229*ACO3 +
!                0.04229*HCHO + 0.04744*MACR + 0.04036*ALD + 0.06756*HO2 +
!                0.01404*XO2 + NO2
!  k154 : OLNN + NO3 --> 0.28775*ONIT + 1.71225*NO2 +
!                0.28775*HO2 + 0.19943*HCHO + 0.88319*ALD + 0.33405*KET
!  k159 :  XO2 + NO  -->  NO2
!  k160 :  XO2 + NO3  -->  NO2
!  k172 :  N + NO  -->  N2 + O3P  (destruction for N)
!  k173 :  N + O2  -->  NO + O3P
!  k188 :  ClO + NO  -->  NO2 + Cl
!  k217 :  BrO + NO  -->  NO2 + Br
!================================================================

!  N / NO2
    ZRNOxN = ( + PK(JX,JPK_JNO)*ZRNOxNO ) / ( + PK(JX,JPK_N_NO)*PQM(JX,JPNO) +           &
 &               PK(JX,JPK_N_O2)*0.21*PHNM(JX) )

    ZRNOxN = MAX( 0.d0 , ZRNOxN )

!  NO / NO2
    ZRNOxNO = ( + ZRNOxNO3*( + PK(JX,JPK_JNO3a) + PK(JX,JPK_NO3_NO2a)*PQM(JX,JPNO2) ) +  &
 &    PK(JX,JPK_JNO2) + PK(JX,JPK_O3P_NO2a)*PQM(JX,JPO3P) +                              &
 &    PK(JX,JPK_N_O2)*ZRNOxN*0.21*PHNM(JX) ) / ( + PK(JX,JPK_JNO) +                      &
 &    PK(JX,JPK_O3P_NO)*PQM(JX,JPO3P) + PK(JX,JPK_HO2_NO)*PQM(JX,JPHO2) +                &
 &    PK(JX,JPK_O3_NO)*PQM(JX,JPO3) + 2.0*PK(JX,JPK_NO_NO)*0.21*PHNM(JX)*PQM(JX,JPNO) +  &
 &    PK(JX,JPK_NO3_NO)*PQM(JX,JPNO3) + PK(JX,JPK_MO2_NO)*PQM(JX,JPMO2) +                &
 &    0.91884*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +    &
 &    0.847*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) +                                          &
 &    0.95122*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) + PK(JX,JPK_ACO3_NO)*PQM(JX,JPACO3) +    &
 &    PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_NO)*PQM(JX,JPXO2) +              &
 &    PK(JX,JPK_ClO_NO)*PQM(JX,JPClO) + PK(JX,JPK_BrO_NO)*PQM(JX,JPBrO) )

    ZRNOxNO = MAX( 0.d0 , ZRNOxNO )

!  NO3 / NO2
    ZRNOxNO3 = ( + PK(JX,JPK_O3P_NO2b)*PQM(JX,JPO3P) + PK(JX,JPK_O3_NO2)*PQM(JX,JPO3) ) / &
 &   ( + PQM(JX,JPNO2)*( + PK(JX,JPK_NO3_NO2a) + PK(JX,JPK_NO3_NO2b) ) +                 &
 &    PK(JX,JPK_JNO3a) + PK(JX,JPK_JNO3b) + PK(JX,JPK_OH_NO3)*PQM(JX,JPOH) +             &
 &    PK(JX,JPK_HO2_NO3b)*PQM(JX,JPHO2) + PK(JX,JPK_NO3_NO)*PQM(JX,JPNO) +               &
 &    2.0*PK(JX,JPK_NO3_NO3)*PQM(JX,JPNO3) +                                             &
 &    PK(JX,JPK_ALKENEbis_NO3)*PQM(JX,JPALKENEbis) +                                     &
 &    PK(JX,JPK_ISOTOT_NO3)*PQM(JX,JPISOTOT) +                                           &
 &    0.10099*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) + 0.4*PK(JX,JPK_PAN_NO3)*PQM(JX,JPPAN) + &
 &    PK(JX,JPK_MO2_NO3)*PQM(JX,JPMO2) + PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +            &
 &    PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) +          &
 &    PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) + PK(JX,JPK_ACO3_NO3)*PQM(JX,JPACO3) +          &
 &    PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_NO3)*PQM(JX,JPXO2) )

    ZRNOxNO3 = MAX( 0.d0 , ZRNOxNO3 )

!  TOTAL SUM OF RATIOS WITHIN FAMILY :

    ZRNOx = 1. + ZRNOxN + ZRNOxNO + ZRNOxNO3

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS :

    ZANOxNO2 = 0.0d0

    PQM(JX,JPNO2) = ZANOxNO2*PQM(JX,JPNO2) + (1.-ZANOxNO2)*PQM(JX,JPNOx)/ZRNOx

    ZANOxN = 0.0d0

    PQM(JX,JPN) = ZANOxN*PQM(JX,JPN) + (1.-ZANOxN)*PQM(JX,JPNO2)*ZRNOxN

    ZANOxNO = 0.0d0

    PQM(JX,JPNO) = ZANOxNO*PQM(JX,JPNO) + (1.-ZANOxNO)*PQM(JX,JPNO2)*ZRNOxNO

    ZANOxNO3 = 0.0d0

    PQM(JX,JPNO3) = ZANOxNO3*PQM(JX,JPNO3) + (1.-ZANOxNO3)*PQM(JX,JPNO2)*ZRNOxNO3

    ZRClOxCl   = PQM(JX,JPCl) / PQM(JX,JPClO)

    ENDIF
ENDDO

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN
!================================================================
!  FOR FAMILY ClOx = ClO + Cl
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT :

!  k025 :  HOCl  -->  Cl + OH
!  k026 :  ClONO2  -->  Cl + NO3
!  k027 :  ClONO2  -->  ClO + NO2
!  k028 :  Cl2O2  -->  Cl + Cl + O2
!  k036 :  BrCl  -->  Br + Cl
!  k184 :  MO2 + ClO  -->  CH3O + Cl + O2
!  k186 :  Cl + O3  -->  ClO + O2
!  k187 :  ClO + O3P  -->  Cl + O2
!  k188 :  ClO + NO  -->  NO2 + Cl
!  k189 :  Cl + CH4  -->  HCl + CH3  (destruction for Cl)
!  k191 :  Cl + HO2  -->  HCl + O2  (destruction for Cl)
!  k192 :  Cl + HO2  -->  OH + ClO  (destruction for Cl)
!  k193 :  ClO + OH  -->  Cl + HO2
!  k196 :  ClO + NO2  -->  ClONO2
!  k198 :  ClO + HO2  -->  HOCl + O2
!  k199 :  OH + HOCl  -->  H2O + ClO
!  k200 :  O3P + HOCl  -->  OH + ClO
!  k202 :  Cl + HOCl  -->  OH + Cl2  (destruction for Cl)
!  k203 :  ClO + ClO  -->  Cl2O2
!  k204 :  Cl2O2  -->  ClO + ClO
!  k206 :  ClO + ClO  -->  OClO + Cl
!  k219 :  BrO + ClO  -->  Br + Cl + O2
!  k220 :  BrO + ClO  -->  BrCl + O2
!  k234 :  ClONO2 + H2O  -->  HOCl + HNO3  (production for HOCl)
!  k235 :  ClONO2 + HCl  -->  Cl2 + HNO3  (destruction for ClONO2)
!  k238 :  HOCl + HCl  -->  Cl2 + H2O  (destruction for HOCl)
!================================================================

!  ClONO2 / ClO
    ZRClOxClONO2 = ( + PK(JX,JPK_ClO_NO2)*PQM(JX,JPNO2) ) / ( + PK(JX,JPK_JClONO2a) +    &
 &    PK(JX,JPK_JClONO2b) + PK(JX,JPK_ClONO2_H2O)*PQM(JX,JPH2O) +                        &
 &    PK(JX,JPK_ClONO2_HCl)*PQM(JX,JPHCl) )

!  HOCl / ClO
    ZRClOxHOCl = ( + PK(JX,JPK_ClO_HO2)*PQM(JX,JPHO2) +                                  &
 &    PK(JX,JPK_ClONO2_H2O)*ZRClOxClONO2*PQM(JX,JPH2O) ) / ( + PK(JX,JPK_JHOCl) +        &
 &    PK(JX,JPK_OH_HOCl)*PQM(JX,JPOH) + PK(JX,JPK_O3P_HOCl)*PQM(JX,JPO3P) +              &
 &    PK(JX,JPK_HOCl_HCl)*PQM(JX,JPHCl) )

!  Cl2O2 / ClO
    ZRClOxCl2O2 = ( + PK(JX,JPK_ClO_ClOa)*PQM(JX,JPClO) ) / ( + PK(JX,JPK_JCl2O2) +      &
 &    PK(JX,JPK_Cl2O2) )

!  BrCl / ClO
    ZRClOxBrCl = ( + PK(JX,JPK_BrO_ClOc)*PQM(JX,JPBrO) ) / ( + PK(JX,JPK_JBrCl) )

!  Cl / ClO
    ZRClOxCl = ( + PK(JX,JPK_JHOCl)*ZRClOxHOCl + PK(JX,JPK_JClONO2a)*ZRClOxClONO2 +      &
 &    2.0*PK(JX,JPK_JCl2O2)*ZRClOxCl2O2 + PK(JX,JPK_JBrCl)*ZRClOxBrCl +                  &
 &    PK(JX,JPK_MO2_ClO)*PQM(JX,JPMO2) + PK(JX,JPK_ClO_O3P)*PQM(JX,JPO3P) +              &
 &    PK(JX,JPK_ClO_NO)*PQM(JX,JPNO) + PK(JX,JPK_ClO_OHa)*PQM(JX,JPOH) +                 &
 &    PK(JX,JPK_ClO_ClOc)*PQM(JX,JPClO) + PK(JX,JPK_BrO_ClOb)*PQM(JX,JPBrO) ) /          &
 &    ( + PQM(JX,JPHO2)*( + PK(JX,JPK_Cl_HO2a) + PK(JX,JPK_Cl_HO2b) ) +                  &
 &    PK(JX,JPK_Cl_O3)*PQM(JX,JPO3) + PK(JX,JPK_Cl_CH4)*PQM(JX,JPCH4) +                  &
 &    PK(JX,JPK_Cl_HOCl)*PQM(JX,JPHOCl) )

    ZRClOxCl = MAX( 0.d0 , ZRClOxCl )

!  TOTAL SUM OF RATIOS WITHIN FAMILY :

    ZRClOx = 1. + ZRClOxCl

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS :

    ZAClOxClO = 0.5

    PQM(JX,JPClO) = ZAClOxClO*PQM(JX,JPClO) + (1.-ZAClOxClO)*PQM(JX,JPClOx)/ZRClOx

    ZAClOxCl = 0.0d0

    PQM(JX,JPCl) = ZAClOxCl*PQM(JX,JPCl) + (1.-ZAClOxCl)*PQM(JX,JPClO)*ZRClOxCl

    ZRBrOxBr   = PQM(JX,JPBr) / PQM(JX,JPBrO)

    ENDIF
ENDDO

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN
!================================================================
!  FOR FAMILY BrOx = BrO + Br
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT :

!  k032 :  BrO  -->  Br + O3P
!  k033 :  BrONO2  -->  Br + NO3
!  k034 :  HOBr  -->  Br + OH
!  k036 :  BrCl  -->  Br + Cl
!  k185 :  HCHO + Br  -->  HO2 + CO + HBr  (destruction for Br)
!  k215 :  Br + O3  -->  BrO + O2
!  k216 :  BrO + O3P  -->  Br + O2
!  k217 :  BrO + NO  -->  NO2 + Br
!  k218 :  BrO + ClO  -->  OClO + Br
!  k219 :  BrO + ClO  -->  Br + Cl + O2
!  k220 :  BrO + ClO  -->  BrCl + O2
!  k221 :  BrO + BrO  -->  Br + Br + O2
!  k222 :  Br + HO2  -->  HBr + O2  (destruction for Br)
!  k224 :  BrO + OH  -->  Br + HO2
!  k226 :  BrO + NO2  -->  BrONO2
!  k227 :  BrO + HO2  -->  HOBr + O2
!  k228 :  HOBr + O3P  -->  OH + BrO
!================================================================

!  BrONO2 / BrO
    ZRBrOxBrONO2 = ( + PK(JX,JPK_BrO_NO2)*PQM(JX,JPNO2) ) / ( + PK(JX,JPK_JBrONO2) )

!  HOBr / BrO
    ZRBrOxHOBr = ( + PK(JX,JPK_BrO_HO2)*PQM(JX,JPHO2) ) / ( + PK(JX,JPK_JHOBr) +         &
 &    PK(JX,JPK_HOBr_O3P)*PQM(JX,JPO3P) )

!  BrCl / BrO
    ZRBrOxBrCl = ( + PK(JX,JPK_BrO_ClOc)*PQM(JX,JPClO) ) / ( + PK(JX,JPK_JBrCl) )

!  Br / BrO
    ZRBrOxBr = ( + PQM(JX,JPClO)*( + PK(JX,JPK_BrO_ClOa) + PK(JX,JPK_BrO_ClOb) ) +       &
 &    PK(JX,JPK_JBrO) + PK(JX,JPK_JBrONO2)*ZRBrOxBrONO2 + PK(JX,JPK_JHOBr)*ZRBrOxHOBr +  &
 &    PK(JX,JPK_JBrCl)*ZRBrOxBrCl + PK(JX,JPK_BrO_O3P)*PQM(JX,JPO3P) +                   &
 &    PK(JX,JPK_BrO_NO)*PQM(JX,JPNO) + 2.0*PK(JX,JPK_BrO_BrO)*PQM(JX,JPBrO) +            &
 &    PK(JX,JPK_BrO_OH)*PQM(JX,JPOH) ) / ( + PK(JX,JPK_HCHO_Br)*PQM(JX,JPHCHO) +         &
 &    PK(JX,JPK_Br_O3)*PQM(JX,JPO3) + PK(JX,JPK_Br_HO2)*PQM(JX,JPHO2) )

    ZRBrOxBr = MAX( 0.d0 , ZRBrOxBr )

!  TOTAL SUM OF RATIOS WITHIN FAMILY :

    ZRBrOx = 1. + ZRBrOxBr

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS :

    ZABrOxBrO = 0.5

    PQM(JX,JPBrO) = ZABrOxBrO*PQM(JX,JPBrO) + (1.-ZABrOxBrO)*PQM(JX,JPBrOx)/ZRBrOx

    ZABrOxBr = 0.0d0

    PQM(JX,JPBr) = ZABrOxBr*PQM(JX,JPBr) + (1.-ZABrOxBr)*PQM(JX,JPBrO)*ZRBrOxBr

  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO ! END OF LOOP ALONG HORIZONTAL DIRECTION

IF (GHOXFAM) THEN    

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN

    IF (PQM(JX,JPOH) < 1.0d-10) then
      ZRHOxH   = 0.0d0
      ZRHOxHO2 = 0.0d0
    ELSE
      ZRHOxH   = PQM(JX,JPH) / PQM(JX,JPOH)
      ZRHOxHO2 = PQM(JX,JPHO2) / PQM(JX,JPOH)
    ENDIF

!================================================================
!  FOR FAMILY HOx = H + OH + HO2
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT :
!
!  k053 :  O3 + OH  -->  HO2 + O2
!  k054 :  O3 + HO2  -->  OH + O2 + O2
!  k056 :  H2O2 + OH  -->  HO2 + H2O
!  k064 :  OH + NO3  -->  NO2 + HO2
!  k065 :  HO2 + NO  -->  NO2 + OH
!  k069 :  HO2 + NO3  --> NO2 + OH
!  k081 :  OH + H2  -->  H2O + H
!  k082 :  OH + SO2  -->  SULF + HO2
!  k083 :  CO + OH  -->  H + CO2
!  k090 :  AROMATIC + OH --> 0.93480*ADDT + 0.10260*XO2 +
!                0.10260*HO2 + 0.00285*PHO
!  k091 :  HCHO + OH  -->  HO2 + CO + H2O
!  k094 :  MACR + OH --> 0.53660*ACO3 + 0.14812*MACR +
!                1.03417*CO + 0.47963*HO2 + 0.05649*ALD + 0.0077*KET +
!                0.09179*XO2 + 0.76844*H2O
!  k098 :  PAN + OH  -->  0.53828*HCHO + 0.27962*MACR +
!                0.69128*NO3 + 0.30781*PAN + 0.30781*HO2 + 0.23046*H2O + XO2
!  k161 :  H + O2  -->  HO2
!  k162 :  O3 + H  -->  OH + O2
!  k164 :  O3P + OH  -->  O2 + H
!  k165 :  O3P + HO2  -->  OH + O2
!  k166 :  H + HO2  -->  OH + OH
!  k192 :  Cl + HO2  -->  OH + ClO
!  k193 :  ClO + OH  -->  Cl + HO2
!  k224 :  BrO + OH  -->  Br + HO2
!  k243 :  CO + OH  -->  HO2 + CO2
!================================================================
!
!  H / OH
!
      ZRHOxH = ( + PK(JX,JPK_OH_H2)*5.d-7*PHNM(JX) + PK(JX,JPK_CO_OHa)*PQM(JX,JPCO) +                &
 &      PK(JX,JPK_O3P_OH)*PQM(JX,JPO3P) ) / ( + PK(JX,JPK_H_O2)*0.21*PHNM(JX) +                      &
 &      PK(JX,JPK_O3_H)*PQM(JX,JPO3) + PK(JX,JPK_H_HO2a)*PQM(JX,JPHO2) )
!
      ZAHOxH = 0.0
!
      PQM(JX,JPH) = ZAHOxH*PQM(JX,JPH) + (1.-ZAHOxH)*PQM(JX,JPOH)*ZRHOxH
!
!  HO2 / OH
!
      ZRHOxHO2 = ( + PK(JX,JPK_O3_OH)*PQM(JX,JPO3) + PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) +                           &
 &      PK(JX,JPK_OH_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_OH_SO2)*PQM(JX,JPSO2) +                                        &
 &      0.10260*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) +                                                        &
 &      PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) + 0.47963*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) +                            &
 &      0.30781*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) + PK(JX,JPK_H_O2)*ZRHOxH*0.21*PHNM(JX) +                           &
 &      PK(JX,JPK_ClO_OHa)*PQM(JX,JPClO) + PK(JX,JPK_BrO_OH)*PQM(JX,JPBrO) + PK(JX,JPK_CO_OHb)*PQM(JX,JPCO) ) /    &
 &      ( + PK(JX,JPK_O3_HO2)*PQM(JX,JPO3) + PK(JX,JPK_HO2_NO)*PQM(JX,JPNO) + PK(JX,JPK_HO2_NO3b)*PQM(JX,JPNO3) +  &
 &      PK(JX,JPK_O3P_HO2)*PQM(JX,JPO3P) + PK(JX,JPK_H_HO2a)*PQM(JX,JPH) + PK(JX,JPK_Cl_HO2b)*PQM(JX,JPCl) )
!
      ZAHOxHO2 = 0.5
!
      PQM(JX,JPHO2) = ZAHOxHO2*PQM(JX,JPHO2) + (1.-ZAHOxHO2)*PQM(JX,JPOH)*ZRHOxHO2
!
!  QUADRATIC LOSS FOR FAMILY HOx = H + OH + HO2
!
!  loss(HOx)**2 = + 2.0*k167*[H]*[HO2] + 2.0*k168*[H]*[HO2] +
!                2.0*k055*[OH]*[HO2] + 2.0*k170*[OH]*[OH] + 2.0*k171*[OH]*[OH] +
!                2.0*k057*[HO2]*[HO2] + 2.0*k058*[HO2]*[HO2]*[H2O]
!
      ZL2HOx = + 2.0*( + PK(JX,JPK_H_HO2b)*ZRHOxH*ZRHOxHO2 +                                                       &
 &      PK(JX,JPK_H_HO2c)*ZRHOxH*ZRHOxHO2 + PK(JX,JPK_OH_HO2)*ZRHOxHO2 + PK(JX,JPK_OH_OHa) + PK(JX,JPK_OH_OHb) +   &
 &      PK(JX,JPK_HO2_HO2a)*ZRHOxHO2*ZRHOxHO2 + PK(JX,JPK_HO2_HO2b)*ZRHOxHO2*ZRHOxHO2*ZG_H2O(JX) )
!
!  LINEAR LOSS FOR FAMILY HOx = H + OH + HO2
!
!  loss(HOx) = + k062*[OH]*[NO] + k063*[OH]*[NO2] +
!                k070*[OH]*[HONO] + k071*[OH]*[HNO3] + k072*[OH]*[HNO4] +
!                k085*[CH4]*[OH] + k086*[ETH]*[OH] + k088*[ALKENEbis]*[OH] +
!                k089*[ISOTOT]*[OH] + k092*[ALD]*[OH] + k093*[KET]*[OH] +
!                k095*[OP1]*[OH] + k099*[ONIT]*[OH] + k194*[ClO]*[OH] +
!                k195*[OH]*[HCl] + k199*[OH]*[HOCl] + k211*[OH]*[CH3CCl3] +
!                k212*[OH]*[CH3Cl] + k214*[OH]*[HCFC22] + k225*[OH]*[HBr] +
!                k230*[OH]*[CH3Br] + k066*[HO2]*[NO2] + k068*[HO2]*[NO3] +
!                0.897400*k090*[AROMATIC]*[OH] + 0.520370*k094*[MACR]*[OH] +
!                0.692190*k098*[PAN]*[OH] + k112*[PHO]*[HO2] + k126*[MO2]*[HO2]
!                k127*[HC8P]*[HO2] + k128*[OLIP]*[HO2] + k129*[ISOP]*[HO2] +
!                k130*[TOLP]*[HO2] + k131*[ACO3]*[HO2] + k132*[OLNN]*[HO2] +
!                k155*[XO2]*[HO2] + k191*[Cl]*[HO2] + k198*[ClO]*[HO2] +
!                k222*[Br]*[HO2] + k227*[BrO]*[HO2]
!
      ZL1HOx = + ZRHOxHO2*( + PK(JX,JPK_HO2_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_HO2_NO3a)*PQM(JX,JPNO3) +                    &
 &      PK(JX,JPK_PHO_HO2)*PQM(JX,JPPHO) + PK(JX,JPK_MO2_HO2)*PQM(JX,JPMO2) + PK(JX,JPK_HC8P_HO2)*PQM(JX,JPHC8P) +      &
 &      PK(JX,JPK_OLIP_HO2)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_HO2)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_HO2)*PQM(JX,JPTOLP) +  &
 &      PK(JX,JPK_ACO3_HO2)*PQM(JX,JPACO3) + PK(JX,JPK_OLNN_HO2)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_HO2)*PQM(JX,JPXO2) +    &
 &      PK(JX,JPK_Cl_HO2a)*PQM(JX,JPCl) + PK(JX,JPK_ClO_HO2)*PQM(JX,JPClO) + PK(JX,JPK_Br_HO2)*PQM(JX,JPBr) +           &
 &      PK(JX,JPK_BrO_HO2)*PQM(JX,JPBrO) ) + PQM(JX,JPOH)*( + 0.897400*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) +      &
 &      0.520370*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + 0.692190*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) ) +                       &
 &      PK(JX,JPK_OH_NO)*PQM(JX,JPNO) + PK(JX,JPK_OH_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_OH_HONO)*PQM(JX,JPHONO) +           &
 &      PK(JX,JPK_OH_HNO3)*ZG_HNO3(JX) + PK(JX,JPK_OH_HNO4)*PQM(JX,JPHNO4) + PK(JX,JPK_CH4_OH)*PQM(JX,JPCH4) +          &
 &      PK(JX,JPK_ETH_OH)*PQM(JX,JPETH) + PK(JX,JPK_ALKENEbis_OHb)*PQM(JX,JPALKENEbis) +                                &
 &      PK(JX,JPK_ISOTOT_OH)*PQM(JX,JPISOTOT) +                                                                         &
 &      PK(JX,JPK_ALD_OH)*PQM(JX,JPALD) + PK(JX,JPK_KET_OH)*PQM(JX,JPKET) + PK(JX,JPK_OP1_OHa)*PQM(JX,JPOP1) +          &
 &      PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) + PK(JX,JPK_ClO_OHb)*PQM(JX,JPClO) + PK(JX,JPK_OH_HCl)*ZG_HCl(JX) +           &
 &      PK(JX,JPK_OH_HOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPCH3CCl3) +                                   &
 &      PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPCH3Cl) +                                                                           &
 &      PK(JX,JPK_OH_HCFC22)*PQM(JX,JPHCFC22) + PK(JX,JPK_OH_HBr)*ZG_HBr(JX) + PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br)
!
!  PRODUCTION FOR FAMILY HOx = H + OH + HO2
!
!  prod(HOx) = + 2.0*k012*[HCHO] + 2.0*k023*[H2O] + k029*[HCl] +
!                2.0*k163*[O1D]*[H2] + 2.0*k169*[H2]*[O3P] + k177*[O1D]*[CH4] +
!                k179*[CH3]*[O3P] + k190*[Cl]*[H2] + k004*[HONO] + k005*[HNO3] +
!                k007*[HNO4] + 2.0*k010*[H2O2] + k014*[OP1] + 2.0*k015*[OP2] +
!                k016*[OP2] + k025*[HOCl] + k034*[HOBr] + 2.0*k052*[O1D]*[H2O] +
!                0.02*k084*[ISOTOT]*[O3P] + 0.37222*k107*[ALKENEbis]*[O3] +
!                0.28*k108*[ISOTOT]*[O3] + 0.20864*k109*[MACR]*[O3] +
!                0.036*k110*[PAN]*[O3] + k116*[ADDT]*[O3] + k176*[O1D]*[CH4] +
!                k181*[HCHO]*[O3P] + k200*[O3P]*[HOCl] + k202*[Cl]*[HOCl] +
!                k223*[O1D]*[HBr] + k228*[HOBr]*[O3P] + k006*[HNO4] +
!                k013*[ALD] + 0.77528*k018*[MACR] + k019*[ONIT] + k020*[ONIT] +
!                k067*[HNO4] + 0.28*k084*[ISOTOT]*[O3P] +
!                0.31237*k087*[ALKANEbis]*[OH] + 0.03679*k097*[OP2]*[OH] +
!                k100*[HCHO]*[NO3] + 0.57975*k102*[MACR]*[NO3] +
!                0.24074*k107*[ALKENEbis]*[O3] + 0.3*k108*[ISOTOT]*[O3] +
!                0.28812*k109*[MACR]*[O3] + 0.08*k110*[PAN]*[O3] +
!                k115*[ADDT]*[O2] + 0.74716*k120*[HC8P]*[NO] + k121*[OLIP]*[NO]
!                0.847*k122*[ISOP]*[NO] + 0.95122*k123*[TOLP]*[NO] +
!                0.12175*k124*[ACO3]*[NO] + 0.16657*k125*[OLNN]*[NO] +
!                0.98436*k134*[HC8P]*[MO2] + k135*[OLIP]*[MO2] +
!                k136*[ISOP]*[MO2] + 1.02861*k137*[TOLP]*[MO2] +
!                0.87734*k138*[ACO3]*[MO2] + 0.68801*k139*[OLNN]*[MO2] +
!                0.48134*k140*[HC8P]*[ACO3] + 0.5008*k141*[OLIP]*[ACO3] +
!                0.506*k142*[ISOP]*[ACO3] + k143*[TOLP]*[ACO3] +
!                0.08506*k144*[ACO3]*[ACO3] + 0.18866*k145*[OLNN]*[ACO3] +
!                k146*[OLNN]*[OLNN] + k148*[MO2]*[NO3] +
!                0.80993*k149*[HC8P]*[NO3] + k150*[OLIP]*[NO3] +
!                k151*[ISOP]*[NO3] + k152*[TOLP]*[NO3] +
!                0.06756*k153*[ACO3]*[NO3] + 0.28775*k154*[OLNN]*[NO3] +
!                k156*[XO2]*[MO2] + k181*[HCHO]*[O3P] + k182*[HCHO]*[Cl] +
!                k183*[CH3O]*[O2] + k185*[HCHO]*[Br]
!
      ZPHOx = + PQM(JX,JPO3)*( + 0.37222*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                                 &
 &      0.28*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) + 0.20864*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) +                       &
 &      0.036*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) + PK(JX,JPK_ADDT_O3)*PQM(JX,JPADDT) +                                    &
 &      0.24074*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) + 0.3*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +              &
 &      0.28812*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) + 0.08*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) +                           &
 &      PQM(JX,JPNO3)*( + PK(JX,JPK_HCHO_NO3)*PQM(JX,JPHCHO) + 0.57975*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +            &
 &      PK(JX,JPK_MO2_NO3)*PQM(JX,JPMO2) + 0.80993*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +                                &
 &      PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) + &
 &      0.06756*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPACO3) + 0.28775*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) +                    &
 &      PQM(JX,JPACO3)*( + 0.12175*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +                                                   &
 &      0.87734*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) + 0.48134*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                      &
 &      0.5008*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) + 0.506*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) +                       &
 &      PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) + 0.08506*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                            &
 &      0.18866*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) ) + 2.0*( + PK(JX,JPK_JHCHOb)*PQM(JX,JPHCHO) +                     &
 &      PK(JX,JPK_JH2O)*ZG_H2O(JX) + PK(JX,JPK_O1D_H2)*PQM(JX,JPO1D)*5.d-7*PHNM(JX) +                                  &
 &      PK(JX,JPK_H2_O3P)*5.d-7*PHNM(JX)*PQM(JX,JPO3P) + PK(JX,JPK_JH2O2)*PQM(JX,JPH2O2) +                             &
 &      PK(JX,JPK_JOP2a)*PQM(JX,JPOP2) + PK(JX,JPK_O1D_H2O)*PQM(JX,JPO1D)*ZG_H2O(JX) ) +                               &
 &      PQM(JX,JPO3P)*( + PK(JX,JPK_CH3_O3P)*PQM(JX,JPCH3) + 0.02*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT) +             &
 &      PK(JX,JPK_HCHO_O3P)*PQM(JX,JPHCHO) + PK(JX,JPK_O3P_HOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_HOBr_O3P)*PQM(JX,JPHOBr) + &
 &      0.28*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT) ) + PQM(JX,JPMO2)*( +                                              &
 &      0.98436*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) +                              &
 &      PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) + 1.02861*PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) +                              &
 &      0.68801*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_MO2)*PQM(JX,JPXO2) ) + PQM(JX,JPNO)*( +             &
 &      0.74716*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +                                &
 &      0.847*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) + 0.95122*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) +                          &
 &      0.16657*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) + PQM(JX,JPO1D)*( + PK(JX,JPK_O1D_CH4b)*PQM(JX,JPCH4) +            &
 &      PK(JX,JPK_O1D_CH4a)*PQM(JX,JPCH4) + PK(JX,JPK_O1D_HBr)*ZG_HBr(JX) ) + PQM(JX,JPHNO4)*( + PK(JX,JPK_JHNO4b) +   &
 &      PK(JX,JPK_JHNO4a) + PK(JX,JPK_HNO4) ) + PQM(JX,JPCl)*( + PK(JX,JPK_Cl_H2)*5.d-7*PHNM(JX) +                     &
 &      PK(JX,JPK_Cl_HOCl)*PQM(JX,JPHOCl) ) + PQM(JX,JPOP2)*( + PK(JX,JPK_JOP2b) +                                     &
 &      0.03679*PK(JX,JPK_OP2_OH)*PQM(JX,JPOH) ) + PQM(JX,JPONIT)*( + PK(JX,JPK_JONITa) + PK(JX,JPK_JONITb) ) +        &
 &      PK(JX,JPK_JHCl)*ZG_HCl(JX) + PK(JX,JPK_JHONO)*PQM(JX,JPHONO) + PK(JX,JPK_JHNO3)*ZG_HNO3(JX) +                  &
 &      PK(JX,JPK_JOP1)*PQM(JX,JPOP1) + PK(JX,JPK_JHOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_JHOBr)*PQM(JX,JPHOBr) +            &
 &      PK(JX,JPK_JALD)*PQM(JX,JPALD) + 0.77528*PK(JX,JPK_JMACR)*PQM(JX,JPMACR) +                                      &
 &      0.31237*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis)*PQM(JX,JPOH) +                                            &
 &      PK(JX,JPK_ADDT_O2b)*PQM(JX,JPADDT)*0.21*PHNM(JX) + PK(JX,JPK_OLNN_OLNNa)*PQM(JX,JPOLNN)*PQM(JX,JPOLNN) +       &
 &      PQM(JX,JPHCHO)*( + PK(JX,JPK_HCHO_O3P)*PQM(JX,JPO3P) + PK(JX,JPK_HCHO_Cl)*PQM(JX,JPCl) +                       &
 &      PK(JX,JPK_HCHO_Br)*PQM(JX,JPBr) ) + PK(JX,JPK_CH3O_O2)*PQM(JX,JPCH3O)*0.21*PHNM(JX)
!
!  CALCULATE NEW CONCENTRATION FOR FAMILY PIVOT OH
!
      ZARGUM = max( 0.0_JPRB , ZL1HOx**2. + 4.0*ZL2HOx*ZPHOx )
!
      ZAHOxOH = 0.5
!
      PQM(JX,JPOH) = ZAHOxOH*PQM(JX,JPOH) + (1.-ZAHOxOH)*(SQRT(ZARGUM) - ZL1HOx) / (2.0*ZL2HOx)
!
  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO ! END OF LOOP ALONG HORIZONTAL DIRECTION

ELSE !  EXPLICIT CALCULATION FOR HOx

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN
!
!  d[H]/dt = 0.0
!
      PQM(JX,JPH) = max( 1.0d-10 , ( + 5.d-7*PHNM(JX)*( + PK(JX,JPK_OH_H2)*PQM(JX,JPOH) +                              &
 &      PK(JX,JPK_O1D_H2)*PQM(JX,JPO1D) + PK(JX,JPK_H2_O3P)*PQM(JX,JPO3P) + PK(JX,JPK_Cl_H2)*PQM(JX,JPCl) ) +          &
 &      PQM(JX,JPOH)*( + PK(JX,JPK_CO_OHa)*PQM(JX,JPCO) + PK(JX,JPK_O3P_OH)*PQM(JX,JPO3P) ) +                          &
 &      PK(JX,JPK_JHCHOb)*PQM(JX,JPHCHO) + PK(JX,JPK_JH2O)*ZG_H2O(JX) + PK(JX,JPK_JHCl)*ZG_HCl(JX) +                   &
 &      PK(JX,JPK_O1D_CH4b)*PQM(JX,JPO1D)*PQM(JX,JPCH4) + PK(JX,JPK_CH3_O3P)*PQM(JX,JPCH3)*PQM(JX,JPO3P) ) / ( +       &
 &      PQM(JX,JPHO2)*( + PK(JX,JPK_H_HO2a) + PK(JX,JPK_H_HO2b) + PK(JX,JPK_H_HO2c) ) +                                &
 &      PK(JX,JPK_H_O2)*0.21*PHNM(JX) + PK(JX,JPK_O3_H)*PQM(JX,JPO3) ) )
!
!  d[OH]/dt = 0.0
!
      PQM(JX,JPOH) = max( 1.0d-10 , ( + PQM(JX,JPO3)*( + PK(JX,JPK_O3_HO2)*PQM(JX,JPHO2) +                             &
 &      0.37222*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) + 0.28*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +             &
 &      0.20864*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) + 0.036*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) +                            &
 &      PK(JX,JPK_ADDT_O3)*PQM(JX,JPADDT) + PK(JX,JPK_O3_H)*PQM(JX,JPH) ) + PQM(JX,JPO3P)*( +                          &
 &      0.02*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT) + PK(JX,JPK_O3P_HO2)*PQM(JX,JPHO2) +                               &
 &      PK(JX,JPK_H2_O3P)*5.d-7*PHNM(JX) + PK(JX,JPK_HCHO_O3P)*PQM(JX,JPHCHO) + PK(JX,JPK_O3P_HOCl)*PQM(JX,JPHOCl) +   &
 &      PK(JX,JPK_HOBr_O3P)*PQM(JX,JPHOBr) ) + PQM(JX,JPO1D)*( + 2.0*PK(JX,JPK_O1D_H2O)*ZG_H2O(JX) +                   &
 &      PK(JX,JPK_O1D_H2)*5.d-7*PHNM(JX) + PK(JX,JPK_O1D_CH4a)*PQM(JX,JPCH4) + PK(JX,JPK_O1D_HBr)*ZG_HBr(JX) ) +       &
 &      PQM(JX,JPHO2)*( + PK(JX,JPK_HO2_NO)*PQM(JX,JPNO) + PK(JX,JPK_HO2_NO3b)*PQM(JX,JPNO3) +                         &
 &      2.0*PK(JX,JPK_H_HO2a)*PQM(JX,JPH) + PK(JX,JPK_Cl_HO2b)*PQM(JX,JPCl) ) + PQM(JX,JPOP2)*( +                      &
 &      PK(JX,JPK_JOP2a) + PK(JX,JPK_JOP2b) + 0.43859*PK(JX,JPK_OP2_OH)*PQM(JX,JPOH) ) + PQM(JX,JPOP1)*( +             &
 &      PK(JX,JPK_JOP1) + PK(JX,JPK_OP1_OHb)*PQM(JX,JPOH) ) + PQM(JX,JPHOCl)*( + PK(JX,JPK_JHOCl) +                    &
 &      PK(JX,JPK_Cl_HOCl)*PQM(JX,JPCl) ) + PK(JX,JPK_JHONO)*PQM(JX,JPHONO) + PK(JX,JPK_JHNO3)*ZG_HNO3(JX) +           &
 &      PK(JX,JPK_JHNO4b)*PQM(JX,JPHNO4) + 2.0*PK(JX,JPK_JH2O2)*PQM(JX,JPH2O2) + PK(JX,JPK_JH2O)*ZG_H2O(JX) +          &
 &      PK(JX,JPK_JHOBr)*PQM(JX,JPHOBr) + 0.02327*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis)*PQM(JX,JPOH) ) / ( +    &
 &      PQM(JX,JPOP1)*( + PK(JX,JPK_OP1_OHa) + PK(JX,JPK_OP1_OHb) ) + 2.0*( + PK(JX,JPK_OH_OHa)*PQM(JX,JPOH) +         &
 &      PK(JX,JPK_OH_OHb)*PQM(JX,JPOH) ) + PQM(JX,JPClO)*( + PK(JX,JPK_ClO_OHa) + PK(JX,JPK_ClO_OHb) ) +               &
 &      PK(JX,JPK_O3_OH)*PQM(JX,JPO3) + PK(JX,JPK_OH_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) +          &
 &      PK(JX,JPK_OH_NO)*PQM(JX,JPNO) + PK(JX,JPK_OH_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_OH_NO3)*PQM(JX,JPNO3) +            &
 &      PK(JX,JPK_OH_HONO)*PQM(JX,JPHONO) + PK(JX,JPK_OH_HNO3)*ZG_HNO3(JX) + PK(JX,JPK_OH_HNO4)*PQM(JX,JPHNO4) +       &
 &      PK(JX,JPK_OH_H2)*5.d-7*PHNM(JX) + PK(JX,JPK_OH_SO2)*PQM(JX,JPSO2) + PK(JX,JPK_CO_OHa)*PQM(JX,JPCO) +           &
 &      PK(JX,JPK_CH4_OH)*PQM(JX,JPCH4) + PK(JX,JPK_ETH_OH)*PQM(JX,JPETH) +                                            &
 &      PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                                                                 &
 &      PK(JX,JPK_ALKENEbis_OHb)*PQM(JX,JPALKENEbis) + PK(JX,JPK_ISOTOT_OH)*PQM(JX,JPISOTOT) +                         &
 &      PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) +                                                                    &
 &      PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) + PK(JX,JPK_ALD_OH)*PQM(JX,JPALD) + PK(JX,JPK_KET_OH)*PQM(JX,JPKET) +        &
 &      PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) + PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) +        &
 &      PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) + PK(JX,JPK_O3P_OH)*PQM(JX,JPO3P) + PK(JX,JPK_OH_HCl)*ZG_HCl(JX) +           &
 &      PK(JX,JPK_OH_HOCl)*PQM(JX,JPHOCl) + PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPCH3CCl3) +                                  &
 &      PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPCH3Cl) +                                                                          &
 &      PK(JX,JPK_OH_HCFC22)*PQM(JX,JPHCFC22) + PK(JX,JPK_BrO_OH)*PQM(JX,JPBrO) + PK(JX,JPK_OH_HBr)*ZG_HBr(JX) +       &
 &      PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br) + PK(JX,JPK_CO_OHb)*PQM(JX,JPCO) ) )
!
! &d[HO2]/dt = 0.0
!
      ZPRHO2 =  + PQM(JX,JPOH)*( + PK(JX,JPK_O3_OH)*PQM(JX,JPO3) + PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) +                 &
 &      PK(JX,JPK_OH_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_OH_SO2)*PQM(JX,JPSO2) +                                            &
 &      0.31237*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                                                         &
 &      0.10260*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) + PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) +                        &
 &      0.47963*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + 0.03679*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) +                          &
 &      0.30781*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) + PK(JX,JPK_ClO_OHa)*PQM(JX,JPClO) +                                   &
 &      PK(JX,JPK_BrO_OH)*PQM(JX,JPBrO) + PK(JX,JPK_CO_OHb)*PQM(JX,JPCO) ) +                                           &
 &      PQM(JX,JPNO3)*( + PK(JX,JPK_HCHO_NO3)*PQM(JX,JPHCHO) +                                                         &
 &      0.57975*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) + PK(JX,JPK_MO2_NO3)*PQM(JX,JPMO2) +                                &
 &      0.80993*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) +                              &
 &      PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) +                                      &
 &      0.06756*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPACO3) + 0.28775*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) +                    &
 &      PQM(JX,JPACO3)*( + 0.12175*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +                                                   &
 &      0.87734*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) + 0.48134*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                      &
 &      0.5008*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) + 0.506*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) +                       &
 &      PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) + 0.08506*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                            &
 &      0.18866*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) ) + PQM(JX,JPMO2)*( +                                              &
 &      0.98436*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) +                              &
 &      PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) + 1.02861*PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) +                              &
 &      0.68801*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_MO2)*PQM(JX,JPXO2) ) + PQM(JX,JPNO)*( +             &
 &      0.74716*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) +                                &
 &      0.847*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) + 0.95122*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) +                          &
 &      0.16657*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) + PQM(JX,JPHCHO)*( + PK(JX,JPK_JHCHOb) +                           &
 &      PK(JX,JPK_HCHO_O3P)*PQM(JX,JPO3P) + PK(JX,JPK_HCHO_Cl)*PQM(JX,JPCl) + PK(JX,JPK_HCHO_Br)*PQM(JX,JPBr) ) +      &
 &      PQM(JX,JPO3)*( + 0.24074*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) + 0.3*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +&
 &      0.28812*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) + 0.08*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) +                           &
 &      0.21*PHNM(JX)*( + PK(JX,JPK_ADDT_O2b)*PQM(JX,JPADDT) + PK(JX,JPK_H_O2)*PQM(JX,JPH) +                           &
 &      PK(JX,JPK_CH3O_O2)*PQM(JX,JPCH3O) ) + PQM(JX,JPHNO4)*( + PK(JX,JPK_JHNO4a) + PK(JX,JPK_HNO4) ) +               &
 &      PQM(JX,JPONIT)*( + PK(JX,JPK_JONITa) + PK(JX,JPK_JONITb) ) + PK(JX,JPK_JALD)*PQM(JX,JPALD) +                   &
 &      PK(JX,JPK_JOP2a)*PQM(JX,JPOP2) + 0.77528*PK(JX,JPK_JMACR)*PQM(JX,JPMACR) +                                     &
 &      0.28*PK(JX,JPK_ISOTOT_O3P)*PQM(JX,JPISOTOT)*PQM(JX,JPO3P) + PK(JX,JPK_OLNN_OLNNa)*PQM(JX,JPOLNN)*PQM(JX,JPOLNN)
!
      ZPEHO2 =  + PQM(JX,JPH)*( + PK(JX,JPK_H_HO2a) + PK(JX,JPK_H_HO2b) + PK(JX,JPK_H_HO2c) ) +                        &
 &      2.0*( + PK(JX,JPK_HO2_HO2a)*PQM(JX,JPHO2) + PK(JX,JPK_HO2_HO2b)*PQM(JX,JPHO2)*ZG_H2O(JX) ) +                   &
 &      PQM(JX,JPNO3)*( + PK(JX,JPK_HO2_NO3a) + PK(JX,JPK_HO2_NO3b) ) + PQM(JX,JPCl)*( + PK(JX,JPK_Cl_HO2a) +          &
 &      PK(JX,JPK_Cl_HO2b) ) + PK(JX,JPK_O3_HO2)*PQM(JX,JPO3) + PK(JX,JPK_OH_HO2)*PQM(JX,JPOH) +                       &
 &      PK(JX,JPK_HO2_NO)*PQM(JX,JPNO) + PK(JX,JPK_HO2_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_PHO_HO2)*PQM(JX,JPPHO) +         &
 &      PK(JX,JPK_MO2_HO2)*PQM(JX,JPMO2) + PK(JX,JPK_HC8P_HO2)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_HO2)*PQM(JX,JPOLIP) +   &
 &      PK(JX,JPK_ISOP_HO2)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_HO2)*PQM(JX,JPTOLP) + PK(JX,JPK_ACO3_HO2)*PQM(JX,JPACO3) + &
 &      PK(JX,JPK_OLNN_HO2)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_HO2)*PQM(JX,JPXO2) + PK(JX,JPK_O3P_HO2)*PQM(JX,JPO3P) +     &
 &      PK(JX,JPK_ClO_HO2)*PQM(JX,JPClO) + PK(JX,JPK_Br_HO2)*PQM(JX,JPBr) + PK(JX,JPK_BrO_HO2)*PQM(JX,JPBrO)
!
      PQM(JX,JPHO2) = max( 1.0d-10 , ZPRHO2 / ZPEHO2 )
!
  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO ! END OF LOOP ALONG HORIZONTAL DIRECTION

ENDIF ! END OF CONDITION UPON GHOXFAM

!=========================================================================
!  EXPLICIT CALCULATION FOR SHORT-LIVED SPECIES THAT ARE NOT TRANSPORTED
!=========================================================================

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN
!  d[CH3]/dt = 0.0
    PQM(JX,JPCH3) = MAX( 1.0d-10 , ( + PQM(JX,JPCH4)*( +                                 &
 &    PK(JX,JPK_CH4_OH)*PQM(JX,JPOH) + PK(JX,JPK_O1D_CH4a)*PQM(JX,JPO1D) +               &
 &    PK(JX,JPK_Cl_CH4)*PQM(JX,JPCl) ) ) / ( + PK(JX,JPK_CH3_O3P)*PQM(JX,JPO3P) +        &
 &    PK(JX,JPK_CH3_O2)*0.21*PHNM(JX) ) )

  ENDIF
ENDDO

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN
!  d[CH3O]/dt = 0.0
    PQM(JX,JPCH3O) = MAX( 1.0d-10 , ( + PQM(JX,JPMO2)*( + PK(JX,JPK_MO2_NO)*PQM(JX,JPNO) + &
 &    0.66*PK(JX,JPK_MO2_MO2)*PQM(JX,JPMO2) + PK(JX,JPK_MO2_ClO)*PQM(JX,JPClO) ) +         &
 &    PK(JX,JPK_JOP1)*PQM(JX,JPOP1) + PK(JX,JPK_O1D_CH4b)*PQM(JX,JPO1D)*PQM(JX,JPCH4) ) /  &
 &    ( + PK(JX,JPK_CH3O_O2)*0.21*PHNM(JX) ) )

  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO ! END OF LOOP ALONG HORIZONTAL DIRECTION

! Cas chimie strato - pas d'optimisation des boucles
IF (.NOT.CHEM_LONLYSTRAT) THEN

DO JX=KIDIA,KFDIA
  IF ( LDAY(JX) ) THEN

!  d[ADDT]/dt = 0.0
    PQM(JX,JPADDT) = MAX( 1.0d-10 , ( +                                                  &
 &    0.93480*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC)*PQM(JX,JPOH) ) / ( +             &
 &    0.21*PHNM(JX)*( + PK(JX,JPK_ADDT_O2a) + PK(JX,JPK_ADDT_O2b) ) +                    &
 &    PK(JX,JPK_ADDT_NO2)*PQM(JX,JPNO2) + PK(JX,JPK_ADDT_O3)*PQM(JX,JPO3) ) )

  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO ! END OF LOOP ALONG HORIZONTAL DIRECTION

ENDIF ! END OF CONDITION UPON STRATOSPHERIC CHEMISTRY

!--  2. NIGHT-TIME CHEMISTRY
IF (CHEM_LONLYSTRAT) THEN

!================================================================
!  AT NIGHT, FAMILY Ox = O3P + O1D + O3
!  IS REDUCED TO O3 SPECIE
!================================================================
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!  O3P
    PQM(JX,JPO3P) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!  O1D
    PQM(JX,JPO1D) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!  O3
    PQM(JX,JPO3) = MAX( 0.d0 , PQM(JX,JPOx) )
  ENDIF
ENDDO


DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!================================================================
!  FOR FAMILY NOx = N + NO2 + NO3
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT AT NIGHT :
!  k074 :  O3 + NO2  -->  NO3 + O2
!  k078 :  NO3 + NO2  -->  N2O5  (destruction only)
!================================================================

!  N
    PQM(JX,JPN) = 0.d0

!  NO
    PQM(JX,JPNO) = 0.d0

!  NO3 / NO2
    ZRNOxNO3 = ( + PK(JX,JPK_O3_NO2)*PQM(JX,JPO3) ) / ( + PQM(JX,JPNO2)*( +              &
 &    PK(JX,JPK_NO3_NO2a) + PK(JX,JPK_NO3_NO2b) ) + 2.0*PK(JX,JPK_NO3_NO3)*PQM(JX,JPNO3) )

    ZRNOxNO3 = MAX( 0.d0 , ZRNOxNO3 )

!  TOTAL SUM OF RATIOS WITHIN FAMILY AT NIGHT :
    ZRNOx = 1. + ZRNOxNO3

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS AT NIGHT :
    ZANOxNO2 = 0.d0

    PQM(JX,JPNO2) = ZANOxNO2*PQM(JX,JPNO2) + (1.-ZANOxNO2)*PQM(JX,JPNOx)/ZRNOx

    ZANOxNO3 = 0.d0

    PQM(JX,JPNO3) = ZANOxNO3*PQM(JX,JPNO3) + (1.-ZANOxNO3)*PQM(JX,JPNO2)*ZRNOxNO3

  ENDIF
ENDDO

DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!================================================================
!  AT NIGHT, FAMILY ClOx = ClO + Cl
!  IS REDUCED TO ClO SPECIE
!================================================================

!  ClO
    PQM(JX,JPClO) = MAX( 0.d0 , PQM(JX,JPClOx) )

!  Cl
    PQM(JX,JPCl) = 0.d0
  ENDIF
ENDDO

DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!================================================================
!  AT NIGHT, FAMILY BrOx = BrO + Br
!  IS REDUCED TO BrO SPECIE
!================================================================

!  BrO
    PQM(JX,JPBrO) = MAX( 0.d0 , PQM(JX,JPBrOx) )

!  Br
    PQM(JX,JPBr) = 0.d0

  ENDIF
ENDDO

!================================================================
!  AT NIGHT, FAMILY HOx AND SHORT-LIVED SPECIES DO NOT EXIST
!================================================================
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!   H
    PQM(JX,JPH) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!   OH
    PQM(JX,JPOH) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!   HO2
    PQM(JX,JPHO2) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!   CH3
    PQM(JX,JPCH3) = 0.d0
  ENDIF
ENDDO
DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX) ) THEN
!   CH3O
    PQM(JX,JPCH3O) = 0.d0
  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO  ! END OF LOOP UPON HORIZONTAL DIRECTION

ELSE ! TROPO-STRATOSPHERIC CHEMISTRY  boucles ci-dessous non optimisees

DO JX=KIDIA,KFDIA
  IF (.NOT. LDAY(JX)) THEN

!================================================================
!  AT NIGHT, FAMILY Ox = O3P + O1D + O3
!  IS REDUCED TO O3 SPECIE
!================================================================

!  O3P
    PQM(JX,JPO3P) = 0.d0

!  O1D
    PQM(JX,JPO1D) = 0.d0

!  O3
    PQM(JX,JPO3) = MAX( 0.d0 , PQM(JX,JPOx) )

!================================================================
!  FOR FAMILY NOx = N + NO + NO2 + NO3
!  FOLLOWING REACTIONS ARE TAKEN INTO ACCOUNT AT NIGHT :

!  k064 :  OH + NO3  -->  NO2 + HO2
!  k065 :  HO2 + NO  -->  NO2 + OH
!  k069 :  HO2 + NO3  --> NO2 + OH
!  k073 :  O3 + NO  -->  NO2 + O2
!  k074 :  O3 + NO2  -->  NO3 + O2
!  k075 :  NO + NO + O2  -->  NO2 + NO2
!  k076 :  NO3 + NO  -->  NO2 + NO2
!  k077 :  NO3 + NO2  -->  NO + NO2 + O2
!  k078 :  NO3 + NO2  -->  N2O5  (destruction only)
!  k080 :  NO3 + NO3  -->  NO2 + NO2 + O2
!  k102 : MACR + NO3 --> 0.90869*HNO3 + 0.42992*ACO3 +
!                0.10099*MACR + 0.05049*ALD + 0.00606*KET + 0.10099*NO2 +
!                0.10099*XO2 + 0.57975*HO2 + 1.28646*CO
!  k106 :  PAN + NO3 --> 0.6*ONIT + 0.6*NO3 + 0.4*PAN + 0.4*HCHO + 0.4*NO2 + XO2
!  k119 :  MO2 + NO  -->  CH3O + NO2
!  k120 : HC8P + NO --> 0.33628*ALD + 0.03065*HCHO +
!                0.54089*KET + 0.03609*MACR + 0.74716*HO2 + 0.09255*MO2 +
!                0.07839*HC8P + 0.12222*XO2 + 0.08116*ONIT + 0.91884*NO2
!  k121 : OLIP + NO --> 1.40361*HCHO + 0.41431*ALD + 0.04833*KET + HO2 + NO2
!  k122 : ISOP + NO --> 0.4489*MACR + 0.606*HCHO +
!                0.3682*ALKENEbis + 0.847*HO2 + 0.847*NO2 + 0.153*ONIT
!  k123 : TOLP + NO --> 0.95122*NO2 + 0.95122*HO2 + 2.08075*MACR + 0.04878*ONIT
!  k124 : ACO3 + NO --> 0.77298*MO2 + 0.10527*ACO3 +
!                0.06891*HCHO + 0.07273*ALD + 0.0855*MACR + 0.12175*HO2 +
!                0.02530*XO2 + NO2
!  k125 : OLNN + NO --> 0.16657*ONIT + 1.83342*NO2 +
!                0.16657*HO2 + 0.23919*HCHO + 1.03345*ALD + 0.38671*KET
!  k148 :  MO2 + NO3  -->  HCHO + HO2 + NO2
!  k149 : HC8P + NO3 --> 0.32478*ALD + 0.80993*HO2 +
!                0.03209*HCHO + 0.6412*KET + 0.03717*MACR + 0.09954*MO2 +
!                0.09067*HC8P + 0.16478*XO2 + NO2
!  k150 : OLIP + NO3 --> 1.45792*HCHO + 0.37131*ALD + 0.01531*KET + HO2 + NO2
!  k151 : ISOP + NO3 --> 0.60390*MACR + 0.41604*ALKENEbis +
!                0.686*HCHO + HO2 + NO2
!  k152 : TOLP + NO3 --> 2.83695*MACR + HO2 + NO2
!  k153 : ACO3 + NO3 --> 0.89016*MO2 + 0.04229*ACO3 +
!                0.04229*HCHO + 0.04744*MACR + 0.04036*ALD + 0.06756*HO2 +
!                0.01404*XO2 + NO2
!  k154 : OLNN + NO3 --> 0.28775*ONIT + 1.71225*NO2 +
!                0.28775*HO2 + 0.19943*HCHO + 0.88319*ALD + 0.33405*KET
!  k159 :  XO2 + NO  -->  NO2
!  k160 :  XO2 + NO3  -->  NO2
!  k188 :  ClO + NO  -->  NO2 + Cl
!  k217 :  BrO + NO  -->  NO2 + Br
!================================================================

!  N

    PQM(JX,JPN) = 0.d0

!  NO3 / NO2

    ZRNOxNO3 = ( + PK(JX,JPK_O3_NO2)*PQM(JX,JPO3) ) / ( + PQM(JX,JPNO2)*( +              &
 &    PK(JX,JPK_NO3_NO2a) + PK(JX,JPK_NO3_NO2b) ) + PK(JX,JPK_OH_NO3)*PQM(JX,JPOH) +     &
 &    PK(JX,JPK_HO2_NO3b)*PQM(JX,JPHO2) + PK(JX,JPK_NO3_NO)*PQM(JX,JPNO) +               &
 &    2.0*PK(JX,JPK_NO3_NO3)*PQM(JX,JPNO3) + 0.10099*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) + &
 &    0.4*PK(JX,JPK_PAN_NO3)*PQM(JX,JPPAN) + PK(JX,JPK_MO2_NO3)*PQM(JX,JPMO2) +          &
 &    PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) +          &
 &    PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) +          &
 &    PK(JX,JPK_ACO3_NO3)*PQM(JX,JPACO3) + PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) +          &
 &    PK(JX,JPK_XO2_NO3)*PQM(JX,JPXO2) )

    ZRNOxNO3 = max( 0.d0 , ZRNOxNO3 )

!  NO / NO2

    ZRNOxNO = ( + PK(JX,JPK_NO3_NO2a)*ZRNOxNO3*PQM(JX,JPNO2) ) / ( +                     &
 &    PK(JX,JPK_HO2_NO)*PQM(JX,JPHO2) + PK(JX,JPK_O3_NO)*PQM(JX,JPO3) +                  &
 &    2.0*PK(JX,JPK_NO_NO)*0.21*PHNM(JX)*PQM(JX,JPNO) + PK(JX,JPK_NO3_NO)*PQM(JX,JPNO3) + &
 &    PK(JX,JPK_MO2_NO)*PQM(JX,JPMO2) + 0.91884*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +      &
 &    PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) + 0.847*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) +      &
 &    0.95122*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) + PK(JX,JPK_ACO3_NO)*PQM(JX,JPACO3) +    &
 &    PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_NO)*PQM(JX,JPXO2) +              &
 &    PK(JX,JPK_ClO_NO)*PQM(JX,JPClO) + PK(JX,JPK_BrO_NO)*PQM(JX,JPBrO) )

    ZRNOxNO = max( 0.d0 , ZRNOxNO )

!  TOTAL SUM OF RATIOS WITHIN FAMILY AT NIGHT :

    ZRNOx = 1. + ZRNOxNO + ZRNOxNO3

!  CALCULATE NEW CONCENTRATIONS FOR FAMILY MEMBERS AT NIGHT :

    ZANOxNO2 = 0.d0

    PQM(JX,JPNO2) = ZANOxNO2*PQM(JX,JPNO2) + (1.-ZANOxNO2)*PQM(JX,JPNOx)/ZRNOx

    ZANOxNO = 0.d0

    PQM(JX,JPNO) = ZANOxNO*PQM(JX,JPNO) + (1.-ZANOxNO)*PQM(JX,JPNO2)*ZRNOxNO

    ZANOxNO3 = 0.d0

    PQM(JX,JPNO3) = ZANOxNO3*PQM(JX,JPNO3) + (1.-ZANOxNO3)*PQM(JX,JPNO2)*ZRNOxNO3

!================================================================
!  AT NIGHT, FAMILY ClOx = ClO + Cl
!  IS REDUCED TO ClO SPECIE
!================================================================

!  ClO
    PQM(JX,JPClO) = MAX( 0.d0 , PQM(JX,JPClOx) )

!  Cl
    PQM(JX,JPCl) = 0.d0

!================================================================
!  AT NIGHT, FAMILY BrOx = BrO + Br
!  IS REDUCED TO BrO SPECIE
!================================================================

!  BrO
    PQM(JX,JPBrO) = MAX( 0.d0 , PQM(JX,JPBrOx) )

!  Br
    PQM(JX,JPBr) = 0.d0

!  H
    PQM(JX,JPH) = 0.d0

!  CH3
    PQM(JX,JPCH3) = 0.d0

!  CH3O
    PQM(JX,JPCH3O) = 0.d0

!  ADDT
    PQM(JX,JPADDT) = 0.d0

!  d[OH]/dt = 0.0
    PQM(JX,JPOH) = MAX( 1.0d-10 , ( + PQM(JX,JPO3)*( + PK(JX,JPK_O3_HO2)*PQM(JX,JPHO2) + &
 &    0.37222*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                              &
 &    0.28*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +                                       &
 &    0.20864*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) +                                        &
 &    0.036*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) + PQM(JX,JPOH)*( +                         &
 &    0.02327*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                             &
 &    PK(JX,JPK_OP1_OHb)*PQM(JX,JPOP1) + 0.43859*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) ) +     &
 &    PQM(JX,JPHO2)*( + PK(JX,JPK_HO2_NO)*PQM(JX,JPNO) +                                 &
 &    PK(JX,JPK_HO2_NO3b)*PQM(JX,JPNO3) ) ) / ( + PQM(JX,JPOP1)*( + PK(JX,JPK_OP1_OHa) + &
 &    PK(JX,JPK_OP1_OHb) ) + 2.0*( + PK(JX,JPK_OH_OHa)*PQM(JX,JPOH) +                    &
 &    PK(JX,JPK_OH_OHb)*PQM(JX,JPOH) ) + PQM(JX,JPClO)*( +                               &
 &    PK(JX,JPK_ClO_OHa) + PK(JX,JPK_ClO_OHb) ) + PK(JX,JPK_O3_OH)*PQM(JX,JPO3) +        &
 &    PK(JX,JPK_OH_HO2)*PQM(JX,JPHO2) + PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) +              &
 &    PK(JX,JPK_OH_NO)*PQM(JX,JPNO) + PK(JX,JPK_OH_NO2)*PQM(JX,JPNO2) +                  &
 &    PK(JX,JPK_OH_NO3)*PQM(JX,JPNO3) + PK(JX,JPK_OH_HONO)*PQM(JX,JPHONO) +              &
 &    PK(JX,JPK_OH_HNO3)*ZG_HNO3(JX) + PK(JX,JPK_OH_HNO4)*PQM(JX,JPHNO4) +               &
 &    PK(JX,JPK_OH_H2)*5.e-7*PHNM(JX) + PK(JX,JPK_OH_SO2)*PQM(JX,JPSO2) +                &
 &    ( + PK(JX,JPK_CO_OHa) + PK(JX,JPK_CO_OHb) )*PQM(JX,JPCO) +                         &
 &    PK(JX,JPK_CH4_OH)*PQM(JX,JPCH4) + PK(JX,JPK_ETH_OH)*PQM(JX,JPETH) +                &
 &    PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                                     &
 &    PK(JX,JPK_ALKENEbis_OHb)*PQM(JX,JPALKENEbis) +                                     &
 &    PK(JX,JPK_ISOTOT_OH)*PQM(JX,JPISOTOT) +                                            &
 &    PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) + PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) +    &
 &    PK(JX,JPK_ALD_OH)*PQM(JX,JPALD) + PK(JX,JPK_KET_OH)*PQM(JX,JPKET) +                &
 &    PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) + PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) +              &
 &    PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) + PK(JX,JPK_ONIT_OH)*PQM(JX,JPONIT) +              &
 &    PK(JX,JPK_OH_HCl)*ZG_HCl(JX) + PK(JX,JPK_OH_HOCl)*PQM(JX,JPHOCl) +                 &
 &    PK(JX,JPK_OH_CH3CCl3)*PQM(JX,JPCH3CCl3) + PK(JX,JPK_OH_CH3Cl)*PQM(JX,JPCH3Cl) +    &
 &    PK(JX,JPK_OH_HCFC22)*PQM(JX,JPHCFC22) + PK(JX,JPK_BrO_OH)*PQM(JX,JPBrO) +          &
 &    PK(JX,JPK_OH_HBr)*ZG_HBr(JX) + PK(JX,JPK_OH_CH3Br)*PQM(JX,JPCH3Br) ) )

!  d[HO2]/dt = 0.0
    PQM(JX,JPHO2) = MAX( 1.0d-10 , ( + PQM(JX,JPOH)*( + PK(JX,JPK_O3_OH)*PQM(JX,JPO3) +  &
 &    PK(JX,JPK_H2O2_OH)*PQM(JX,JPH2O2) + PK(JX,JPK_OH_NO3)*PQM(JX,JPNO3) +              &
 &    PK(JX,JPK_OH_SO2)*PQM(JX,JPSO2) +                                                  &
 &    0.31237*PK(JX,JPK_ALKANEbis_OHa)*PQM(JX,JPALKANEbis) +                             &
 &    0.10260*PK(JX,JPK_AROMATIC_OH)*PQM(JX,JPAROMATIC) +                                &
 &    PK(JX,JPK_HCHO_OH)*PQM(JX,JPHCHO) + 0.47963*PK(JX,JPK_MACR_OH)*PQM(JX,JPMACR) +    &
 &    0.03679*PK(JX,JPK_OP2_OH)*PQM(JX,JPOP2) + 0.30781*PK(JX,JPK_PAN_OH)*PQM(JX,JPPAN) + &
 &    PK(JX,JPK_ClO_OHa)*PQM(JX,JPClO) + PK(JX,JPK_BrO_OH)*PQM(JX,JPBrO) +               &
 &    PK(JX,JPK_CO_OHb)*PQM(JX,JPCO) ) + PQM(JX,JPNO3)*( +                               &
 &    PK(JX,JPK_HCHO_NO3)*PQM(JX,JPHCHO) + 0.57975*PK(JX,JPK_MACR_NO3)*PQM(JX,JPMACR) +  &
 &    PK(JX,JPK_MO2_NO3)*PQM(JX,JPMO2) + 0.80993*PK(JX,JPK_HC8P_NO3)*PQM(JX,JPHC8P) +    &
 &    PK(JX,JPK_OLIP_NO3)*PQM(JX,JPOLIP) + PK(JX,JPK_ISOP_NO3)*PQM(JX,JPISOP) +          &
 &    PK(JX,JPK_TOLP_NO3)*PQM(JX,JPTOLP) + 0.06756*PK(JX,JPK_ACO3_NO3)*PQM(JX,JPACO3) +  &
 &    0.28775*PK(JX,JPK_OLNN_NO3)*PQM(JX,JPOLNN) ) + PQM(JX,JPACO3)*( +                  &
 &    0.12175*PK(JX,JPK_ACO3_NO)*PQM(JX,JPNO) +                                          &
 &    0.87734*PK(JX,JPK_ACO3_MO2)*PQM(JX,JPMO2) +                                        &
 &    0.48134*PK(JX,JPK_HC8P_ACO3)*PQM(JX,JPHC8P) +                                      &
 &    0.5008*PK(JX,JPK_OLIP_ACO3)*PQM(JX,JPOLIP) +                                       &
 &    0.506*PK(JX,JPK_ISOP_ACO3)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_ACO3)*PQM(JX,JPTOLP) +  &
 &    0.08506*PK(JX,JPK_ACO3_ACO3)*PQM(JX,JPACO3) +                                      &
 &    0.18866*PK(JX,JPK_OLNN_ACO3)*PQM(JX,JPOLNN) ) + PQM(JX,JPMO2)*( +                  &
 &    0.98436*PK(JX,JPK_HC8P_MO2)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_MO2)*PQM(JX,JPOLIP) +  &
 &    PK(JX,JPK_ISOP_MO2)*PQM(JX,JPISOP) + 1.02861*PK(JX,JPK_TOLP_MO2)*PQM(JX,JPTOLP) +  &
 &    0.68801*PK(JX,JPK_OLNN_MO2)*PQM(JX,JPOLNN) + PK(JX,JPK_XO2_MO2)*PQM(JX,JPXO2) ) +  &
 &    PQM(JX,JPNO)*( + 0.74716*PK(JX,JPK_HC8P_NO)*PQM(JX,JPHC8P) +                       &
 &    PK(JX,JPK_OLIP_NO)*PQM(JX,JPOLIP) + 0.847*PK(JX,JPK_ISOP_NO)*PQM(JX,JPISOP) +      &
 &    0.95122*PK(JX,JPK_TOLP_NO)*PQM(JX,JPTOLP) +                                        &
 &    0.16657*PK(JX,JPK_OLNN_NO)*PQM(JX,JPOLNN) ) + PQM(JX,JPO3)*( +                     &
 &    0.24074*PK(JX,JPK_ALKENEbis_O3)*PQM(JX,JPALKENEbis) +                              &
 &    0.3*PK(JX,JPK_ISOTOT_O3)*PQM(JX,JPISOTOT) +                                        &
 &    0.28812*PK(JX,JPK_MACR_O3)*PQM(JX,JPMACR) + 0.08*PK(JX,JPK_PAN_O3)*PQM(JX,JPPAN) ) + &
 &    PK(JX,JPK_HNO4)*PQM(JX,JPHNO4) +                                                   &
 &    PK(JX,JPK_OLNN_OLNNa)*PQM(JX,JPOLNN)*PQM(JX,JPOLNN) ) / ( + 2.0*( +                &
 &    PK(JX,JPK_HO2_HO2a)*PQM(JX,JPHO2) + PK(JX,JPK_HO2_HO2b)*PQM(JX,JPHO2)*ZG_H2O(JX) ) + &
 &    PQM(JX,JPNO3)*( + PK(JX,JPK_HO2_NO3a) + PK(JX,JPK_HO2_NO3b) ) +                    &
 &    PK(JX,JPK_O3_HO2)*PQM(JX,JPO3) + PK(JX,JPK_OH_HO2)*PQM(JX,JPOH) +                  &
 &    PK(JX,JPK_HO2_NO)*PQM(JX,JPNO) + PK(JX,JPK_HO2_NO2)*PQM(JX,JPNO2) +                &
 &    PK(JX,JPK_PHO_HO2)*PQM(JX,JPPHO) + PK(JX,JPK_MO2_HO2)*PQM(JX,JPMO2) +              &
 &    PK(JX,JPK_HC8P_HO2)*PQM(JX,JPHC8P) + PK(JX,JPK_OLIP_HO2)*PQM(JX,JPOLIP) +          &
 &    PK(JX,JPK_ISOP_HO2)*PQM(JX,JPISOP) + PK(JX,JPK_TOLP_HO2)*PQM(JX,JPTOLP) +          &
 &    PK(JX,JPK_ACO3_HO2)*PQM(JX,JPACO3) + PK(JX,JPK_OLNN_HO2)*PQM(JX,JPOLNN) +          &
 &    PK(JX,JPK_XO2_HO2)*PQM(JX,JPXO2) + PK(JX,JPK_ClO_HO2)*PQM(JX,JPClO) +              &
 &    PK(JX,JPK_BrO_HO2)*PQM(JX,JPBrO) )  )

  ENDIF ! END OF DAY/NIGHT CONDITION
ENDDO  ! END OF LOOP UPON HORIZONTAL DIRECTION

ENDIF ! END OF CONDITION UPON STRATOSPHERIC CHEMISTRY

IF (LHOOK) CALL DR_HOOK('ACCH_EQUI',1,ZHOOK_HANDLE)
END SUBROUTINE ACCH_EQUI
