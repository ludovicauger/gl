 MODULE YOMEMIS

 USE PARKIND1  ,ONLY : JPIM     ,JPRB
 USE YOMCT0B  , ONLY : LECMWF 

 IMPLICIT NONE
 
 SAVE

!! Variables defining the mode to be used for the land
!! surface emissivity calculations. 
!! LATLAS ==> Use emissivity atlas
!! LDYN   ==> Dynamically retrieve emissivities 
!! LSKIN  ==> Use emissivity atlas and dynamically calculate Ts
!! By default, all modes are false

!! F. Karbou 2006
!! N. Bormann, bugfix 2007

 LOGICAL :: LATLAS_AMSU
 LOGICAL :: LDYN_AMSU
 LOGICAL :: LSKIN_AMSU
 LOGICAL :: LATLAS_SSMI
 LOGICAL :: LDYN_SSMI
 LOGICAL :: LSKIN_SSMI
 LOGICAL :: LATLAS_SSMIS
 LOGICAL :: LDYN_SSMIS
 LOGICAL :: LSKIN_SSMIS
 LOGICAL :: LATLAS_TMI
 LOGICAL :: LDYN_TMI
 LOGICAL :: LSKIN_TMI
 LOGICAL :: LATLAS_AMSRE
 LOGICAL :: LDYN_AMSRE
 LOGICAL :: LSKIN_AMSRE


! Threshold used for land/sea discrimination
 REAL(KIND=JPRB)  :: RLSTH

 
! Emissivity from an atlas
! - low angles (an1) and high angles (an2)
! the parameters should be updated in case the emissivity atlases change

! INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_AN1 = 333703
! REAL(KIND=JPRB) ,DIMENSION(12,TOT_EM_AN1)   ::  DATA_EMIS_AN1

! INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_AN2 = 349660
! REAL(KIND=JPRB) ,DIMENSION(12,TOT_EM_AN1)   ::  DATA_EMIS_AN2

 INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_AN1 = 325303
 REAL(KIND=JPRB) ,DIMENSION(12,TOT_EM_AN1)   ::  DATA_EMIS_AN1

 INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_AN2 = 341605
 REAL(KIND=JPRB) ,DIMENSION(12,TOT_EM_AN1)   ::  DATA_EMIS_AN2


 INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_SSMIS = 186198
 REAL(KIND=JPRB) ,DIMENSION(20,TOT_EM_SSMIS)   ::  ATLAS_SSMIS

 INTEGER(KIND=JPIM) , PARAMETER :: TOT_EM_SSMI = 322156
 REAL(KIND=JPRB) ,DIMENSION(18,TOT_EM_SSMI)   ::  ATLAS_SSMI


! Table of coefficients for the parameterisation 

 INTEGER(KIND=JPIM) , PARAMETER :: TOT_PAR = 72
 REAL(KIND=JPRB) ,DIMENSION(8,TOT_PAR)   ::  DATA_MODEL
 INTEGER , PARAMETER :: CONST_PAR = 15
! The constant is needed in the emissivity parameterisation
! REAL(KIND=JPRB) ,DIMENSION(6)   ::  MW_COEF23, MW_COEF50, MW_COEF89


END MODULE YOMEMIS
