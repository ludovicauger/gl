!     ######spl
SUBROUTINE AROINI_FROMMPA
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!**** AROINI_FROMMPA *  - Initiallize modd_frommpa (used under mse) variables
!**   Interface.
!     ----------
!        *CALL* *AROINI_FROMMPA

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Documentation AROME 

!     Author.
!     -------
!        Y. Seity 

!     Modifications.
!     --------------
!        Original : 17-02-2011
!       2016-09, M. Mokhtari & A. Ambar: initialisation of MSV_MSE and add NSV
!       in the list of module MODD_NSV
!     ------------------------------------------------------------------

!surfex module
USE MODD_FROMMPA 
!mpa modules
USE MODD_PARAMETERS,   ONLY : JPMODELMAX
USE MODD_CONF,         ONLY : LCARTESIAN, CPROGRAM
USE MODD_DUST,         ONLY : LDUST, LDEPOS_DST
USE MODD_NSV,          ONLY : CSV, NSV_CHEMBEG, NSV_CHEMEND,&
                              NSV_AERBEG, NSV_AEREND, &
                              NSV_DSTBEG, NSV_DSTEND,       &
                              NSV_DSTDEPBEG, NSV_DSTDEPEND, &
                              NSV_CO2, NSV
USE MODD_CH_AEROSOL,   ONLY : LORILAM
USE MODD_CH_MNHC_n,    ONLY : LUSECHEM, LCH_SURFACE_FLUX


IMPLICIT NONE
REAL(KIND=JPRB):: ZHOOK_HANDLE

!   ---------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AROINI_FROMMPA',0,ZHOOK_HANDLE)

LCARTESIAN_MSE=LCARTESIAN
CPROGRAM_MSE=CPROGRAM
LDUST_MSE=LDUST
LDEPOS_DST_MSE=LDEPOS_DST
NSV_CHEMBEG_MSE=NSV_CHEMBEG
NSV_CHEMEND_MSE=NSV_CHEMEND
NSV_AERBEG_MSE=NSV_AERBEG
NSV_AEREND_MSE=NSV_AEREND
NSV_DSTBEG_MSE=NSV_DSTBEG
NSV_DSTEND_MSE=NSV_DSTEND
NSV_DSTDEPBEG_MSE=NSV_DSTDEPBEG
NSV_DSTDEPEND_MSE=NSV_DSTDEPEND
NSV_CO2_MSE=NSV_CO2
NSV_MSE=NSV
LORILAM_MSE=LORILAM
LUSECHEM_MSE=LUSECHEM
LCH_SURFACE_FLUX_MSE=LCH_SURFACE_FLUX
IF (NSV_MSE > 0) THEN
  ALLOCATE (CSV_MSE(NSV_MSE))  
  CSV_MSE=CSV
ENDIF

!   ---------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AROINI_FROMMPA',1,ZHOOK_HANDLE)

END SUBROUTINE AROINI_FROMMPA 
