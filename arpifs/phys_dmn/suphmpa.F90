SUBROUTINE SUPHMPA(KULOUT)

!**** *SUPHMPA*   - Initialize common meso_NH MODD_ used in physics for AROME

!     Purpose.
!     --------
!           Initialize MODD_PARAMETERS, MODD_CST, MODD_CONF,
!           MODD_RAIN_ICE_DESCR, MODD_RAIN_ICE_PARAM, MODD_BUDGET  
!           parameters used in meso_NH Physics and aladin/meso_NH physics
!           interface 

!**   Interface.
!     ----------
!        *CALL* *SUPHMPA(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        COMMON YOMPHY2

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
!       R. Zaaboul

!     Modifications.
!     --------------
!        Original : 28-Feb-2006
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN, ONLY : TSTEP
USE YOMARAR, ONLY : NSPLITR,NSV,LOWARM,LAROBU_ENABLE,NRR

USE YOMARPHY, ONLY : LMICRO,LTURB,LKFBCONV,LUSECHEM, LRDUST, LORILAM
USE YOMPHY, ONLY :LPHCDPI
USE YOMLDDH   , ONLY : LSDDH, LONLYVAR
USE YOMRIP, ONLY : NINDAT
USE YOMCT0 ,ONLY : LTWOTL
USE YEMGEO, ONLY : LMAP
USE YOMNSV   , ONLY : NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
 &                    NSV_AERBEG, NSV_AEREND
USE YOMDIM    ,ONLY : NPROMA   ,NFLEVG   


IMPLICIT NONE
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: KULOUT ! UNDETERMINED INTENT
INTEGER(KIND=JPIM) :: IDAY, IMONTH, IYEAR, IMYPROC
INTEGER(KIND=JPIM)   :: ILON
INTEGER(KIND=JPIM)   :: ILEV
INTEGER(KIND=JPIM)   :: ISV
INTEGER(KIND=JPIM)   :: IRR

REAL(KIND=JPRB) :: ZTSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!-- Next five strings are kept in modules in MNH, not in AROME !!!
!   ( here they are hardcoded for use in AROINI_BUDGET )

CHARACTER (LEN=4)   :: CLUOUT     ! name of output listing
CHARACTER (LEN=4)   :: CLTURB     ! Kind of turbulence parameterization
CHARACTER (LEN=4)   :: CLTURBDIM  ! dimensionality of the turbulence scheme
CHARACTER (LEN=4)   :: CLRAD      ! Kind of radiation scheme
CHARACTER (LEN=4)   :: CLDCONV    ! Kind of deep convection scheme
CHARACTER (LEN=4)   :: CLCLOUD    ! Kind of microphysical scheme

#include "sucvmnh.intfb.h"
#include "aroini_cstmnh.h"
#include "aroini_micro.h"
#include "aro_iniapft.intfb.h"
#include "aro_subudget.h"
#include "aroini_budget.h"
#include "aroini_turb.h"
#include "aroini_mnhc.h"
#include "aroini_nsv.h"
#include "whichproc.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMPA',0,ZHOOK_HANDLE)

!       1. Initialisation of MesoNH constantes

CALL AROINI_CSTMNH (KULOUT,LTWOTL,.NOT.LMAP)

!       2. Initialisation for microphysics scheme

ZTSTEP=TSTEP
CALL AROINI_MICRO (KULOUT,ZTSTEP,LOWARM,NSPLITR) 

!       3. Initialisation of Budget

ILON = NPROMA
ILEV = NFLEVG
ISV  = NSV
IRR  = NRR
!
LAROBU_ENABLE=LAROBU_ENABLE.OR.(LSDDH.AND..NOT.LONLYVAR).OR.LPHCDPI
CALL ARO_SUBUDGET(ILON,ILEV,ZTSTEP)
!
!! WARNING:
!!    Values of CLRAD,CLDCONV,CLTURB,CLTURBDIM, CLCLOUD
!!    are hard coded here. In MNH they are saved
!!    in modules.
!
CLUOUT     = 'AIBUO'
CLRAD      = 'NONE'
!
IF(LKFBCONV) THEN
  CLDCONV    = 'KAFR'
ELSE
  CLDCONV    = 'NONE'
ENDIF
!
IF(LTURB) THEN
  CLTURB    = 'XXXX'
  CLTURBDIM = '1DIM'
ELSE
  CLTURB    = 'NONE'
  CLTURBDIM = 'NONE'
ENDIF
!
IF(LMICRO) THEN
  CLCLOUD = 'ICE3'
ELSE
  CLCLOUD = 'NONE'
ENDIF
!
CALL AROINI_BUDGET(LAROBU_ENABLE,CLUOUT,KULOUT,ZTSTEP,ISV,IRR, &
                   & CLRAD,CLDCONV,CLTURB,CLTURBDIM, CLCLOUD)

CALL ARO_INIAPFT(KULOUT,LAROBU_ENABLE)


!       4. Initialisation of Turbulence scheme

CALL AROINI_TURB

!       5. initialisation of chemistry, aerosols and dust scheme
!IF ((LUSECHEM).OR.(LORILAM).OR.(LRDUST)) THEN
! ANNEE
!
WRITE(KULOUT,*)'NINDAT =',NINDAT
IYEAR = NINDAT / 10000
! MOIS
!
IMONTH = (NINDAT - 10000*IYEAR ) / 100
! JOUR DU MOIS
!
IDAY = NINDAT - 10000*IYEAR - 100*IMONTH

 CALL WHICHPROC(IMYPROC)
 CALL AROINI_MNHC(LUSECHEM, LORILAM, LRDUST, IDAY, IMONTH,&
 &                   IYEAR, KULOUT,IMYPROC)



!      6. initialisation nsv
!
  CALL AROINI_NSV(NSV_CHEMBEG, NSV_CHEMEND, NSV_AERBEG, NSV_AEREND, &
   &               NSV_DSTBEG, NSV_DSTEND)
   WRITE(UNIT=KULOUT,FMT='('' NSV_CHEMBEG = '',I3, &
 & '' NSV_CHEMEND = '',I3,'' NSV_AERBEG = '',I3,'' NSV_AEREND = '',I3,&
 & ''NSV_DSTBEG = '',I3,''NSV_DSTEND = '',I3)')&
 & NSV_CHEMBEG,NSV_CHEMEND,NSV_AERBEG,NSV_AEREND,NSV_DSTBEG,NSV_DSTEND 

!ENDIF

IF(LKFBCONV) THEN
  CALL SUCVMNH(KULOUT)
ENDIF


! -----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUPHMPA',1,ZHOOK_HANDLE)
END SUBROUTINE SUPHMPA
