SUBROUTINE SUECT0(KULOUT)

!**** *SUECT0*   - Routine to initialize level 0 control common
!                  for ALADIN, called after SUCT0
!     Purpose.
!     --------
!           Initialize level 0 control commons
!**   Interface.
!     ----------
!        *CALL* *SUECT0(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------
!        Module YEMCT0

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation

!     Author.
!     -------
!      V. Ducrocq  *CNRM/GMAP* METEO-FRANCE
!      Original : 92-07-03

!     Modifications.
!     --------------
!      Modified : 02-03-22 M. Jerczynski: removal of NGRSP
!      R. El Khatib : 01-08-07 Pruning options
!      O.Spaniel    : 03-04-15 cleaning - syntax expression
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      C. Fischer : 04-10-20  Add leqlimsat key (saturation bounds in e001)
!      R. Brozkova: 05-07-15  Add key for coupling of X term (NH)
!      R. Radu    : 07-07-04  Optional spectral coupling 
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!        O. Vignes  : 11-05-09  Added LSMIXBC option
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NCONF    ,LNHDYN
USE YEMCT0   , ONLY : NLAM     ,NBICOU   ,NBICOT   ,NBICOQ   ,NBICOP   ,&
 & NBICPD   ,NBICVD   ,NBICNHX ,NECRIPL  ,LQCPL    ,NECOAD   ,NECOTL   ,&
 & LE0COTA  ,LEREADINI,JPLSGT  ,NFRLSG   ,NLSGTS   ,N1LSG    ,&
 & RLSDX    ,NECRILSG ,LRDLSG  ,LEQLIMSAT,LESPCPL,L_ZERO_EZONE,L_GPQ_BDIFF,&
 & LSMIXBC  ,ERESBC   ,VEXPLSMIX, LEQLIMSAT
USE YOMDYNA  , ONLY : NVDVAR, LGWADV
USE YEMSPCPL , ONLY : NEK0     ,NEK1     ,NEFRSPCPL,NEN1     ,NEN2     ,&
 & SPNUDVOR ,SPNUDDIV ,SPNUDT  ,SPNUDQ   ,SPNUDSP

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!      ----------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "posnam.intfb.h"

!      ----------------------------------------------------------------

#include "nemct0.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUECT0',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

LEQLIMSAT = .FALSE.

! Generation of forecast differences for background error sampling
L_ZERO_EZONE=.FALSE.
L_GPQ_BDIFF=.FALSE.

! Large scale mixing of boundary fields (in Canari)
LSMIXBC=.FALSE.
ERESBC=0.15
VEXPLSMIX=2.0

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NEMCT0')
READ(NULNAM,NEMCT0)
LSMIXBC = LSMIXBC.AND.NCONF==701
IF (LESPCPL) THEN
  CALL POSNAM(NULNAM,'NEMSPCPL')
  READ(NULNAM,NEMSPCPL)
ENDIF
!      -----------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' MODULE YEMCT0 '')')
WRITE(UNIT=KULOUT,FMT='('' LEQLIMSAT = '',L2)') LEQLIMSAT

WRITE(KULOUT,*) 'LSMIXBC = ',LSMIXBC
IF (LSMIXBC) THEN
  WRITE(KULOUT,*) 'ERESBC = ',ERESBC
  WRITE(KULOUT,*) 'VEXPLSMIX = ',VEXPLSMIX
ENDIF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECT0',1,ZHOOK_HANDLE)
END SUBROUTINE SUECT0
