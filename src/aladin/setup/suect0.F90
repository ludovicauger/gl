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
!      M. Hortal : 29-04-13 Boundary conditions applied in spectral space
!            in case of no extension zone in grid-point space
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NCONF
USE YEMCT0   , ONLY : LEQLIMSAT, LSMIXBC  ,ERESBC   ,VEXPLSMIX, &
                    & L_GPQ_BDIFF
USE YOMSPBD  , ONLY : LSPBDC, LPREPSPBDC

!      ----------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!      ----------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      ----------------------------------------------------------------

#include "posnam.intfb.h"

!      ----------------------------------------------------------------

#include "nemct0.h"
#include "namspbd.h"

!      ----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUECT0',0,ZHOOK_HANDLE)
!      ----------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------

LEQLIMSAT = .FALSE.
LSPBDC=.FALSE.
LPREPSPBDC=.FALSE.

! Large scale mixing of boundary fields (in Canari)
LSMIXBC=.FALSE.
ERESBC=0.15
VEXPLSMIX=2.0

! FEMARSD calculations
L_GPQ_BDIFF=.FALSE.

!      ----------------------------------------------------------------

!*       2.    Modifies default values.
!              ------------------------

CALL POSNAM(NULNAM,'NEMCT0')
READ(NULNAM,NEMCT0)
LSMIXBC = LSMIXBC.AND.NCONF==701
CALL POSNAM(NULNAM,'NAMSPBD')
READ(NULNAM,NAMSPBD)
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
WRITE(UNIT=KULOUT,FMT='('' MODULE YOMSPBD '')')
WRITE(UNIT=KULOUT,FMT='('' LSPBDC = '',L2)') LSPBDC
WRITE(UNIT=KULOUT,FMT='('' LPREPSPBDC = '',L2)') LPREPSPBDC
WRITE(UNIT=KULOUT,FMT='('' L_GPQ_BDIFF = '',L2)') L_GPQ_BDIFF
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECT0',1,ZHOOK_HANDLE)
END SUBROUTINE SUECT0
