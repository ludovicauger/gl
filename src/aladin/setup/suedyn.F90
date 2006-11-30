SUBROUTINE SUEDYN

!**** *SUEDYN*   - Initialize specific constants and control for the dynamics
!                          for ALADIN
!     Purpose.
!     --------
!           Initialize YEMDYN, the common that controls the
!           dynamics of the model, for the following items:
!           - coupling.
!           - upper boundary condition (LRUBC=T).

!**   Interface.
!     ----------
!        *CALL* *SUEDYN

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        COMMON YEMDYN

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-30
!        Modified : 92-07-06 V.Ducrocq : update frequency of lateral boundary
!        Modified : 92-11-13 I.Ihasz   : initialise horizontal diffusion
!        Modified : 94-05-10 R.Bubnova : filter post-processed fileds - coeff.
!        Modified : 95-02-03 R.Bubnova : cleaning
!        Modified : 99-04-22 R. El Khatib : HDRUBC
!        Modified : 02-03-22 M. Jerczynski : removal of RBELL1 and RBELL2
!        R. El Khatib : 01-08-07 Pruning options
!        Modified : 02-04-11 A. Bogatchev : Adding TCDIS
!        Modified : 03-10-01 C.Moussy : count the number of coupling fields
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!        K. YESSAD (Aug 2005): calls to SUEHDF and SUELDYNB moved in SUDYN.
!        K. YESSAD (Aug 2005): call to SUEHEL has been removed, the SI scheme
!         is now done like in ARPEGE (Helmholtz equation is solved in the
!         normal mode space).

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LRUBC
USE YOMCST   , ONLY : RD       ,RCVD     ,RKAPPA   ,RPI
USE YOMDIM   , ONLY : NSMAX
USE YOMDYN   , ONLY : TSTEP    ,RTEMRB   ,NRUBC
USE YEMDYN   , ONLY : NEFRCL   ,TEFRCL   ,XKCOEF   ,HDRUBC,  TCDIS, NDIMCPL
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMGEM   , ONLY : VBH      ,VAH      ,RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY
USE YEMLAP   , ONLY : NCPLN    ,NPNE
USE YOM_YGFL , ONLY : YGFL,YGFLC

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JM, JN, ICPL, JFL

REAL(KIND=JPRB) :: ZDELTA, ZDIV, ZEPS, ZJM, ZJN, ZPRETP, ZREM, ZXXX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "nemdyn.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values
!        ------------------------

TEFRCL=TSTEP
HDRUBC=0.0_JPRB
TCDIS=0.5_JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default value and print the final one
!        --------------------------------------------------

CALL POSNAM(NULNAM,'NEMDYN')
READ(NULNAM,NEMDYN)

ZEPS=1.E-12_JPRB

! * TCDIS:
IF(TCDIS>1.0_JPRB.OR.TCDIS<0.0_JPRB) THEN
  TCDIS = 0.5_JPRB
  WRITE(NULOUT,'('' WRONG VALUE FOR TCDIS '',F5.1,'' TCDIS SET TO 0.5'')') TCDIS
ELSE
  WRITE(NULOUT,'('' TCDIS='',F8.2)') TCDIS
ENDIF

! * TEFRCL, NEFRCL:
IF (TSTEP > ZEPS) THEN
  ZDIV = TEFRCL/TSTEP
  ZREM = ZDIV - REAL(NINT(ZDIV),JPRB)
  ! 1 second/coupling-interval error is tolerated 
  IF(ABS(ZREM) >= 1._JPRB/TSTEP) THEN
    WRITE(UNIT=NULOUT,FMT='('' TEFRCL MUST BE A MULTIPLE '',''OF TSTEP'')')
    CALL ABOR1('SUEDYN : TEFRCL MUST BE A MULTIPLE OF TSTEP')
  ELSE
    NEFRCL=NINT(TEFRCL/TSTEP)
  ENDIF
ELSE
  NEFRCL=1
ENDIF
WRITE(UNIT=NULOUT,FMT='(''TEFRCL = '',F15.1)') TEFRCL
WRITE(UNIT=NULOUT,FMT='(''NEFRCL = '',I4)') NEFRCL

! * HDRUBC:
HDRUBC=MAX(0.0_JPRB,HDRUBC)
IF (NRUBC == 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' HDRUBC = '',E15.2)') HDRUBC
ENDIF

! * Test number coupling fields:
ICPL=0
DO JFL=1,YGFL%NUMFLDS
  IF (YGFLC(JFL)%NCOUPLING==1.OR.YGFLC(JFL)%NCOUPLING==-1) THEN
    ICPL=ICPL+1
  ENDIF
ENDDO
NDIMCPL=ICPL
WRITE(UNIT=NULOUT,FMT='(''NDIMCPL = '',I4)') NDIMCPL

!     ------------------------------------------------------------------

!*       3.    INITIALIZE RADIATIVE UPPER BDY CONDICITON COEFF.
!              ------------------------------------------------

IF (LRUBC) THEN
  IF ((ABS(VBH(0)) > ZEPS).OR.(ABS(VBH(1)) > ZEPS)) THEN
    WRITE(NULOUT,*) 'VBH(0) /= 0..OR.VBH(1) /= 0 IS IN ',&
     & 'CONTRADICTION WITH UPPER BOUNDARY CONDITION (LRUBC)'  
    CALL ABOR1('SUEDYN : ABOR1 CALLED')
  ENDIF
  ZDELTA=2.0_JPRB+RCVD/RD
  ZPRETP=(VAH(1)*(2.0_JPRB+ZDELTA**2)-&
   & SQRT(VAH(1)**2*(2.0_JPRB+ZDELTA**2)**2-4._JPRB*VAH(1)**2))*0.5_JPRB  
  ZXXX=2.0_JPRB*ZPRETP*RPI      *RSTRET/(RKAPPA *RD    *RTEMRB)**0.5_JPRB
  DO JN=0,NSMAX
    ZJN=REAL(JN,JPRB)/ELY
    DO JM=0,NCPLN(JN)-1
      ZJM=REAL(JM,JPRB)/ELX
      XKCOEF(NPNE(JN)+JM)=-ZXXX*(ZJM**2+ZJN**2)**0.5_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDYN
