SUBROUTINE SUEDYN(YDEGEO,YDGEM)

!**** *SUEDYN*   - Initialize specific constants and control for the dynamics
!                          for ALADIN
!     Purpose.
!     --------
!           Initialize YEMDYN.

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
!      ALADIN/MICECO
!      Original : 92-04-30

!     Modifications.
!     --------------
!      Modified : 02-03-22 M. Jerczynski : removal of RBELL1 and RBELL2
!      R. El Khatib : 01-08-07 Pruning options
!      Modified : 02-04-11 A. Bogatchev : Adding TCDIS
!      Modified : 03-10-01 C.Moussy : count the number of coupling fields
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      F. Vana and K. YESSAD: diffusion for SLHD + cleanings.
!      K. YESSAD (Aug 2005): calls to SUEHDF and SUELDYNB moved in SUDYN.
!      K. YESSAD (Aug 2005): call to SUEHEL has been removed, the SI scheme
!       is now done like in ARPEGE (Helmholtz equation is solved in the
!       normal mode space).
!      K. Yessad (Jan 2010): remove useless variables.
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      A. Mary (Jan 2012) : remove XKCOEF (useless) and add LESIDG and
!       semi-implicit initialization
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules 
!                              and renamed namelists and functions
!                              O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF
USE YEMDYN   , ONLY : YREDYN
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YEMGEO   , ONLY : TEGEO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEGEO), INTENT(INOUT) :: YDEGEO
TYPE(TGEM) , INTENT(INOUT) :: YDGEM
REAL(KIND=JPRB), POINTER :: TCDIS,RTHRESIDG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

#include "nemdyn.nam.h"

!     ------------------------------------------------------------------


IF (LHOOK) CALL DR_HOOK('SUEDYN',0,ZHOOK_HANDLE)

ASSOCIATE( &
 & LESIDG=>YREDYN%LESIDG, &
 & RSTRET=>YDGEM%RSTRET, &
 & LMRT=>YDEGEO%LMRT)

! Associate variables read in namelist

TCDIS=>YREDYN%TCDIS
RTHRESIDG=>YREDYN%RTHRESIDG

!*       1.    Set default values
!        ------------------------

TCDIS=0.5_JPRB
! RTHRESIDG remains high until LESIDG option has been entirely coded. 
RTHRESIDG=0.5_JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default value and print the final one
!        --------------------------------------------------

CALL POSNAM(NULNAM,'NEMDYN')
READ(NULNAM,NEMDYN)

! * TCDIS:
IF(TCDIS>1.0_JPRB.OR.TCDIS<0.0_JPRB) THEN
  TCDIS = 0.5_JPRB
  WRITE(NULOUT,'('' WRONG VALUE FOR TCDIS '',F5.1,'' TCDIS SET TO 0.5'')') TCDIS
ELSE
  WRITE(NULOUT,'('' TCDIS='',F8.2)') TCDIS
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

LESIDG = (NCONF<900).AND.LMRT.AND.(ABS(RSTRET-1.0_JPRB)>RTHRESIDG)

!     ------------------------------------------------------------------

!*       4.    PRINTINGS
!              ---------

WRITE(NULOUT,*) ''
WRITE(NULOUT,*) '* SUEDYN: Semi-implicit scheme.'
WRITE(NULOUT,FMT='('' LESIDG = '',L2)') LESIDG
WRITE(NULOUT,FMT='('' RTHRESIDG = '',E14.8)') RTHRESIDG

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUEDYN
