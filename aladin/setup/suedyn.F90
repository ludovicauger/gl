SUBROUTINE SUEDYN

!**** *SUEDYN*   - Initialize constants and control for the dynamics
!                          for ALADIN
!     Purpose.
!     --------
!           Initialize YEMDYN, the common that controls the
!           dynamics of the model.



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

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LRUBC    ,NSTOP    ,LFPART2
USE YOMCST   , ONLY : RD       ,RCVD     ,RKAPPA   ,RPI
USE YOMDIM   , ONLY : NSMAX    ,NFLEVG
USE YOMDYN   , ONLY : TSTEP    ,SITIME   ,RTEMRB   ,NRUBC
USE YEMDYN   , ONLY : NEFRCL   ,TEFRCL   ,XKCOEF   ,HDRUBC,  TCDIS, NDIMCPL
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMGEM   , ONLY : VBH      ,VAH      ,RSTRET
USE YEMGEO   , ONLY : ELX      ,ELY
USE YEMLAP   , ONLY : NCPLN    ,NPNE
USE YOMINI   , ONLY : NEINI

USE YOM_YGFL , ONLY : YGFL,YGFLC

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JM, JN, NTRUN, ICPL, JFL

!     LOCAL REAL SCALARS
REAL_B :: ZDELTA, ZDIV, ZEPS, ZJM, ZJN, ZPRETP, ZREM, ZXXX


#include "nemdyn.h"

!     ------------------------------------------------------------------
!*    1. Set default values
!        ------------------
TEFRCL=TSTEP
HDRUBC=_ZERO_
TCDIS=_HALF_

!     ------------------------------------------------------------------
!*    2. Modify default value and print the final one
!        --------------------------------------------
CALL POSNAM(NULNAM,'NEMDYN')
READ(NULNAM,NEMDYN)

IF(TCDIS>_ONE_.OR.TCDIS<_ZERO_) THEN
 TCDIS = _HALF_
 WRITE(NULOUT,'('' WRONG VALUE FOR TCDIS '',F5.1,'' TCDIS SET TO 0.5'')') TCDIS
ELSE
 WRITE(NULOUT,'('' TCDIS='',F8.2)') TCDIS
ENDIF

ZEPS=1.E-12_JPRB

IF (TSTEP > ZEPS) THEN
  ZDIV = TEFRCL/TSTEP
  ZREM = ZDIV - REAL(NINT(ZDIV),JPRB)
! 1 second/coupling-interval error is tolerated 
  IF(ABS(ZREM) >= 1._JPRB/TSTEP) THEN
    WRITE(UNIT=NULOUT,FMT='('' TEFRCL MUST BE A MULTIPLE '',''OF TSTEP'')')
    CALL ABOR1
  ELSE
    NEFRCL=NINT(TEFRCL/TSTEP)
  ENDIF
ELSE
  NEFRCL=1
ENDIF

HDRUBC=MAX(_ZERO_,HDRUBC)

WRITE(UNIT=NULOUT,FMT='(''TEFRCL = '',F15.1)') TEFRCL
IF (NRUBC == 2) THEN
  WRITE(UNIT=NULOUT,FMT='('' HDRUBC = '',E15.2)') HDRUBC
ENDIF

! Test number coupling fields
ICPL=0
DO JFL=1,YGFL%NUMFLDS
  IF (YGFLC(JFL)%LCOUPLING) THEN
  ICPL=ICPL+1
  ENDIF
ENDDO
NDIMCPL=ICPL  

!     ------------------------------------------------------------------

!*       3.    SOLVE INVERSE HELMHOLTZ EQUATION
!              --------------------------------

IF (NFLEVG > 1 .AND. ((NSTOP > 0 .OR. NEINI > 0) .AND. .NOT.LFPART2)) THEN
  SITIME=-1
  CALL SUEHEL(0)
ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

CALL SUEHDF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE RADIATIVE UPPER BDY CONDICITON COEFF.
!              ------------------------------------------------

IF (LRUBC) THEN
  IF ((ABS(VBH(0)) > ZEPS).OR.(ABS(VBH(1)) > ZEPS)) THEN
    WRITE(NULOUT,*) 'VBH(0) /= 0..OR.VBH(1) /= 0 IS IN ',&
     &'CONTRADICTION WITH UPPER BOUNDARY CONDITION (LRUBC)'
    CALL ABOR1('SUEDYN : ABOR1 CALLED')
  ENDIF
  ZDELTA=_TWO_+RCVD/RD
  ZPRETP=(VAH(1)*(_TWO_+ZDELTA**2)-&
   &SQRT(VAH(1)**2*(_TWO_+ZDELTA**2)**2-4._JPRB*VAH(1)**2))*_HALF_
  ZXXX=_TWO_*ZPRETP*RPI      *RSTRET/(RKAPPA *RD    *RTEMRB)**_HALF_
  DO JN=0,NSMAX
    ZJN=REAL(JN,JPRB)/ELY
    DO JM=0,NCPLN(JN)-1
      ZJM=REAL(JM,JPRB)/ELX
      XKCOEF(NPNE(JN)+JM)=-ZXXX*(ZJM**2+ZJN**2)**_HALF_
    ENDDO
  ENDDO
ENDIF
RETURN
END SUBROUTINE SUEDYN
