SUBROUTINE SUEJK

!**** *SUEJK*  - Initialize Jk handling, plus basic tests

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUEJK

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See purpose above

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------

!     Author.
!     -------
!        Vincent Guidard & Claude Fischer *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original :    01-Apr-2004
!        B Chapnik: 03-Jun-08 introduction of different tuning parameters ALPHAKVOR, DIV, ETC...
!                             and tuning coef. array ZALPHAK
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed namelist
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YEMJK    , ONLY : LEJK     ,NSMAXJK, &
& ALPHAKT, ALPHAKQ, ALPHAKVOR, ALPHAKDIV, ALPHAKP, &
& PRESINFJK, PRESUPJK
USE YOMVAR   , ONLY : L3DFGAT
USE YOMCT0   , ONLY : NCONF    ,LELAM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "nemjk.nam.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEJK',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

WRITE(NULOUT,*) ' *** SUEJK : SETUP Jk Term in  LAM 3DVAR'

!     2. READ NAMELIST AND CHECK CONSISTENCY
!     --------------------------------------

LEJK=.FALSE.
NSMAXJK=12
ALPHAKT = 1.0_JPRB
ALPHAKVOR = 1.0_JPRB
ALPHAKDIV = 1.0_JPRB
ALPHAKQ = 1.0_JPRB
ALPHAKP = 1.0_JPRB
PRESINFJK=105000.0_JPRB
PRESUPJK=105000.0_JPRB
CALL POSNAM(NULNAM,'NEMJK')
READ(NULNAM,NEMJK)

IF (LEJK) THEN
  IF (PRESUPJK > PRESINFJK) CALL ABOR1('PRESUPJK>PRESINFJK, CHECK NAMELIST')

  WRITE(NULOUT,*) 'LEJK switched on'
  WRITE(NULOUT,*) 'Jk truncation :',NSMAXJK
  WRITE(NULOUT,*) 'Jk weight  for temperature   :',ALPHAKT
  WRITE(NULOUT,*) 'Jk weight  for vorticity   :',ALPHAKVOR
  WRITE(NULOUT,*) 'Jk weight  for divergence   :',ALPHAKDIV
  WRITE(NULOUT,*) 'Jk weight  for humidity   :',ALPHAKQ
  WRITE(NULOUT,*) 'JK activated above press. level', PRESINFJK
  WRITE(NULOUT,*) 'JK fully active above pressure level',PRESUPJK

  IF (.NOT.LELAM) CALL ABOR1('Jk is only meaningful in a LAM'  // &
    & ' for the time being')
  IF (NCONF/100 == 8) THEN
    CALL ABOR1('NCONF/100 == 8 NOT SUPPORTED WITH LEJK')
  ENDIF
  IF (L3DFGAT) CALL ABOR1('L3DFGAT NOT SUPPORTED WITH LEJK')
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEJK',1,ZHOOK_HANDLE)
END SUBROUTINE SUEJK
