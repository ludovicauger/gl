SUBROUTINE VERDISINT(YDVFE,CDOPER,CDBC,KPROMA,KSTART,KPROF,KFLEV,PIN,POUT,KBC)

!**** *VERDISINT*   VERtical DIScretization -
!                INTerface for finite element type vertical operations:
!                derivative or integral

!     Purpose.
!     --------
!          This subroutine prepares an interface to VERINT
!          computing vertical integral with respect to eta
!          and VERDER computing vertical derivative with 
!          respect to eta of a function given at full or 
!          half model levels using a general scheme.

!**   Interface.
!     ----------
!        *CALL* *VERDISINT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDOPER    - type of integral or derivative applied:
!                      'ITOP' - integral from top
!                      'IBOT' - integral from bottom
!                      'INGW' - invertible integral operator
!                      'HDER' - first derivative at half levels
!                      'FDER' - first derivative on full levels
!                      'DDER' - second derivative on full levels
!                      'DEGW' - invertible derivative operator
!          CDBC      - boundary conditions used ('00','01','10','11', 
!                      first digit for top, second digit for bottom,
!                      0 for value prescribed, 1 for derivative prescribed)
!          KPROMA    - horizontal dimension.
!          KSTART    - first element of work.
!          KPROF     - depth of work.
!          KFLEV     - vertical dimension for array PIN.
!          PIN       - input field
!        OPTIONAL:
!          KBC       - determine the definition of boundary conditions used;
!                      KBC=NVFE_DERBC/INTBC if not present

!        OUTPUT: 
!          POUT      - integral or derivative of PIN according to CDOPER

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        none

!     Reference.
!     ----------

!     Author.
!     -------
!        P. Smolikova (CHMI/LACE/ALADIN)

!     Modifications.
!     --------------
!        Original : Sep 2017
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVER   ,ONLY : LVERTFE, NVFE_DERBC, NVFE_INTBC
USE YOMLUN    ,ONLY : NULERR
USE YOMVERT   ,ONLY : TVFE

!     ---------------------------------------------------------------------------

IMPLICIT NONE
TYPE(TVFE)        ,INTENT(IN)    :: YDVFE
CHARACTER(LEN=4)  ,INTENT(IN)    :: CDOPER
CHARACTER(LEN=2)  ,INTENT(IN)    :: CDBC
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(KPROMA,0:KFLEV+1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(KPROMA,KFLEV+1) 
INTEGER(KIND=JPIM),OPTIONAL,INTENT(IN) :: KBC

!     ------------------------------------------------------------------

CHARACTER(LEN=15)  :: CLOPER
INTEGER(KIND=JPIM) :: IFLEV_IN, IFLEV_OUT, IND, ITYPE, IBC
REAL(KIND=JPRB)    :: ZIN(KPROMA,0:KFLEV+1)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

REAL(KIND=JPRB),ALLOCATABLE :: ZOPER(:,:) 

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "verder.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('VERDISINT',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IF(.NOT.LVERTFE) CALL ABOR1(' ! LVERTFE=.F. IN VERDISINT !!!')

IF (PRESENT(KBC)) THEN
  IBC=KBC
ELSEIF (CDOPER=='INGW'.OR.CDOPER=='ITOP'.OR.CDOPER=='IBOT') THEN
  IBC=NVFE_INTBC
ELSEIF (CDOPER=='DEGW'.OR.CDOPER=='FDER'.OR.CDOPER=='HDER'.OR.CDOPER=='DDER') THEN
  IBC=NVFE_DERBC
ENDIF

IF (IBC > 3) THEN
  WRITE(NULERR,*) 'VERDISINT: IBC=',IBC,' MAY NOT BE USED'
  CALL ABOR1(' VERDISINT: ABOR1 CALLED')
ENDIF

!*   1. Set operator size according to boundary conditions applied
!    --------------------------------------------------------------

!*   1.1 Vertical integral
!    ---------------------
IF (CDOPER=='INGW') THEN
  IND=0
  IFLEV_IN = KFLEV+1
  IFLEV_OUT = KFLEV+1
  IF (IBC==0) THEN
    ITYPE=1
  ELSE
    ITYPE=0
  ENDIF
ELSEIF (CDOPER=='ITOP') THEN
  IND=1
  IFLEV_IN = KFLEV
  IFLEV_OUT = KFLEV+1
  ITYPE=0
ELSEIF (CDOPER=='IBOT') THEN
  IND=1
  IFLEV_IN = KFLEV
  IFLEV_OUT = KFLEV+1
  ITYPE=1
ENDIF
IF (CDOPER=='INGW'.OR.CDOPER=='ITOP'.OR.CDOPER=='IBOT') THEN
  IF (IBC==1.OR.IBC==3) THEN
    IND=0
    IFLEV_IN = KFLEV+2
  ENDIF
ENDIF

!*   1.2 Vertical derivative
!    -----------------------
IF (CDOPER=='DEGW') THEN
  IF (IBC==1 .OR. IBC==3) THEN
    IFLEV_IN = KFLEV+2
  ELSE
    IFLEV_IN = KFLEV+1
  ENDIF
  IND=0
  IFLEV_OUT = KFLEV+1
ELSEIF (CDOPER=='HDER') THEN
  IF (IBC==1 .OR. IBC==3) THEN
    IND=0
    IFLEV_IN = KFLEV+2
  ELSE
    IND=1
    IFLEV_IN = KFLEV
  ENDIF
  IFLEV_OUT = KFLEV+1
ELSEIF (CDOPER=='FDER'.OR.CDOPER=='DDER') THEN
  IF (IBC==1 .OR. IBC==3) THEN
    IND=0
    IFLEV_IN = KFLEV+2
  ELSE
    IND=1
    IFLEV_IN = KFLEV
  ENDIF
  IFLEV_OUT = KFLEV
ENDIF

     
!*   1.3 Rewrite for special cases
!    -----------------------------
IF (CDBC=='00') THEN
  IND=0
  IFLEV_IN = KFLEV+2
ENDIF

ALLOCATE(ZOPER(IFLEV_OUT,IND:IFLEV_IN))

!*   2. Set operator according to boundary conditions applied
!    --------------------------------------------------------

!*   2.1 Vertical integral
!    ---------------------
IF (CDOPER=='INGW') THEN

  IF (IBC==0) THEN
    ZOPER = YDVFE%RINTE
    CLOPER='RINTE'
  ELSE
    ZOPER = YDVFE%RINTGW
    CLOPER='RINTGW'
  ENDIF

ELSEIF (CDOPER=='ITOP'.OR.CDOPER=='IBOT') THEN

  IF (IBC==0) THEN
    ZOPER = YDVFE%RINTE
    CLOPER='RINTE'
  ELSEIF (IBC==1.OR.IBC==3) THEN
    IF (CDBC=='00') THEN
      ZOPER = YDVFE%RINTBF00
      CLOPER='RINTBF00'
    ELSE
      ZOPER = YDVFE%RINTBF11 
      CLOPER='RINTBF11'
      ZIN(:,0)=0.0_JPRB
      ZIN(:,KFLEV+1)=0.0_JPRB
    ENDIF
  ELSEIF (IBC==2) THEN
    IF (CDBC=='00') THEN
      ZOPER = YDVFE%RINTBF00
      CLOPER='RINTBF00'
    ELSE
      ZOPER = YDVFE%RINTBF11_IMPL
      CLOPER='RINTBF11_IMPL'
      ZIN(:,0)=0.0_JPRB
      ZIN(:,KFLEV+1)=0.0_JPRB
    ENDIF
  ENDIF

ENDIF
ZIN(:,1:KFLEV)=PIN(:,1:KFLEV)

!*   2.2 Vertical derivative
!    -----------------------

IF (CDOPER=='DEGW') THEN

  ZOPER = YDVFE%RDERGW
  CLOPER='RDERGW'

ELSEIF (CDOPER=='HDER') THEN

  ZOPER = YDVFE%RDERBH00
  CLOPER='RDERBH00'
  IF (CDBC=='01') THEN
    IF (IBC==2) THEN
      ZOPER = YDVFE%RDERBH01_IMPL
      CLOPER='RDERBH01_IMPL'
    ELSEIF (IBC==3) THEN
      ZOPER = YDVFE%RDERBH01 
      CLOPER='RDERBH01'
    ELSE
      WRITE(NULERR,*) 'VERDISINT: HDER NOT IMPLEMENTED &
       & FOR CDBC=',CDBC,' AND IBC=',IBC
      CALL ABOR1(' VERDISINT: ABOR1 CALLED')
    ENDIF
  ELSEIF (CDBC/='00') THEN
    WRITE(NULERR,*) 'VERDISINT: HDER NOT IMPLEMENTED &
     & FOR CDBC=', CDBC
    CALL ABOR1(' VERDISINT: ABOR1 CALLED')
  ENDIF

ELSEIF (CDOPER=='FDER') THEN

  IF (IBC==0) THEN
    ZOPER = YDVFE%RDERI 
    CLOPER='RDERI'
  ELSEIF (IBC==1.OR.IBC==3) THEN
    IF (CDBC=='00') THEN
      ZOPER = YDVFE%RDERBF00
      CLOPER='RDERBF00'
    ELSEIF (CDBC=='01') THEN
      ZOPER = YDVFE%RDERBF01
      CLOPER='RDERBF01'
    ELSEIF (CDBC=='10') THEN
      ZOPER = YDVFE%RDERBF10
      CLOPER='RDERBF10'
    ELSEIF (CDBC=='11') THEN
      ZOPER = YDVFE%RDERBF11
      CLOPER='RDERBF11'
    ENDIF
  ELSEIF (IBC==2) THEN
    IF (CDBC=='00') THEN
      WRITE(NULERR,*) 'VERDISINT: RDERBF00_IMPL NOT DEFINED IN SUVERTFE!!'
      CALL ABOR1(' VERDISINT: ABOR1 CALLED')
    ELSEIF (CDBC=='01') THEN
      ZOPER = YDVFE%RDERBF01_IMPL
      CLOPER='RDERBF01_IMPL'
    ELSEIF (CDBC=='10') THEN
      ZOPER = YDVFE%RDERBF10_IMPL
      CLOPER='RDERBF10_IMPL'
    ELSEIF (CDBC=='11') THEN
      ZOPER = YDVFE%RDERBF11_IMPL
      CLOPER='RDERBF11_IMPL'
    ENDIF
  ENDIF

ELSEIF (CDOPER=='DDER') THEN

  IF (IBC==0) THEN
    ZOPER = YDVFE%RDDERI
    CLOPER='RDDERI'
  ELSEIF (IBC==1) THEN
    IF (CDBC=='00') THEN
      ZOPER = YDVFE%RDDERI
      CLOPER='RDDERI'
    ELSEIF (CDBC=='01') THEN
      ZOPER = YDVFE%RDDERBF01
      CLOPER='RDDERBF01'
    ELSE
      WRITE(NULERR,*) 'VERDISINT: WRONG BOUNDARY CONDITIONS USED.'
      WRITE(NULERR,*) 'VERDISINT: ONLY RDDERI OR RDDERBF01 FOR IBC=',IBC
      CALL ABOR1(' VERDISINT: ABOR1 CALLED')
    ENDIF
  ELSEIF (IBC==2) THEN
    IF (CDBC=='11') THEN
      ZOPER = YDVFE%RDDERBF11_IMPL
      CLOPER='RDDERBF11_IMPL'
    ELSE
      WRITE(NULERR,*) 'VERDISINT: WRONG BOUNDARY CONDITIONS USED.'
      WRITE(NULERR,*) 'VERDISINT: ONLY RDDERBF11_IMPL FOR IBC == 2!!'
      CALL ABOR1(' VERDISINT: ABOR1 CALLED')
    ENDIF
  ELSEIF (IBC==3) THEN
    IF (CDBC=='11') THEN
      ZOPER = YDVFE%RDDERBF11 
      CLOPER='RDDERBF11'
    ELSEIF (CDBC=='01') THEN
      ZOPER = YDVFE%RDDERBF01
      CLOPER='RDDERBF01'
    ELSE
      WRITE(NULERR,*) 'VERDISINT: WRONG BOUNDARY CONDITIONS USED.'
      WRITE(NULERR,*) 'VERDISINT: ONLY RDDERBF01 OR RDDERBF11 FOR &
       & IBC=',IBC
      CALL ABOR1(' VERDISINT: ABOR1 CALLED')
    ENDIF
  ENDIF

ENDIF

!*   3. Apply the required operation
!    --------------------------------

IF (CDOPER=='INGW'.OR.CDOPER=='ITOP'.OR.CDOPER=='IBOT') THEN
  CALL VERINT(KPROMA,KSTART,KPROF,IFLEV_IN,IFLEV_OUT,ZOPER,ZIN(:,IND),POUT,ITYPE)
ELSEIF (CDOPER=='DEGW'.OR.CDOPER=='FDER'.OR.CDOPER=='HDER'.OR.CDOPER=='DDER') THEN
  CALL VERDER(KPROMA,KSTART,KPROF,IFLEV_IN,IFLEV_OUT,ZOPER,PIN(:,IND),POUT)
ELSE 
  WRITE(NULERR,*) 'VERDISINT: UNKNOWN CDOPER=', CDOPER
  CALL ABOR1(' VERDISINT: ABOR1 CALLED')
ENDIF

IF (ALLOCATED(ZOPER)) DEALLOCATE(ZOPER)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('VERDISINT',1,ZHOOK_HANDLE)
END SUBROUTINE VERDISINT
