SUBROUTINE EJGALFA(LDTOUQ)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR  ,NFLEVG
USE YOMGEM   , ONLY : NBDYSZ
USE YOMSP    , ONLY : SPVOR   ,SPDIV  ,SPT  ,   SPQ
USE YOMJG    , ONLY : LNOQ
USE YEMBICU  , ONLY : EALFA


#ifdef DOC
!**** *EJGALFA* - The analysis increments near to the boundaries are set
!                          to zero

!    Purpose.
!    -------

!    Interface. CALL EJGALFA
!    ----------

!    Implicit arguments :
!    --------------------

!    Explicit arguments :
!    --------------------
!                         LDTOUQ : LOGICAL IF HUMIDITY IS TAKEN INTO
!                                     ACCOUNT OR NOT

!    Method.
!    -------
!             Using the EALFA function for setting zero the increments
!                      at the extension zone



!    Externals: see below.
!    ----------
!                       v
!    Author : G. Gregoric, A. Horanyi   CNRM/GMAP/EXT
!    --------

!    Modifications :
!    ---------------
!    97-12-12 Original
!    ------------------------------------------------------------------
#endif

IMPLICIT NONE


LOGICAL LDTOUQ
REAL_B :: ZREEVOR(NBDYSZ,NFLEVG), ZREEDIV(NBDYSZ,NFLEVG)
REAL_B :: ZREET(NBDYSZ,NFLEVG), ZREEQ(NBDYSZ,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!           In Aladin case, we have to ensure zero increment
!           at boundaries.


!     transformation to GP space

CALL ESPEREESM(NFLSUR,NFLEVG,SPVOR,ZREEVOR)
CALL ESPEREESM(NFLSUR,NFLEVG,SPDIV,ZREEDIV)
CALL ESPEREESM(NFLSUR,NFLEVG,SPT,ZREET)
IF (LDTOUQ .AND. .NOT.LNOQ) THEN
  CALL ESPEREESM(NFLSUR,NFLEVG,SPQ,ZREEQ)
ENDIF

!       Multiply by 1-EALFA to ensure zero
!       increment on boundaries and E zone


DO JROF=1,NBDYSZ
  DO JLEV=1,NFLEVG
    ZREEVOR(JROF,JLEV)=ZREEVOR(JROF,JLEV)*(_ONE_-EALFA(JROF,1))
    ZREEDIV(JROF,JLEV)=ZREEDIV(JROF,JLEV)*(_ONE_-EALFA(JROF,1))
    ZREET(JROF,JLEV)=ZREET(JROF,JLEV)*(_ONE_-EALFA(JROF,2))
    IF (LDTOUQ .AND. .NOT.LNOQ) THEN
      ZREEQ(JROF,JLEV)=ZREEQ(JROF,JLEV)*(_ONE_-EALFA(JROF,3))
    ENDIF
  ENDDO
ENDDO

!          going back .....

CALL EREESPESM(NFLSUR,NFLEVG,SPVOR,ZREEVOR)
CALL EREESPESM(NFLSUR,NFLEVG,SPDIV,ZREEDIV)
CALL EREESPESM(NFLSUR,NFLEVG,SPT,ZREET)

IF (LDTOUQ .AND. .NOT.LNOQ) THEN
  CALL EREESPESM(NFLSUR,NFLEVG,SPQ,ZREEQ)
ENDIF


RETURN
END SUBROUTINE EJGALFA
