SUBROUTINE EJGALFA(LDTOUQ)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLSUR  ,NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPVOR   ,SPDIV  ,SPT  ,   SPQ
USE YEMBICU  , ONLY : EALFA
USE YOM_YGFL , ONLY : YGFL      ,YQ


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
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Bogatchev : 03-10-06 removing LNOQ and light modifications following GFL style
!    ------------------------------------------------------------------
#endif

IMPLICIT NONE


LOGICAL LDTOUQ
REAL_B :: ZREEVOR(NGPTOT,NFLEVG), ZREEDIV(NGPTOT,NFLEVG)
REAL_B :: ZREET(NGPTOT,NFLEVG), ZREEQ(NGPTOT,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF


!     ------------------------------------------------------------------

!           In Aladin case, we have to ensure zero increment
!           at boundaries.


!     transformation to GP space

CALL ESPEREE(NFLSUR,NFLEVG,SPVOR,ZREEVOR)
CALL ESPEREE(NFLSUR,NFLEVG,SPDIV,ZREEDIV)
CALL ESPEREE(NFLSUR,NFLEVG,SPT,ZREET)
IF (LDTOUQ .AND. YQ%LSP) THEN
  CALL ESPEREE(NFLSUR,NFLEVG,SPQ,ZREEQ)
ENDIF

!       Multiply by 1-EALFA to ensure zero
!       increment on boundaries and E zone


DO JROF=1,NGPTOT
  DO JLEV=1,NFLEVG
    ZREEVOR(JROF,JLEV)=ZREEVOR(JROF,JLEV)*(_ONE_-EALFA(JROF,1))
    ZREEDIV(JROF,JLEV)=ZREEDIV(JROF,JLEV)*(_ONE_-EALFA(JROF,1))
    ZREET(JROF,JLEV)=ZREET(JROF,JLEV)*(_ONE_-EALFA(JROF,2))
    IF (LDTOUQ .AND.YQ%LSP) THEN
      ZREEQ(JROF,JLEV)=ZREEQ(JROF,JLEV)*(_ONE_-EALFA(JROF,3))
    ENDIF
  ENDDO
ENDDO

!          going back .....

CALL EREESPE(NFLSUR,NFLEVG,SPVOR,ZREEVOR)
CALL EREESPE(NFLSUR,NFLEVG,SPDIV,ZREEDIV)
CALL EREESPE(NFLSUR,NFLEVG,SPT,ZREET)

IF (LDTOUQ .AND.YQ%LSP) THEN
  CALL EREESPE(NFLSUR,NFLEVG,SPQ,ZREEQ)
ENDIF


RETURN
END SUBROUTINE EJGALFA
