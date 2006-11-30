SUBROUTINE EJGALFA(LDTOUQ)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLSUR  ,NFLEVG
USE YOMGEM   , ONLY : NGPTOT
USE YOMSPJB  , ONLY : SPVORJB ,SPDIVJB,SPTJB,   SPQJB
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO
USE YOMGRB   , ONLY : NGRBQ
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
!    R. El Khatib : 01-12-06 Cleaning sm variables
!    A. Bogatchev : 03-10-06 removing LNOQ and light modifications following GFL style
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!    ------------------------------------------------------------------
#endif

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDTOUQ 
REAL(KIND=JPRB) :: ZREEVOR(NGPTOT,NFLEVG), ZREEDIV(NGPTOT,NFLEVG)
REAL(KIND=JPRB) :: ZREET(NGPTOT,NFLEVG), ZREEQ(NGPTOT,NFLEVG)

LOGICAL         :: LLQINJB
INTEGER(KIND=JPIM) :: JLEV, JROF, JFIELD
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ereespe.intfb.h"
#include "esperee.intfb.h"

!     ------------------------------------------------------------------

!!determine if Q in JB (no more YQ%LSPJB)

DO JFIELD=1,N_SPJB_VARS
IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) LLQINJB=SPJB_VARS_INFO(JFIELD)%L_IN_SPGFL
ENDDO


!           In Aladin case, we have to ensure zero increment
!           at boundaries.

!     transformation to GP space

IF (LHOOK) CALL DR_HOOK('EJGALFA',0,ZHOOK_HANDLE)
CALL ESPEREE(NFLSUR,NFLEVG,SPVORJB,ZREEVOR)
CALL ESPEREE(NFLSUR,NFLEVG,SPDIVJB,ZREEDIV)
CALL ESPEREE(NFLSUR,NFLEVG,SPTJB,ZREET)
IF (LDTOUQ .AND. LLQINJB) THEN
  CALL ESPEREE(NFLSUR,NFLEVG,SPQJB,ZREEQ)
ENDIF

!       Multiply by 1-EALFA to ensure zero
!       increment on boundaries and E zone

DO JROF=1,NGPTOT
  DO JLEV=1,NFLEVG
    ZREEVOR(JROF,JLEV)=ZREEVOR(JROF,JLEV)*(1.0_JPRB-EALFA(JROF,1))
    ZREEDIV(JROF,JLEV)=ZREEDIV(JROF,JLEV)*(1.0_JPRB-EALFA(JROF,1))
    ZREET(JROF,JLEV)=ZREET(JROF,JLEV)*(1.0_JPRB-EALFA(JROF,2))
    IF (LDTOUQ .AND. LLQINJB) THEN
      ZREEQ(JROF,JLEV)=ZREEQ(JROF,JLEV)*(1.0_JPRB-EALFA(JROF,3))
    ENDIF
  ENDDO
ENDDO

!          going back .....

CALL EREESPE(NFLSUR,NFLEVG,SPVORJB,ZREEVOR)
CALL EREESPE(NFLSUR,NFLEVG,SPDIVJB,ZREEDIV)
CALL EREESPE(NFLSUR,NFLEVG,SPTJB,ZREET)

IF (LDTOUQ .AND. LLQINJB) THEN
  CALL EREESPE(NFLSUR,NFLEVG,SPQJB,ZREEQ)
ENDIF

IF (LHOOK) CALL DR_HOOK('EJGALFA',1,ZHOOK_HANDLE)
END SUBROUTINE EJGALFA
