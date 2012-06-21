!OPTIONS XOPT(NOEVAL)
SUBROUTINE LWBV15 ( KIDIA,KFDIA,KLON,KLEV &
  &, KMODE,KFLUX,KRAD,KLIM &
  &, PDP,PDT0,PEMIS,PPMB,PTL &
  &, PTAVE &
  &, PCOLC,PFLUC &
  &, PABCU,PBINT,PBSUI,PCTS,PCNTRB,PFDN,PFUP)

!**** *LWBV15*   - COMPUTE PLANCK FUNC., PERF. VERT. INTEGRATION
!****              FROZEN VERSION (CYCLE 15) OF LWBV

!     PURPOSE.
!     --------
!           TO COMPUTE THE PLANCK FUNCTION AND PERFORM THE
!           VERTICAL INTEGRATION. SPLIT OUT FROM LW FOR MEMORY
!           SAVING

!**   INTERFACE.
!     ----------

!        *LWVB15* IS CALLED FROM *LW15*

!        EXPLICIT ARGUMENTS :
!        --------------------
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PDT0   : (KLON)             ; SURFACE TEMPERATURE DISCONTINUITY
! PEMIS  : (KLON)             ; SURFACE EMISSIVITY
! PPMB   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PTAVE  : (KLON,KLEV)       ; TEMPERATURE
! PTL    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!          1. COMPUTES THE PLANCK FUNCTIONS ON THE INTERFACES AND THE
!     GRADIENT OF PLANCK FUNCTIONS IN THE LAYERS.
!          2. PERFORMS THE VERTICAL INTEGRATION DISTINGUISHING THE CON-
!     TRIBUTIONS OF THE ADJACENT AND DISTANT LAYERS AND THOSE FROM THE
!     BOUNDARIES.
!          3. COMPUTES THE CLEAR-SKY COOLING RATES.

!     EXTERNALS.
!     ----------

!          *LWB15*, *LWV15*

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        96-11: Ph. Dandin. Meteo-France
!        ORIGINAL : 89-07-14 BY JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : R
USE YOMLW15  , ONLY : NINT15   ,NUA15
USE YOMRDU15 , ONLY : NUAER15  ,NTRAER15 ,RCDAY15


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLUX
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLIM
INTEGER_M :: KLON
INTEGER_M :: KMODE
INTEGER_M :: KRAD



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

REAL_B :: PDP(KLON,KLEV)&
  &,  PDT0(KLON)        ,PEMIS(KLON)       ,PPMB(KLON,KLEV+1)&
  &,  PTL(KLON,KLEV+1)&
  &,  PTAVE(KLON,KLEV)

REAL_B :: PCOLC(KLON,KLEV), PFLUC(KLON,2,KLEV+1)

REAL_B :: PABCU(KLON,NUA15,3*KLEV+1)&
  &,  PBINT(KLON,KLEV+1)&
  &,  PBSUI(KLON)&
  &,  PCTS(KLON,KLEV), PCNTRB(KLON,KLEV+1,KLEV+1)&
  &,  PFDN(KLON,KLEV+1)&
  &,  PFUP(KLON,KLEV+1)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------
REAL_B :: ZB(KLON,NINT15,KLEV+1)&
  &,  ZBSUR(KLON,NINT15), ZBTOP(KLON,NINT15)&
  &,  ZDBSL(KLON,NINT15,KLEV*2)&
  &,  ZGA(KLON,8,2,KLEV), ZGB(KLON,8,2,KLEV)&
  &,  ZGASUR(KLON,8,2)   , ZGBSUR(KLON,8,2)&
  &,  ZGATOP(KLON,8,2)   , ZGBTOP(KLON,8,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JKL, JL

!     LOCAL REAL SCALARS
REAL_B :: ZDFNET


!     ------------------------------------------------------------------

!*         2.    COMPUTES PLANCK FUNCTIONS
!                -------------------------


CALL LWB15 ( KIDIA,KFDIA,KLON,KLEV,KMODE,KFLUX,KRAD &
 &, PDT0,PTAVE,PTL &
 &, ZB,PBINT,PBSUI,ZBSUR,ZBTOP,ZDBSL &
 &, ZGA,ZGB,ZGASUR,ZGBSUR,ZGATOP,ZGBTOP     )

!     ------------------------------------------------------------------

!*         3.    PERFORMS THE VERTICAL INTEGRATION
!                ---------------------------------


CALL LWV15 ( KIDIA,KFDIA,KLON,KLEV,KMODE,KFLUX,KRAD &
  &, NUAER15,NTRAER15 &
  &, KLIM &
  &, PABCU,ZB,PBINT,PBSUI,ZBSUR,ZBTOP,ZDBSL,PEMIS,PPMB,PTAVE &
  &, ZGA,ZGB,ZGASUR,ZGBSUR,ZGATOP,ZGBTOP &
  &, PCNTRB,PCTS,PCOLC,PFLUC                     )

DO JK = 1 , KLEV+1
  DO JL = KIDIA,KFDIA
    PFDN(JL,JK) = PFLUC(JL,2,JK)
    PFUP(JL,JK) = PFLUC(JL,1,JK)
  ENDDO
ENDDO


DO JKL = 1 , KLEV
  JK = KLEV+1 - JKL
  DO JL = KIDIA,KFDIA
    ZDFNET = PFLUC(JL,1,JK+1) + PFLUC(JL,2,JK+1)&
     &-PFLUC(JL,1,JK  ) - PFLUC(JL,2,JK  )
    PCOLC(JL,JK) = RCDAY15 * ZDFNET / PDP(JL,JKL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LWBV15
