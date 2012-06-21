      SUBROUTINE RD801

!**** *RD801*  - reads in the inputs for sensitivity job 801

!     Purpose.
!     --------
!     Read in the input files for sensitivity analysis

!**   Interface.
!     ----------
!        *CALL* *RD801


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Florence Rabier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 93-10-12
!        Modified : 94-03-18 L.Labbe : Orography as dummy argument
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        M. Hamrud  :  95-10-01 - Interface block for SUSPEC
!        L. Dragulanescu : 97-05-23 - 3DVAR ALADIN
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LELAM
      USE YOMDIM   , ONLY : NFLEV    ,NSPEC2
      USE YOMSP    , ONLY : SP5VOR   ,SP5DIV   ,SP7VOR   ,SP7DIV   ,
     &            SP5T     ,SP5Q     ,SP5W     ,SP5S     ,SP5SPD   ,
     &            SP5SVD   ,SP7T     ,SP7Q     ,SP7W     ,SP7S     ,
     &            SP7SPD   ,SP7SVD   ,SP5SV    ,SP7SV    ,SP5SP    ,
     &            SP7SP
      USE YOMVAR   , ONLY : LTRREF
      USE YOMVRTL  , ONLY : L801TL
      USE YEMSP    , ONLY : SP5UB    ,SP5VB    ,SP7UB    ,SP7VB

      IMPLICIT LOGICAL(L)
      REAL ZSPOR(NSPEC2)

      INTERFACE
#include "suspec.h"
      END INTERFACE

      REAL :: ZSP5UB(1:NFLEV), ZSP5VB(1:NFLEV)
      REAL :: ZSP7UB(1:NFLEV), ZSP7VB(1:NFLEV)

!     ------------------------------------------------------------------

!*       1.    READ ACCORDING TO LTRREF THE INPUT FILES
!              ----------------------------------------

      IF(LTRREF)THEN
        IF(LELAM) THEN
          LLSPOR=.FALSE. 
          LLFIRST=.TRUE.
        ENDIF
        LLINOR=.FALSE.
        CALL SUSPEC(LLFIRST,2,SP7VOR,SP7DIV,SP7T,SP7Q,SP7W,SP7S,SP7SV,
     &    SP7SP,ZSPOR,SP7SPD,SP7SVD,ZSP7UB,ZSP7VB,LLINOR,LLSPOR)
        IF(LELAM) THEN 
          DO JLEV = 1, NFLEV
            SP7UB(JLEV) = ZSP7UB(JLEV)
            SP7VB(JLEV) = ZSP7VB(JLEV)
          ENDDO
        ENDIF
      ELSE
        IF(LELAM) THEN
          LLSPOR=.FALSE.
          LLFIRST=.TRUE.
        ENDIF
        LLINOR=.FALSE.
        CALL SUSPEC(LLFIRST,0,SP5VOR,SP5DIV,SP5T,SP5Q,SP5W,SP5S,SP5SV,
     &    SP5SP,ZSPOR,SP5SPD,SP5SVD,ZSP5UB,ZSP5VB,LLINOR,LLSPOR)
        IF(LELAM) THEN
          DO JLEV = 1, NFLEV
            SP5UB(JLEV) = ZSP5UB(JLEV)
            SP5VB(JLEV) = ZSP5VB(JLEV)
          ENDDO
        ENDIF
        IF(L801TL) THEN
          CALL ADD3TO5
          CALL SUSPE0
          IF (LELAM) CALL SUESPE0
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RD801
