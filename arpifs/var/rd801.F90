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
!        E. Holm    :  97-11-28 - Call to SUSPEC changed (incl. ozone)
!        L. Dragulanescu : 97-05-23 - 3DVAR ALADIN
!        R. El Khatib : 98-04-02 - Cleanup 3DVAR ALADIN
!        P.Smolikova  : 02-09-30 - Interface to SUSPEC for d4 in NH
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFLSUR   ,NSPEC2
USE YOMSP    , ONLY : SP5VOR   ,SP5DIV   ,SP7VOR   ,SP7DIV   ,&
            &SP5T     ,SP5Q     ,SP5O3    ,SP5W     ,SP5S     ,&
            &SP5SPD   ,SP5SVD   ,SP7T     ,SP7Q     ,SP7O3    ,&
            &SP7W     ,SP7S     ,SP7SPD   ,SP7SVD   ,SP5SV    ,&
            &SP7SV    ,SP5SP    ,SP7SP
USE YOMVAR   , ONLY : LTRREF
USE YOMLUN   , ONLY : NULOUT
USE YOMVRTL  , ONLY : L801TL
USE YEMSP    , ONLY : SP5UB    ,SP5VB    ,SP7UB    ,SP7VB


IMPLICIT NONE

REAL_B :: ZSPOR(NSPEC2)
REAL_B :: ZSPVDAUX(NFLSUR,NSPEC2)

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLSPOR


INTERFACE
#include "suspec.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ ACCORDING TO LTRREF THE INPUT FILES
!              ----------------------------------------

LLFIRST=.TRUE.
IF (LTRREF) THEN
  WRITE(NULOUT,*) 'RD801:reading the ICMRF file into spa7 (LTRREF=.T.)'
  LLINOR=.FALSE.
  CALL SUSPEC(LLFIRST,2,SP7VOR,SP7DIV,SP7T,SP7Q,SP7O3,SP7W,SP7S,&
   &SP7SPD,SP7SVD,ZSPVDAUX,SP7SV,SP7SP,ZSPOR,SP7UB,SP7VB,&
   &LLINOR,LLSPOR)
ELSE
  WRITE(NULOUT,*) 'RD801:reading the ICMSHINIT file into spa5 (LTRREF=.T.)'
  WRITE(NULOUT,*) '      and adding spa5=spa5+spa3=forecast+perturb'
  LLINOR=.FALSE.
  CALL SUSPEC(LLFIRST,0,SP5VOR,SP5DIV,SP5T,SP5Q,SP5O3,SP5W,SP5S,&
   &SP5SPD,SP5SVD,ZSPVDAUX,SP5SV,SP5SP,ZSPOR,SP5UB,SP5VB,&
   &LLINOR,LLSPOR)
  IF(L801TL) THEN
    CALL ADD3TO5
    CALL SUSPE0
    IF (LELAM) THEN
      CALL SUESPE0
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RD801
