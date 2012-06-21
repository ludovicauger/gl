SUBROUTINE ECOPTRA(CDCONF)

!**** *ECOPTRA*  - copies the trajectory of the model
!                     the mean for ALADIN
!     Purpose.
!     --------
!     Copy the trajectory

!**   Interface.
!     ----------
!        *CALL* *ECOPTRA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The additional state variables (the means
!                                 of u and v) of the ALADIN model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!      ALADIN internal documentation around TL and AD

!     Author.
!     -------
!           Andras Horanyi CNRM/GMAP/EXT (based on COPTRA)

!     Modifications.
!     --------------
!        Original : 95-07-19
!        Modified : 97-05-23 L.Dragulanescu  -for conf. 801 with L801TL
!        Modified : 99-11-05 C.Fischer - remove Matsuno
!        Modified : 01-11-22 A.Bogatchev - fixed bug in calling form CNT3
!    R. El Khatib : 01-12-06 Cleaning sm variables
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NSTART   ,NSTOP
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG
USE YEMSP    , ONLY : SPA1     ,SP5A1    ,SP7A1
USE YEMSPT   , ONLY : SPA1T
USE YEMSPT7  , ONLY : SPA1T7
USE YOMVAR   , ONLY : LTRREF
USE YOMNMIA  , ONLY : NITNMI


IMPLICIT NONE


CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JVAR ,ISTEP


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY IN CORE.
!              -------------------------

IF(NSTEP==-999) THEN
 ISTEP=NSTART-NITNMI
ELSE
 ISTEP=NSTEP
ENDIF
IF(.NOT.LTRREF)THEN
  IF(CDCONF == 'T')THEN

!*       1.1   COPY SPECTRAL MEAN FIELDS
    DO JVAR=1,2
      DO JLEV=1,NFLEVG
        SPA1T(JLEV,JVAR,ISTEP)=SPA1(JLEV,JVAR)
      ENDDO
    ENDDO

!     ------------------------------------------------------------------

!*       2.    READ TRAJECTORY IN CORE.
!              ------------------------

  ELSEIF(CDCONF == 'B'.OR.CDCONF == 'V')THEN
    DO JVAR=1,2
      DO JLEV=1,NFLEVG
        SP5A1(JLEV,JVAR)=SPA1T(JLEV,JVAR,ISTEP)
      ENDDO
    ENDDO
  ENDIF
!     ------------------------------------------------------------------

ELSE
!*       3.    WRITE Reference (needed for Jb) IN CORE.
!              ----------------------------------------

  IF(CDCONF == 'T')THEN
    DO JVAR=1,2
      DO JLEV=1,NFLEVG
        SPA1T7(JLEV,JVAR,ISTEP)=SPA1(JLEV,JVAR)
      ENDDO
    ENDDO

!     ------------------------------------------------------------------

!*       4.    Read Reference (needed for Jb) IN CORE.
!              ----------------------------------------

  ELSEIF(CDCONF == 'B')THEN
!C
    DO JVAR=1,2
      DO JLEV=1,NFLEVG
        SP7A1(JLEV,JVAR)=SPA1T7(JLEV,JVAR,ISTEP)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------



RETURN
END SUBROUTINE ECOPTRA
