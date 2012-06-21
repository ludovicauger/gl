SUBROUTINE LEGDIR(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NLED1    ,NLED3    ,NLED4
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMGEM   , ONLY : NBDYSZ

#ifdef DOC

!**** *LEGDIR* - Direct Legendre transform

!     Purpose.
!     --------
!     Direct Legendre transform

!**   Interface.
!     ----------
!        *CALL* *LEGDIR(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF)

!        Explicit arguments :
!        --------------------
!           KM                         : ZONAL WAVE NUMBER
!           KFLSUR                     : first dimension of PSPEC
!           KFIELD                     : NUMBER OF FIELDS TO BE TRANSFORMED
!           PSPEC                      : SPECTRAL ARRAY (output)
!           PREEL                      : FOURIER ARRAY (input)
!           PLPBUF                     : IO BUFFER
!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.     PRLE2  - prepare Legendre polonomials
!     ----------     PRFI2B - prepare input arrays
!                    LEDIR  - transform
!                    UPDSPB - update spectral array
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to UPDSPB
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR
INTEGER_M :: KM


REAL_B :: PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZLEPO(NLED3,0:NLED1)
REAL_B :: ZSIA(0:NLED1,2*KFIELD),ZAIA(0:NLED1,2*KFIELD)
REAL_B :: ZOA(NLED4,2*KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC


INTERFACE
#include "updspb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*        1.    PREPERE LEGENDRE POLYNOMIALS.
!               -----------------------------

CALL PRLE2(KM,ZLEPO,PLPBUF)
!     ------------------------------------------------------------------

!*       2.    PREPARE THE FIELDS.
!              -------------------

CALL PRFI2BO(KFIELD,KM,ZAIA,ZSIA,PREEL)
!     ------------------------------------------------------------------

!*       3.    LEGENDRE TRANSFORM.
!              -------------------

IFC=2*KFIELD
CALL LEDIR(KM,IFC,ZAIA,ZSIA,ZOA,ZLEPO)
!     ------------------------------------------------------------------

!*       4.    UPDATE SPECTRAL ARRAY.
!              ----------------------

CALL UPDSPB(KM,1,KFIELD,ZOA,PSPEC)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LEGDIR
