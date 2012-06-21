SUBROUTINE LEGINV(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF)

!**** *LEGINV* - Inverse Legendre transform

!     Purpose.
!     --------
!     Inverse Legendre transform

!**   Interface.
!     ----------
!        *CALL* *LEGINV(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF)

!        Explicit arguments :
!        --------------------
!           KM                         : zonal wave number
!           KFLSUR                     : first dimension of PSPEC
!           KFIELD                     : number of fields to be transformed
!           PSPEC(KFLSUR,NSPEC2)       : spectral input array
!           PREEL(NBDYSZ,KFIELD)       : fourier output array
!           PLPBUF(NBLIOLP,NIOBFLP)    : IO buffer

!        Implicit arguments :
!        --------------------
!        None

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to PRFI1B
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of dummy argument LDPOLE, and code under LDPOLE.
!         - removal of calls to LTPOLS.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NSPEC2   ,NLEI1    ,NLEI3    ,NLEI4
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR
INTEGER_M :: KM


REAL_B :: PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: ZLEPO(0:NLEI3,NLEI4)
REAL_B :: ZIA(NLEI1,2*KFIELD)
REAL_B :: ZSOA(0:NLEI3,2*KFIELD),ZAOA(0:NLEI3,2*KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC, IFIRST, ILAST


INTERFACE
#include "prfi1b.h"
END INTERFACE

!     ------------------------------------------------------------------

!*        1.    LEGENDRE POLYNOMIALS.
!               ---------------------

CALL PRLE1(KM,ZLEPO,PLPBUF)
!     ------------------------------------------------------------------

!*       2.    PREPARE THE FIELDS.
!              -------------------

IFIRST=1
ILAST=KFIELD
CALL PRFI1B(KM,ZIA(1,1),PSPEC,IFIRST,ILAST)

!     ------------------------------------------------------------------

!*       3.    LEGENDRE TRANSFORM.
!              -------------------

IFC=2*KFIELD
CALL LEINV(KM,IFC,ZIA,ZAOA,ZSOA,ZLEPO)

!     ------------------------------------------------------------------

!*       4.    SYMMETRIC/ANTISYMMETRIC RECOMBINATION.
!              --------------------------------------

CALL ASRE1BO(KFIELD,KM,ZAOA,ZSOA,PREEL)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LEGINV
