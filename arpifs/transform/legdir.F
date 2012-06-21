      SUBROUTINE LEGDIR(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF)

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
      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZLEPO(NLED3,0:NLED1)
      REAL ZSIA(0:NLED1,2*KFIELD),ZAIA(0:NLED1,2*KFIELD)
      REAL ZOA(NLED4,2*KFIELD)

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
