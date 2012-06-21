      SUBROUTINE LEGINV(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF,LDPOLE)

!**** *LEGINV* - Inverse Legendre transform

!     Purpose.
!     --------
!     Inverse Legendre transform

!**   Interface.
!     ----------
!        *CALL* *LEGINV(KM,KFLSUR,KFIELD,PSPEC,PREEL,PLPBUF,LDPOLE)

!        Explicit arguments :
!        --------------------
!           KM                         : zonal wave number
!           KFLSUR                     : first dimension of PSPEC
!           KFIELD                     : number of fields to be transformed
!           PSPEC(KFLSUR,NSPEC2)       : spectral input array
!           PREEL(NBDYSZ,KFIELD)       : fourier output array
!           PLPBUF(NBLIOLP,NIOBFLP)    : IO buffer
!           LDPOLE                     : true if pole point requested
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
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NSPEC2   ,NLEI1    ,NLEI3    ,
     &            NLEI4
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL(L)
      REAL PSPEC(KFLSUR,NSPEC2),PREEL(NBDYSZ,KFIELD)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZLEPO(0:NLEI3,NLEI4)
      REAL ZIA(NLEI1,2*KFIELD)
      REAL ZSOA(0:NLEI3,2*KFIELD),ZAOA(0:NLEI3,2*KFIELD)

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

!*       3.2   POLE COMPUTATIONS.
      IF(LDPOLE) THEN
        IF(KM.EQ.0) THEN
          DO JF=1,KFIELD
            DO J=0,NLOEN(0)+2
              PREEL(J+NSTAGP(0),JF)      = 0.0
              PREEL(J+NSTAGP(NDGL+1),JF) = 0.0
            ENDDO
          ENDDO
          DO JF=1,KFIELD
            CALL LTPOLS(1,1,ZIA(1,2*JF-1),PREEL(1+NSTAGP(0),JF),
     &                  PREEL(1+NSTAGP(NDGL+1),JF))
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    SYMMETRIC/ANTISYMMETRIC RECOMBINATION.
!              --------------------------------------

      CALL ASRE1BO(KFIELD,KM,ZAOA,ZSOA,PREEL)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LEGINV
