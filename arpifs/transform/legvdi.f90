      SUBROUTINE LEGVDI(KM,KMLOC,KFLSUR,KFIELD,PSPVOR,PSPDIV,PREELU,
     &                  PREELV,PLPBUF)

      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSPEC2   ,NTMAX    ,
     &            NLED1    ,NLED3    ,NLED4
      USE YOMLEG   , ONLY : RACTHE
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMGEM   , ONLY : NDGLU    ,NBDYSZ

#ifdef DOC


!**** *LEGVDI* - Direct Legendre transform
!                Compute vorticity and divergence
!     Purpose.
!     --------
!     Compute vorticity and divergence in spectral space from u an v
!     in Fourier space

!**   Interface.
!     ----------
!        *CALL* *LEGVDI(..)*

!        Explicit arguments :
!        --------------------
!           KM                         : zonal wave number
!           KMLOC                      : local numbering of zonal wave number
!           KFLSUR                     : first dimension of spctral arrays
!           KFIELD                     : number of fields to be transformed
!           PSPVOR                     : spectral vorticity (output)
!           PSPDIV                     : spectral divergence(output)
!           PREELU                     : fourier space u wind (input)
!           PREELV                     : fourier space v wind (input)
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
!        Original : 87-10-15  (LEGDIR)
!        Modification : 90-10-15 (LEGVDI) Yves Bouteloup *DMN*
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to UPDSPB
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL PSPVOR(KFLSUR,NSPEC2),       PSPDIV(KFLSUR,NSPEC2)
      REAL PREELU(NBDYSZ,KFIELD),       PREELV(NBDYSZ,KFIELD)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZLEPO(NLED3,0:NLED1),        ZEPSNM(0:NTMAX+2)
      REAL ZSIA(0:NLED1,4*KFIELD),      ZAIA(0:NLED1,4*KFIELD)
      REAL ZOA1(NLED4,4*KFIELD),        ZOA2(NLED4,4*KFIELD)
      REAL ZBUF(1,NDGL)

      INTERFACE
#include "updspb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*        1.    PREPARE LEGENDRE POLYNOMIALS AND EPSNM
!               --------------------------------------

      CALL PRLE2(KM,ZLEPO,PLPBUF)

      CALL PREPSNM(KM,KMLOC,ZEPSNM)
!     ------------------------------------------------------------------

!*       2.    PREPARE THE FIELDS
!              -------------------
      CALL PRFI2BO(KFIELD,KM,ZAIA,ZSIA,PREELU)
      IV=2*KFIELD+1
      CALL PRFI2BO(KFIELD,KM,ZAIA(0,IV),ZSIA(0,IV),PREELV)

!     ------------------------------------------------------------------

!*       3.    DIVIDE U AND V BY A*COS(THETA)
!              ------------------------------

      ISL=NDGNH-NDGLU(KM)+1
      ISL=MAX(1,ISL)

      DO J=1,4*KFIELD
        DO JGL=ISL,NDGNH
          ZAIA(JGL,J)=ZAIA(JGL,J)*RACTHE(JGL)
          ZSIA(JGL,J)=ZSIA(JGL,J)*RACTHE(JGL)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*       4.    LEGENDRE TRANSFORM
!              -------------------

      IFC=4*KFIELD
      CALL LEDIR(KM,IFC,ZAIA,ZSIA,ZOA1,ZLEPO)

!     ------------------------------------------------------------------

!*       5.    COMPUTE VORTICITY DIVERGENCE.
!              -----------------------------

      IU=1
      IV=2*KFIELD+1
      IVOR=1
      IDIV=2*KFIELD+1
      CALL UVTVD(KM,KFIELD,ZEPSNM,ZOA1(1,IU),ZOA1(1,IV),ZOA2(1,IVOR),
     &           ZOA2(1,IDIV))

!     ------------------------------------------------------------------

!*       6.    UPDATE SPECTRAL ARRAY.
!              ----------------------

      CALL UPDSPB(KM,1,KFIELD,ZOA2(1,IVOR),PSPVOR)
      CALL UPDSPB(KM,1,KFIELD,ZOA2(1,IDIV),PSPDIV)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LEGVDI
