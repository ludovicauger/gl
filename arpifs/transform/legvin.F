      SUBROUTINE LEGVIN(KM,KMLOC,KFLSUR,KFIELD,PSPVOR,PSPDIV,PREELU,
     &                  PREELV,PLPBUF,LDPOLE)


      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NSPEC2   ,NTMAX    ,
     &            NLEI1    ,NLEI3    ,NLEI4
      USE YOMLEG   , ONLY : RACTHE
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMGEM   , ONLY : NLOEN    ,NDGLU    ,NSTAGP   ,NBDYSZ

#ifdef DOC

!**** *LEGVIN -  Inverse Legendre transform for winds

!     Purpose.
!     --------
!     To go from vorticity/divergence in spectral space to u and v
!     in Fourier space.

!**   Interface.
!     ----------
!     *CALL* LEGVIN(KM,KFLSUR,KFIELD,PSPVOR,PSPDIV,PREELU,PREELV,PLPBUF,
!                   LDPOLE)

!        Explicit arguments :
!        --------------------
!           KM                         : zonal wave number
!           KMLOC                      : local numbering of zonal wave number
!           KFLSUR                     : first dimension of spctral arrays
!           KFIELD                     : number of fields to be transformed
!           PSPVOR                     : spectral vorticity (input)
!           PSPDIV                     : spectral divergence(input)
!           PREELU                     : fourier space u wind (output)
!           PREELV                     : fourier space v wind (output)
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
!        Original : 87-10-15  LEGINV
!                   90-10-15  LEGVIN  (Y BOUTELOUP  EERM/CRMD)
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 94-08-02 R. El Khatib - interface to PRFI1B
!        Modified : 95-06-06 L.Isaksen - Reordering of spectral arrays
!        Modified : 95-10-01 MPP Group - Adapted for Message Passing
!        Modified : 95-12-22 M.Hamrud    Change of PREELx layout
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
      REAL PSPVOR(KFLSUR,NSPEC2),   PSPDIV(KFLSUR,NSPEC2)
      REAL PREELU(NBDYSZ,KFIELD)
      REAL PREELV(NBDYSZ,KFIELD)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL ZLEPO(0:NLEI3,NLEI4),    ZEPSNM(0:NTMAX+2)
      REAL ZIA(NLEI1,8*KFIELD)
      REAL ZSOA(0:NLEI3,4*KFIELD),  ZAOA(0:NLEI3,4*KFIELD)

      INTERFACE
#include "prfi1b.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*        1.    LEGENDRE POLYNOMIALS AND EPSNM.
!               -------------------------------

      CALL PRLE1(KM,ZLEPO,PLPBUF)

      CALL PREPSNM(KM,KMLOC,ZEPSNM)

!     ------------------------------------------------------------------

!*       2.    PREPARE THE FIELDS.
!              -------------------

      IFIRST=1
      ILAST=KFIELD
      CALL PRFI1B(KM,ZIA(1,1),PSPVOR,IFIRST,ILAST)
      IDIV=2*KFIELD+1
      CALL PRFI1B(KM,ZIA(1,IDIV),PSPDIV,IFIRST,ILAST)
!     ------------------------------------------------------------------

!*       3.    COMPUTE U AND V IN SPECTRAL SPACE.
!              ----------------------------------

      IVOR=1
      IDIV=2*KFIELD+1
      IU  =4*KFIELD+1
      IV  =6*KFIELD+1
      CALL VDTUV(KM,KFIELD,ZEPSNM,ZIA(1,IVOR),ZIA(1,IDIV),ZIA(1,IU),
     &           ZIA(1,IV))

!     ------------------------------------------------------------------

!*       4.    INVERSE LEGENDRE TRANSFORM.
!              ---------------------------

      ISTA=4*KFIELD+1
      IFC=4*KFIELD
      CALL LEINV(KM,IFC,ZIA(1,ISTA),ZAOA,ZSOA,ZLEPO)

!     ------------------------------------------------------------------

!*       5.    DIVISION BY A*COS(THETA) SYMMETRIC/ANTISYMMETRIC RECOMBINATION.
!              --------------------------------------


!*       5.1   DIVISON BY A*COS(THETA)
      ISL=NDGNH-NDGLU(KM)+1
      ISL=MAX(ISL,1)
      DO J=1,4*KFIELD
        DO JGL=ISL,NDGNH
          ZAOA(JGL,J)=ZAOA(JGL,J)*RACTHE(JGL)
          ZSOA(JGL,J)=ZSOA(JGL,J)*RACTHE(JGL)
        ENDDO
      ENDDO

!*       5.2   POLE COMPUTATIONS.
      IF(LDPOLE) THEN
        IF(KM.EQ.1) THEN
          DO JF=1,KFIELD
            DO J=0,NLOEN(0)+2
              PREELU(J+NSTAGP(0),JF  )=0.0
              PREELU(J+NSTAGP(NDGL+1),JF)=0.0
              PREELV(J+NSTAGP(0),JF     )=0.0
              PREELV(J+NSTAGP(NDGL+1),JF)=0.0
            ENDDO
          ENDDO
          DO JF=1,KFIELD
            CALL LTPOLV(1,1,ZIA(1,IVOR+2*(JF-1)),ZIA(1,IDIV+2*(JF-1)),
     &       PREELU(3+NSTAGP(0),JF),PREELU(3+NSTAGP(NDGL+1),JF),
     &       PREELV(3+NSTAGP(0),JF),PREELV(3+NSTAGP(NDGL+1),JF))
          ENDDO
        ENDIF
      ENDIF

!*       5.3   ASSYMETRIC/SYMMETRIC RECOMBINATION.
      CALL ASRE1BO(KFIELD,KM,ZAOA,ZSOA,PREELU)
      IV=2*KFIELD+1
      CALL ASRE1BO(KFIELD,KM,ZAOA(0,IV),ZSOA(0,IV),PREELV)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LEGVIN
