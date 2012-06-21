      SUBROUTINE PRFI1AD(LDORCTV,KM,PIA,PSPVOR,PSPDIV,PSPHV,
     &                   PSPSV,PSPSP,PSPOR)

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NLEI1    ,
     &            NLEI2
      USE YOMLAP   , ONLY : NASM0
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *PRFI1AD* - Prepare spectral fields for inverse Legendre transform

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre           .
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1,2 and NLCM(KM)+1 are zeroed in preparation for computing
!        u,v and derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFI1AD(LDORCTV,KM,PIA,PSPVOR,PSPDIV,PSPHV,
!                      PSPSV,PSPSP,PSPOR)

!        Explicit arguments :  LDORCTV- orography requested or not
!        --------------------  KM     - zonal wavenumber
!                              PIA    - spectral components for transform
!                              PSPVOR - vorticity
!                              PSPDIV - divergence
!                              PSPHV  - thermodynamic variables
!                              PSPSV  - passiv scalar variables
!                              PSPSP  - surface pressure
!                              PSPOR  - orography


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-25
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-15 Laurent Labbe - orography as control var. -
!        Modified : 96-02-20 Lars Isaksen - Adapted for Message Passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM
      REAL PIA(NLEI1,NLEI2)
      REAL PSPVOR(:,:)  ,PSPDIV(:,:)
      REAL PSPHV (:,:,:),PSPSV (:,:,:)
      REAL PSPSP (:)
      REAL PSPOR (:)
! === END OF INTERFACE BLOCK ===

      INTERFACE
#include "prfi1bad.h"
#include "prfi1b1ad.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------

      IFIRST=1
      ILAST=NFLEVL

!*       1.1      VORTICITY AND DIVERGENCE.

      IF (NFLEVL.GT.0) THEN
        IVOR=1
        CALL PRFI1BAD(KM,PIA(1,IVOR),PSPVOR,IFIRST,ILAST)
        IDIV=2*NFLEVL+1
        CALL PRFI1BAD(KM,PIA(1,IDIV),PSPDIV,IFIRST,ILAST)
        IF(KM.EQ.0)THEN
          PSPVOR(:,NASM0(0))=0.
          PSPDIV(:,NASM0(0))=0.
        ENDIF
      ENDIF

!*       1.2   SURFACE PRESSURE.

      IF (NPSP.EQ.1) THEN
        IPS=8*NFLEVL+1
        CALL PRFI1B1AD(KM,PIA(1,IPS),PSPSP)
      ENDIF

!*       1.3   PASSIV SCALAR VARIABLES.

      IF (NFLEVL.GT.0) THEN
        DO JV=1,NFPASS
          IPASS=2*NPSP+8*NFLEVL+2*NFLEVL*(JV-1)+1
          CALL PRFI1BAD(KM,PIA(1,IPASS),PSPSV(:,:,JV),IFIRST,ILAST)
        ENDDO

!*       1.4   THERMO-DYNAMIC VARIABLES.

        DO JV=1,NFTHER
          ITHER=2*NPSP+8*NFLEVL+2*NFLEVL*NFPASS+2*NFLEVL*(JV-1)+1
          CALL PRFI1BAD(KM,PIA(1,ITHER),PSPHV(:,:,JV),IFIRST,ILAST)
        ENDDO
      ENDIF

!*       1.5   OROGRAPHY

      
      IF(LDORCTV.AND.NPSP.EQ.1)THEN
        IOROG=2*NPSP+8*NFLEVL+2*NFLEVL*(NFPASS+NFTHER)+1
        CALL PRFI1B1AD(KM,PIA(1,IOROG),PSPOR)
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFI1AD

