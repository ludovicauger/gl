      SUBROUTINE EUPDSP(CDCONF,KM,POA1,POA2)

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NFAUX    ,
     &            NLED2    ,NLED5
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPSV     ,SPSP
      USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E
      USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *EUPDSP* - Update spectral arrays after direct meridional FFT

!     Purpose.
!     --------
!        To update the spectral arrays for a fixed zonal wave-number
!        from values in POA1 and POA2.

!**   Interface.
!     ----------
!        CALL EUPDSP(CDCONF,KM,POA1,POA2)

!        Explicit arguments :  CDCONF - configuration of work (see man.)
!        --------------------  KM - zonal wave-number
!                              POA1 - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              POA2 - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  The spectral arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.  EUPDSPB - basic transfer routine
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from UPDSP of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL POA1(NDGLSUR,NLED2),       POA2(NDGLSUR,NLED5)
      CHARACTER*1 CDCONF

      INTERFACE
#include "eupdspb.h"
#include "eupdspb1.h"
      END INTERFACE

      LLA=CDCONF.EQ.'A'.OR.CDCONF.EQ.'G'
      LLB=CDCONF.EQ.'B'
      LLC=CDCONF.EQ.'C'

!     ------------------------------------------------------------------

!*       1.    UPDATE FIELDS IN YOMSP
!              -----------------------

!*       1.1      VORTICITY AND DIVERGENCE.
      IF (NFLEVL.GT.0) THEN
        IVOR1=1
        CALL EUPDSPB(KM,1,NFLEVL,POA2(1,IVOR1),SPVOR)
        IDIV1=2*NFLEVL+1
        CALL EUPDSPB(KM,1,NFLEVL,POA2(1,IDIV1),SPDIV)
      ENDIF

!*       1.2   SURFACE PRESSURE.
      IF (NPSP.EQ.1) THEN
        IPS1=4*NFLEVL+1
        CALL EUPDSPB1(KM,POA1(1,IPS1),SPSP)
      ENDIF

      IF (NFLEVL.GT.0) THEN

!*       1.3   THERMO-DYNAMIC VARIABLES.
        DO JV=1,NFTHER
          ITHER1=2*NPSP+4*NFLEVL+2*NFLEVL*(JV-1)+1
          CALL EUPDSPB(KM,1,NFLEVL,POA1(1,ITHER1),SPHV(:,:,JV))
        ENDDO

!*       1.4   PASSIV SCALAR VARIABLES.
        DO JV=1,NFPASS
          IPASS1=2*NPSP+4*NFLEVL+2*NFLEVL*NFTHER+2*NFLEVL*(JV-1)+1
          CALL EUPDSPB(KM,1,NFLEVL,POA1(1,IPASS1),SPSV(:,:,JV))
        ENDDO

!*       1.5   AUXILLARY VARIABLES.
        IF(LLA)THEN
          IVARS=NFAUX
        ELSEIF(LLB)THEN
          IVARS=NFPP3E
        ELSEIF(LLC)THEN
          IVARS=NFMP3E
        ELSE
          IVARS=0
          CALL ABOR1(' EUPDSP - UNKNOWN CONFIGURATION ')
        ENDIF
        DO JV=1,IVARS
          IAUX1=2*NPSP+4*NFLEVL+2*NFLEVL*(NFTHER+NFPASS)+
     &          2*NFLEVL*(JV-1)+1
          CALL EUPDSPB(KM,1,NFLEVL,POA1(1,IAUX1),SPAUX(:,:,JV))
        ENDDO
      ENDIF 

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUPDSP
