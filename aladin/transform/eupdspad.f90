      SUBROUTINE EUPDSPAD(CDCONF,KM,POA1,POA2)

      USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NFAUX    ,
     &            NLED2    ,NLED5
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,
     &            SPSV     ,SPSP
      USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E

#ifdef DOC

!**** *EUPDSPAD* - Update spectral arrays after direct meridional FFT -- adjoint

!     Purpose.
!     --------
!        To update the spectral arrays for a fixed zonal wave-number
!        from values in POA1 and POA2.

!**   Interface.
!     ----------
!        CALL EUPDSPAD(CDCONF,KM,POA1,POA2)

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

!     Externals.  EUPDSPBAD - basic transfer routine
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from EUPDSP of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      REAL POA1(NDGLSUR,NLED2),       POA2(NDGLSUR,NLED5)
      CHARACTER*1 CDCONF

      INTERFACE
#include "eupdspbad.h"
#include "eupdspb1ad.h"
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
        CALL EUPDSPBAD(KM,1,NFLEVL,POA2(1,IVOR1),SPVOR)
        IDIV1=2*NFLEVL+1
        CALL EUPDSPBAD(KM,1,NFLEVL,POA2(1,IDIV1),SPDIV)
      ENDIF                   

!*       1.2   SURFACE PRESSURE.
      IPS1=4*NFLEVL+1
      CALL EUPDSPB1AD(KM,POA1(1,IPS1),SPSP)

!*       1.3   THERMO-DYNAMIC VARIABLES.
      DO JV=1,NFTHER
        ITHER1=2+4*NFLEVL+2*NFLEVL*(JV-1)+1
        CALL EUPDSPBAD(KM,1,NFLEVL,POA1(1,ITHER1),SPHV(:,:,JV))
      ENDDO

!*       1.4   PASSIV SCALAR VARIABLES.
      DO JV=1,NFPASS
        IPASS1=2+4*NFLEVL+2*NFLEVL*NFTHER+2*NFLEVL*(JV-1)+1
        CALL EUPDSPBAD(KM,1,NFLEVL,POA1(1,IPASS1),SPSV(:,:,JV))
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
        CALL ABOR1(' EUPDSPAD - UNKNOWN CONFIGURATION ')
      ENDIF
      DO JV=1,IVARS
        IAUX1=2+4*NFLEVL+2*NFLEVL*(NFTHER+NFPASS)+2*NFLEVL*(JV-1)+1
        CALL EUPDSPBAD(KM,1,NFLEVL,POA1(1,IAUX1),SPAUX(:,:,JV))
      ENDDO

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE EUPDSPAD
