SUBROUTINE EUPDSPAD(CDCONF,KM,POA1,POA2)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NFPASS   ,NFAUX    ,NLED2    ,NLED5
USE YEMDIM   , ONLY : NDGLSUR
USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,SPSP
USE YOMPPW   , ONLY : NFPP3E   ,NFMP3E
USE YOMMP    , ONLY : NPSP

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
!        Modified : 99-04-23 C. Fischer add npsp for M.P.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM


REAL_B :: POA1(NLED2,NDGLSUR),       POA2(NLED5,NDGLSUR)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAUX1, IDIV1, IPASS1, IPS1, ITHER1, IVARS, IVOR1, JV

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLA, LLB, LLC


INTERFACE
#include "eupdspbad.h"
#include "eupdspb1ad.h"
END INTERFACE

LLA=CDCONF == 'A'.OR.CDCONF == 'G'
LLB=CDCONF == 'B'
LLC=CDCONF == 'C'

!     ------------------------------------------------------------------

!*       1.    UPDATE FIELDS IN YOMSP
!              -----------------------


!*       1.1      VORTICITY AND DIVERGENCE.
IF (NFLEVL > 0) THEN
  IVOR1=1
  CALL EUPDSPBAD(KM,1,NFLEVL,POA2,IVOR1,NLED5,SPVOR)
  IDIV1=2*NFLEVL+1
  CALL EUPDSPBAD(KM,1,NFLEVL,POA2,IDIV1,NLED5,SPDIV)
ENDIF

!*       1.2   SURFACE PRESSURE.
IF (NPSP == 1) THEN
  IPS1=4*NFLEVL+1
  CALL EUPDSPB1AD(KM,POA1,IPS1,NLED2,SPSP)
ENDIF

IF (NFLEVL > 0) THEN

!*       1.3   THERMO-DYNAMIC VARIABLES.
  DO JV=1,NFTHER
    ITHER1=2*NPSP+4*NFLEVL+2*NFLEVL*(JV-1)+1
    CALL EUPDSPBAD(KM,1,NFLEVL,POA1,ITHER1,NLED2,SPHV(:,:,JV))
  ENDDO

!*       1.4   PASSIV SCALAR VARIABLES.
  DO JV=1,NFPASS
    IPASS1=2*NPSP+4*NFLEVL+2*NFLEVL*NFTHER+2*NFLEVL*(JV-1)+1
    CALL EUPDSPBAD(KM,1,NFLEVL,POA1,IPASS1,NLED2,SPSV(:,:,JV))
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
    IAUX1=2*NPSP+4*NFLEVL+2*NFLEVL*(NFTHER+NFPASS)+2*NFLEVL*(JV-1)+1
    CALL EUPDSPBAD(KM,1,NFLEVL,POA1,IAUX1,NLED2,SPAUX(:,:,JV))
  ENDDO
ENDIF

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE EUPDSPAD
