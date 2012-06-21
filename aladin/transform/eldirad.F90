SUBROUTINE ELDIRAD(CDCONF,KWORK,KM,KMLOC,PLPBUF,KLENB,PBUF)

!**** *ELDIRAD* - Control of direct meridional FOURIER transform step - adjoint

!     Purpose.
!     --------
!        Transform from Fourier space to spectral space

!**   Interface.
!     ----------
!        *CALL* *ELDIRAD(CDCONF,KWORK,KM,PLPBUF,KLENB,PBUF)

!        Explicit arguments :
!        --------------------

!              CDCONF: CONFIGURATION
!              KWORK : THE LENGTH OF WORKING ARRAY FOR FFT
!              KM    : WAVENUMBER
!              PLPBUF: IO BUFFER
!              KLENB : FIRST DIMENSION OF PBUF
!              PBUF  : IO BUFFER


!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         EPRFIAD   - interface between the Fourier buffers and
!                     the temporary working arrays
!         EFDIRAD   - direct fourier transform (AD)
!         ELDSPC2AD - calculation of VOR and DIV from U and V (AD)
!         EUPDSPAD  - updating of spectral arrays (AD)
!         EUPDSPFPAD- updating of spectral arrays (AD), full-pos

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!         Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ELDIR)
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NG3D1N   ,NLED2    ,NLED5
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YEMDIM   , ONLY : NDGLSUR
USE YOMFP4   , ONLY : NGT1FP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC
INTEGER_M :: KWORK



REAL_B :: ZWORK(KWORK)
REAL_B :: ZFFT(NLED2,NDGLSUR)
REAL_B :: ZVODI(NLED5,NDGLSUR)
REAL_B :: PBUF(KLENB,NDGLG)
REAL_B :: PLPBUF(1,1)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC


!     ------------------------------------------------------------------

!*       O.    SET TO ZERO THE LOCAL ARRAYS
!              ----------------------------

ZFFT=_ZERO_
ZWORK=_ZERO_
ZVODI=_ZERO_


!     ------------------------------------------------------------------

!*       4.    UPDATE SPECTRAL ARRAYS
!              ----------------------

IF (CDCONF == 'P') THEN
  CALL ABOR1('ELDIRAD: EUPDSPFPAD NOT YET CODED ')
ELSE
  CALL EUPDSPAD(CDCONF,KM,ZFFT,ZVODI)
ENDIF

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*       3.    CALCULATION OF VOR AND DIV FROM U AND V
!              -----------------------------------------

CALL ELDSPC2AD(CDCONF,NFLEVL,KM,KMLOC,ZFFT,ZVODI)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       2.    DIRECT FOURIER TRANSFORM MERIDIONALLY
!              -------------------------------------

IF (CDCONF == 'A'.OR.CDCONF == 'T'.OR.CDCONF == 'G') THEN
  IFC=NG3D1N*2*NFLEVL+2
ELSEIF (CDCONF == 'B') THEN
  IFC=NG3D1P*2*NFLEVL+2
ELSEIF (CDCONF == 'C') THEN
  IFC=NG3D1M*2*NFLEVL+2
ELSEIF (CDCONF == 'P') THEN
  IFC=2*NGT1FP
ELSE
  CALL ABOR1('ELDIRAD - UNKNOWN CONFIGURATION')
ENDIF

CALL EFDIRAD(KM,IFC,ZFFT,NLED2,ZWORK,KWORK)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    PREPARE WORK ARRAYS
!              -------------------

CALL EPRFIAD(CDCONF,KM,KMLOC,.FALSE.,ZFFT,KLENB,PBUF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELDIRAD
