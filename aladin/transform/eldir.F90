SUBROUTINE ELDIR(CDCONF,KWORK,KM,KMLOC,PLPBUF,KLENB,PBUF)

!**** *ELDIR* - Control of direct meridional FOURIER transform step

!     Purpose.
!     --------
!        Tranform from Fourier space to spectral space

!**   Interface.
!     ----------
!        *CALL* *ELDIR(CDCONF,KWORK,KFTM,KM1,PLPBUF,KLENB,PBUF)

!        Explicit arguments :
!        --------------------

!              CDCONF: CONFIGURATION
!              KWORK : THE LENGTH OF WORKING ARRAY FOR FFT
!              KM    : WAVENUMBER
!              PLPBUF: IO buffer
!              KLENB : first dimension of PBUF
!              PBUF  : IO buffer


!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!         EPRFI   - interface between the Fourier buffers and
!                   the temporary working arrays
!         EFDIR   - direct fourier transform
!         ELDSPC2 - calculation of VOR and DIV from U and V
!         UPDSP   - updating of spectral arrays (fields)
!         UPDSPT  - updating of spectral arrays (tendencies)

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!          Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 91-12-06
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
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

!*       1.    PREPARE WORK ARRAYS
!              -------------------

CALL EPRFI(CDCONF,KM,KMLOC,.FALSE.,ZFFT,KLENB,PBUF)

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
  CALL ABOR1('ELDIR - UNKNOWN CONFIGURATION')
ENDIF

CALL EFDIR(KM,IFC,ZFFT,NLED2,ZWORK,KWORK)

!     ------------------------------------------------------------------

!*       3.    CALCULATION OF VOR AND DIV FROM U AND V
!              -----------------------------------------

CALL ELDSPC2(CDCONF,NFLEVL,KM,KMLOC,ZFFT,ZVODI)

!     ------------------------------------------------------------------

!*       4.    UPDATE SPECTRAL ARRAYS
!              ----------------------

IF (CDCONF == 'P') THEN
  CALL EUPDSPFP(KM,ZFFT,ZVODI)
ELSE
  CALL EUPDSP(CDCONF,KM,ZFFT,ZVODI)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELDIR
