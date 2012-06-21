SUBROUTINE EPRFIAD(CDCONF,KM,KMLOC,LDIO,PFFT,KLENB,PBUF)

!**** *EPRFIAD* - Interface between Fourier buffers and temporary
!                          working array - adjoint

!     Purpose.
!     --------
!        To do an interface between the Fourier buffers and the
!        temporary working arrays of the meridional FFT

!**   Interface.
!     ----------
!        *CALL* *EPRFIAD(CDCONF,KM,LDIO,PFFT,KLENB,PBUF)

!        Explicit arguments :
!        --------------------
!                 CDCONF          : configuration
!                 KM              : meridional wavenumber
!                 LDIO            : IO scheme or not
!                 PFFT            : temporary working array
!                 KLENB           : the length of the Fourier buffer
!                 PBUF            : IO buffer


!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.   MIOCWRIT   - MIO package complex write routine
!     ----------   EPRFIBAD   - basic interface routine

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!         Modified: 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EPRFI)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NG3D1N   ,NLED2
USE YOMCT0   , ONLY : LMESSP   ,NPRTRW
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YEMDIM   , ONLY : NDGLSUR
USE YOMGT0B  , ONLY : GT0BUF   ,NSTAGT0B ,NSTAGT1B
USE YOMIOS   , ONLY : NTABDTCA ,NTABDTCB ,NTABDTCC ,NTABDTCP ,&
            &NIOFOU1  ,NBLFOU
USE YOMFP4   , ONLY : NGT1FP
USE YOMMP    , ONLY : NPSP
USE YOMGTXB  , ONLY : GTXBUF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO



REAL_B :: PFFT(NLED2,NDGLSUR)
REAL_B :: PBUF(KLENB,NDGLG)

CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDS, ITBLEN, IVARS


INTERFACE
#include "eprfibad.h"
END INTERFACE
!     ------------------------------------------------------------------

!*    2.  EXTRACT FIELDS FROM TIME T+1
!         ----------------------------

IF (CDCONF == 'A'.OR.CDCONF == 'T'.OR.CDCONF == 'G') THEN
  IVARS=NG3D1N
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF (CDCONF == 'B') THEN
  IVARS=NG3D1P
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF (CDCONF == 'C') THEN
  IVARS=NG3D1M
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF (CDCONF == 'P') THEN
  IFLDS=NGT1FP
ELSE
  IVARS=0
  IFLDS=NFLEVL*IVARS+NPSP
ENDIF

IF (LMESSP) THEN
  IF (NPRTRW > 1) THEN
    CALL EPRFIBAD(LDIO,IFLDS,NSTAGT1B,KLENB,KM,KMLOC,PFFT,GTXBUF,PBUF)
  ELSE
    CALL EPRFIBAD(LDIO,IFLDS,NSTAGT1B,KLENB,KM,KMLOC,PFFT,GT0BUF,PBUF)
  ENDIF
ELSE
  CALL EPRFIBAD(LDIO,IFLDS,NSTAGT0B,KLENB,KM,KMLOC,PFFT,GT0BUF,PBUF)
ENDIF

!     ------------------------------------------------------------------

!*    1.    READ IN BUFFER (AD)
!           -------------------
IF(LDIO) THEN
  ITBLEN=NBLFOU*NDGLG
  IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCA(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'B') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCB(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'C') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCC(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'P') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCP(1,KM),ITBLEN,PBUF)
  ELSE
    CALL ABOR1(' EPRFIAD - UNKNOWN CONFIGURATION ')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFIAD


