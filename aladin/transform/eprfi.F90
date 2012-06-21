SUBROUTINE EPRFI(CDCONF,KM,KMLOC,LDIO,PFFT,KLENB,PBUF)

!**** *EPRFI* - Interface between Fourier buffers and temporary
!                          working array

!     Purpose.
!     --------
!        To do an interface between the Fourier buffers and the
!        temporary working arrays of the meridional FFT

!**   Interface.
!     ----------
!        *CALL* *EPRFI(PFFT3,PFFT2,KFTM,KM1,KM2)

!        Explicit arguments :
!        --------------------
!                 CDCONF          : configuration
!                 KLENB           : first dimension of IO buffer
!                 PFFT            : temporary working array
!                 KM              : meridional wavenumber
!                 PBUF            : IO buffer


!        Implicit arguments :  The Grid point buffers of the model.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------   EPRFIB   - basic interface routine

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Modified  : 96-05-20  Patrick Le Moigne: rewrite transforms
!                              according to Arpege.
!                     99-12-04 G. Radnoti GTXBUF
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NG3D1N   ,NLED2
USE YOMCT0   , ONLY : LMESSP,  NPRTRW 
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
#include "eprfib.h"
END INTERFACE
!     ------------------------------------------------------------------

!*    1.    READ IN BUFFER
!           --------------
IF(LDIO) THEN
  ITBLEN=NBLFOU*NDGLG
  IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCA(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'B') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCB(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'C') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCC(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'P') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCP(1,KM),ITBLEN,PBUF)
  ELSE
    CALL ABOR1(' EPRFI - UNKNOWN CONFIGURATION ')
  ENDIF
ENDIF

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
  CALL EPRFIB(LDIO,IFLDS,NSTAGT1B,KLENB,KM,KMLOC,PFFT,GTXBUF,PBUF)
 ELSE
  CALL EPRFIB(LDIO,IFLDS,NSTAGT1B,KLENB,KM,KMLOC,PFFT,GT0BUF,PBUF)
 ENDIF
ELSE
  CALL EPRFIB(LDIO,IFLDS,NSTAGT0B,KLENB,KM,KMLOC,PFFT,GT0BUF,PBUF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EPRFI
