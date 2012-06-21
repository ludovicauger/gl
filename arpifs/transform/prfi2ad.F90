SUBROUTINE PRFI2AD(CDCONF,KM,KMLOC,LDIO,PAIA,PSIA,KLENB,PBUF)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NG3D1N   ,NLED1    ,NLED2
USE YOMCT0   , ONLY : LMESSP, NPRTRW
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMFP4   , ONLY : NGT1FP
USE YOMIOS   , ONLY : NTABDTCA ,NTABDTCB ,NIOFOU1  ,NBLFOU
USE YOMGT0B  , ONLY : NLENGT0B ,NLENGT1B ,GT0BUF   ,NSTAGT0B ,NSTAGT1B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *PRFI2AD* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!        *CALL* *PRFI2AD(CDCONF,KM,KMLOC,LDIO,PAIA,PSIA,KLENB,PBUF)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              LDIO - IO or not
!                              PAIA - antisymmetric part of Fourier
!                              components for KM  (output)
!                              PSIA - symmetric part of Fourier
!                              components for KM  (output)
!                              KLENB - first dimension of IO buffer
!                              PBUF  - IO buffer

!        Implicit arguments :  The Grid point arrays of the model.
!        --------------------

!     Method.
!     -------

!     Externals.   MIOCWRITE- MIO package complex read routine
!     ----------   PRFI2BAD   - basic copying routine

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
!        Modified : 93-04-05 D. Giard - CDCONF='T'
!        Modified : 93-11-18 M. Hamrud - only one Fourier file
!        Modified : 94-11-01 M. Hamrud - New conf 'G' - vor,div->vor,div
!                    instead of u,v->vor,div
!        Modified : 95-06-06 L. Isaksen  Reordering of spectral arrays
!        Modified : 96-02-20 L. Isaksen  Adapted for Message Passing
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC

!     DUMMY LOGICAL SCALARS
LOGICAL LDIO


CHARACTER*1 CDCONF
REAL_B :: PSIA(NLED2,0:NLED1),   PAIA(NLED2,0:NLED1)
REAL_B :: PBUF(KLENB,NDGL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFLDS, ITBLEN, IVARS


INTERFACE
#include "prfi2bad.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       2.    EXTRACT SYM./ANTISYM. FIELDS FROM TIME T+1.
!              -------------------------------------------

IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
  IVARS=NG3D1N
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF(CDCONF == 'B') THEN
  IVARS=NG3D1P
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF(CDCONF == 'C') THEN
  IVARS=NG3D1M
  IFLDS=NFLEVL*IVARS+NPSP
ELSEIF(CDCONF == 'P') THEN
  IFLDS=NGT1FP
ELSE
  IVARS=0
  IFLDS=NFLEVL*IVARS+NPSP
ENDIF
IF (LMESSP) THEN
  IF (NPRTRW > 1) THEN
    CALL PRFI2BAD(LDIO,IFLDS,NSTAGT1B,KLENB,NLENGT1B,KM,KMLOC,&
     &PAIA,PSIA,GTXBUF,PBUF)
  ELSE
    CALL PRFI2BAD(LDIO,IFLDS,NSTAGT1B,KLENB,NLENGT1B,KM,KMLOC,&
     &PAIA,PSIA,GT0BUF,PBUF)
  ENDIF
ELSE
  CALL PRFI2BAD(LDIO,IFLDS,NSTAGT0B,KLENB,NLENGT0B,KM,KMLOC,&
   &PAIA,PSIA,GT0BUF,PBUF)
ENDIF

!     ------------------------------------------------------------------

!*       1.   READ IN BUFFER.
!             -----------------
IF(LDIO) THEN
  ITBLEN=NBLFOU*NDGL
  IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCA(1,KM),ITBLEN,PBUF)
  ELSEIF (CDCONF == 'B') THEN
    CALL MIOCWRIT(NIOFOU1,NTABDTCB(1,KM),ITBLEN,PBUF)
  ELSE
    CALL ABOR1(' PRFI2AD - UNKNOWN CONFIGURATION ')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI2AD


