SUBROUTINE PRFI2(CDCONF,KM,KMLOC,LDIO,PAIA,PSIA,KLENB,PBUF)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP, NPRTRW
USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NG3D1N   ,NLED1    ,NLED2
USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
USE YOMIOS   , ONLY : NTABDTCA ,NTABDTCB ,NTABDTCC ,NTABDTCP ,&
            &NIOFOU1  ,NBLFOU
USE YOMFP4   , ONLY : NGT1FP
USE YOMGT0B  , ONLY : NLENGT0B ,NLENGT1B ,GT0BUF   ,NSTAGT0B ,NSTAGT1B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMMP    , ONLY : NPSP

#ifdef DOC

!**** *PRFI2* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!        *CALL* *PRFI2(CDCONF,KM,KMLOC,LDIO,PAIA,PSIA,KLENB,PBUF)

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

!     Externals.   MIOCREAD - MIO package complex read routine
!     ----------   PRFI2B   - basic copying routine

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
!        Modified : 93-03-19 D. Giard - CDCONF='T'
!        Modified : 93-??-?? ???????? - CDCONF='C'--> bug if CDCONF='T'
!        Modified : 93-05-13 D. Giard - correction of the previous bug
!        Modified : 93-11-18 M. Hamrud - use only one Fourier buffer
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                            instead of u,v->vor,div
!        MPP Group: 95-10-01 Support for Distributed Memory version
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
#include "prfi2b.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1.   READ IN BUFFER.
!             -----------------
IF(LDIO) THEN
  ITBLEN=NBLFOU*NDGL
  IF (CDCONF == 'A' .OR. CDCONF == 'T' .OR. CDCONF == 'G') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCA(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'B') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCB(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'C') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCC(1,KM),ITBLEN,PBUF)
  ELSEIF(CDCONF == 'P') THEN
    CALL MIOCREAD(NIOFOU1,NTABDTCP(1,KM),ITBLEN,PBUF)
  ELSE
    CALL ABOR1(' PRFI2 - UNKNOWN CONFIGURATION ')
  ENDIF
ENDIF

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
  IF(NPRTRW > 1) THEN
    CALL PRFI2B(LDIO,IFLDS,NSTAGT1B,KLENB,NLENGT1B,KM,KMLOC,&
     &PAIA,PSIA,GTXBUF,PBUF)
  ELSE
    CALL PRFI2B(LDIO,IFLDS,NSTAGT1B,KLENB,NLENGT1B,KM,KMLOC,&
     &PAIA,PSIA,GT0BUF,PBUF)
  ENDIF
ELSE
  CALL PRFI2B(LDIO,IFLDS,NSTAGT0B,KLENB,NLENGT0B,KM,KMLOC,&
   &PAIA,PSIA,GT0BUF,PBUF)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI2
