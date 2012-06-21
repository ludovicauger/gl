SUBROUTINE ELINVAD(CDCONF,KWORK,KM,KMLOC,PLPBUF,KLENB,PBUF)

!**** *ELINVAD* - Inverse FOURIER transform meridionally - adjoint

!     Purpose.
!     --------
!        Transform from Laplace space to Fourier space, compute U and V
!        and derivatives of state variables.

!**   Interface.
!     ----------
!        *CALL* *ELINVAD(CDCONF,KWORK,KM,PLPBUF,KLENB,PBUF)

!        Explicit arguments :
!        --------------------
!                      CDCONF : CONFIGURATION
!                      KWORK : THE SIZE OF THE WORKING ARRAY OF FFT
!                      KM    : ZONAL WAVE NUMBER
!                      PLPBUF: IO BUFFER
!                      KLENB : FIRST DIMENSION OF PBUF
!                      PBUF  : IO BUFFER


!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       EASREAD  - interface between ZFFT and Fourier buffers (AD)
!       EFINVAD  - inverse fourier transform meridionally (AD)
!       ELSPC1AD - calculation of u,v and N-S derivatives in spectral space(AD)
!       EPRFI1AD - prepare spectral fields for inverse FFT (AD)


!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!            Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ELINV)
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-11-30 Haddouch, Gaytandjieva, Fischer phase with cy21t2r5
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NFTHER   ,NFPASS   ,&
            &NLEI2    ,NLEI6    ,NLEI7    ,LADER
USE YEMDIM   , ONLY : NDGLSUR
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15,NPRTRW
USE YOMGTXB  , ONLY : GTXBUF
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENB
INTEGER_M :: KM
INTEGER_M :: KMLOC
INTEGER_M :: KWORK



!     LOCAL INTEGER SCALARS
INTEGER_M :: IFC, ISTA

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLABC, LLADGJ, LLBEHK, LLCFIL, LLDEF, LLDERR,&
           &LLGHI, LLIO, LLJKL, LLTRAJ



INTERFACE
#include "easread.h"
#include "eprfi1ad.h"
END INTERFACE

CHARACTER*1 CDCONF

REAL_B :: ZWORK(KWORK)
REAL_B :: ZFFT(NLEI2,NDGLSUR)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)
REAL_B :: PBUF(KLENB,NDGLG)
!     ------------------------------------------------------------------
!*       1.     Set to zero local array
!               ------------------------
ZFFT(1:NLEI2,1:NDGLSUR)=_ZERO_

!     ------------------------------------------------------------------
!*       6.    INTERFACE BETWEEN ZFFT AND FOURIER BUFFERS
!              ------------------------------------------
LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'
IF (NPRTRW > 1) THEN

  IF(LLABC.OR.LLGHI) THEN
    LLIO=LIOFOU1
    LLTRAJ=.FALSE.
    CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GTXBUF,NLENGT0B,&
     &KLENB,PBUF,LLTRAJ)
  ELSEIF(LLDEF.OR.LLJKL) THEN
     LLIO=LIOFOU15
     LLTRAJ=.TRUE.
     CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GTXBUF,NLENGT5B,&
      &KLENB,PBUF,LLTRAJ)
  ELSE
     CALL ABOR1(' ELINVAD - CONFIGURATION NOT SUPPORTED ')
  ENDIF

ELSE
  IF(LLABC.OR.LLGHI) THEN
    LLIO=LIOFOU1
    LLTRAJ=.FALSE.
  CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,&
   &KLENB,PBUF,LLTRAJ)
  ELSEIF(LLDEF.OR.LLJKL) THEN
    LLIO=LIOFOU15
    LLTRAJ=.TRUE.
   CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GT5BUF,NLENGT5B,&
    &KLENB,PBUF,LLTRAJ)
  ELSE
    CALL ABOR1(' ELINVAD - CONFIGURATION NOT SUPPORTED ')
  ENDIF
ENDIF
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       4.    INVERSE FFT TRANSFORM MERIDIONALLY
!              ----------------------------------
IF (CDCONF /= 'P') THEN
  LLDERR=LLE(CDCONF,'F')
  IF(LADER.AND..NOT.LLDERR) THEN
    ISTA=4*NFLEVL+1
    IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2-ISTA+1
  ELSE
    ISTA=NLEI6+1
    IFC=NLEI7
  ENDIF
ELSE
  IF (LFIT3) THEN
    ISTA=4*NLEVUMOM+1
  ELSE
    ISTA=1
  ENDIF
  IFC=2*NGT0FPB
ENDIF

CALL EFINVAD(KM,IFC,ZWORK,KWORK,ZFFT,ISTA,NLEI2)
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       3.     Spectral computations for u,v and derivatives
!               ---------------------------------------------
CALL ELSPC1AD(CDCONF,KM,ZFFT)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       2.     Prepare spectral fields
!               -----------------------
LLADGJ=CDCONF == 'A'.OR.CDCONF == 'D'.OR.CDCONF == 'G'.OR.&
       &CDCONF == 'J'.OR.CDCONF == 'M'.OR.CDCONF == '1'
LLBEHK=CDCONF == 'B'.OR.CDCONF == 'E'.OR.CDCONF == 'H'.OR.CDCONF == 'K'
LLCFIL=CDCONF == 'C'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'L'


IF(LLADGJ) THEN
  CALL EPRFI1AD(KM,ZFFT,SPVOR,SPDIV,SPHV,SPSV,SPSP)
ELSEIF(LLBEHK) THEN
  CALL EPRFI1AD(KM,ZFFT,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP)
ELSEIF(LLCFIL)THEN
  CALL EPRFI1AD(KM,ZFFT,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP)
ELSEIF(CDCONF == 'P') THEN
  CALL ABOR1('ELINVAD: EPRFIPAD NOT YET CODED ')
ELSE
  CALL ABOR1(' ELINVAD - CONFIGURATION NOT SUPPORTED ')
ENDIF
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ELINVAD
