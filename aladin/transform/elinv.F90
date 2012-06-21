SUBROUTINE ELINV(CDCONF,KWORK,KM,KMLOC,PLPBUF,KLENB,PBUF)

!**** *ELINV* - Inverse FOURIER transform meridionally

!     Purpose.
!     --------
!        Transform from Laplace space to Fourier space, compute U and V
!        and derivatives of state variables.

!**   Interface.
!     ----------
!        *CALL* *ELINV(CDCONF,KWORK,KM,PLPBUF,KLENB,PBUF)

!        Explicit arguments :
!        --------------------

!                      KWORK : THE SIZE OF THE WORKING ARRAY OF FFT
!                      KM    : zonal wave number
!                      PLPBUF: IO buffer
!                      KLENB : first dimension of PBUF
!                      PBUF  : IO buffer
!                      CDCONF : CONFIGURATION


!     Implicit arguments :  None
!     --------------------
!     Externals.
!     ----------
!         EPRFI1 - prepare spectral fields for inverse FFT
!         ELSPC1 - compute u,v and N-S derivatives in spectral space
!         EFINV  - inverse fourier transform meridionally
!         EASRE  - interface between ZFFT and Fourier buffers
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!     Author.
!     -------
!            Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!     Modifications.
!     --------------
!        Original : 91-12-06
!        Checked  : 95-06-07  F90
!        Modified : 95-07-25  A. Horanyi for trajectory handling
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                             according to Arpege.
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 99-11-10 H. HADDOUCH  rewrite transforms
!                             according to Arpege.
!        Modified : 00-01-11 R.Mladek: removal of Cray IO-scheme 
!                                      (phasing with CY23T1)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NFTHER   ,NFPASS   ,&
            &NLEI2    ,NLEI6    ,NLEI7    ,LADER
USE YEMDIM   , ONLY : NDGLSUR
USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
USE YOMCT0   , ONLY : NPRTRW
USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
USE YOMGTXB  , ONLY : GTXBUF
USE YOMFP4   , ONLY : NGT0FPB
USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,&
            &SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,&
            &SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,&
            &SP7SP    ,SPEVELT1 ,SP5VELT1 ,SP7VELT1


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
#include "easre.h"
#include "eprfi1.h"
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
!*       2.     Prepare spectral fields
!               -----------------------
LLADGJ=CDCONF == 'A'.OR.CDCONF == 'D'.OR.CDCONF == 'G'.OR.&
       &CDCONF == 'J'.OR.CDCONF == 'M'.OR.CDCONF == '1'
LLBEHK=CDCONF == 'B'.OR.CDCONF == 'E'.OR.CDCONF == 'H'.OR.CDCONF == 'K'
LLCFIL=CDCONF == 'C'.OR.CDCONF == 'F'.OR.CDCONF == 'I'.OR.CDCONF == 'L'

IF(LLADGJ) THEN
  CALL EPRFI1(KM,ZFFT,SPVOR,SPDIV,SPHV,SPSV,SPSP,SPEVELT1)
ELSEIF(LLBEHK) THEN
  CALL EPRFI1(KM,ZFFT,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP,SP5VELT1)
ELSEIF(LLCFIL)THEN
  CALL EPRFI1(KM,ZFFT,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP,SP7VELT1)
ELSEIF(CDCONF == 'P') THEN
  CALL EPRFIP(KM,ZFFT)
ELSE
  CALL ABOR1(' ELINV - CONFIGURATION NOT SUPPORTED ')
ENDIF
!     ------------------------------------------------------------------
!*       3.     Spectral computations for u,v and derivatives
!               ---------------------------------------------
CALL ELSPC1(CDCONF,KM,ZFFT)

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

CALL EFINV(KM,IFC,ZWORK,KWORK,ZFFT,NLEI2,ISTA)
!     ------------------------------------------------------------------
!*       6.    INTERFACE BETWEEN ZFFT AND FOURIER BUFFERS
!              ------------------------------------------
LLABC=CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'
LLDEF=CDCONF == 'D'.OR.CDCONF == 'E'.OR.CDCONF == 'F'
LLGHI=CDCONF == 'G'.OR.CDCONF == 'H'.OR.CDCONF == 'I'
LLJKL=CDCONF == 'J'.OR.CDCONF == 'K'.OR.CDCONF == 'L'

LLIO=.FALSE.
IF (NPRTRW > 1) THEN

  IF(LLABC.OR.LLGHI.OR.(CDCONF == 'P')) THEN
    LLTRAJ=.FALSE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GTXBUF,NLENGT0B,&
     &KLENB,PBUF,LLTRAJ)
  ELSEIF(LLDEF.OR.LLJKL) THEN
    LLTRAJ=.TRUE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GTXBUF,NLENGT5B,&
     &KLENB,PBUF,LLTRAJ)
  ELSEIF (CDCONF == '1' .OR.CDCONF == 'M') THEN
    LLIO=.FALSE.
    LLTRAJ=.FALSE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GTXBUF,NLENGT0B,&
     &KLENB,PBUF,LLTRAJ)
  ELSE
    CALL ABOR1(' ELINV - CONFIGURATION NOT SUPPORTED ')
  ENDIF

ELSE
  IF (LLABC.OR.LLGHI.OR.(CDCONF == 'P')) THEN
    LLTRAJ=.FALSE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,&
     &KLENB,PBUF,LLTRAJ)
  ELSEIF (LLDEF.OR.LLJKL) THEN
    LLTRAJ=.TRUE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GT5BUF,NLENGT5B,&
     &KLENB,PBUF,LLTRAJ)
  ELSEIF (CDCONF == '1' .OR.CDCONF == 'M') THEN
    LLIO=.FALSE.
    LLTRAJ=.FALSE.
    CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,&
     &KLENB,PBUF,LLTRAJ)
  ELSE
    CALL ABOR1(' ELINV - CONFIGURATION NOT SUPPORTED ')
  ENDIF
ENDIF
!     ------------------------------------------------------------------
RETURN
END SUBROUTINE ELINV
