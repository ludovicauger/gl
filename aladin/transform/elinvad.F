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
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGLG    ,NFLEVL   ,NFTHER   ,NFPASS   ,
     &            NLEI2    ,NLEI6    ,NLEI7    ,LADER
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YOMCT0   , ONLY : LIOFOU1  ,LIOFOU15
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMGT0B  , ONLY : NLENGT0B ,GT0BUF   ,NSTAGT0B
      USE YOMGT5B  , ONLY : NLENGT5B ,GT5BUF   ,NSTAGT5B
      USE YOMFP4   , ONLY : NGT0FPB
      USE YOMVPOS  , ONLY : NLEVUMOM ,LFIT3
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SP5VOR   ,SP5DIV   ,
     &            SP7VOR   ,SP7DIV   ,SPHV     ,SP5HV    ,SP7HV    ,
     &            SPSV     ,SP5SV    ,SP7SV    ,SPSP     ,SP5SP    ,
     &            SP7SP

      IMPLICIT LOGICAL (L)


      INTERFACE
#include "easread.h"
#include "eprfi1ad.h"
      END INTERFACE

      CHARACTER*1 CDCONF

      REAL ZWORK(KWORK)
      REAL ZFFT(NDGLSUR,NLEI2)
      REAL PLPBUF(NBLIOLP,NIOBFLP)
      REAL PBUF(KLENB,NDGLG)
!     ------------------------------------------------------------------
!*       1.     Set to zero local array
!               ------------------------
      ZFFT(1:NDGLSUR,1:NLEI2)=0.0

!     ------------------------------------------------------------------
!*       6.    INTERFACE BETWEEN ZFFT AND FOURIER BUFFERS
!              ------------------------------------------
      LLABC=CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'
      LLDEF=CDCONF.EQ.'D'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'F'
      LLGHI=CDCONF.EQ.'G'.OR.CDCONF.EQ.'H'.OR.CDCONF.EQ.'I'
      LLJKL=CDCONF.EQ.'J'.OR.CDCONF.EQ.'K'.OR.CDCONF.EQ.'L'

      IF (LLABC.OR.LLGHI.OR.(CDCONF.EQ.'P')) THEN
        LLIO=LIOFOU1
        LLTRAJ=.FALSE.
        CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,
     &              KLENB,PBUF,LLTRAJ)
      ELSEIF (LLDEF.OR.LLJKL) THEN
        LLIO=LIOFOU15
        LLTRAJ=.TRUE.
        CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GT5BUF,NLENGT5B,
     &              KLENB,PBUF,LLTRAJ)
      ELSEIF (CDCONF.EQ.'1' .OR.CDCONF.EQ.'M') THEN
        LLIO=.FALSE.
        LLTRAJ=.FALSE.
        CALL EASREAD(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,
     &              KLENB,PBUF,LLTRAJ)
      ELSE
        CALL ABOR1(' ELINVAD - CONFIGURATION NOT SUPPORTED ')
      ENDIF 
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       4.    INVERSE FFT TRANSFORM MERIDIONALLY
!              ----------------------------------
      IF (CDCONF.NE.'P') THEN
        LLDERR=LLE(CDCONF,'F')
        IF(LADER.AND..NOT.LLDERR) THEN
          ISTA=4*NFLEVL+1
          IFC=2*NFLEVL*(4+NFTHER+NFPASS)+2-ISTA+1
          IF(LOROCTV)THEN
            IFC=IFC+4
          ENDIF
        ELSE
          ISTA=NLEI6+1
          IF(LOROCTV)THEN
            IFC=NLEI7-4
          ELSE
            IFC=NLEI7
          ENDIF
        ENDIF
      ELSE
        IF (LFIT3) THEN
          ISTA=4*NLEVUMOM+1
        ELSE
          ISTA=1
        ENDIF
        IFC=2*NGT0FPB
      ENDIF

      CALL EFINVAD(KM,IFC,ZWORK,KWORK,ZFFT(1,ISTA))
!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       3.     Spectral computations for u,v and derivatives
!               ---------------------------------------------
      CALL ELSPC1AD(CDCONF,KM,ZFFT)

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------
!*       2.     Prepare spectral fields
!               -----------------------
      LLADGJ=CDCONF.EQ.'A'.OR.CDCONF.EQ.'D'.OR.CDCONF.EQ.'G'.OR.
     &       CDCONF.EQ.'J'.OR.CDCONF.EQ.'M'.OR.CDCONF.EQ.'1'
      LLBEHK=CDCONF.EQ.'B'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'H'.OR.
     &       CDCONF.EQ.'K'
      LLCFIL=CDCONF.EQ.'C'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'I'.OR.
     &       CDCONF.EQ.'L'

      IF(LLADGJ) THEN
        CALL EPRFI1AD(KM,ZFFT,SPVOR,SPDIV,SPHV,SPSV,SPSP)
      ELSEIF(LLBEHK) THEN
        CALL EPRFI1AD(KM,ZFFT,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP)
      ELSEIF(LLCFIL)THEN
        CALL EPRFI1AD(KM,ZFFT,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP)
      ELSEIF(CDCONF.EQ.'P') THEN
        CALL EPRFIPAD(KM,ZFFT)
      ELSE
        CALL ABOR1(' ELINVAD - CONFIGURATION NOT SUPPORTED ')
      ENDIF
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE ELINVAD
