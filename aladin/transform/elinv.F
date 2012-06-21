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
     &            SP7SP    ,SPEVELT1 ,SP5VELT1 ,SP7VELT1

      IMPLICIT LOGICAL (L)


      INTERFACE
#include "easre.h"
#include "eprfi1.h"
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
!*       2.     Prepare spectral fields
!               -----------------------
      LLADGJ=CDCONF.EQ.'A'.OR.CDCONF.EQ.'D'.OR.CDCONF.EQ.'G'.OR.
     &       CDCONF.EQ.'J'.OR.CDCONF.EQ.'M'.OR.CDCONF.EQ.'1'
      LLBEHK=CDCONF.EQ.'B'.OR.CDCONF.EQ.'E'.OR.CDCONF.EQ.'H'.OR.
     &       CDCONF.EQ.'K'
      LLCFIL=CDCONF.EQ.'C'.OR.CDCONF.EQ.'F'.OR.CDCONF.EQ.'I'.OR.
     &       CDCONF.EQ.'L'

      IF(LLADGJ) THEN
        CALL EPRFI1(KM,ZFFT,SPVOR,SPDIV,SPHV,SPSV,SPSP,SPEVELT1)
      ELSEIF(LLBEHK) THEN
        CALL EPRFI1(KM,ZFFT,SP5VOR,SP5DIV,SP5HV,SP5SV,SP5SP,SP5VELT1)
      ELSEIF(LLCFIL)THEN
        CALL EPRFI1(KM,ZFFT,SP7VOR,SP7DIV,SP7HV,SP7SV,SP7SP,SP7VELT1)
      ELSEIF(CDCONF.EQ.'P') THEN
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

      CALL EFINV(KM,IFC,ZWORK,KWORK,ZFFT(1,ISTA))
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
        CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,
     &   KLENB,PBUF,LLTRAJ)
      ELSEIF (LLDEF.OR.LLJKL) THEN
        LLIO=LIOFOU15
        LLTRAJ=.TRUE.
        CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT5B,ZFFT,GT5BUF,NLENGT5B,
     &   KLENB,PBUF,LLTRAJ)
      ELSEIF (CDCONF.EQ.'1' .OR.CDCONF.EQ.'M') THEN
        LLIO=.FALSE.
        LLTRAJ=.FALSE.
        CALL EASRE(CDCONF,LLIO,KM,KMLOC,NSTAGT0B,ZFFT,GT0BUF,NLENGT0B,
     &   KLENB,PBUF,LLTRAJ)
      ELSE
        CALL ABOR1(' ELINV - CONFIGURATION NOT SUPPORTED ')
      ENDIF 
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE ELINV
