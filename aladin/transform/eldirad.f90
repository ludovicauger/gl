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
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NFLEVL   ,NG3D1N   ,NLED2    ,
     &            NLED5
      USE YOMCT0   , ONLY : LIOFOU1
      USE YOMPPW   , ONLY : NG3D1P   ,NG3D1M
      USE YOMIOS   , ONLY : NBLIOLP  ,NIOBFLP
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMFP4   , ONLY : NGT1FP

      IMPLICIT LOGICAL (L)

      REAL ZWORK(KWORK)
      REAL ZFFT(NDGLSUR,NLED2)
      REAL ZVODI(NDGLSUR,NLED5)
      REAL PBUF(KLENB,NDGL)
      REAL PLPBUF(NBLIOLP,NIOBFLP)

      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       O.    SET TO ZERO THE LOCAL ARRAYS
!              ----------------------------

      ZFFT=0.0
      ZWORK=0.
      ZVODI=0.


!     ------------------------------------------------------------------

!*       4.    UPDATE SPECTRAL ARRAYS
!              ----------------------

      IF (CDCONF.EQ.'P') THEN
        CALL EUPDSPFPAD(KM,ZFFT,ZVODI)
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

      IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'T'.OR.CDCONF.EQ.'G') THEN
        IFC=NG3D1N*2*NFLEVL+2
      ELSEIF (CDCONF.EQ.'B') THEN
        IFC=NG3D1P*2*NFLEVL+2
      ELSEIF (CDCONF.EQ.'C') THEN
        IFC=NG3D1M*2*NFLEVL+2
      ELSEIF (CDCONF.EQ.'P') THEN
        IFC=2*NGT1FP
      ELSE
        CALL ABOR1('ELDIRAD - UNKNOWN CONFIGURATION')
      ENDIF

      CALL EFDIRAD(KM,IFC,ZFFT,ZWORK,KWORK)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    PREPARE WORK ARRAYS
!              -------------------

      CALL EPRFIAD(CDCONF,KM,KMLOC,LIOFOU1,ZFFT,KLENB,PBUF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE ELDIRAD
