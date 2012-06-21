      SUBROUTINE FFT99AD(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

!**** *FFT99AD* - ADJOINT FOURIER TRANSFORMATIONS
!               INTERFACE TO FFT991 OR RFFTMLT
!               CHANGE OF METRIC
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *FFT99(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,KS)

!        Explicit arguments :
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   FFT991,RFFTMLT
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-12-10
!        Modified : 95-08-07 for ALADIN change of the metric
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NFFTCR   ,LELAM   ,LNEWFFT
      USE YOMFFT   , ONLY : NFFTW

      IMPLICIT LOGICAL(L)

      INTEGER KFAX(19)
      REAL PX(KDLSUR*KFFT),PTRIGS(KLOEN*NFFTCR)
      REAL PWORK(KDLSUR*NFFTW*NFFTCR)


      IF (.NOT.LELAM) THEN

!       ARPEGE CASE:

        IF(KS.EQ.1)THEN
          DO JFFT=1,KFFT
            DO JLON=1,KLOEN
              PX((JFFT-1)*KDLSUR+JLON)=PX((JFFT-1)*KDLSUR+JLON)*KLOEN
            ENDDO
          ENDDO
        ENDIF

        IS=-1*KS
        IF(KFFT.GT.0)THEN
          IF(NFFTCR.EQ.1)THEN
            IF (LNEWFFT) THEN
              CALL FFT992(PX,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
            ELSE
              CALL FFT991(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
            ENDIF
          ELSEIF(NFFTCR.EQ.2)THEN
            DO JLOT=1,KFFT/NFFTW+1
              IFFTL=(JLOT-1)*NFFTW+1
              IFFTH=MIN(JLOT*NFFTW,KFFT)
              IZ=IFFTH-IFFTL+1
              IF(IZ.LE.0)GOTO 110
              IA=1+(IFFTL-1)*KDLSUR
              CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,
     &         IS)
  110         continue
            ENDDO
          ENDIF
        ENDIF

        IF(KS.EQ.-1)THEN
          DO JFFT=1,KFFT
            DO JLON=1,KLOEN
              PX((JFFT-1)*KDLSUR+JLON)=PX((JFFT-1)*KDLSUR+JLON)/KLOEN
            ENDDO
          ENDDO
        ENDIF

      ELSE

!      ALADIN CASE:

        IF(KS.EQ.-1)THEN
          DO JFFT=1,KFFT
            DO JLON=1,1
              PX((JFFT-1)*KDLSUR+JLON)=2.*PX((JFFT-1)*KDLSUR+JLON)
            ENDDO
          ENDDO
        ENDIF

        IS=-1*KS
        IF(KFFT.GT.0)THEN
          IF(NFFTCR.EQ.1)THEN
            IF (LNEWFFT) THEN
              CALL FFT992(PX,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
            ELSE
              CALL FFT991(PX,PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,KFFT,IS)
            ENDIF
          ELSEIF(NFFTCR.EQ.2)THEN
            DO JLOT=1,KFFT/NFFTW+1
              IFFTL=(JLOT-1)*NFFTW+1
              IFFTH=MIN(JLOT*NFFTW,KFFT)
              IZ=IFFTH-IFFTL+1
              IF(IZ.LE.0)GOTO 210
              IA=1+(IFFTL-1)*KDLSUR
              CALL RFFTMLT(PX(IA),PWORK,PTRIGS,KFAX,KX,KDLSUR,KLOEN,IZ,
     &         IS)
  210         continue
            ENDDO
          ENDIF
        ENDIF

        IF (KS.EQ.1) THEN
          ZNORM=2.*REAL(KLOEN)
          DO JFFT=1,KFFT
            DO JLON=1,1
              PX((JFFT-1)*KDLSUR+JLON)=(ZNORM/2.)*
     &         PX((JFFT-1)*KDLSUR+JLON)
            ENDDO
          ENDDO

          DO JFFT=1,KFFT
            DO JLON=3,KLOEN+1
              PX((JFFT-1)*KDLSUR+JLON)=ZNORM*PX((JFFT-1)*KDLSUR+JLON)
            ENDDO
          ENDDO
        ENDIF


        IF(KS.EQ.-1)THEN
          ZNORM=1./(2.*REAL(KLOEN))
          DO JFFT=1,KFFT
            DO JLON=1,KLOEN
              PX((JFFT-1)*KDLSUR+JLON)=ZNORM*PX((JFFT-1)*KDLSUR+JLON)
            ENDDO
          ENDDO
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE FFT99AD
