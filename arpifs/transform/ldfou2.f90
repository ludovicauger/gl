      SUBROUTINE LDFOU2(CDCONF,KM,PAIA,PSIA)

!**** *LDFOU2* - Division by a*cos(theta) of u and v

!     Purpose.
!     --------
!        In Fourier space divide u and v by  a*cos(theta).

!**   Interface.
!     ----------
!        CALL LDFOU2(KM,PAIA,PSIA)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KM - zonal wavenumber
!                              PAIA(0:NLED1,NLED2) - antisymmetric fourier
!                                                   fields
!                              PSIA(NLEI1,NLED2) - symmetric fourier
!                                                   fields

!        Implicit arguments :  RACTHE (YOMLEG) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                    instead of u,v->vor,div
!        MPP Group: 95-10-01 Message Passing option added
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGNH    ,NFLEVL   ,NLED1    ,NLED2
      USE YOMLEG   , ONLY : RACTHE
      USE YOMGEM   , ONLY : NDGLU
      USE YOMFPC   , ONLY : LFPUVDZ  ,LFPUVKP
      USE YOMFP4   , ONLY : NGT1FP   ,NGT0FPB  ,NGT03FP
      USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVPSI  ,NLEVABSV ,
     &            NLEVVORT ,LFIT3

      IMPLICIT LOGICAL (L)
      REAL PSIA(0:NLED1,NLED2),   PAIA(0:NLED1,NLED2)
      CHARACTER*1 CDCONF

!     ------------------------------------------------------------------

!*       1.    DIVIDE U V BY A*COS(THETA)
!              --------------------------

      ISL=MAX(NDGNH-NDGLU(KM)+1,1)

!*       1.1      U AND V 

      IF (CDCONF.EQ.'A'.OR.CDCONF.EQ.'B'.OR.CDCONF.EQ.'C'
     &    .OR.CDCONF.EQ.'T') THEN
        DO JGL=ISL,NDGNH
          DO J=1,4*NFLEVL
            PAIA(JGL,J)=PAIA(JGL,J)*RACTHE(JGL)
            PSIA(JGL,J)=PSIA(JGL,J)*RACTHE(JGL)
          ENDDO
        ENDDO

!*       1.2      POST-PROCESSED U AND V

      ELSEIF (CDCONF.EQ.'P'.AND.LFIT3) THEN

!       Post-processing of Wind :
        IF (NLEVUMOM.GT.0) THEN
          IWIND=0
          DO JGL=ISL,NDGNH
            DO J=1,4*NLEVUMOM
              PAIA(JGL,IWIND+J)=PAIA(JGL,IWIND+J)*RACTHE(JGL)
              PSIA(JGL,IWIND+J)=PSIA(JGL,IWIND+J)*RACTHE(JGL)
            ENDDO
          ENDDO
        ENDIF
!       Post-processing Stream function/Potential velocity
        IF (LFPUVKP.AND.NLEVPSI.GT.0) THEN
          IPSI=4*NLEVUMOM
          DO JGL=ISL,NDGNH
            DO J=1,4*NLEVPSI
              PAIA(JGL,IPSI+J)=PAIA(JGL,IPSI+J)*RACTHE(JGL)
              PSIA(JGL,IPSI+J)=PSIA(JGL,IPSI+J)*RACTHE(JGL)
            ENDDO
          ENDDO
        ENDIF

        I3FPLED=2*(NGT1FP-NGT0FPB+NGT03FP)

!       Post-processing Divergence
        IF (LFPUVDZ.AND.NLEVDIVE.GT.0) THEN
          IDIV=I3FPLED-4*NLEVDIVE
          DO JGL=ISL,NDGNH
            DO J=1,4*NLEVDIVE
              PAIA(JGL,IDIV+J)=PAIA(JGL,IDIV+J)*RACTHE(JGL)
              PSIA(JGL,IDIV+J)=PSIA(JGL,IDIV+J)*RACTHE(JGL)
            ENDDO
          ENDDO
        ENDIF
!       Post-processing Relative Vorticity
        IF (LFPUVDZ.AND.NLEVVORT.GT.0) THEN
          IVOR=I3FPLED-4*NLEVDIVE-4*NLEVVORT
          DO JGL=ISL,NDGNH
            DO J=1,4*NLEVVORT
              PAIA(JGL,IVOR+J)=PAIA(JGL,IVOR+J)*RACTHE(JGL)
              PSIA(JGL,IVOR+J)=PSIA(JGL,IVOR+J)*RACTHE(JGL)
            ENDDO
          ENDDO
        ENDIF
!       Post-processing Absolute Vorticity
        IF (LFPUVDZ.AND.NLEVABSV.GT.0) THEN
          IABS=I3FPLED-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV
          DO JGL=ISL,NDGNH
            DO J=1,4*NLEVABSV
              PAIA(JGL,IABS+J)=PAIA(JGL,IABS+J)*RACTHE(JGL)
              PSIA(JGL,IABS+J)=PSIA(JGL,IABS+J)*RACTHE(JGL)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE LDFOU2
