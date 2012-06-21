      SUBROUTINE EPRFIB(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT
     &                  ,PGPB,PBUF)

!**** *EPRFIB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EPRFIB(KSTAB,KLENB,KLENGPB,KFLEV,PGPB,PFFT,KM1,KM2,KFTM)

!        Explicit arguments :
!        -------------------
!                 KFLDS   : number of fileds to extract
!                 PFFT    : temporary working array of the meridional FFT
!                 KM      : meridional wavenumber
!                 PBUF    : IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        ALADIN/MICECO

!     Modifications.
!     --------------
!        Original : 92-04-29
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGLG    ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NPROCL
      USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1

      IMPLICIT LOGICAL (L)


      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELD,KLENB,KM,KMLOC
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(OUT) :: PFFT(:,:)
      REAL   ,INTENT(IN) ::  PBUF(:,:)
      REAL   ,INTENT(IN) ::  PGPB(:)

!     ------------------------------------------------------------------

!*       1.    INTERFACE BETWEEN THE WORKING ARRAY AND THE FOURIER BUFFER
!              ----------------------------------------------------------
      IF (LDIO) THEN
        CALL ABOR1(' EPRFIB : IO not yet coded ')
      ENDIF

      IF (.NOT.LMESSP) THEN

        IOFF=KLENB*KM

        DO JGL=1,NDGLG
          DO JF =1,KFIELD
            IJR = 2*(JF-1)+1
            IJI = IJR+1
!DIR$ IVDEP
!OCL NOVREC
            PFFT(JGL,IJR) = PGPB(KSTAB(JGL)+IOFF+IJR)
            PFFT(JGL,IJI) = PGPB(KSTAB(JGL)+IOFF+IJI)
          ENDDO
        ENDDO

      ELSE   ! MESSAGE PASSING VERSION

        DO JF =1,KFIELD
          IJR = 2*(JF-1)+1
          IJI = IJR+1
          DO JGL=1,NDGLG
            IPROC=NPROCL(JGL)
            ISTAN=(NSTAGT1B(IPROC)+NPNTGTB1(KMLOC,JGL))*2*KFIELD
            PFFT(JGL,IJR) = PGPB(ISTAN+IJR)
            PFFT(JGL,IJI) = PGPB(ISTAN+IJI)
          ENDDO
        ENDDO

      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFIB
