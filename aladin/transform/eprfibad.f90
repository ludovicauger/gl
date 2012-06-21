      SUBROUTINE EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT
     &                   ,PGPB,PBUF)

!**** *EPRFIBAD* - Interface between the Fourier buffers and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT

!**   Interface.
!     ----------
!     *CALL* *EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,PFFT,PBUF)

!        Explicit arguments :
!        -------------------
!                 LDIO    : IO scheme or not
!                 KFIELD  : number of fields
!                 KSTAB   : start addresses in Fourier buffer
!                 KLENB   : first dimension of I/O buffer
!                 KM      : meridional wavenumber
!                 PFFT    : temporary working array of the meridional FFT
!                 PBUF    : IO buffer

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   Fourier space buffers
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EPRFIB)
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGLG    ,NSTALB   ,NSTAUB
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NPROCL
      USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1

      IMPLICIT LOGICAL (L)



      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELD,KLENB,KM,KMLOC
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(IN)  :: PFFT(:,:)
      REAL   ,INTENT(IN)  :: PBUF(:,:)
      REAL   ,INTENT(OUT) :: PGPB(:)

!     ------------------------------------------------------------------

!*       1.    INTERFACE BETWEEN THE WORKING ARRAY AND THE FOURIER BUFFER
!              ----------------------------------------------------------
      IF (LDIO) THEN
        CALL ABOR1(' EPRFIBAD : IO not yet coded ')
      ENDIF

      IF (.NOT.LMESSP) THEN
        IOFF=KLENB*KM

        DO JGL=1,NDGLG
          DO JF =1,KFIELD
            IJR = 2*(JF-1)+1
            IJI = IJR+1
!DIR$ IVDEP
!OCL NOVREC
            PGPB(KSTAB(JGL)+IOFF+IJR) =  PFFT(JGL,IJR) 
            PGPB(KSTAB(JGL)+IOFF+IJI) =  PFFT(JGL,IJI) 
          ENDDO
        ENDDO

      ELSE   ! MESSAGE PASSING VERSION
        DO JF =1,KFIELD
          IJR = 2*(JF-1)+1
          IJI = IJR+1
          DO JGL=1,NDGLG
            IPROC=NPROCL(JGL)
            ISTAN=(NSTAGT1B(IPROC)+NPNTGTB1(KMLOC,JGL))*KFIELD
            PGPB(ISTAN+IJR) = PFFT(JGL,IJR)
            PGPB(ISTAN+IJI) = PFFT(JGL,IJI)
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFIBAD
