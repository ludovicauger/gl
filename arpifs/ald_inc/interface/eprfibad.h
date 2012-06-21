      SUBROUTINE EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT
     S                   ,PGPB,PBUF)
!
!**** *EPRFIBAD* - Interface between the Fourier buffers and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT
!
!**   Interface.
!     ----------
!     *CALL* *EPRFIBAD(LDIO,KFIELD,KSTAB,KLENB,KM,PFFT,PBUF)
!
!        Explicit arguments :
!        -------------------
!                 LDIO    : IO scheme or not
!                 KFIELD  : number of fields
!                 KSTAB   : start addresses in Fourier buffer
!                 KLENB   : first dimension of I/O buffer
!                 KM      : meridional wavenumber
!                 PFFT    : temporary working array of the meridional FFT
!                 PBUF    : IO buffer
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   Fourier space buffers
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD
!
!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT
!
!     Modifications.
!     --------------
!        Original : 95-07-27
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EPRFIB)
!     ------------------------------------------------------------------
!
      USE YOMDIM   , ONLY : NSTALB   ,NSTAUB
!
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELD,KLENB,KM,KMLOC
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(IN)  :: PFFT(:,:)
      REAL   ,INTENT(IN)  :: PBUF(:,:)
      REAL   ,INTENT(OUT) :: PGPB(:)
!
      END SUBROUTINE EPRFIBAD 
