      SUBROUTINE EPRFIB(LDIO,KFIELD,KSTAB,KLENB,KM,KMLOC,PFFT
     S                  ,PGPB,PBUF)
!
!**** *EPRFIB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT
!
!**   Interface.
!     ----------
!     *CALL* *EPRFIB(KSTAB,KLENB,KLENGPB,KFLEV,PGPB,PFFT,KM1,KM2,KFTM)
!
!        Explicit arguments :
!        -------------------
!                 KFLDS   : number of fileds to extract
!                 PFFT    : temporary working array of the meridional FFT
!                 KM      : meridional wavenumber
!                 PBUF    : IO buffer
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   None.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!
!     Author.
!     -------
!        ALADIN/MICECO
!
!     Modifications.
!     --------------
!        Original : 92-04-29
!     ------------------------------------------------------------------
!
      USE YOMDIM   , ONLY : NSTALB   ,NSTAUB
!
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELD,KLENB,KM,KMLOC
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(OUT) :: PFFT(:,:)
      REAL   ,INTENT(IN) ::  PBUF(:,:)
      REAL   ,INTENT(IN) ::  PGPB(:)
!
      END  SUBROUTINE EPRFIB
