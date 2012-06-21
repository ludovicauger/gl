      SUBROUTINE EASREB(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     +                  PFFT,PGPB,PBUF)
!
!**** *EASREB* - Interface between the Fourier buffers and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT
!
!**   Interface.
!     ----------
!     *CALL* *EASREB(...)*
!
!        Explicit arguments :
!        -------------------
!                              KSTAB   - start addresses in Fourier buffer
!                              KLENB   - first dimension of I/O buffer
!                              KLENGPB - length of Fourier buffer
!                              PGPB    - Fourier space buffer
!                              PFFT    - temporary working array of the
!                                           meridional FFT
!                              KM      - zonal wavenumber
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
!        Checked  : 95-06-07  F90-LD
!        Modified : 96-05-20  Patrick Le Moigne: rewrite transforms
!                             according to Arpege.
!     ------------------------------------------------------------------
!
      USE YEMDIM   , ONLY : NDGLSUR
      USE YOMDIM   , ONLY : NDGLG
!
      REAL PGPB(:)
      REAL PFFT(NDGLSUR,2*KFIELD)
      INTEGER KM,KMLOC,KFIELD,KLENB
      REAL PBUF(KLENB,NDGLG)
      INTEGER KSTAB(:)
      LOGICAL LDIO
      END SUBROUTINE EASREB
