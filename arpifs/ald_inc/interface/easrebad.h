      SUBROUTINE EASREBAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,  
     +                                     PFFT,PGPB,PBUF)
!
!**** *EASREBAD* - Interface between the Fourier buffers and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between the Fourier buffers and the
!        temporary working array of the meridional FFT
!
!**   Interface.
!     ----------
!     *CALL* *EASREBAD(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,PFFT,PGPB,PBUF)
!
!        Explicit arguments :
!        -------------------
!                              LDIO    - IO scheme or not
!                              KFIELD  - number of fields
!                              KSTAB   - start addresses in Fourier buffer
!                              KLENB   - first dimension of I/O buffer
!                              KLENGPB - length of Fourier buffer
!                              KM      - zonal wavenumber
!                              PFFT    - temporary working array of the
!                                           meridional FFT
!                              PGPB    - Fourier space buffer 
!                              PBUF    - IO buffer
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
!                            according to ARPEGE (based on EASRE)
!       
!     ------------------------------------------------------------------
!
      USE YOMDIM   , ONLY : NDGLG
      USE YEMDIM   , ONLY : NDGLSUR
!
!
      REAL PGPB(:)
      REAL PFFT(NDGLSUR,2*KFIELD)
      REAL PBUF(KLENB,NDGLG)
      INTEGER KSTAB(:)
      LOGICAL LDIO
! === END OF INTERFACE BLOCK ===
      END SUBROUTINE EASREBAD
