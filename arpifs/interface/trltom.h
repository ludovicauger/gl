      SUBROUTINE TRLTOM(PFBUF,KFBUFL,KLENL,KLENM,KSTA,KFIELD)

!**** *trltom * - transposition in Fourierspace

!     Purpose.
!     --------
!              Transpose Fourier coefficients from partitioning
!              over latitudes to partitioning over wave numbers
!              This is done between inverse Legendre Transform
!              and inverse FFT.
!              This is the inverse routine of TRMTOL.

!**   Interface.
!     ----------
!        *call* *trltom(...)*

!        Explicit arguments : PFBUF  - Fourier coefficient buffer. It is
!        --------------------          used for both input and output.
!                                      KSTA 
!                             KFBUFL - Dimension of PFBUF
!                             KLENL  - Size of data sent to other PE's
!                             KLENM  - Size of data recieved from other
!                                      PE's
!                             KSTA   - Start address of data sent to/
!                                      received from other PE's
!                             KFIELD - Number of fields communicated

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified : 97-06-18 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPRTRW   ,LFAST
      USE YOMMP    , ONLY : NPRCIDS  ,NPHASE   ,MYSETW   ,MYSENDA  ,
     &            MYRECVA  ,MYMSGS   ,MYSENDSETA,MYRECVSETA,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGLM
      USE YOMMPI   , ONLY : MREALT
      USE YOMGT0B  , ONLY : MSTABF   ,NLENGB

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KFBUFL,KFIELD
      INTEGER,INTENT(IN)  :: KLENL(1:NPRTRW+1)
      INTEGER,INTENT(IN)  :: KLENM(1:NPRTRW+1)
      INTEGER,INTENT(IN)  :: KSTA (1:NPRTRW+1)
      REAL   ,INTENT(INOUT)  :: PFBUF(:)
      END SUBROUTINE TRLTOM
