      SUBROUTINE TRMTOL(PFBUF,KFBUF,KLENL,KLENM,KSTA,KFIELD)

!**** *trmtol * - transposition in Fourier space

!     Purpose.
!     --------
!              Transpose Fourier buffer data from partitioning
!              over wave numbers to partitioning over latitudes


!**   Interface.
!     ----------
!        *call* *trmtol*

!        Explicit arguments : PFBUF   -
!        -------------------- KFBUF   -
!                             KLENL   -
!                             KLENM   -
!                             KSTA    -
!                             KFIELD  -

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
!        Modified : 97-06-17 G. Mozdzynski - control MPI mailbox use
!                                            (NCOMBFLEN) for nphase.eq.1
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,NPHASE   ,MYSENDA  ,
     &            MYRECVA  ,MYMSGS   ,MYSENDSETA,MYRECVSETA,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGML
      USE YOMMPI   , ONLY : MREALT
      USE YOMGT0B  , ONLY : MSTABF   ,NLENGB

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)    :: KFBUF,KFIELD
      INTEGER,INTENT(IN)    :: KLENL(1:NPROCA+1)
      INTEGER,INTENT(IN)    :: KLENM(1:NPROCA+1)
      INTEGER,INTENT(IN)    :: KSTA (1:NPROCA+1)
      REAL   ,INTENT(INOUT) :: PFBUF(:)
      END SUBROUTINE TRMTOL
