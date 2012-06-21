      SUBROUTINE TRLTOM(PFBUF,KFBUFL,KFBUFM,KLENL,KLENM,KSTA,KFIELD)

!**** *trltom * - transposition in Fourierspace

!     Purpose.
!     --------
!              transpose Fourier buffer from partitioning
!              over latitudes to partitioning over wave numbers

!**   Interface.
!     ----------
!        *call* *trltom*

!        Explicit arguments : PFBUF  -
!        -------------------- KFBUFL -
!                             KFBUFM -
!                             KLENL  -
!                             KLENM  -
!                             KSTA   -
!                             KFIELD -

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

      USE YOMCT0   , ONLY : NPROC    ,NPROCA
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,NPHASE   ,MYSENDA  ,
     &            MYRECVA  ,MYMSGS   ,MYSENDSETA,MYRECVSETA,NCOMBFLEN
      USE YOMTAG   , ONLY : MTAGLM
      USE YOMMPI   , ONLY : MREALT
      USE YOMGT0B  , ONLY : MSTABF   ,NLENGB

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KFBUFL,KFBUFM,KFIELD
      INTEGER,INTENT(IN)  :: KLENL(1:NPROCA+1)
      INTEGER,INTENT(IN)  :: KLENM(1:NPROCA+1)
      INTEGER,INTENT(IN)  :: KSTA (1:NPROCA+1)
      REAL   ,INTENT(INOUT)  :: PFBUF(:)
      END SUBROUTINE TRLTOM
