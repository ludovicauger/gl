      SUBROUTINE OSNDGPF(PSND,KPARAM,KLEVEL,KSND)

!**** *osndgpf * - Routine to send a distributed output grid point field

!     Purpose.
!     --------
! send this processors part of a distributed output grid point field 

!**   Interface.
!     ----------
!        *CALL* *osndgpf *

!        Explicit arguments :
!        --------------------
!        PSND   : grid point field to send
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being sent and buffered
!        KLEVEL : field level (this should be 0 for surface fields)
!        KSND   : processor we want to send to

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC
      USE YOMDIM   , ONLY : NFLEVG
      USE YOMGEM   , ONLY : NGPTOT   ,NBDYSZ

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)    :: PSND (NBDYSZ)
      INTEGER,INTENT(IN) :: KPARAM,KLEVEL,KSND

      IF( NPROC.GT.1. AND. NGPTOT.GT.0 )THEN
        ITAG = MTAGDISTGP+(KPARAM*NFLEVG+KLEVEL)*NPROC+MYPROC
        CALL MPE_SEND(PSND,NGPTOT,MREALT,NPRCIDS(KSND),
     &                ITAG,0,0,0,IERR)
        IF( IERR.LT.0 )THEN
          CALL ABOR1(' OSNDGPF: GG ERROR IN MPE_SEND')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE OSNDGPF
