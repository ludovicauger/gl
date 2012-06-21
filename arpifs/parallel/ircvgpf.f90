      SUBROUTINE IRCVGPF(PRCV,PFLD,KPARAM,KLEVEL,KRCV)

!**** *ircvgpf * - Routine to receive a distributed grid point field

!     Purpose.
!     --------
! receive this processors part of a distributed input grid point field 
! as per the NPRGPNS/NPRGPEW distribution.

!**   Interface.
!     ----------
!        *CALL* *ircvgpf *

!        Explicit arguments :
!        --------------------
!        PRCV   : grid point field to receive
!        PFLD   : if nproc is 1 then PFLD is the distributed field
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being distributed and buffered
!        KLEVEL : field level (this should be 0 for surface fields)
!        KRCV   : processor we want to receive from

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
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX ,NBDYSZ

      IMPLICIT LOGICAL (L)

      REAL,INTENT(OUT)    :: PRCV (NBDYSZ)
      REAL,INTENT(IN)     :: PFLD (NGPTOTMX)
      INTEGER,INTENT(IN)  :: KPARAM,KLEVEL,KRCV

      IF( NGPTOT.GT.0 )THEN
        ITAG=MTAGDISTGP+(KPARAM*NFLEVG+KLEVEL)*NPROC+MYPROC
        IF( NPROC.GT.1 )THEN
          CALL MPE_RECV(PRCV,NGPTOT,MREALT,NPRCIDS(KRCV),ITAG,
     &                  0,0,0,ILEN,ISENDER,ITAGR,IERR)
          IF( IERR.LT.0 ) CALL ABOR1(' IRCVGPF:ERROR IN MPE_RECV')
        ELSE
          ILEN=NGPTOT
          DO J=1,ILEN
            PRCV(J)=PFLD(J)
          ENDDO
        ENDIF
        IF( ILEN.NE.NGPTOT )THEN
          CALL ABOR1(' IRCVGPF: INVALID RECEIVE MESSAGE LENGTH')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE IRCVGPF
