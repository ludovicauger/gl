      SUBROUTINE IRCVGPFFP(PRCV,PFLD,KPARAM,KLEVEL,KRCV)

!**** *ircvgpf * - Routine to receive a distributed grid point field
!                  FULL- POS Dimensioning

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
!        Nils Wedi: taken from IRCVGPF

!     Modifications.
!     --------------
!        Original : 97-07-28
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC
      USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPL  ,NFPRGPLX

      IMPLICIT LOGICAL (L)

      REAL PRCV (NFPRGPL)
      REAL PFLD (NFPRGPLX)

      IF( NFPRGPL.GT.0 )THEN
        ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+MYPROC
        IF( NPROC.GT.1 )THEN
          CALL MPE_RECV(PRCV,NFPRGPL,MREALT,NPRCIDS(KRCV),ITAG,
     &                  0,0,0,ILEN,ISENDER,ITAGR,IERR)
          IF( IERR.LT.0 ) CALL ABOR1(' IRCVGPF:ERROR IN MPE_RECV')
        ELSE
          ILEN=NFPRGPL
          DO J=1,ILEN
            PRCV(J)=PFLD(J)
          ENDDO
        ENDIF
        IF( ILEN.NE.NFPRGPL )THEN
          CALL ABOR1(' IRCVGPFFP: INVALID RECEIVE MESSAGE LENGTH')
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE IRCVGPFFP
