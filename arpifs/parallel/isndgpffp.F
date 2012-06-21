      SUBROUTINE ISNDGPFFP(PSND,PFLD,KPARAM,KLEVEL)

!**** *isndgpf * - Routine to distribute an input grid point field
!                  FULL-POS dimensions 

!     Purpose.
!     --------
! distribute and send an input grid point field to the required processors, 
! as per the NPROCA/NPROCB distribution.

!**   Interface.
!     ----------
!        *CALL* *isndgpf *

!        Explicit arguments :
!        --------------------
!        PSND   : grid point field to distribute
!        PFLD   : if nproc is 1 then PFLD is the distributed field
!        KPARAM : grib code or other code to discriminate field
!                 from other fields being distributed and buffered
!        KLEVEL : field level (this should be 0 for surface fields)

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
!        Nils Wedi: taken from ISNDGPF

!     Modifications.
!     --------------
!        Original : 97-07-28
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,NUMPROCFP
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LMESSP
      USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPG  ,NFPRGPLX

      IMPLICIT LOGICAL (L)

      REAL PSND (NFPRGPG)
      REAL PFLD (NFPRGPLX)    
      INTEGER IOFF(NPROCA+1)

      IF( NPROCB.GT.1 ) THEN
        CALL ABOR1(' ISNDGPFFP: NPROCB.GT.1 NOT CODED ...')
      ENDIF

      IOFF(1)=1
      IF(.NOT.LMESSP) THEN
        IOFF(2)=NFPRGPG+1
      ELSE
        DO JA=1,NPROCA
          ILOFF=0
          DO JJ=1,NFPRGPG
            ILOFF=ILOFF+1
            IF( NUMPROCFP(JJ).EQ.JA ) THEN
              IOFF(JA+1)=ILOFF+1
            ENDIF
          ENDDO
        ENDDO
      ENDIF

      DO JB=1,NPROCB
        DO JA=1,NPROCA

          ILEN=IOFF(JA+1)-IOFF(JA)
          DO J=1,ILEN
            PFLD(J)=PSND(IOFF(JA)+J-1)
          ENDDO
          
          IF( ILEN.GT.0 )THEN
            ISND =(JB-1)*NPROCA + JA
            ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+ISND
            IF( NPROC.GT.1 )THEN
              CALL MPE_SEND(PFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' ISNDGPFFP:ERROR IN MPE_SEND')
              ENDIF
            ENDIF
          ENDIF

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ISNDGPFFP
