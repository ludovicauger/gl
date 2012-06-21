      SUBROUTINE ORCVGPFFP(PRCV,PFLD,KPARAM,KLEVEL)

!**** *orcvgpf * - Routine to receive a distributed output grid point field
!                  FULL-POS Dimensions
!     Purpose.
!     --------
! receive a distributed output grid point field from the required 
! processors, as per the NPROCA/NPROCB distribution.

!**   Interface.
!     ----------
!        *CALL* *orcvgpf *

!        Explicit arguments :
!        --------------------
!        PRCV   : global grid point field to be received
!        PFLD   : if nproc is > 1 then PFLD is the distributed field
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
!        Nils Wedi: taken from ORCVGPF,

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

      REAL PRCV (NFPRGPG)
      REAL PFLD (NFPRGPLX)
      INTEGER IOFF(NPROCA+1)

      IF( NPROCB.GT.1 ) THEN
        CALL ABOR1(' ORCVGPF: NPROCB.GT.1 NOT CODED')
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

          IF( NPROC.GT.1 )THEN
            IRCV = (JB-1)*NPROCA + JA
            ITAG = MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+IRCV
            ILENB = NFPRGPLX
            CALL MPE_RECV(PFLD,ILENB,MREALT,NPRCIDS(IRCV),
     &                    ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1(' ORCVGPF: GG ERROR IN MPE_RECV')
            ENDIF
          ENDIF
          
          ILEN=IOFF(JA+1)-IOFF(JA)
          DO J=1,ILEN
            PRCV(IOFF(JA)+J-1)=PFLD(J)
          ENDDO

        ENDDO
      ENDDO
      
      RETURN
      END SUBROUTINE ORCVGPFFP
