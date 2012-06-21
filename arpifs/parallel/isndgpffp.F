      SUBROUTINE ISNDGPFFP(PSND,PFLD,KPARAM,KLEVEL)

!**** *isndgpf * - Routine to distribute an input grid point field
!                  FULL-POS dimensions 

!     Purpose.
!     --------
! distribute and send an input grid point field to the required processors, 
! as per the NPRGPNS/NPRGPEW distribution.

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
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
      USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPG  ,NFPRGPLX

      IMPLICIT LOGICAL (L)

      REAL PSND (NFPRGPG)
      REAL PFLD (NFPRGPLX)    

      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS

          IF( NPROC.GT.1 )THEN

            CALL SET2PE(ISND,JA,JB,0,0)
            ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+ISND

            ILEN=0
            DO JJ=1,NFPRGPG
              IF( NUMPROCFP(JJ).EQ.ISND ) THEN
                ILEN=ILEN+1
                PFLD(ILEN)=PSND(JJ)
              ENDIF
            ENDDO

            IF( ILEN.GT.0 )THEN
              CALL MPE_SEND(PFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' ISNDGPFFP:ERROR IN MPE_SEND')
              ENDIF
            ENDIF

          ELSE

            DO JJ=1,NFPRGPG
              PFLD(JJ)=PSND(JJ)
            ENDDO

          ENDIF

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ISNDGPFFP
