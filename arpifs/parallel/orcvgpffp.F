      SUBROUTINE ORCVGPFFP(PRCV,PFLD,KPARAM,KLEVEL)

!**** *orcvgpf * - Routine to receive a distributed output grid point field
!                  FULL-POS Dimensions
!     Purpose.
!     --------
! receive a distributed output grid point field from the required 
! processors, as per the NPRGPNS/NPRGPEW distribution.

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
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
      USE YOMFPG   , ONLY : NFPLEV   ,NFPRGPG  ,NFPRGPLX

      IMPLICIT LOGICAL (L)

      REAL PRCV (NFPRGPG)
      REAL PFLD (NFPRGPLX)

      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS

          IF( NPROC.GT.1 )THEN

            CALL SET2PE(IRCV,JA,JB,0,0)
            ITAG = MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NPROC+IRCV
            ILENB = NFPRGPLX

            ILENR0=0
            DO JJ=1,NFPRGPG
              IF( NUMPROCFP(JJ).EQ.IRCV ) ILENR0=ILENR0+1
              IF( ILENR0.GT.0 ) EXIT
            ENDDO

            IF ( ILENR0.GT.0 ) THEN
              CALL MPE_RECV(PFLD,ILENB,MREALT,NPRCIDS(IRCV),
     &                    ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
            ENDIF

            IF( IERR.LT.0 )THEN
              CALL ABOR1(' ORCVGPF: GG ERROR IN MPE_RECV')
            ENDIF

            ILENR0=0
            DO JJ=1,NFPRGPG
              IF( NUMPROCFP(JJ).EQ.IRCV ) THEN
                ILENR0=ILENR0+1
                PRCV(JJ)=PFLD(ILENR0)
              ENDIF
            ENDDO

          ELSE

            DO JJ=1,NFPRGPG
              PRCV(JJ)=PFLD(JJ)
            ENDDO

          ENDIF
          
        ENDDO
      ENDDO
      
      RETURN
      END SUBROUTINE ORCVGPFFP
