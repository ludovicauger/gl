      SUBROUTINE ISNDEZON(PSND,PFLD,KPARAM,KLEVEL)

!**** *isndgpf * - Routine to distribute an input grid point field
!                  EZONE dimensions 

!     Purpose.
!     --------
! distribute and send an input grid point field to the required processors, 
! as per the NSTREFP distribution.

!**   Interface.
!     ----------
!        *CALL* *isndezon *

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
!        G. Radnoti: taken from ISNDGPF

!     Modifications.
!     --------------
!        Original : 97-07-28
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMFPG   , ONLY : NFPLEV  
      USE YOMFPEZO , ONLY : NFPEG, NFPEX, NSTREFP, NFPSTAE 

      IMPLICIT LOGICAL (L)

      REAL PSND (NFPEG)
      REAL PFLD (NFPEX)    

      DO J=1,NSTREFP
          IF( NSTREFP.GT.1 ) THEN
            ISND=J
            ITAG=MTAGDISTGP+(KPARAM*NFPLEV+KLEVEL)*NSTREFP+ISND
            ILEN=0
            IST=NFPSTAE(J)
            IF (J.LT.NSTREFP) THEN
                 IEND=NFPSTAE(J+1) - 1
            ELSE
                 IEND=NFPEG
            ENDIF              
            DO JJ=1,NFPEG
              IF( JJ.GE.IST.AND.JJ.LE.IEND ) THEN
                ILEN=ILEN+1
                PFLD(ILEN)=PSND(JJ)
              ENDIF
            ENDDO

            IF( ILEN.GT.0 )THEN
              CALL MPE_SEND(PFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' ISNDEZON:ERROR IN MPE_SEND')
              ENDIF
            ENDIF
          ELSE
            DO JJ=1,NFPEG
              PFLD(JJ)=PSND(JJ)
            ENDDO
          ENDIF        
      ENDDO
      RETURN
      END SUBROUTINE ISNDEZON
