      SUBROUTINE ISNDGPF(PSND,PFLD,KPARAM,KLEVEL)

!**** *isndgpf * - Routine to distribute an input grid point field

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTMX

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN)     :: PSND (NDLON*(NDGL+2))
      REAL,INTENT(OUT)    :: PFLD (NGPTOTMX)
      INTEGER,INTENT(IN)  :: KPARAM,KLEVEL

      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS

          IGLOFF=NPTRFRSTLAT(JA)
          IGL1 = NFRSTLAT(JA)
          IGL2 = NLSTLAT(JA)

          IOFF=0
          IF(JA.GT.1) THEN
            IF( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) )THEN
              ILAST=NLSTLAT(JA-1)-1
            ELSE
              ILAST=NLSTLAT(JA-1)
            ENDIF
            DO J=NFRSTLAT(1),ILAST
              IOFF=IOFF+NLOENG(J)
            ENDDO
          ENDIF

          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
              PFLD(ILEN+JLON)=
     &          PSND(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)
            ENDDO
            ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO

          IF( ILEN.GT.0 )THEN
            CALL SET2PE(ISND,JA,JB,0,0)
            ITAG=MTAGDISTGP+(KPARAM*NFLEVG+KLEVEL)*NPROC+ISND
            IF( NPROC.GT.1 )THEN
              CALL MPE_SEND(PFLD,ILEN,MREALT,NPRCIDS(ISND),
     &                      ITAG,0,0,0,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1(' ISNDGPF:ERROR IN MPE_SEND')
              ENDIF
            ENDIF
          ENDIF

        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ISNDGPF
