      SUBROUTINE ORCVGPF(PRCV,PFLD,KPARAM,KLEVEL)

!**** *orcvgpf * - Routine to receive a distributed output grid point field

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
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-19
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PFLD does not contain polar values any longer, and non polar
!            values are stored from its element 1.
!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : NPRCIDS  ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMMPI   , ONLY : MREALT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOTMX

      IMPLICIT LOGICAL (L)

!     * Remark: the actual useful dimension for PRCV is NGPTOTG.
!       Dimension NDLON*(NDGLG+2) is kept for consistency with callers.
      REAL,INTENT(OUT)    :: PRCV (NDLON*(NDGL+2))
      REAL,INTENT(IN)     :: PFLD (NGPTOTMX)
      INTEGER,INTENT(IN)  :: KPARAM,KLEVEL

      DO JB=1,NPRGPEW
        DO JA=1,NPRGPNS
          IGLOFF = NPTRFRSTLAT(JA)
          IGL1 = NFRSTLAT(JA)
          IGL2 = NLSTLAT(JA)
          IOFF = 0
          IF(JA.GT.1) THEN
            IF( NLSTLAT(JA-1).EQ.NFRSTLAT(JA) )THEN
              ILAST = NLSTLAT(JA-1)-1
            ELSE
              ILAST = NLSTLAT(JA-1)
            ENDIF
            DO J=NFRSTLAT(1),ILAST
              IOFF = IOFF+NLOENG(J)
            ENDDO
          ENDIF
          IF( NPROC.GT.1 )THEN
            CALL SET2PE(IRCV,JA,JB,0,0)
            ITAG = MTAGDISTGP+(KPARAM*NFLEVG+KLEVEL)*NPROC+IRCV
            ILENB = NDLON*(NDGL+2)
            CALL MPE_RECV(PFLD,ILENB,MREALT,NPRCIDS(IRCV),
     &                    ITAG,0,0,0,ILENR,ISENDER,ITAGR,IERR)
            IF( IERR.LT.0 )THEN
              CALL ABOR1(' ORCVGPF: GG ERROR IN MPE_RECV')
            ENDIF
          ENDIF
          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB)
              PRCV(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=
     &          PFLD(ILEN+JLON)
            ENDDO
            ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,JB)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE ORCVGPF
