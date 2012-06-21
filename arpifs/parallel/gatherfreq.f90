      SUBROUTINE GATHERFREQ(PLFREQ,PFREQ,PFREQ2,KVIMOD,KLCFRQ,KCHECK)

!**** *GATHERFREQ*  - Gather partitioned frequency arrays to global form

!     Purpose.
!     --------
!           Gather global versions of FREQ and FREQ2 arrays on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERFREQ(PLFREQ,PFREQ,PFREQ2,KVIMOD,KLCFRQ,KCHECK)

!        Explicit arguments :
!        --------------------
!        PLFREQ          : Local frequency array  (input)
!        PFREQ,PFREQ2    : Global frequency arrays (output)
!        KCHECK          : Global check sum

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        MPE_SEND, MPE_RECV  -  communication interface

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 97-12-12
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NUMXP    ,NXMAX    ,NXPECG
      USE YOMCT0   , ONLY : NPRTRW
      USE YOMLAP   , ONLY : MYMS
      USE YOMMP    , ONLY : NPRCIDS  ,NUMXPP   ,NCOMBFLEN     ,MYSENDA,
     &         MYRECVA,     NPTRMS   ,NALLMS
      USE YOMMPI   , ONLY : MREALT
      USE YOMLUN   , ONLY : NULERR
      USE YOMTAG   , ONLY : MTAGFREQ

      IMPLICIT LOGICAL(L)
      REAL,INTENT(IN) :: PLFREQ(KVIMOD,KLCFRQ)
      REAL,INTENT(OUT) :: PFREQ(NXPECG*3,KVIMOD),PFREQ2(NXPECG*6,KVIMOD)

      REAL,ALLOCATABLE :: ZRECVBUF(:,:)

!     1.    Store local frequencies in global arrays
!           ----------------------------------------

      ILCFRQ =0
      DO JMLOC=1,NUMXP
        IM=MYMS(JMLOC)
        ICFRQ=(IM*(NXMAX+1)-IM*(IM-1)/2)*3
        ICFREQ=2*ICFRQ

        DO JK=1,KVIMOD
          IORDR=3*(NXMAX+1-IM)
!OCL NOVREC
          DO J=1,IORDR
            PFREQ (ICFRQ+J,JK)=PLFREQ(JK,ILCFRQ+J)
            PFREQ2(ICFREQ+2*(J-1)+1,JK)=PLFREQ(JK,ILCFRQ+J)
            PFREQ2(ICFREQ+2*(J-1)+2,JK)=PLFREQ(JK,ILCFRQ+J)
          ENDDO
        ENDDO

        ILCFRQ=ILCFRQ+IORDR
      ENDDO
      ICFRQTOT=ILCFRQ

!     ------------------------------------------------------------------

!     2.    Send local spectral arrays to all PE's in the A-set
!           ---------------------------------------------------

      ALLOCATE (ZRECVBUF(KVIMOD,NXPECG*3))
      IBUFLEN=SIZE(ZRECVBUF)
      ITAG=MTAGFREQ
      ISENDLEN=KVIMOD*ILCFRQ
      DO JROCA=1,NPRTRW-1

        ISEND=MYSENDA(JROCA)
        CALL MPE_SEND(PLFREQ,ISENDLEN,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &       IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERFREQ : ERROR IN MPE_SEND')

        IRECV=MYRECVA(JROCA)
        CALL MPE_RECV(ZRECVBUF,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                ITAG,0,0,0,ILREC,IRECVID,ITAG,IERR)
        IF (IERR.LT.0) CALL ABOR1(' GATHERFREQ : ERROR IN MPE_RECV')

        CALL PE2SET(IRECVID,IA,IB,IRECVSETA,IV)
        IRECVNUMXP=NUMXPP(IRECVSETA)

        IRCFRQ =0
        DO JMLOC=1,IRECVNUMXP
          IM=NALLMS(NPTRMS(IRECVSETA)-1+JMLOC)
          ICFRQ=(IM*(NXMAX+1)-IM*(IM-1)/2)*3
          ICFREQ=2*ICFRQ
          DO JK=1,KVIMOD
            IORDR=3*(NXMAX+1-IM)
!OCL NOVREC
            DO J=1,IORDR
              PFREQ (ICFRQ+J         ,JK)=ZRECVBUF(JK,IRCFRQ+J)
              PFREQ2(ICFREQ+2*(J-1)+1,JK)=ZRECVBUF(JK,IRCFRQ+J)
              PFREQ2(ICFREQ+2*(J-1)+2,JK)=ZRECVBUF(JK,IRCFRQ+J)
            ENDDO
          ENDDO

          IRCFRQ=IRCFRQ+IORDR
        ENDDO
        ICFRQTOT=ICFRQTOT+IRCFRQ
      ENDDO

      KCHECK=ICFRQTOT*2

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GATHERFREQ
