      SUBROUTINE GATHERBDY(PRBDY,PRBDYG)

!**** *GATHERBDY*  - Gather a partitioned boundary array to global form

!     Purpose.
!     --------
!           Gather global version of a boundary field RXXX(NBDYSZ) array
!           on each PE

!**   Interface.
!     ----------
!        *CALL* *GATHERBDY(PRBDY,PRBDYG)

!        Explicit arguments :
!        --------------------
!        PRBDY (NBDYSZ)  : Local version of PRBDY (input)
!        PRBDYG(NGPTOTG) : Global version of PRBDY (output)

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original  : 96-05-05
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,LMESSP
      USE YOMMP    , ONLY : NPRCIDS  ,MYSETA   ,MYSETB   ,NLAGBDY  ,
     &            MYSENDG  ,MYRECVG  ,NSTA     ,NONL     ,NPTRFRSTLAT,
     &            NFRSTLAT ,NLSTLAT
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGBDY
      USE YOMGEM   , ONLY : NLOEN    ,NLOENG   ,NGPTOT   ,NGPTOTMX   ,
     &            NGPTOTG
      USE YOMLUN   , ONLY : NULERR

      IMPLICIT LOGICAL(L)
      REAL ,INTENT(IN)  :: PRBDY(:)
      REAL ,INTENT(OUT) :: PRBDYG(:)
! === END OF INTERFACE BLOCK ===

      REAL ZPRBDY(NGPTOTMX)
!     ------------------------------------------------------------------

!     1.    Send local spectral arrays to all PEs
!           --------------------------------------------------------


      IFPT = 1
      ITOTREC = 0
      ITOTADD = 0

      ITAG=MTAGBDY
      IBUFLEN=NGPTOTMX
      DO JROC=1,NPROC+NLAGBDY

        IF (JROC.LT.NPROC) THEN
          ISEND=MYSENDG(JROC)
          CALL MPE_SEND(PRBDY,NGPTOT,MREALT,NPRCIDS(ISEND),ITAG,0,0,0,
     &       IERR)
          IF (IERR.LT.0) CALL ABOR1(' GATHERBDY : ERROR IN MPE_SEND')
        ENDIF

        IF (JROC.GT.NLAGBDY) THEN
          IF (JROC.LT.NPROC+NLAGBDY) THEN
            IRECV=MYRECVG(JROC-NLAGBDY) 
            CALL MPE_RECV(ZPRBDY,IBUFLEN,MREALT,NPRCIDS(IRECV),
     &                     ITAG,0,0,0,ILREC,IRECVID,ITAGR,IERR)
            IF (IERR.LT.0) CALL ABOR1(' GATHERBDY : ERROR IN MPE_RECV')
            ITOTREC = ITOTREC+ILREC

!   Determine A-set and B-set for the PE sending data

            IAPROC=MOD(IRECVID-1,NPROCA)+1
            IBPROC=(IRECVID-1)/NPROCA+1
          ELSE

!   Store local data in the proper place in the global array

            IAPROC=MYSETA
            IBPROC=MYSETB
            ZPRBDY(1:NGPTOT)=PRBDY(1:NGPTOT)
            ITOTREC = ITOTREC+NGPTOT
          ENDIF

!   Determine where to store the received data

          IOFF = 0
          IF(IAPROC.GT.1) THEN
            IF( NLSTLAT(IAPROC-1).EQ.NFRSTLAT(IAPROC) )THEN
              ILAST = NLSTLAT(IAPROC-1)-1
            ELSE
              ILAST = NLSTLAT(IAPROC-1)
            ENDIF
            DO J=NFRSTLAT(1),ILAST
              IOFF = IOFF+NLOENG(J)
            ENDDO
          ENDIF
          IGLOFF = NPTRFRSTLAT(IAPROC)
          IGL1 = NFRSTLAT(IAPROC)
          IGL2 = NLSTLAT(IAPROC)

!   Store the received data in the global array

          ILEN = 0
          ILOFF = 0
          DO JGL=IGL1,IGL2
            ITOTADD = ITOTADD+NONL(IGLOFF+JGL-IGL1,IBPROC)
            DO JLON=1,NONL(IGLOFF+JGL-IGL1,IBPROC)
              PRBDYG(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,IBPROC)+JLON-1)=
     &          ZPRBDY(ILEN+JLON+IFPT-1)
            ENDDO
            ILEN = ILEN + NONL(IGLOFF+JGL-IGL1,IBPROC)
            ILOFF = ILOFF + NLOENG(JGL)
          ENDDO
        ENDIF
      ENDDO
      
      IF(ITOTREC.NE.NGPTOTG) THEN
        WRITE(NULERR,*)'ITOTREC= ',ITOTREC,' NGPTOTG=',NGPTOTG
        CALL ABOR1(' GATHERBDY : DID NOT RECIEVE CORRECT DATA')
      ENDIF
      IF(ITOTADD.NE.NGPTOTG) THEN
        WRITE(NULERR,*)'ITOTADD= ',ITOTADD,' NGPTOTG=',NGPTOTG
        CALL ABOR1(' GATHERBDY : DID NOT WORK')
      ENDIF

      RETURN
      END SUBROUTINE GATHERBDY
