      SUBROUTINE DIWRGRID(KNUM,KIND,KDIM,PREAL)


      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LELAM
      USE YOMMPI   , ONLY : MREALT
      USE YOMOP    , ONLY : NAGDIO   ,NBSOUT

#ifdef DOC

!**** *DIWRGRID*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRGRID(.....)*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!        The grid point fields of the model.

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        MPP Group *METEO-FRANCE*

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PREAL(KDIM)
      REAL ZREALTOT(NGPTOTG)
      REAL ZFLD(NGPTOTMX)

      JF= KNUM-NBSOUT

      IF (KIND.EQ.0) THEN

!     send fields to output node

        IF (NGPTOT.GT.0) THEN
          ISND=NAGDIO(1,JF)
          ILEN=NGPTOT
          ITAG=MTAGDISTGP+KNUM*ISND*NPROC+MYPROC
          IF(NPRCIDS(ISND).NE.MYPROC)THEN
            CALL MPE_SEND(PREAL,ILEN,MREALT,NPRCIDS(ISND),
     &           ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_SEND')
          ENDIF
        ENDIF
      ENDIF

      IF (KIND.EQ.1) THEN

!     receive gridpoint field

        DO JB=1,NPROCB
          DO JA=1,NPROCA
            IRCV=(JB-1)*NPROCA+JA
            ITAG=MTAGDISTGP+KNUM*NAGDIO(1,JF)*NPROC+IRCV
            ILENB=NGPTOTMX
            IF (NPRCIDS(IRCV).NE.MYPROC) THEN
              CALL MPE_RECV(ZFLD,ILENB,MREALT,NPRCIDS(IRCV),ITAG,0,0,
     &             0,ILENR,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_RECV')
            ELSE
              DO J=1,NGPTOT
                ZFLD(J)=PREAL(J)
              ENDDO
            ENDIF

            IGLOFF=NPTRFRSTLAT(JA)
            IGL1  = NFRSTLAT(JA)
            IGL2  = NLSTLAT(JA)
            IOFF=0
            IF (JA.GT.1) THEN
              IF (NLSTLAT(JA-1).EQ.NFRSTLAT(JA)) THEN
                ILAST=NLSTLAT(JA-1)-1
              ELSE
                ILAST=NLSTLAT(JA-1)
              ENDIF
              DO J=NFRSTLAT(1),ILAST
                IOFF=IOFF+NLOENG(J)
              ENDDO
            ENDIF
            ILEN=0
            ILOFF=0
            DO JGL=IGL1,IGL2
              DO JLON=1,NONL(IGLOFF+JGL-IGL1,JB) 
                ZREALTOT(IOFF+ILOFF+NSTA(IGLOFF+JGL-IGL1,JB)+JLON-1)=
     &           ZFLD(ILEN+JLON)
              ENDDO
              ILEN=ILEN+NONL(IGLOFF+JGL-IGL1,JB)
              ILOFF=ILOFF + NLOENG(JGL)
            ENDDO

          ENDDO
        ENDDO

        IF (.NOT.LELAM) THEN
          IDEB1=1
          IFIN1=NLOENG(1)
          IDEB2=IFIN1+1
          IFIN2=IDEB2+NGPTOTG-1
          IDEB3=IFIN2+1
          IFIN3=KDIM

          PREAL(IDEB1:IFIN1) = ZREALTOT(1)
          PREAL(IDEB2:IFIN2) = ZREALTOT(:)
          PREAL(IDEB3:IFIN3) = ZREALTOT(NGPTOTG)
        ELSE
          PREAL=ZREALTOT
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE DIWRGRID
