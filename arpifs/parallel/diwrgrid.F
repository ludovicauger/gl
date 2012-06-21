      SUBROUTINE DIWRGRID(KIOPROC,KNUM,KIND,KDIM,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPRGPNS  ,NPRGPEW  ,LELAM   ,
     &            NPRINTLEV
      USE YOMMPI   , ONLY : MREALT
      USE YOMPPC   , ONLY : LMOVIE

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
!        Modified : 97-12-08 R. El Khatib NPRINTLEV
!        Modified : 98-03-13 VALPARAISO team
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - PREAL does not contain polar values any longer, and non polar
!            values are stored from its element 1 in all cases.
!          - removal of dummy argument LDWRMO.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PREAL(KDIM)
      REAL ZREALTOT(NGPTOTG)
      REAL ZFLD(NGPTOTMX)

      IF (KIND.EQ.0) THEN

!     send fields to output node  :  KIOPROC

        IF (NGPTOT.GT.0) THEN
          ILEN=NGPTOT
          IF (LMOVIE) THEN
            ITAG=MTAGDISTGP*10+KNUM*KIOPROC*NPROC+MYPROC
          ELSE
            ITAG=MTAGDISTGP+KNUM*KIOPROC*NPROC+MYPROC
          ENDIF
          IF(KIOPROC.NE.MYPROC)THEN
            CALL MPE_SEND(PREAL,ILEN,MREALT,KIOPROC,
     &           ITAG,0,0,0,IERR)
            IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_SEND')
            IF (NPRINTLEV.EQ.2) THEN
              WRITE(NULOUT,*) 'DIWRGRID : send gridpoint field',
     &       ' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,
     &       ' with tag ',ITAG
            ENDIF
          ENDIF
        ENDIF
      ENDIF

      IF (KIND.EQ.1) THEN

!     KIOPROC receives gridpoint field

        DO JB=1,NPRGPEW
          DO JA=1,NPRGPNS
            CALL SET2PE(IRCV,JA,JB,0,0)
            IF (LMOVIE) THEN
              ITAG=MTAGDISTGP*10+KNUM*KIOPROC*NPROC+IRCV
            ELSE
              ITAG=MTAGDISTGP+KNUM*KIOPROC*NPROC+IRCV
            ENDIF
            ILENB=NGPTOTMX
            IF (IRCV.NE.KIOPROC) THEN
              CALL MPE_RECV(ZFLD,ILENB,MREALT,IRCV,ITAG,0,0,
     &             0,ILENR,ISENDER,ITAGR,IERR)
              IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_RECV')
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DIWRGRID : recv gridpoint field',
     &         ' num ',KNUM,' from ',ISENDER,' to ',KIOPROC,
     &         ' with tag ',ITAGR
              ENDIF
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

        PREAL(1:NGPTOTG)=ZREALTOT(1:NGPTOTG)

      ENDIF

      RETURN
      END SUBROUTINE DIWRGRID
