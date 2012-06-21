      SUBROUTINE DIWRGRID(KIOPROC,KNUM,KIND,KDIM,PREAL,LDWRMO)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LELAM   ,
     &            NPRINTLEV
      USE YOMMPI   , ONLY : MREALT
      USE YOMPPC   , ONLY : LMOVIE
      USE YOMDIM   , ONLY : NDGLG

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

        DO JB=1,NPROCB
          DO JA=1,NPROCA
            IRCV=(JB-1)*NPROCA+JA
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

        IF (.NOT.LELAM.AND..NOT.LDWRMO) THEN
          IDEB1=1
          IFIN1=NLOENG(1)
          IDEB2=IFIN1+1
          IFIN2=IDEB2+NGPTOTG-1
          IDEB3=IFIN2+1
          IFIN3=KDIM
          ZNP=0.
          DO JLON=1,NLOENG(1)
            ZNP=ZNP+ZREALTOT(JLON)
          ENDDO
          ZNP=ZNP/NLOENG(1)
          ZSP=0.
          DO JLON=1,NLOENG(NDGLG)
            ZSP=ZSP+ZREALTOT(NGPTOTG-NLOENG(NDGLG)+JLON)
          ENDDO
          ZSP=ZSP/NLOENG(NDGLG)

          PREAL(IDEB1:IFIN1) = ZNP
          PREAL(IDEB2:IFIN2) = ZREALTOT(:)
          PREAL(IDEB3:IFIN3) = ZSP
        ELSE
          PREAL=ZREALTOT
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE DIWRGRID
