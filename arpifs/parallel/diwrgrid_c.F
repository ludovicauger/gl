      SUBROUTINE DIWRGRID_C(KIOPROC,KNUM,KIND,KDIM,PREAL)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,NSTA     ,NONL     ,
     &            NPTRFRSTLAT,NFRSTLAT ,NLSTLAT
      USE YOMTAG   , ONLY : MTAGDISTGP
      USE YOMGEM   , ONLY : NLOENG   ,NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,NPRINTLEV
      USE YOMMPI   , ONLY : MREALT

#ifdef DOC

!**** *DIWRGRID*  - SEND OR RECEIVE GRID-POINT DATA (OUTPUT)

!     Purpose.
!     --------
!           ARPEGE file.

!**   Interface.
!     ----------
!        *CALL* *DIWRGRID_C(.....)*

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
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)


      REAL PREAL(KDIM)
      REAL ZREALTOT(NGPTOTG)
      REAL ZFLD(NGPTOTMX)

      IF (KIND.EQ.0) THEN

!     send fields to output node : KIOPROC

        IF (NGPTOT.GT.0) THEN
          ILEN=NGPTOT
          ITAG=MTAGDISTGP+KNUM*KIOPROC*NPROC+MYPROC
          IF(NPROC.GT.1)THEN
            CALL MPE_SEND(PREAL,ILEN,MREALT,KIOPROC,ITAG,0,0,0,IERR)
            IF (NPRINTLEV.EQ.2) THEN
              WRITE(NULOUT,*) 'DIWRGRID : send gridpoint field',
     &       ' num ',KNUM,' from ',MYPROC,' to ',KIOPROC,
     &       ' with tag ',ITAG
            ENDIF
            IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_SEND')
          ENDIF
        ENDIF
      ENDIF

      IF (KIND.EQ.1) THEN

!     KIOPROC receives gridpoint field

        DO JB=1,NPROCB
          DO JA=1,NPROCA
            ILENB=NGPTOTMX
            IRCV=(JB-1)*NPROCA+JA
            ITAG=MTAGDISTGP+KNUM*KIOPROC*NPROC+IRCV
            IF (NPRCIDS(IRCV).NE.KIOPROC) THEN
              CALL MPE_RECV(ZFLD,ILENB,MREALT,NPRCIDS(IRCV),ITAG,0,0,
     &         0,ILENR,ISENDER,ITAGR,IERR)
              IF (NPRINTLEV.EQ.2) THEN
                WRITE(NULOUT,*) 'DIWRGRID : recv gridpoint field',
     &         ' num ',KNUM,' from ',ISENDER,' to ',KIOPROC,
     &         ' with tag ',ITAGR
              ENDIF
              IF (IERR.LT.0) CALL ABOR1('DIWRGRID: ERROR IN MPE_RECV')
            ELSE
              DO J=1,NGPTOT
                ZFLD(J)=PREAL(J)
              ENDDO
            ENDIF

            IGLOFF= NPTRFRSTLAT(JA)
            IGL1 =NFRSTLAT(JA)
            IGL2 =NLSTLAT(JA)
            IOFF =0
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

        IDEB1=1
        IFIN1=NLOENG(1)
        IDEB2=IFIN1+1
        IFIN2=IDEB2+NGPTOTG-1
        IDEB3=IFIN2+1
        IFIN3=KDIM

        PREAL(IDEB1:IFIN1)=ZREALTOT(1)
        PREAL(IDEB2:IFIN2)=ZREALTOT(:)
        PREAL(IDEB3:IFIN3)=ZREALTOT(NGPTOTG)

      ENDIF

      RETURN
      END SUBROUTINE DIWRGRID_C
