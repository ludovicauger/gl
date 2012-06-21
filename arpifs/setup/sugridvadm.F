      SUBROUTINE SUGRIDVADM(KDEB,KFIN,KGP,KFIRST,PFIELD)

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDPHY  , ONLY : NVSF     ,NVCLIP   ,NVCLIV
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMPHYDS , ONLY : CVARSF   ,CVCLIP   ,CVCLIV   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN

#ifdef DOC

!**** *SUGRIDVADM*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRIDVADM(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KDEB   - first latitude to be read from file
!         KFIN   - last latitude to be read from file
!         KGP    - dimension for PFIELD
!         KFIRST - first field to look for in generic arrays
!        OUTPUT:
!         PFIELD - array for fields

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        OPENFA
!        RDGPFA
!        DISGRID
!        FAIRME
!        Is called by SUGRIDF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        from SUGRCLIADM/SUGRIDVA 

!     Modifications.
!     --------------
!        ORIGINAL : 97-12-03
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(IN) :: KGP,KFIRST
      INTEGER, INTENT(OUT) :: KDEB,KFIN
      REAL,INTENT(OUT) :: PFIELD(NGPTOT,KGP)

      REAL ZFIELDBUF(NGPTOTG)
      INTEGER IDATEF(11), IFLD(MAXFIELD)

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

      CALL SUARPIO(1)

!     ------------------------------------------------------------------
!*       2.    OPEN AND CHECK FILE.
!              -------------------

      IF (MYPROC.LE.NSTRIN) THEN
        IFILE=19
        CALL OPENFA(IFILE,IUNTIN,KDEB,KFIN,IINDEX,IDATEF)
      ENDIF

!     ------------------------------------------------------------------
!*       3.    COUNT, THEN POSSIBLY READ & SEND FIELDS TO OTHERS.
!              -------------------------------------------------

      INUM=0
      IFIELD=KFIRST-1
      IND=0

!*       3.1    VARSF

      DO JV=1,NVSF
        IFIELD=IFIELD+1
        IND=IND+1
        IF (CVARSF(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IND
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              INDEX=IINDEX
              CALL RDGPFA(IUNTIN,CVARSF(JV),KDEB,KFIN,INDEX,ZFIELDBUF,
     &                    JV,0,NFLDPTP(IFIELD),'CLIMATE','VARSF',
     &                    .FALSE.)           
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
              PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE 
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       3.2    VCLIP

      DO JV=1,NVCLIP
        IFIELD=IFIELD+1
        IND=IND+1
        IF (CVCLIP(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IND
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              INDEX=IINDEX
              CALL RDGPFA(IUNTIN,CVCLIP(JV),KDEB,KFIN,INDEX,ZFIELDBUF,
     &                    JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIP',
     &                    .FALSE.)           
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
              PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!*       3.3    VCLIV

      DO JV=1,NVCLIV
        IFIELD=IFIELD+1
        IND=IND+1
        IF (CVCLIV(JV).NE.'                ') THEN
          INUM=INUM+1
          IF (INUM.LE.MAXFIELD) THEN
            IFLD(INUM)=IND
            IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
              INDEX=IINDEX
              CALL RDGPFA(IUNTIN,CVCLIV(JV),KDEB,KFIN,INDEX,ZFIELDBUF,
     &                    JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIV',
     &                    .FALSE.)           
              CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
! for myself (I/O)
              PFIELD(1:NGPTOT,IND)=ZFIELDBUF(1:NGPTOT)
            ENDIF
          ELSE
            WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
            CALL ABOR1('SUGRIDVADM : ABOR1 CALLED')
          ENDIF
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
!*       4.    CLOSE FILE.
!              ----------

      IF (MYPROC.LE.NSTRIN) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------
!*       5.    RECEIVE FIELDS.
!              --------------

      DO JNUM=1,INUM
        IF (NAGDIO(1,JNUM).NE.MYPROC) THEN
          IFIELD=IFLD(JNUM)
          CALL DISGRID(JNUM,1,NGPTOT,PFIELD(1,IFIELD))
        ENDIF
      ENDDO

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUGRIDVADM
