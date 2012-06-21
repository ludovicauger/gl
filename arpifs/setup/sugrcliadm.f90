      SUBROUTINE SUGRCLIADM(KDEB,KFIN,KGP,KFIRST,PFIELD)


      USE YOMLUN   , ONLY : NULOUT
      USE YOMDPHY  , ONLY : NVCLIX
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMPHYDS , ONLY : CVCLIX   ,NFLDPTP
      USE YOMMCC   , ONLY : LMCC01
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN

#ifdef DOC

!**** *SUGRCLIADM*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRCLIADM(...)*

!        Explicit arguments :
!        ------------------
!        INPUT:
!         KDEB   - first latitude to be read from file
!         KFIN    - last latitude to be read from file
!         KGP     - dimension for PFIELD
!         KFIRST  - first field to be filled in PFIELD
!        OUTPUT:
!         PFIELD  - array for fields

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls 'FA' and LFI routines.
!        Is called by SUGRIDF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        K. YESSAD and RYAD EL KHATIB *METEO-FRANCE*
!        after routine SUGRCLIA 

!     Modifications.
!     --------------
!        ORIGINAL : 97-11-17
!        Modified 98-08-10 by K. YESSAD: removal of a false comment.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

      INTEGER, INTENT(OUT) :: KDEB,KFIN
      INTEGER, INTENT(IN) :: KGP,KFIRST
      REAL,INTENT(OUT) :: PFIELD(NGPTOT,KGP)

!     LOCAL:
      REAL ZFIELDBUF(NGPTOTG)
      INTEGER IDATEF(11), IFLD(MAXFIELD)


!     ------------------------------------------------------------------



!*       1.    OPEN AND CHECK FILE.
!              --------------------

      IF (MYPROC.LE.NSTRIN) THEN
        IFILE=10
        CALL OPENFA(IFILE,IUNTIN,KDEB,KFIN,IINDEX,IDATEF)
      ENDIF


!*     2.    COUNT, THEN POSSIBLY READ & SEND FIELDS TO OTHERS
!            -------------------------------------------------

        INUM=0
        IFIELD=KFIRST-1

        DO JV=1,NVCLIX
          IFIELD=IFIELD+1
          INDEX=IINDEX
          IF(CVCLIX(JV).NE.'                '.AND..NOT.LMCC01) THEN
            INUM=INUM+1
            IF (INUM.LE.MAXFIELD) THEN
              IFLD(INUM)=IFIELD
              IF (NAGDIO(1,INUM).EQ.MYPROC) THEN
                CALL RDGPFA(IUNTIN,CVCLIX(JV),KDEB,KFIN,INDEX,ZFIELDBUF,
     &           JV,0,NFLDPTP(IFIELD),'CLIMATE','VCLIX',.TRUE.)           
                CALL DISGRID(INUM,0,NGPTOTG,ZFIELDBUF)
                PFIELD(1:NGPTOT,IFIELD)=ZFIELDBUF(1:NGPTOT)
              ENDIF
            ELSE 
              WRITE(NULOUT,*) ' MAXFIELD TOO SMALL !'
              CALL ABOR1('SUGRCLIADM : ABOR1 CALLED')
            ENDIF
          ENDIF
        ENDDO


!*     3.  CLOSE FILE
!          ----------

      IF (MYPROC.LE.NSTRIN) THEN
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF


!*     4.  RECEIVE FIELDS
!          --------------

      DO JNUM=1,INUM
        IF (NAGDIO(1,JNUM).NE.MYPROC) THEN
          IFIELD=IFLD(JNUM)
          CALL DISGRID(JNUM,1,NGPTOT,PFIELD(1,IFIELD))
        ENDIF
      ENDDO


      RETURN
      END SUBROUTINE SUGRCLIADM
