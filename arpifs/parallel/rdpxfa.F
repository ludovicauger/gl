      SUBROUTINE RDPXFA(PFIELDS,CDPREF,KLEV,CDSUFF,KFIELDS,KFILE)


!**** *RDPXFA*  - Read pre-processed fields from intermediate file PX... (Fullpos)
!                     Part of DM counterpart of SPECFITASM.

!     Purpose.
!     --------
!        To Read and distribute the horizontally pre-processed gridpoint fields 
!        that should be modified : after fit of orography or before being read by 
!        SUSPECADM (fit).
!        File will be closed at end of WRFPPX.

!**   Interface.
!     ----------
!        *CALL* *RDPXFA*

!        Explicit arguments :
!        --------------------

!            PFIELDS : gridpoint fields buffer
!            CDPREF  : prefix of field names to read
!            KLEV    : level  of field names to read
!            CDSUFF  : suffix of field names to read
!            KFIELDS : number of fields in buffer
!            KFILE   : identificator of the file to use

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           OPENFA
!        Processor communication routines
!           DISGRID
!        DM environment setup routine
!           SUARPIO
!        Is called by SPECFITADM

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17


!     Author.
!     -------
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 97-12-29
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG    ,NLOENG
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD
      USE YOMMP    , ONLY : MYPROC   ,NSTRIN
      USE YOMDIM   , ONLY : NDGLG    ,NDLON
      USE YOMCT1   , ONLY : LRFILAF

      INTEGER,       INTENT(IN)  :: KFIELDS, KFILE, KLEV(KFIELDS) 
      CHARACTER*(*), INTENT(IN)  :: CDPREF(KFIELDS), CDSUFF(KFIELDS) 
      REAL,          INTENT(OUT) :: PFIELDS(NGPTOT,KFIELDS)

      INTEGER IDATEF(11)
      REAL ZFIELDBUF(NGPTOTG), ZREALG(NDLON*(NDGLG+2))

!      -----------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

      IF (KFIELDS.GT.MAXFIELD) THEN
        WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
        CALL ABOR1('RDPXFA : ABOR1 CALLED')
      ENDIF
      CALL SUARPIO(1)


!*    2.    OPEN AND CHECK FILE.
!           --------------------

      IF (MYPROC.LE.NSTRIN) THEN
        CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
      ENDIF


!     3.    READ & SEND FIELDS
!           ------------------

      DO JNUM=1,KFIELDS
        IF (NAGDIO(1,JNUM).EQ.MYPROC) THEN
          CALL FACILE(IREP,IUNTIN,CDPREF(JNUM),KLEV(JNUM),CDSUFF(JNUM),
     &     ZREALG,.FALSE.)
          IROF=1
          INDEX=IINDEX
          DO JGL=IDEB,IFIN
            DO JLON=1,NLOENG(JGL)
              ZFIELDBUF(IROF) = ZREALG(INDEX+JLON)
              IROF=IROF+1
            ENDDO
            INDEX=INDEX+NLOENG(JGL)
          ENDDO
          CALL DISGRID(JNUM,0,NGPTOTG,ZFIELDBUF)
          PFIELDS(1:NGPTOT,JNUM)=ZFIELDBUF(1:NGPTOT)
        ENDIF
      ENDDO


!     4.    RECIEVE FIELDS
!           --------------

      DO JNUM=1,KFIELDS
        IF (NAGDIO(1,JNUM).NE.MYPROC) THEN
          CALL DISGRID(JNUM,1,NGPTOT,PFIELDS(1,JNUM))
        ENDIF
      ENDDO


!*    5.    CLOSE FILE
!           ----------

      IF (MYPROC.LE.NSTRIN) THEN
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RDPXFA
