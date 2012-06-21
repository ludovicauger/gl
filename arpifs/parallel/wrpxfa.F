      SUBROUTINE WRPXFA(PGPFIELDS,CDGPPREF,KGPLEV,CDGPSUFF,KGPFIELDS,
     &                  PSPFIELDS,CDSPPREF,KSPLEV,CDSPSUFF,KSPFIELDS,
     &                  KFILE)


!**** *WRPXFA*  - Write pre-processed fields from intermediate file PX... (Fullpos)
!                     Part of DM counterpart of SPECFITASM.

!     Purpose.
!     --------
!        To resume and write the horizontally pre-processed gridpoint fields 
!        that have been modified : after fit of orography and other fits
!        Uses the file opend by RDFPPX.

!**   Interface.
!     ----------
!        *CALL* *WRPXFA*

!        Explicit arguments :
!        --------------------

!            PGPFIELDS : gridpoint fields buffer
!            CDGPPREF  : prefix of gridpoint field names to read
!            KGPLEV    : level  of gridpoint field names to read
!            CDGPSUFF  : suffix of gridpoint field names to read
!            KGPFIELDS : number of gridpoint fields in buffer
!            KFILE     : identificator of the file to use

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           FA routines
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
!    R. El Khatib : 98-04-06 No packing of orography
!        Modified : 98-02-13 R. El Khatib DIWRSPE -> DIWRSPE+SPREORD
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMOP    , ONLY : NAGDIO   ,MAXFIELD   ,NASPIO
      USE YOMMP    , ONLY : MYPROC   ,MYSETA     ,NSTROUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMDIM   , ONLY : NDGLG    ,NDLON      ,NSPEC2G  ,NSPEC2  ,
     &            NSEFRE
      USE YOMCT1   , ONLY : LRFILAF

      INTEGER,       INTENT(IN)  :: KGPFIELDS, KGPLEV(KGPFIELDS)
      INTEGER,       INTENT(IN)  :: KSPFIELDS, KSPLEV(KSPFIELDS)
      INTEGER,       INTENT(IN)  :: KFILE
      CHARACTER*(*), INTENT(IN)  :: CDGPPREF(KGPFIELDS)
      CHARACTER*(*), INTENT(IN)  :: CDSPPREF(KSPFIELDS)
      CHARACTER*(*), INTENT(IN)  :: CDGPSUFF(KGPFIELDS) 
      CHARACTER*(*), INTENT(IN)  :: CDSPSUFF(KSPFIELDS) 
      REAL,          INTENT(IN)  :: PGPFIELDS(NGPTOT,KGPFIELDS)
      REAL,          INTENT(IN)  :: PSPFIELDS(KSPFIELDS,NSPEC2)

      INTEGER IDATEF(11)
      REAL ZFIELDBUF(NDLON*(NDGLG+2)), ZSPECBUF(NSPEC2G), ZDATA(NSEFRE)

!      -----------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------

      IDIMG=NDLON*(NDGLG+2)
      ISPN=NPOSSP(MYSETA)
      ISPX=NPOSSP(MYSETA+1)-1
      IF (KGPFIELDS+KSPFIELDS.GT.MAXFIELD) THEN
        WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
        CALL ABOR1('WRPXFA : ABOR1 CALLED')
      ENDIF
      CALL SUARPIO(2)


!*    2.    OPEN AND CHECK FILE.
!           --------------------

      IF (MYPROC.LE.NSTROUT) THEN
        CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
        CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)
      ENDIF


!     3.    SEND FIELDS
!           -----------

      INUM=0
      DO JFLD=1,KGPFIELDS
        INUM=INUM+1
        IOPROC=NAGDIO(1,INUM)
        IF (IOPROC.NE.MYPROC) THEN
          CALL DIWRGRID(IOPROC,INUM,0,NGPTOT,PGPFIELDS(1,JFLD),.TRUE.)
        ENDIF
      ENDDO
      DO JFLD=1,KSPFIELDS
        INUM=INUM+1
        IF (NASPIO(1,INUM).NE.MYPROC) THEN
          DO JS=1,NSPEC2
            ZSPECBUF(JS)=PSPFIELDS(JFLD,JS)
          ENDDO 
          IOPROC=NASPIO(1,INUM)
          CALL DIWRSPE(IOPROC,INUM,0,0,NSPEC2,ZSPECBUF,.FALSE.)
        ENDIF
      ENDDO


!     4.    RECIEVE AND WRITE FIELDS
!           ------------------------

      INUM=0
      DO JFLD=1,KGPFIELDS
        INUM=INUM+1
        IOPROC=NAGDIO(1,INUM)
        IF (IOPROC.EQ.MYPROC) THEN
          ZFIELDBUF(1:NGPTOT)=PGPFIELDS(1:NGPTOT,JFLD)
          CALL DIWRGRID(IOPROC,INUM,1,IDIMG,ZFIELDBUF,.TRUE.)
          CALL FAIENC(IREP,IUNTIN,CDGPPREF(JFLD),KGPLEV(JFLD),
     &                CDGPSUFF(JFLD),ZFIELDBUF,.FALSE.)
        ENDIF
      ENDDO
      DO JFLD=1,KSPFIELDS
        INUM=INUM+1
        IF (NASPIO(1,INUM).EQ.MYPROC) THEN
          DO JS=ISPN,ISPX
            ZSPECBUF(JS)=PSPFIELDS(JFLD,JS-ISPN+1)
          ENDDO 
          IOPROC=NASPIO(1,INUM)
          CALL DIWRSPE(IOPROC,INUM,1,0,NSPEC2G,ZSPECBUF,.FALSE.)
          CALL SPREORD(1,ZDATA,ZSPECBUF,.FALSE.)
          IF (CDSPPREF(JFLD).EQ.'SPEC'.AND.
     &        CDSPSUFF(JFLD).EQ.'SURFGEOPOTEN') THEN
            INCOD=0
            CALL FAGOTE(IREP,IUNTIN,INCOD,INBPDG,INBCSP,ISTRON,IPUILA,
     &       IDMOPL)
          ENDIF
          CALL FAIENC(IREP,IUNTIN,CDSPPREF(JFLD),KSPLEV(JFLD),
     &     CDSPSUFF(JFLD),ZDATA,.TRUE.)
          IF (CDSPPREF(JFLD).EQ.'SPEC'.AND.
     &        CDSPSUFF(JFLD).EQ.'SURFGEOPOTEN') THEN
            CALL FAGOTE(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &       IDMOPL)
          ENDIF
        ENDIF
      ENDDO


!*    5.    CLOSE FILE
!           ----------

      IF (MYPROC.LE.NSTROUT) THEN
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ENDIF


!*    6.    WAIT FOR THE FILE TO BE COMPLETED 
!           ---------------------------------

      CALL MPE_BARRIER(IERR)
      IF( IERR.NE.0 )THEN
        CALL ABOR1(' WRPXFA : ERROR IN MPE_BARRIER')
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRPXFA
