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
!    J. Latour    : 98-07-20 Suppress call to SUARPIO
!    R. El Khatib : 98-02-13 DIWRSPE -> DIWRSPE+SPREORD
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of the last argument (.TRUE.) in 'CALL DIWRGRID'.
!     ------------------------------------------------------------------
 
      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
      USE YOMOP    , ONLY : MAXFIELD, CFNPL
      use YOMFPOP  , ONLY : CFPCA
      USE YOMMP    , ONLY : MYPROC   ,MYSETA   ,NSTROUT
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMDIM   , ONLY : NDGLG    ,NDLON      ,NSPEC2G  ,NSPEC2  ,
     &            NSEFRE
      USE YOMCT1   , ONLY : LRFILAF

      LOGICAL LLCPOUT, LLSPOR

      INTEGER,       INTENT(IN)  :: KGPFIELDS, KGPLEV(KGPFIELDS)
      INTEGER,       INTENT(IN)  :: KSPFIELDS, KSPLEV(KSPFIELDS)
!
      INTEGER IASPIO(KSPFIELDS+KGPFIELDS)
      INTEGER IAGDIO(KSPFIELDS+KGPFIELDS)

      INTEGER,       INTENT(IN)  :: KFILE
      CHARACTER*(*), INTENT(IN)  :: CDGPPREF(KGPFIELDS)
      CHARACTER*(*), INTENT(IN)  :: CDSPPREF(KSPFIELDS)
      CHARACTER*(*), INTENT(IN)  :: CDGPSUFF(KGPFIELDS) 
      CHARACTER*(*), INTENT(IN)  :: CDSPSUFF(KSPFIELDS) 
      CHARACTER*16 CLNOMA, CLLEC

      REAL,          INTENT(IN)  :: PGPFIELDS(NGPTOT,KGPFIELDS)
      REAL,          INTENT(IN)  :: PSPFIELDS(KSPFIELDS,NSPEC2)

      INTEGER IDATEF(11)
      REAL ZSPECSND(NSPEC2)
      REAL ZGVALCO(NGPTOTG+2), ZSVALCO(NSEFRE+2)
      REAL ZDATA(NSEFRE)

      REAL, ALLOCATABLE ::  ZFIELDBUF(:,:)
      REAL, ALLOCATABLE ::  ZSPECBUF(:,:)

!      -----------------------------------------------------------

!*    1.    PREPARATIONS
!           ------------
      LLCPOUT=MYPROC.LE.NSTROUT
      IDIMSVAL=NSEFRE+2
      IDIMGVAL=NGPTOTG+2

      ISPN=NPOSSP(MYSETA)
      ISPX=NPOSSP(MYSETA+1)-1
      IF (KGPFIELDS+KSPFIELDS.GT.MAXFIELD) THEN
        WRITE(NULOUT,*) ' INCOMING OVERFLOW !'
        CALL ABOR1('WRPXFA : ABOR1 CALLED')
      ENDIF
!
      IASPIO = -999
      DO J=1,KGPFIELDS + KSPFIELDS
        IASPIO(J)=MOD(J-1,NSTROUT)+1
        IAGDIO(J)=MOD(J-1,NSTROUT)+1
      ENDDO
      INMGPX=0
      INMSPX=0
      DO J=1,KGPFIELDS
        IF(IAGDIO(J) .EQ. MYPROC) THEN
          INMGPX = INMGPX + 1
        ENDIF
      ENDDO
      DO J=1,KSPFIELDS
        IF(IASPIO(J+KGPFIELDS) .EQ. MYPROC) THEN
          INMSPX = INMSPX + 1
        ENDIF
      ENDDO



!*    2.    OPEN AND CHECK FILE.
!           --------------------

      IF (MYPROC.EQ.1) THEN
        CALL OPENFA(KFILE,IUNTIN,IDEB,IFIN,IINDEX,IDATEF)
      ELSEIF(MYPROC.GT.1 .AND. MYPROC.LE.NSTROUT) THEN
        CLLEC=CFPCA(1)
        INBARI=0
        IUNTIN=NPPPSH
        CALL FANOUV(IREP,IUNTIN,.TRUE.,CFNPL,'OLD',.TRUE.,
     &   .TRUE.,1,1,INBARI,CLLEC)
      ENDIF 

      IF (LLCPOUT) THEN
        CALL FAVEUR(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,
     &   IDMOPL)
      ENDIF


!     3.    SEND FIELDS
!           -----------

      INUM=0
      DO JFLD=1,KGPFIELDS
        INUM=INUM+1
        IOPROC=IAGDIO(INUM)
        IF (IOPROC.NE.MYPROC) THEN
          CALL DIWRGRID(IOPROC,INUM,0,NGPTOT,PGPFIELDS(1,JFLD))
        ENDIF
      ENDDO
      DO JFLD=1,KSPFIELDS
        INUM=INUM+1
        IOPROC=IASPIO(INUM)
        IF (IOPROC.NE.MYPROC) THEN
          DO JS=1,NSPEC2
            ZSPECSND(JS)=PSPFIELDS(JFLD,JS)
          ENDDO 
          CALL DIWRSPE(IOPROC,INUM,0,0,NSPEC2,ZSPECSND,.FALSE.)
        ENDIF
      ENDDO


!     4.1    RECIEVE FIELDS
!            --------------

      IF(INMGPX.GE.1) THEN
        ALLOCATE(ZFIELDBUF(NGPTOTG,INMGPX))
      ENDIF
      IF(INMSPX.GE.1) THEN
        ALLOCATE(ZSPECBUF(NSPEC2G,INMSPX))
      ENDIF

      IF(LLCPOUT .AND. INMGPX.GE.1) THEN
        INUM=0
        IFLDLOC=0
        DO JFLD=1,KGPFIELDS
          INUM=INUM+1
          IOPROC=IAGDIO(INUM)
          IF (IOPROC.EQ.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            ZFIELDBUF(1:NGPTOT,IFLDLOC)=PGPFIELDS(1:NGPTOT,JFLD)
            CALL DIWRGRID(IOPROC,INUM,1,NGPTOTG,ZFIELDBUF(1,IFLDLOC))
          ENDIF
        ENDDO
      ENDIF

      IF(LLCPOUT .AND. INMSPX.GE.1) THEN
        IFLDLOC=0
        DO JFLD=1,KSPFIELDS
          INUM=INUM+1
          IOPROC=IASPIO(INUM)
          IF (IOPROC.EQ.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            DO JS=ISPN,ISPX
              ZSPECBUF(JS,IFLDLOC)=PSPFIELDS(JFLD,JS-ISPN+1)
            ENDDO 
            CALL DIWRSPE(IOPROC,INUM,1,0,NSPEC2G,ZSPECBUF(1,IFLDLOC),
     &       .FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*    4.2   WRITE FIELDS
!     ------------------

      IF(LLCPOUT .AND. INMGPX.GE.1) THEN
        INUM=0
        IFLDLOC=0
        DO JFLD=1,KGPFIELDS
          INUM=INUM+1
          IOPROC=IAGDIO(INUM)
          IF (IOPROC.EQ.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZGVALCO(:)=0.0
            CALL FACOND(IREP,IUNTIN,CDGPPREF(JFLD),KGPLEV(JFLD),
     &       CDGPSUFF(JFLD),ZFIELDBUF(1,IFLDLOC),.FALSE.,CLNOMA,
     &       ILNOMA,ZGVALCO,ILONGD)
            IF(MYPROC .GT. 1) THEN
              CALL DICOMOUT(CLNOMA,ILNOMA,ZGVALCO,ILONGD,IDIMGVAL,INUM)
            ELSE
              CALL FAISAN(IREP,IUNTIN,CLNOMA(1:ILNOMA),ZGVALCO,ILONGD)
            ENDIF
          ENDIF
        ENDDO
      ENDIF  ! test on LLCPOUT and INMGPX

      IF(MYPROC.EQ.1) THEN
        INUM=0
        IFLDLOC=0
        DO JFLD=1,KGPFIELDS
          INUM=INUM+1
          IOPROC=IAGDIO(INUM)
          IF (IOPROC.NE.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZGVALCO(:)=0.0
            CALL DICOMOUT(CLNOMA,ILNOMA,ZGVALCO,ILONGD,IDIMGVAL,INUM)
            CALL FAISAN(IREP,IUNTIN,CLNOMA(1:ILNOMA),ZGVALCO,ILONGD)
          ENDIF
        ENDDO
      ENDIF      ! test MYPROC

      IF(LLCPOUT .AND. INMSPX.GE.1) THEN
        IFLDLOC=0
        INUM=KGPFIELDS
        DO JFLD=1,KSPFIELDS
          LLSPOR=CDSPPREF(JFLD).EQ.'SPEC'.AND.
     &     CDSPSUFF(JFLD).EQ.'SURFGEOPOTEN'
          INUM=INUM+1
          IOPROC=IASPIO(INUM)
          IF (IOPROC.EQ.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            CALL SPREORD(1,ZDATA,ZSPECBUF(1,IFLDLOC),.FALSE.)
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZSVALCO(:)=0.0
            IF (LLSPOR) THEN
              INCOD=0
              CALL FAGOTE(IREP,IUNTIN,INCOD,INBPDG,INBCSP,ISTRON,IPUILA,
     &         IDMOPL)
            ENDIF
            CALL FACOND(IREP,IUNTIN,CDSPPREF(JFLD),KSPLEV(JFLD),
     &       CDSPSUFF(JFLD),ZDATA,.TRUE.,CLNOMA,ILNOMA,ZSVALCO,ILONGD)
            IF (LLSPOR) THEN
              CALL FAGOTE(IREP,IUNTIN,INGRIB,INBPDG,INBCSP,ISTRON,
     &         IPUILA,IDMOPL)
            ENDIF
            IF(MYPROC .GT. 1) THEN
              CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,INUM)
            ELSE
              CALL FAISAN(IREP,IUNTIN,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
            ENDIF 
          ENDIF
        ENDDO
      ENDIF
      IF(MYPROC.EQ.1) THEN
        INUM=KGPFIELDS
        IFLDLOC=0
        DO JFLD=1,KSPFIELDS
          INUM=INUM+1
          IOPROC=IASPIO(INUM)
          IF (IOPROC.NE.MYPROC) THEN
            IFLDLOC=IFLDLOC+1
            ILNOMA=0
            ILONGD=0
            CLNOMA=' '
            ZSVALCO(:)=0.0
            CALL DICOMOUT(CLNOMA,ILNOMA,ZSVALCO,ILONGD,IDIMSVAL,INUM)
            CALL FAISAN(IREP,IUNTIN,CLNOMA(1:ILNOMA),ZSVALCO,ILONGD)
          ENDIF
        ENDDO
      ENDIF      ! test MYPROC

!*    5.    CLOSE FILE
!           ----------

      IF (LLCPOUT) THEN
        IF (LRFILAF .AND. MYPROC.EQ.1) THEN
          CALL LFILAF(IREP,IUNTIN,.FALSE.)
        ENDIF
        IF (MYPROC.EQ.1) THEN
          CALL FAIRME(IREP,IUNTIN,'KEEP')
        ELSE
          CALL FAIRNO(IREP,IUNTIN,'DELETE')
        ENDIF
      ENDIF                     


!*    6.    WAIT FOR THE FILE TO BE COMPLETED (this file is re-read later)
!           ---------------------------------
!
      CALL MPE_BARRIER(IERR)
      IF ( IERR.NE.0 )THEN
        CALL ABOR1(' WRPXFA : ERROR IN MPE_BARRIER')
      ENDIF


!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRPXFA
