      SUBROUTINE EBICLI (KFIELDS,KNIV,CDPREF,CDSUFF,KNUM,PFIELDS,
     &                   LDBIP,LDWRITE)

      USE YEMGEO   , ONLY : LBIPX   ,LBIPY
      USE YOMDIM   , ONLY : NDGL    ,NDLON   ,NDGUN   ,NDGUX   ,NDLUN  ,
     &                      NDLUX   ,NDGSA   ,NDGEN   ,NDLSM
      USE PTRFPB2  , ONLY : MATS0   ,MAACT   ,MASDO
      USE YOMAFN   , ONLY : CNST    ,CNLSM   ,CNSDOG  ,CNACOT  ,CNDPAT
      USE YOMLUN   , ONLY : NULOUT
      USE YOMFPSC2 , ONLY : NFPROMAL
      USE YOMRFPDS , ONLY : NRFPOS
      USE PTRFPB2  , ONLY : NFPVT0

#ifdef DOC
!**** *EBICLI*

!     PURPOSE
!     -------
!     Biperiodicization and correction of climate fields and writing to fa  

!**   INTERFACE
!     ---------

!     CALL EBICLI ()

!     EXPLICIT ARGUMENTS
!     ------------------
!     KFIELDS:   num. of fields
!     KNIV():    level for faienc
!     CDPREF():  prefix for faienc
!     CDSUFF():  suffix for faienc
!     KNUM:      unit num. for faienc
!     PFIELDS(): array of climate fields
!     LDBIP():   TRUE if the field can be biperiodicized
!     LDWRITE(): TRUE if the field should be written to fa

!     METHOD
!     ------
!     See documentation

!     AUTHOR
!     -------
!     T. Szabo

!     MODIFICATIONS
!     -------------
!     Original: 98-10-29
#endif

!---------------------------------------------------------------------
! INCLUDES
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! ARGUMENTS
!---------------------------------------------------------------------
      INTEGER KFIELDS
      INTEGER KNUM
      CHARACTER*8 CDPREF(KFIELDS)
      CHARACTER*12 CDSUFF(KFIELDS)  
      INTEGER KNIV(KFIELDS)    
      REAL PFIELDS(NDLON*NDGL,KFIELDS)
      REAL ZDUM1(NFPROMAL,NRFPOS)
      REAL ZDUM2(NFPROMAL,NFPVT0)
      LOGICAL LDBIP(KFIELDS)
      LOGICAL LDWRITE(KFIELDS)

!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------

      LOGICAL LLCONV,LLU,LLV
      REAL ZAUX(NDLON*NDGL,KFIELDS)
      CHARACTER*1 CLCONF
      CHARACTER CLNAME*16(KFIELDS)

!---------------------------------------------------------------------
!* Preparation of fields for biperiodicization

      IST=1
      IEND=NDLON*NDGL
      IFPROMA=NDLON*NDGL
      CLCONF='C'
      DO JF=1,KFIELDS
        CLNAME(JF)=CDPREF(JF)(1:4)//CDSUFF(JF)
      ENDDO

      ZDUM1(:,:)=0.
      ZDUM2(:,:)=0.

      CALL FPFILLB(IST,IEND,IFPROMA,IDUM,IDUM,PFIELDS,KFIELDS,
     &             ZDUM1,IDUM,ZDUM2,ZDUM,IDUM,CLCONF,IDUM,CLNAME)


!* Biperiodicization.

      DO JF=1,KFIELDS
        IF (LDBIP(JF))
     &    CALL FPBIPER(NDLUN,NDLUX,NDGUN,NDGUX,NDLON,NDGL,1,IFPROMA,
     &                 PFIELDS(1,JF),LBIPX,LBIPY)
      ENDDO

!* Set to -999 the pointers of climate fields

      CALL SURFPDS

!* Set the pointers of auxiliary array

      DO JF=1,KFIELDS
        IF (CLNAME(JF).EQ.CNST) MATS0=JF
        IF (CLNAME(JF).EQ.CNLSM) MAACT=JF
        IF (CLNAME(JF).EQ.CNSDOG) MASDO=JF
      ENDDO   

!* Correction of fields

      DO JF=1,KFIELDS
        IF (CLNAME(JF).EQ.CNACOT) CLNAME(JF)='SURF.U.ANISO.DIR'
        IF (CLNAME(JF).EQ.CNDPAT) CLNAME(JF)='SURF.V.ANISO.DIR'
      ENDDO
             
      CALL FPCORPHY(IST,IEND,IFPROMA,KFIELDS,KFIELDS,PFIELDS,KFIELDS,
     &              PFIELDS,IDUM,ZDUM,CLNAME,.TRUE.)

      DO JF=1,KFIELDS
        IF (CLNAME(JF).EQ.'SURF.U.ANISO.DIR') CLNAME(JF)=CNACOT
        IF (CLNAME(JF).EQ.'SURF.V.ANISO.DIR') CLNAME(JF)=CNDPAT
      ENDDO

!* Instead of fpnilphy.F:

      IU=-999
      IV=-999
      ISTD=-999
      DO JF=1,KFIELDS
        IF (CLNAME(JF).EQ.CNACOT) THEN
          IU=JF
        ELSEIF (CLNAME(JF).EQ.CNDPAT) THEN
          IV=JF
        ELSEIF (CLNAME(JF).EQ.CNSDOG) THEN
          ISTD=JF
        ENDIF
      ENDDO
      IF (IU.NE.-999.AND.IV.NE.-999.AND.ISTD.NE.-999) THEN
!     Anisotropy of orography
!     => Deconvolution
        ZAUX=PFIELDS
        LLCONV=.FALSE.
        LLU=.TRUE.
        LLV=.TRUE.
        CALL CVLANISO(IST,IEND,IFPROMA,LLCONV,LLU,LLV,
     &                PFIELDS(1,IU),PFIELDS(1,IV),
     &                ZAUX(1,IU),ZAUX(1,IV),PFIELDS(1,ISTD))
      ENDIF

!* Writing

      DO JF=1,KFIELDS

        ZMAX=-1E30
        ZMIN= 1E30

        DO J=1,NDLON*NDGL
          IF (ZMAX.LT.PFIELDS(J,JF)) ZMAX=PFIELDS(J,JF)
          IF (ZMIN.GT.PFIELDS(J,JF)) ZMIN=PFIELDS(J,JF)
        ENDDO

        WRITE(NULOUT,*) ' EBICLI: FIELD ',CDPREF(JF),CDSUFF(JF),
     &                  ' MAXIMUM VALUE: ',ZMAX,' MINIMUM VALUE: ',ZMIN
        IF (LDBIP(JF))    WRITE(NULOUT,*) ' BIPERIODIZATION'
        IF (LDWRITE(JF))  WRITE(NULOUT,*) ' WRITING'

        IF (LDWRITE(JF)) THEN
          CALL FAIENC(IREP,KNUM,CDPREF(JF),KNIV(JF),CDSUFF(JF),
     &                PFIELDS(1,JF),.FALSE.)
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE EBICLI
