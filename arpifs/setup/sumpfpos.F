      SUBROUTINE SUMPFPOS(LDFPBUF,PLA,PLO,PGM,PNORX,PNORY)

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NPROC    ,NPRGPEW   ,LMESSP   ,LALLOPR
      USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
      USE YOMFPD   , ONLY : NFPSIZEG ,NFPSIZEL
      USE YOMFPG   , ONLY : RFPLA    ,RFPLO    ,RFPGM    ,RFPNORX  ,
     &            RFPNORY  ,NFPRGPL  ,NFPRGPLX ,NFPRGPG
      USE YOMFPGIND, ONLY : NFPRGPNUM,NFPRGPIND
      USE YOMMP    , ONLY : MYPROC   ,NUMPROCFP

#ifdef DOC

!**** *SUMPFPOS*  - SET UP MESSAGE PASSINF FOR FULL-POS

!     PURPOSE.
!     --------
!        To initialize control array for the distribution and 
!        to distribute some global fields.

!**   INTERFACE.
!     ----------
!       *CALL* *SUMPFPOS*

!        EXPLICIT ARGUMENTS
!        ------------------
!         INPUT : 
!         LDFPBUF      : .FALSE. if model and fullpos buffer have the same 
!                        characteristics
!         NFPRGPG      : global number of output points
!         PLA, PLO, PGM: latitudes, longitudes,map factor,
!         PNORX, PNORY : compass 
!                        computed on the complete output grid(s)

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       SUPROCFP

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original : 98-10-05 from sufpg
!     ------------------------------------------------------------------
#endif


      IMPLICIT LOGICAL(L)

      LOGICAL, INTENT(IN) :: LDFPBUF
      REAL,    INTENT(IN) :: PLA(NFPRGPG), PLO(NFPRGPG), PGM(NFPRGPG)
      REAL,    INTENT(IN) :: PNORX(NFPRGPG), PNORY(NFPRGPG)

      INTEGER INUMDOM(NFPRGPG)

!-----------------------------------------------------------------------


!*     0. WARNING
!         -------

      WRITE(NULOUT,'('' SUMPFPOS PRINTS OUT : '')')
      IF (NPRGPEW .NE. 1) THEN
        WRITE(NULOUT,*) 'FULLPOS IS NOT YET WORKING WITH LEVEL B ',
     &   ' DISTRIBUTION'
        CALL ABOR1('SUMPFPOS : ABOR1 CALLED')
      ENDIF


!*     1. COMPUTE CONTROL ARRAY FOR DISTRIBUTION
!         --------------------------------------

      IF (LMESSP) THEN
!       Processor number each output point belongs :
        ALLOCATE(NUMPROCFP(NFPRGPG))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990) 
     &     'NUMPROCFP',SIZE(NUMPROCFP),SHAPE(NUMPROCFP)
        ENDIF
      ENDIF

!     Number of output point each processor treats : 
      ALLOCATE(NFPRGPNUM(NPROC))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 
     &   'NFPRGPNUM',SIZE(NFPRGPNUM),SHAPE(NFPRGPNUM)
      ENDIF

      IF (NPROC.EQ.1) THEN

        IF (LMESSP) THEN
          NUMPROCFP(:)=1          
        ENDIF

        NFPRGPNUM(:)=NFPRGPG         
        NFPRGPL=NFPRGPG
        NFPRGPLX=NFPRGPG

        NFPSIZEL(:)=NFPSIZEG(:)

      ELSE

        CALL SUPROCFP(LDFPBUF,PLA,PLO,NUMPROCFP)

        DO JROC=1,NPROC
          NFPRGPNUM(JROC)=COUNT(NUMPROCFP .EQ. JROC) 
        ENDDO
        NFPRGPL=NFPRGPNUM(MYPROC)
        NFPRGPLX=MAXVAL(NFPRGPNUM)


        IPTR=1
        DO JDOM=1,NFPDOM
          INUMDOM(IPTR:IPTR+NFPSIZEG(JDOM)-1)=JDOM
          IPTR=IPTR+NFPSIZEG(JDOM)
        ENDDO
        DO JJPG=1,NFPRGPG
          IF (NUMPROCFP(JJPG).EQ.MYPROC) THEN
            NFPSIZEL(INUMDOM(JJPG))=NFPSIZEL(INUMDOM(JJPG))+1
          ENDIF
        ENDDO

      ENDIF

      IF (LMESSP) THEN
!       Global index of each output point in each processor
        ALLOCATE(NFPRGPIND(NFPRGPLX,NPROC))
        IF (LALLOPR) THEN
          WRITE(NULOUT,9990)
     &     'NFPRGPIND',SIZE(NFPRGPIND),SHAPE(NFPRGPIND)
        ENDIF
        IF (NFPRGPLX.GT.0) THEN
          NFPRGPIND(:,:)=-9999999
          DO JROC=1,NPROC
            IPL=0
            DO JJPG=1,NFPRGPG
              IF (NUMPROCFP(JJPG).EQ.JROC) THEN
                IPL=IPL+1
                NFPRGPIND(IPL,JROC)=JJPG
              ENDIF
            ENDDO 
          ENDDO
        ENDIF
      ENDIF



!*     2. DISTRIBUTE FIELDS
!         -----------------

      ALLOCATE(RFPLA(NFPRGPL))
      ALLOCATE(RFPLO(NFPRGPL))
      ALLOCATE(RFPGM(NFPRGPL))
      ALLOCATE(RFPNORX(NFPRGPL))
      ALLOCATE(RFPNORY(NFPRGPL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'RFPLA   ',SIZE(RFPLA),SHAPE(RFPLA)
        WRITE(NULOUT,9990) 'RFPLO   ',SIZE(RFPLO),SHAPE(RFPLO)
        WRITE(NULOUT,9990) 'RFPGM   ',SIZE(RFPGM),SHAPE(RFPGM)
        WRITE(NULOUT,9990) 'RFPNORX ',SIZE(RFPNORX),SHAPE(RFPNORX)
        WRITE(NULOUT,9990) 'RFPNORY ',SIZE(RFPNORY),SHAPE(RFPNORY)
      ENDIF
      IF (NFPRGPL.GT.0) THEN
        IF (NFPRGPL.EQ.NFPRGPG) THEN
!         All points are treated by the same processor           
          RFPLA  (:)=PLA  (:)
          RFPLO  (:)=PLO  (:)
          RFPGM  (:)=PGM  (:)
          RFPNORX(:)=PNORX(:)
          RFPNORY(:)=PNORY(:)
        ELSE
!         Actual distribution
          IPL=0
          DO JJPG=1,NFPRGPG
            IF (NUMPROCFP(JJPG).EQ.MYPROC) THEN
              IPL=IPL+1
              RFPLA(IPL)=PLA(JJPG)
              RFPLO(IPL)=PLO(JJPG)
              RFPGM(IPL)=PGM(JJPG)
              RFPNORX(IPL)=PNORX(JJPG)
              RFPNORY(IPL)=PNORY(JJPG)
            ENDIF
          ENDDO
        ENDIF
      ENDIF


!*     3. FINAL PRINTS OUT
!         ----------------

      WRITE(UNIT=NULOUT,FMT='('' NFPRGPL = '',I6,'' NFPRGPLX = '',I6)')
     & NFPRGPL, NFPRGPLX

! ---------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE SUMPFPOS
