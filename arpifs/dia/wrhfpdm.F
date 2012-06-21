      SUBROUTINE WRHFPDM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NPPPSH   ,NULFP01  ,
     &            NULFP02  ,NULFP03  ,NULFP04  ,NULFP05  ,NULFP06  ,
     &            NULFP07  ,NULFP08  ,NULFP09  ,NULFP10  ,NULFP11  ,
     &            NULFP12  ,NULFP13  ,NULFP14  ,NULFP15
      USE YOMCT0   , ONLY : CNMEXP   ,LFPART2  ,NPROCA   ,LAGHIS   ,
     &            NPROC    ,LELAM    ,LMESSP
      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS
      USE YOMFPC   , ONLY : CFPFMT   ,CFPIDEN  ,NFPDOM   ,NFPPHY   ,
     &            NFPCFU   ,NFPXFU   ,NFPGRIB  ,NDOMFP   ,LFPSPEC  ,
     &            LFPNORM
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPSIZEG ,NFPLUN   ,
     &            NFPLUX   ,NFPGUN   ,NFPGUX   ,NFPD1
      USE YOMFPG   , ONLY : NFPRGRI  ,NFPRGPG  ,NFPRGPL  ,NFPRGPLX ,
     &            LFPOLE
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NFPXFLD  ,LIOFPD   ,LIOFPP
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMFP4L  , ONLY : NFLDFPL  ,NBITFPL  ,NDOMFPL  ,NINDFPL  ,
     &            RLEVFPL  ,NDYNFPL  ,NAUX3FPL ,NGT0FPL  ,NGT03FPL ,
     &            NSPAFPL  ,NSPDFPL
      USE PTRFP4   , ONLY : NBITFPP  ,NFLDFPP  ,NDOMFPP  ,NINDFPP
      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : NAGDIO, CFNPL,  LINC, MAXFIELD
      USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
      USE YOMMP    , ONLY : MYPROC ,MYSETA ,MYSETB ,NSTROUT ,NUMPROCFP
      USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND


#ifdef DOC

!**** *WRHFP*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS TO
!                ARPEGE/ALADIN FILES

!     PURPOSE.
!     --------
!        Extract the post-processed fields, sort out the output points for
!        each domain, then write records on files.
!        Parts 1; 2; 3; 4.2.2; 4.2.3; 4.2.4 and 5 are executed only in the
!         "main" processor IPROC1.
!        On optimized version (april 98) NAGDIO is used to distribute each
!        field to a different processor. All coding / decoding is then done
!        by all processors. Only the final writing on output file is done
!        only by one processor (GATHFLNM).

!**   INTERFACE.
!     ----------
!       *CALL* *WRHFP*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work (DM-global)

!        IMPLICIT ARGUMENTS
!        --------------------
!         See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FAITOU,LFIMST,FAUTIF,FAVEUR,FADIES,FAIRME,FANDAR,FAGOTE,
!            FAIENC,LFILAF,EXTFPF,FPBIPER,FPNORM.
!            OSNDGPFFP,ORCVGPFFP,MPE_BARRIER.
!      Is called by GRIDFPOS,IOPACK.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-02-28 G. Radnoti ( aladin case+biperiodicization)
!        Modified : 95-12-28 R. El Khatib ( mean value instead of 
!                   biperiodicization for gridpoint fields)
!        Modified : 96-02-07 R. El Khatib (no packing in intermediate file)
!        Modified : 97-06-09 R. El Khatib (update file only if new one)
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified by K. YESSAD (OCT 1997): residual bugs corrections in DM code.
!        Optimized : J. Latour (April 98): parallel compression of fields.
!        Modified : 98-04-06 R. El Khatib (do not pack on more than 31 bits)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXBIT=31)


!     DUMMY:
      CHARACTER,INTENT(IN) :: CDCONF*1

!     LOCAL:
      CHARACTER CLP*1, CLTYPE*1, CLZTYPE*1, CLTYPRCV*1
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN(NFPDOM)
      CHARACTER*(JPOSDIR+8+JPOSLEN+5) CLFIC(NFPDOM)                    
!     CHARACTER*(JPOSDIR) CLFPFN(NFPDOM)
!     CHARACTER*(JPOSDIR) CLFIC(NFPDOM)                    
      CHARACTER CLFNISH*13,CLLEC*16
      CHARACTER CLPROC*3,  CLINC*4
!
      CHARACTER :: CLNOMA*(16)
      INTEGER :: ILNOMA, ILONGD

      REAL :: ZZVALCO(NFPD1+2)

      REAL, ALLOCATABLE :: ZREAL(:,:)
      REAL, ALLOCATABLE :: ZREALL(:,:)

      INTEGER IDFLDPTR(NDYNFPL), IPFLDPTR(NPHYFPB+NCFUFPB+NXFUFPB)
      INTEGER IULFP(JPOSDOM), IDATEF(11), IPTR(NFPDOM), IREC(NFPDOM)
      INTEGER INGRIB(NFPDOM),INBPDG(NFPDOM),INBCSP(NFPDOM)
      INTEGER ISTRON(NFPDOM),IPUILA(NFPDOM),IDMOPL(NFPDOM)
      LOGICAL LLOLD(NFPDOM)

!     Arrays for FULLPOS NORMS in case of NPROC .GT. 1       

      CHARACTER*1 CLFPTYPE(NFPXFLD,NFPDOM)
      INTEGER IFPFPLEV(NFPXFLD,NFPDOM)
      REAL ZMEANFP(NFPXFLD,NFPDOM)
      REAL ZMINFP(NFPXFLD,NFPDOM)
      REAL ZMAXFP(NFPXFLD,NFPDOM)

!     IFIELDST : total number of fields to be extracted
!     IFLDSCH  : number of fields to be extracted once at a time
!     ICHUNKS  : number of extraction operation to perform
!     IBF      : first field to be extracted
!     IEF      : last field to be extracted
!     INF      : actual number of fields to be extracted
!     ZREAL    : extracted and sorted fields
!     IDFLDPTR : array of dynamic field pointers for extraction
!     IPFLDPTR : array of physical field pointers for extraction
!     IULFP    : logical unit number of output files
!     IPTR     : pointer of each subdomain in the general output array
!     IREC     : number of fields to be written out on file
!     LLOLD    : .TRUE. if output file already exists.

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS.
!           ----------------------------

!*   Check LMESSP : WRHFPDM is for LMESSP true only

      IF(.NOT.LMESSP) THEN
          CALL ABOR1 (' WRHFPDM : LMESSP MUST BE .TRUE.')
      ENDIF
        
!     * Define "main" processor IPROC1.
      IPROCA1=1
      IPROCB1=1
      IPROC1=(IPROCB1-1)*NPROCA+IPROCA1
      LLPROC1=(MYSETA.EQ.IPROCA1).AND.(MYSETB.EQ.IPROCB1)
      LLDMGLOBAL=LMESSP.AND.LLPROC1
      KDIMZVAL=NFPD1+2
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

!*       1.1 COMPUTE START POINTER FOR EACH SUBDOMAIN

      IPTR(1)=1
      DO JD=2,NFPDOM
        IPTR(JD)=IPTR(JD-1)+NFPSIZEG(JD-1)
      ENDDO

!*       1.2 COMPUTE FIELD POINTERS

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &      CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      LLPHY=CDCONF.EQ.'I'

      IF (LLDYN) THEN
        IFIELDST=NDYNFPL
        DO JF=1,IFIELDST
          IDFLDPTR(JF)=JF
        ENDDO
      ELSEIF(LLPHY) THEN
        IFIELDST=NPHYFPB+NCFUFPB+NXFUFPB
        DO JF=1,IFIELDST
          IPFLDPTR(JF)=JF
        ENDDO
      ELSE
        IFIELDST=0
        CALL ABOR1(' WRHFP : UNKNOWN CONFIGURATION')
      ENDIF

!*       1.3 COMPUTE NUMBER OF FIELDS TO BE WRITTEN OUT ON EACH FILE

      DO JD=1,NFPDOM
        IREC(JD)=0
      ENDDO

      DO JFLD=1, IFIELDST
        IF (LLDYN) THEN
          DO JD=1,NDOMFPL(JFLD)
            IREC(NINDFPL(JD,JFLD))=IREC(NINDFPL(JD,JFLD))+1
          ENDDO
        ELSEIF(LLPHY) THEN
          DO JD=1,NDOMFPP(JFLD)
            IREC(NINDFPP(JD,JFLD))=IREC(NINDFPP(JD,JFLD))+1
          ENDDO
        ENDIF
      ENDDO

!*       1.4 COMPUTE PREFIX FIELD NAME FOR UPPER AIR VARIABLES

      ILVMX=0
      IF (CDCONF.EQ.'E') THEN
        CLP='P'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'U') THEN
        CLP='H'
        ILVMX=100000
      ELSEIF (CDCONF.EQ.'Y') THEN
        CLP='V'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'M') THEN
        CLP='T'
        ILVMX=1000
      ELSEIF (CDCONF.EQ.'Z') THEN
        CLP='S'
        ILVMX=1000
      ENDIF

!*       1.5 Initialize array NAGDIO for distribution of fields on processors
!*           Output fields to be compressed on NSTROUT processors

      CALL SUARPIO(2)

!     ------------------------------------------------------------------

!*       2. OPEN OUTPUT FILES
!           -----------------

      IREP=0

      IF (LAGHIS.AND.LLPHY.AND.(NPHYFPB+NXFUFPB).GT.0) THEN
        ISTEP=NSTEP-1
      ELSE
        ISTEP=NSTEP
      ENDIF
!
      IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
        IULFP(1)=NPPPSH
        CLFPFN(1)=CFNPL
        IFPGRIB=0
      ELSE
        IULFP(1)=NULFP01
        IULFP(2)=NULFP02
        IULFP(3)=NULFP03
        IULFP(4)=NULFP04
        IULFP(5)=NULFP05
        IULFP(6)=NULFP06
        IULFP(7)=NULFP07
        IULFP(8)=NULFP08
        IULFP(9)=NULFP09
        IULFP(10)=NULFP10
        IULFP(11)=NULFP11
        IULFP(12)=NULFP12
        IULFP(13)=NULFP13
        IULFP(14)=NULFP14
        IULFP(15)=NULFP15
        IF (LINC) THEN
          IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
        ELSE
          IINC=ISTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        DO JD=1,NFPDOM
          ILEN=INDEX(CFPFN(JD),' ')-1
          CLFPFN(JD)=CFPFN(JD)(1:ILEN)//'+'//CLINC
        ENDDO
        IFPGRIB=NFPGRIB
      ENDIF

      INBARP = NFPDYNB+NFPPHY+NFPCFU+NFPXFU
      INIMES = 0
      INBARI = 0

!   Parallel code

        IF (MYPROC.EQ.1) THEN
	   DO JD=1,NFPDOM
              ILN2=LEN_TRIM(CLFPFN(JD))
              ILN3=LEN(CLFPFN(JD))
              CLFIC(JD)(1:ILN3) = ' '
              CLFIC(JD)(1:ILN2) = CLFPFN(JD)(1:ILN2)
           ENDDO
        ELSEIF (MYPROC.GT.1 .AND. MYPROC.LE.NSTROUT) THEN
          WRITE(CLPROC,'(I3.3)') MYPROC
          DO JD=1,NFPDOM
             ILN2=LEN_TRIM(CLFPFN(JD))
             ILN3=LEN(CLFPFN(JD))
             CLFIC(JD)(1:ILN3) = ' '
             CLFIC(JD)(1:ILN2+4)=CLPROC(1:3)//'_'//CLFPFN(JD)(1:ILN2)
          ENDDO
        ENDIF
!
        IF(MYPROC.LE.NSTROUT) THEN
          DO JD=1,NFPDOM
            IF (IREC(JD).GT.0) THEN
              CALL FAITOU(IREP,IULFP(JD),.TRUE.,CLFIC(JD),'UNKNOWN',
     &         .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CFPCA(JD))
              CALL LFIMST(IREP,IULFP(JD),.FALSE.)
              CALL FAUTIF(IREP,IULFP(JD),CFPIDEN)
              CALL FAVEUR(IREP,IULFP(JD),INGRIB(JD),INBPDG(JD),
     &         INBCSP(JD),ISTRON(JD),IPUILA(JD),IDMOPL(JD))
            ENDIF
          ENDDO
        ENDIF
         
!     ------------------------------------------------------------------

!*       3. UPDATE
!           ------

      LLOLD=.FALSE.

      IF (MYPROC .LE. NSTROUT) THEN

        LLLOLD=.TRUE.
        DO JD=1,NFPDOM
          IF (.NOT.LLOLD(JD)) LLLOLD=.FALSE.
        ENDDO         
        IF (.NOT.LLLOLD) THEN
          CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
          INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
          IF (LLEXIST) THEN
            IUNTIN=NINISH
            CLLEC='CADRE LECTURE   '
            INBARI=0
            CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &                 .TRUE.,1,1,INBARI,CLLEC)
            CALL LFIMST(IREP,IUNTIN,.FALSE.)
            CALL FADIES(IREP,IUNTIN,IDATEF)
            CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
          ELSE
            CALL ABOR1 (' WRHFP : INPUT FILE NOT FOUND')
          ENDIF
          IF (IDATEF(7).EQ.0) THEN          ! Post-processing from analysis
            ISEC=0
          ELSE                              ! Post-processing from forecast
            IF (IDATEF(6).EQ.1) THEN
              ISEC=IDATEF(7)*3600
            ELSEIF(IDATEF(6).EQ.2) THEN
              ISEC=IDATEF(7)*3600*24
            ELSE
              ISEC=0
              CALL ABOR1 (' WRHFP : UNKNOWN VALUE IDATEF(6)')
            ENDIF
          ENDIF
          ISEC=ISEC+NINT(REAL(ISTEP)*TSTEP)
          ISEC=ISEC/3600
          IF (ISEC.LE.0) THEN
            IDATEF(6) = 1
            IDATEF(7) = 0
            IDATEF(8) = 0
            IF (IDATEF(9).EQ.0) THEN          ! Analysis
              IDATEF(9) = 0
            ELSE                              ! Initialized analysis
              IDATEF(9) = 1
            ENDIF
          ELSE                                 ! N hours or N days forecast
            IF (ISEC.LT.86400) THEN
              IDATEF(6) = 1
              IDATEF(7) = ISEC
            ELSE
              IDATEF(6) = 2
              IDATEF(7) = ISEC/24
            ENDIF
            IDATEF(8) = 0
            IDATEF(9) = 10
          ENDIF
          IDATEF(10) = 0
          IDATEF(11) = 0
        ENDIF

        DO JD=1,NFPDOM
          IF (IREC(JD).GT.0.AND..NOT.LLOLD(JD)) THEN
            CALL FANDAR(IREP,IULFP(JD),IDATEF)
          ENDIF
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

!*       4. EXTRACT AND COPY FIELDS
!           -----------------------

!        4.1 PRELIMINARY PRINT

      IF (LLDMGLOBAL.AND.LFPNORM) THEN
        WRITE(NULOUT,FMT='(''FULL-POS NORMS'')')
      ENDIF

!*       4.2 LOOP ON PACKETS OF FIELDS

!       WRITE(NULOUT,*)'WRHFP : NFPXFLD = ',NFPXFLD
!       WRITE(NULOUT,*)'WRHFP : NFPRGPG = ',NFPRGPG
!       WRITE(NULOUT,*)'WRHFP : NFPRGPL = ',NFPRGPL
!  

        IBF=1
        IEF=IFIELDST
        INF=IFIELDST
   
!        4.2.1 Extract fields
 
!    in Fullpos, poles are never written to files
          ISTGLO=0
          ISTLOC=0

!          * extracts DM-local data, put them in ZREALL.

          IFPD1L=NFPRGPL

          IF (LLDYN.OR.LLPHY) THEN
            ALLOCATE(ZREAL(NFPD1,IFIELDST))
            ALLOCATE(ZREALL(IFPD1L,IFIELDST))
!           WRITE(NULOUT,*)'ZREAL allocated : ',NFPD1,IFIELDST
!           WRITE(NULOUT,*)'ZREALL allocated : ',IFPD1L,IFIELDST
          ENDIF

          IF    (LLDYN) THEN
            CALL EXTFPF(INF,NFPDYNB,NIOFPD,NIOBFFPD,NBLIOFPD,LIOFPD,
     &       GDFPBUF,NLENDFPBL,NSTADFPB,IDFLDPTR,IBF,
     &       NPCKFFPD,NEXPBFPD,ZREALL,IFPD1L,ISTLOC)
          ELSEIF(LLPHY) THEN
            CALL EXTFPF(INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,LIOFPP,
     &       GPFPBUF,NLENPFPBL,NSTAPFPB,IPFLDPTR,IBF,
     &       NPCKFFPP,NEXPBFPP,ZREALL,IFPD1L,ISTLOC)
          ENDIF

!          * communicates DM-local data to the DM-global array ZREAL of the
!            "main" processor IPROC1.
!
          IF (LLDYN.OR.LLPHY) THEN
 
!          *  Single processor case : NFPRGPL=NFPRGPG in this case.

            IF (NPROC.EQ.1) THEN
              DO JFIELD=1,INF
                 ZREAL(1:NFPRGPG,JFIELD)
     &           =ZREALL(1:NFPRGPG,JFIELD)
              ENDDO
 
!          *  Multi processor case

            ELSE 
 
!*  Send all local fields (ZREALL) to NSTROUT processors
!*  Receive all fields in NSTROUT processors : array ZREAL filled

                CALL DIWRGRFP(ZREAL,ZREALL,INF,IBF)

            ENDIF   ! endif multiprocessor case
!
!           IF( NPROC.GT.1 )THEN
!             CALL MPE_BARRIER(IERR)
!             IF( IERR.NE.0 )THEN
!               CALL ABOR1(' WRHFP: ERROR IN MPE_BARRIER')
!             ENDIF
!           ENDIF
!

            DEALLOCATE(ZREALL)

          ENDIF  !  (LLDYN .OR. LLPHY)

!        4.2.2 biperiodicization if extension zone is required
!      write(NULOUT,*)' NDOM CFPFMT LELAM ',NDOMFP,CFPFMT,LELAM
!       call flush(NULOUT)

        IF ((MYPROC .LE. NSTROUT).AND.(NDOMFP.NE.0) .AND.
     &      (CFPFMT.EQ.'LELAM'.OR.
     &      (CFPFMT.EQ.'MODEL'.AND.LELAM))) THEN

!  Parallel code

           DO JFIELD=1,INF
            IF(NAGDIO(1,JFIELD) .EQ. MYPROC) THEN
!
            IF (LLDYN.OR.(LLPHY.AND..NOT.LFPART2.AND.LFPSPEC)) THEN
!            Effective biperiodicisation
            CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),
     &       1,NFPD1,ZREAL(1,JFIELD),.TRUE.,.TRUE.)
            ELSEIF (LLPHY) THEN
!            Fill extension zone with mean value of C+I zone
            CALL FPBIPER(NFPLUN,NFPLUX,NFPGUN,NFPGUX,NLON(1),NLAT(1),
     &       1,NFPD1,ZREAL(1,JFIELD),.FALSE.,.FALSE.)
            ENDIF

            ENDIF
           ENDDO
!
        ENDIF     ! (Biperiodicization)

!        4.2.3 Add poles values
!
!       IF (LLDMGLOBAL.AND.( (CFPFMT.EQ.'GAUSS'.AND.LFPOLE).OR.
!    &     (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM) )) THEN
!          * North pole:
!         IROWN=NFPRGRI(1)
!         DO JF=1,INF
!           ZNP=0.0
!           DO JLON=1,NFPRGRI(1)
!             ZNP=ZNP+ZREAL(IROWN+JLON,JF)
!           ENDDO
!           ZNP=ZNP/NFPRGRI(1)
!           DO JLON=1,NFPRGRI(1)
!             ZREAL(JLON,JF)=ZNP
!           ENDDO
!         ENDDO
!          * South pole:
!         INDX=NFPRGRI(1)+NFPRGPG
!         IROWS=INDX-NFPRGRI(NLAT(1))
!         DO JF=1,INF
!           ZSP=0.0
!           DO JLON=1,NFPRGRI(NLAT(1))
!             ZSP=ZSP+ZREAL(IROWS+JLON,JF)
!           ENDDO
!           ZSP=ZSP/NFPRGRI(NLAT(1))
!           DO JLON=1,NFPRGRI(NLAT(1))
!             ZREAL(INDX+JLON,JF)=ZSP
!           ENDDO
!         ENDDO
!       ENDIF
!
!        4.2.4 Loop on fields in a packet to write out on output files

        IF (LLDYN .AND. MYPROC .LE. NSTROUT) THEN
!
          ISPA2=NGT0FPL-NGT03FPL
          ISPA3=NSPAFPL-ISPA2
          IAUX3=NAUX3FPL

          DO JFLD=IBF,IEF

            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPL(JFLD)
            INBIT=NBITFPL(JFLD)
            IF (INBIT.GT.JPMAXBIT) THEN
              IFPCOD=0
            ELSE
              IFPCOD=IFPGRIB
            ENDIF
            LLUPPER=
     &       ( (JFLD.LE.ISPA3+NSPDFPL).OR.
     &       (JFLD.GT.ISPA3+NSPDFPL+ISPA2.AND.
     &       JFLD.LE.ISPA3+NSPDFPL+ISPA2+IAUX3) )
            IF (LLUPPER) THEN
              CLTYPE=CLP
              IF (CLP.EQ.'V') THEN
!                  Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVFPL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVFPL(JFLD))
              ENDIF
              IFPLEV=MOD(ILEV,ILVMX)
            ELSE
              CLTYPE='2'
              ILEV=1
              IFPLEV=-1
            ENDIF

!  Parallel code
            
            IF (NAGDIO(1,IFIELM) .EQ. MYPROC) THEN
            DO JD=1,NDOMFPL(JFLD)
              ID=NINDFPL(JD,JFLD)
              IP=IPTR(NINDFPL(JD,JFLD))
              IF (IFPCOD.EQ.0) THEN
                INBIT=INBPDG(JD) ! prevent abort in FAGOTE
              ENDIF
              CALL FAGOTE(IREP,IULFP(ID),IFPCOD,INBIT,INBCSP(ID),
     &         ISTRON(ID),IPUILA(ID),IDMOPL(ID))
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZZVALCO(:)=0.E0
              IF (LLUPPER) THEN
                CALL FACOND(IREP,IULFP(ID),CLP,ILEV,CNAM3DS(IFLD),
     &           ZREAL(IP,IFIELM),.FALSE.,CLNOMA,ILNOMA,
     &           ZZVALCO,ILONGD)
              ELSE
                CALL FACOND(IREP,IULFP(ID),CNAM2DS(IFLD)(1:4),ILEV,
     &           CNAM2DS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.,
     &           CLNOMA,ILNOMA,ZZVALCO,ILONGD)
              ENDIF

              IF (LFPNORM) THEN
                ICPRINT=0
                CALL FPNORMDM(ICPRINT,CLTYPE,IFPLEV,IFLD,ID,
     &               ZREAL(IP,IFIELM),ZMEANLOC,ZMINLOC,ZMAXLOC)
              ENDIF

              IF(MYPROC.GT.1) THEN 
! Send compresed field and norms in a single message to processor 1
                CALL GATHFLNM(CLNOMA,ILNOMA,ZZVALCO,ILONGD,KDIMZVAL,
     &          JD,IFIELM,CLTYPE,IFPLEV,ZMEANLOC,ZMINLOC,ZMAXLOC)
              ELSE
! MYPROC .EQ. 1 case : write directly on disk the compressed field
                 CALL FAISAN(IREP,IULFP(ID),CLNOMA(1:ILNOMA),
     &                ZZVALCO,ILONGD)
! store Norms parameters for later printout
                IF(LFPNORM) THEN
                  CLFPTYPE(IFIELM,JD) = CLTYPE
                  IFPFPLEV(IFIELM,JD) = IFPLEV
                  ZMEANFP(IFIELM,JD)  = ZMEANLOC
                  ZMINFP(IFIELM,JD)   = ZMINLOC
                  ZMAXFP(IFIELM,JD)   = ZMAXLOC
                ENDIF  
              ENDIF      ! MYPROC = 1
            ENDDO        ! loop on JD domains
            ENDIF        ! NAGDIO condition
          ENDDO     ! loop on fields

!*  Processor 1 writes the compressed fields to disk
      IF(MYPROC .EQ. 1) THEN
        DO JFLD=IBF,IEF
          IFIELM=JFLD-IBF+1
          IFLD=NFLDFPL(JFLD)
          IF(NAGDIO(1,IFIELM) .NE. 1) THEN
            DO JD=1,NDOMFPL(JFLD)
              ID=NINDFPL(JD,JFLD)
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZZVALCO(:)=0.E0
                CALL GATHFLNM(CLNOMA,ILNOMA,ZZVALCO,ILONGD,KDIMZVAL,
     &          JD,IFIELM,CLTYPRCV,IFPLRCV,ZMEANRCV,ZMINRCV,ZMAXRCV)
              CALL FAISAN(IREP,IULFP(ID),CLNOMA(1:ILNOMA),
     &                    ZZVALCO,ILONGD)
              IF (LFPNORM) THEN
                ICPRINT=1
                CALL FPNORMDM(ICPRINT,CLTYPRCV,IFPLRCV,IFLD,ID,
     &               ZZDUMMY,ZMEANRCV,ZMINRCV,ZMAXRCV)
              ENDIF
            ENDDO  ! End of loop on domains

          ELSE     

            IF (LFPNORM) THEN
!   Print fullpos norms for fields processed by MYPROC = 1
              ICPRINT=1  
              DO JD=1,NDOMFPL(JFLD)
                ID=NINDFPL(JD,JFLD)
                CLTYPRCV = CLFPTYPE(IFIELM,JD)
                IFPLRCV  = IFPFPLEV(IFIELM,JD)
                ZMEANRCV = ZMEANFP(IFIELM,JD)
                ZMINRCV  = ZMINFP(IFIELM,JD)
                ZMAXRCV  = ZMAXFP(IFIELM,JD)
                CALL FPNORMDM(ICPRINT,CLTYPRCV,IFPLRCV,IFLD,ID,
     &               ZZDUMMY,ZMEANRCV,ZMINRCV,ZMAXRCV)
              ENDDO   ! loop on domains for writing norms
            ENDIF
          ENDIF   ! NAGDIO test
        ENDDO  ! End of loop on fields
      ENDIF   ! MYPROC = 1

!* End writing dynamic fields
       
        ELSEIF (LLPHY .AND. MYPROC .LE. NSTROUT) THEN
!
          DO JFLD=IBF,IEF

            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPP(JFLD)
            INBIT=NBITFPP(JFLD)
            IF (INBIT.GT.JPMAXBIT) THEN
              IFPCOD=0
            ELSE
              IFPCOD=IFPGRIB
            ENDIF

!  Parallel code

            IF (NAGDIO(1,IFIELM) .EQ. MYPROC) THEN
            DO JD=1,NDOMFPP(JFLD)
              ID=NINDFPP(JD,JFLD)
              IP=IPTR(NINDFPP(JD,JFLD))
              IF (IFPCOD.EQ.0) THEN
                INBIT=INBPDG(JD) ! prevent abort in FAGOTE
              ENDIF
              CALL FAGOTE(IREP,IULFP(ID),IFPCOD,INBIT,INBCSP(ID), 
     &         ISTRON(ID),IPUILA(ID),IDMOPL(ID))
              LLPAR=NPHYFPB.GT.0.AND.JFLD.GT.0.AND.JFLD.LE.NPHYFPB
              LLCFU=NCFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB
              LLXFU=NXFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB+NCFUFPB.AND.
     &         JFLD.LE.NPHYFPB+NCFUFPB+NXFUFPB
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZZVALCO(:)=0.E0
              IF (LLPAR) THEN
                CALL FACOND(IREP,IULFP(ID),CNAMPDS(IFLD)(1:4),1,
     &           CNAMPDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.,
     &           CLNOMA,ILNOMA,ZZVALCO,ILONGD)
                CLTYPE='P'
              ELSEIF (LLCFU) THEN
                CALL FACOND(IREP,IULFP(ID),CNAMCDS(IFLD)(1:4),1,
     &           CNAMCDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.,
     &           CLNOMA,ILNOMA,ZZVALCO,ILONGD)
                CLTYPE='C'
              ELSEIF (LLXFU) THEN
                CALL FACOND(IREP,IULFP(ID),CNAMXDS(IFLD)(1:4),1,
     &           CNAMXDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.,
     &           CLNOMA,ILNOMA,ZZVALCO,ILONGD)
                CLTYPE='X'
              ELSE
                CALL ABOR1
     &          (' WRHFPDM : INTERNAL ERROR IN WRHFP-WRITE PHYSICS')
              ENDIF
              IF (LFPNORM) THEN
                ICPRINT=0
                IFPLEV=-1
                CALL FPNORMDM(ICPRINT,CLTYPE,IFPLEV,IFLD,ID,
     &               ZREAL(IP,IFIELM),ZMEANLOC,ZMINLOC,ZMAXLOC)
              ENDIF
              IF(MYPROC.GT.1) THEN
! Send compresed field and norms in a single message to processor 1
                CALL GATHFLNM(CLNOMA,ILNOMA,ZZVALCO,ILONGD,KDIMZVAL,
     &          JD,IFIELM,CLTYPE,IFPLEV,ZMEANLOC,ZMINLOC,ZMAXLOC)
              ELSE
! MYPROC .EQ. 1 case : write directly on disk the compressed field
                 CALL FAISAN(IREP,IULFP(ID),CLNOMA(1:ILNOMA),
     &                ZZVALCO,ILONGD)
! store Norms parameters for later printout
                IF(LFPNORM) THEN
                  CLFPTYPE(IFIELM,JD) = CLTYPE
                  IFPFPLEV(IFIELM,JD) = IFPLEV
                  ZMEANFP(IFIELM,JD)  = ZMEANLOC
                  ZMINFP(IFIELM,JD)   = ZMINLOC
                  ZMAXFP(IFIELM,JD)   = ZMAXLOC
                ENDIF
              ENDIF     ! MYPROC = 1
            ENDDO       ! End of loop on domains
            ENDIF       ! NAGDIO test
          ENDDO   ! end loop on fields
!
!*  Processor 1 writes the compressed fields to disk
      IF(MYPROC .EQ. 1) THEN
        DO JFLD=IBF,IEF
          IFIELM=JFLD-IBF+1
          IFLD=NFLDFPP(JFLD)
          IF(NAGDIO(1,IFIELM) .NE. 1) THEN
            DO JD=1,NDOMFPP(JFLD)
              ID=NINDFPP(JD,JFLD)
              ILNOMA=0
              ILONGD=0
              CLNOMA=' '
              ZZVALCO(:)=0.E0
              CALL GATHFLNM(CLNOMA,ILNOMA,ZZVALCO,ILONGD,KDIMZVAL,
     &        JD,IFIELM,CLTYPRCV,IFPLRCV,ZMEANRCV,ZMINRCV,ZMAXRCV)
              CALL FAISAN(IREP,IULFP(ID),CLNOMA(1:ILNOMA),
     &                    ZZVALCO,ILONGD)
              IF (LFPNORM) THEN
                ICPRINT=1
                CALL FPNORMDM(ICPRINT,CLTYPRCV,IFPLRCV,IFLD,ID,
     &               ZZDUMMY,ZMEANRCV,ZMINRCV,ZMAXRCV)
              ENDIF
            ENDDO  ! End of loop on domains
          ELSE
            IF (LFPNORM) THEN
!   Print fullpos norms for fields processed by MYPROC = 1
              ICPRINT=1
              DO JD=1,NDOMFPP(JFLD)
                ID=NINDFPP(JD,JFLD)
                CLTYPRCV = CLFPTYPE(IFIELM,JD)
                IFPLRCV  = IFPFPLEV(IFIELM,JD)
                ZMEANRCV = ZMEANFP(IFIELM,JD)
                ZMINRCV  = ZMINFP(IFIELM,JD)
                ZMAXRCV  = ZMAXFP(IFIELM,JD)
                CALL FPNORMDM(ICPRINT,CLTYPRCV,IFPLRCV,IFLD,ID,
     &               ZZDUMMY,ZMEANRCV,ZMINRCV,ZMAXRCV)
              ENDDO   ! loop on domains for writing norms
            ENDIF     ! test on LFPNORM                     
          ENDIF       ! test on NAGDIO
        ENDDO         ! end of loop on fields
      ENDIF           ! Myproc = 1

!*  End of writing physical fields to disk
!
        ENDIF
    
!
! de allocate ZREAL !

        IF(ALLOCATED(ZREAL)) THEN
           DEALLOCATE(ZREAL)
        ENDIF
!     ------------------------------------------------------------------
!
 1000 CONTINUE

!*       5. CLOSE OUTPUT FILES
!           ------------------

!       IF( NPROC.GT.1 )THEN
!         CALL MPE_BARRIER(IERR)
!         IF( IERR.NE.0 )THEN
!           CALL ABOR1(' WRHFP: ERROR IN MPE_BARRIER')
!         ENDIF
!       ENDIF
!

      IF (MYPROC.LE.NSTROUT) THEN      

        DO JD=1,NFPDOM
          IF (IREC(JD).GT.0) THEN
            IF (LRFILAF .AND. MYPROC.EQ.1) THEN
              CALL LFILAF(IREP,IULFP(JD),.FALSE.)
            ENDIF
            IF (MYPROC.EQ.1) THEN
               CALL FAIRME(IREP,IULFP(JD),'KEEP')
            ELSE
               CALL FAIRME(IREP,IULFP(JD),'DELETE')
            ENDIF
          ENDIF
        ENDDO
      ENDIF

!-----------------------------------------------------------------------
 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

      RETURN
      END SUBROUTINE WRHFPDM
