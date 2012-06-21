      SUBROUTINE WRHFPSM(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NINISH   ,NPPPSH   ,NULFP01  ,
     &            NULFP02  ,NULFP03  ,NULFP04  ,NULFP05  ,NULFP06  ,
     &            NULFP07  ,NULFP08  ,NULFP09  ,NULFP10  ,NULFP11  ,
     &            NULFP12  ,NULFP13  ,NULFP14  ,NULFP15
      USE YOMCT0   , ONLY : CNMEXP   ,LFPART2  ,LAGHIS   ,LELAM
      USE YOMDIM   , ONLY : NFPPHYB  ,NFPDYNB
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS
      USE YOMFPC   , ONLY : CFPFMT   ,CFPIDEN  ,NFPDOM   ,NFPPHY   ,
     &            NFPCFU   ,NFPXFU   ,NFPGRIB  ,LFPSPEC  ,
     &            LFPNORM  ,NFPINCR
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPSIZEG ,NFPLUN   ,
     &            NFPLUX   ,NFPGUN   ,NFPGUX   ,NFPD1
      USE YOMFPG   , ONLY : NFPRGPG  ,LFPEZO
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
      USE YOMOP    , ONLY : CFNPL    ,LINC
      USE YOMFPOP  , ONLY : CFPFN    ,CFPCA
      USE YEMFPG   , ONLY : NFPLOC

#ifdef DOC

!**** *WRHFPSM*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS TO
!                ARPEGE/ALADIN FILES

!     PURPOSE.
!     --------
!        Extract the post-processed fields, sort out the output points for
!        each domain, then write records on files.

!**   INTERFACE.
!     ----------
!       *CALL* *WRHFPSM*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work (DM-global)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FAITOU,LFIMST,FAUTIF,FAVEUR,FADIES,FAIRME,FANDAR,FAGOTE,
!            FAIENC,LFILAF,EXTFPF,FPBIPER,FPNORMSM.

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
!        Modified : 98-07-07 R. El Khatib Back to shared memory code only
!        Modified : 98-04-06 R. El Khatib (do not pack on more than 31 bits)
!        Modified : 98-08-20 R. El Khatib (cleanups)
!        Modified : 98-10-14 G. radnoti (fusion with ezone through EXBIP)
!        Modified : 98-12-17 R. El Khatib (NFPINCR for aladin to arpege)
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
      PARAMETER(JPMAXBIT=31)


!     DUMMY:
      CHARACTER,INTENT(IN) :: CDCONF*1

!     LOCAL:
      CHARACTER CLP*1, CLTYPE*1
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN(NFPDOM), CLINC*4
      CHARACTER CLFNISH*13,CLLEC*16
      REAL ZREAL(NFPD1,NFPXFLD)
      REAL ZBKGRDG(NFPD1*ABS(NFPINCR))
      INTEGER IDFLDPTR(NDYNFPL), IPFLDPTR(NPHYFPB+NCFUFPB+NXFUFPB)
      INTEGER IULFP(JPOSDOM), IDATEF(11), IPTR(NFPDOM), IREC(NFPDOM)
      INTEGER IDATEF0(11)
      INTEGER INGRIB(NFPDOM),INBPDG(NFPDOM),INBCSP(NFPDOM)
      INTEGER ISTRON(NFPDOM),IPUILA(NFPDOM),IDMOPL(NFPDOM)
      LOGICAL LLOLD(NFPDOM)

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
        CALL ABOR1(' WRHFPSM : UNKNOWN CONFIGURATION')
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

!     ------------------------------------------------------------------

!*       2. OPEN OUTPUT FILES
!           -----------------

      IREP=0

      IF (LAGHIS.AND.LLPHY.AND.(NPHYFPB+NXFUFPB).GT.0) THEN
        ISTEP=NSTEP-1
      ELSE
        ISTEP=NSTEP
      ENDIF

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


      DO JD=1,NFPDOM
        IF (IREC(JD).GT.0) THEN

          INQUIRE(FILE=CLFPFN(JD),EXIST=LLOLD(JD))
          IF (NFPINCR.NE.0.AND..NOT.LLOLD(JD)) THEN
            WRITE(NULOUT,*) 'FILE SHOULD ALREADY EXIST : ',CLFPFN(JD)
            CALL ABOR1(' WRHFPSM : MISSING BACKGROUND FILE')
          ENDIF
          CALL FAITOU(IREP,IULFP(JD),.TRUE.,CLFPFN(JD),'UNKNOWN',
     &     .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CFPCA(JD))
          CALL LFIMST(IREP,IULFP(JD),.FALSE.)
          CALL FAUTIF(IREP,IULFP(JD),CFPIDEN)

          CALL FAVEUR(IREP,IULFP(JD),INGRIB(JD),INBPDG(JD),
     &     INBCSP(JD),ISTRON(JD),IPUILA(JD),IDMOPL(JD))

        ENDIF
      ENDDO


!     ------------------------------------------------------------------

!*       3. UPDATE
!           ------

      CLFNISH='ICMSH'//CNMEXP(1:4)//'INIT'
      INQUIRE(FILE=CLFNISH,EXIST=LLEXIST)
      IF (LLEXIST) THEN
        IUNTIN=NINISH
        CLLEC='CADRE LECTURE   '
        INBARI=0
        CALL FAITOU(IREP,IUNTIN,.TRUE.,CLFNISH,'OLD',.TRUE.,
     &             .TRUE.,1,1,INBARI,CLLEC)
        CALL LFIMST(IREP,IUNTIN,.FALSE.)
        CALL FADIES(IREP,IUNTIN,IDATEF)
        CALL FAIRME(IREP,IUNTIN,'UNKNOWN')
      ELSE
        CALL ABOR1 (' WRHFPSM : INPUT FILE NOT FOUND')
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
          CALL ABOR1 (' WRHFPSM : UNKNOWN VALUE IDATEF(6)')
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

      DO JD=1,NFPDOM
        IF (IREC(JD).GT.0) THEN
          IF (LLOLD(JD)) THEN
!           Test the existing date
            CALL FADIES(IREP,IULFP(JD),IDATEF0)
            DO J=1,11
              IF (IDATEF0(J).NE.IDATEF(J)) THEN
                WRITE(NULOUT,*) 'DATES ARE DIFFERENT !!'
                WRITE(NULOUT,*) 'DATE IN FILE  : ',IDATEF0
                WRITE(NULOUT,*) 'DATE COMPUTED : ',IDATEF
                CALL ABOR1(' WRHFPSM : ERROR IN DATE')
              ENDIF
            ENDDO
          ELSE
!           Write the date
            CALL FANDAR(IREP,IULFP(JD),IDATEF)
          ENDIF
        ENDIF
      ENDDO


!     ------------------------------------------------------------------

!*       4. EXTRACT AND COPY FIELDS
!           -----------------------

!        4.1 PRELIMINARY PRINT

      IF (LFPNORM) THEN
        WRITE(NULOUT,FMT='(''FULL-POS NORMS'')')
        WRITE(NULOUT,FMT='(29X,3(6X,A7,9X))') 
     &   'AVERAGE','MINIMUM','MAXIMUM'
      ENDIF

!*       4.2 LOOP ON PACKETS OF FIELDS

      IFLDSCH=NFPXFLD
      ICHUNKS=(IFIELDST-1)/IFLDSCH+1

      DO JCH=1,ICHUNKS

        IBF=(JCH-1)*IFLDSCH+1
        IEF=MIN(JCH*IFLDSCH,IFIELDST)
        INF=IEF-IBF+1

!        4.2.1 Extract fields

!          * extracts data, put them in ZREAL.

        IF    (LLDYN) THEN
          CALL EXTFPF(INF,INF,NFPDYNB,NIOFPD,NIOBFFPD,NBLIOFPD,LIOFPD,
     &     GDFPBUF,NLENDFPBL,NSTADFPB,IDFLDPTR,IBF,
     &     NPCKFFPD,NEXPBFPD,ZREAL,NFPD1,1,.TRUE.)
        ELSEIF(LLPHY) THEN
          CALL EXTFPF(INF,INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,LIOFPP,
     &     GPFPBUF,NLENPFPBL,NSTAPFPB,IPFLDPTR,IBF,
     &     NPCKFFPP,NEXPBFPP,ZREAL,NFPD1,1,.TRUE.)
        ENDIF

!          * extracts extension zone

        IF (LFPEZO) THEN
          CALL EXBIP(LLDYN,LLPHY,IDFLDPTR,IBF,INF,IPFLDPTR,ZREAL,INF,1)
        ENDIF

!        4.2.4 Loop on fields in a packet to write out on output files

        IF (LLDYN) THEN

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

            DO JD=1,NDOMFPL(JFLD)
              ID=NINDFPL(JD,JFLD)
              IP=IPTR(NINDFPL(JD,JFLD))
              IF (NFPINCR.NE.0) THEN
                IF (LLUPPER) THEN
                  CALL FACILE(IREP,IULFP(ID),CLP,ILEV,CNAM3DS(IFLD),
     &             ZBKGRDG,.FALSE.)
                ELSE
                  CALL FACILE(IREP,IULFP(ID),CNAM2DS(IFLD)(1:4),ILEV,
     &             CNAM2DS(IFLD)(5:),ZBKGRDG,.FALSE.)
                ENDIF
                DO JLOC=1,NFPRGPG
                  ZBKGRDG(NFPLOC(JLOC))=ZBKGRDG(NFPLOC(JLOC))
     &                                 +NFPINCR*ZREAL(IP-1+JLOC,IFIELM)
                ENDDO
                ZREAL(IP:IP-1+NFPD1,IFIELM)=ZBKGRDG(1:NFPD1)
              ENDIF  
              IF (IFPCOD.EQ.0) THEN
                INBIT=INBPDG(JD) ! prevent abort in FAGOTE
              ENDIF
              CALL FAGOTE(IREP,IULFP(ID),IFPCOD,INBIT,INBCSP(ID),
     &         ISTRON(ID),IPUILA(ID),IDMOPL(ID))
              IF (LLUPPER) THEN
                CALL FAIENC(IREP,IULFP(ID),CLP,ILEV,CNAM3DS(IFLD),
     &           ZREAL(IP,IFIELM),.FALSE.)
              ELSE
                CALL FAIENC(IREP,IULFP(ID),CNAM2DS(IFLD)(1:4),ILEV,
     &           CNAM2DS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
              ENDIF
              IF (LFPNORM) THEN
                CALL FPNORMSM(CLTYPE,IFPLEV,IFLD,ID,ZREAL(IP,IFIELM))
              ENDIF
            ENDDO

          ENDDO

        ELSEIF (LLPHY) THEN

          DO JFLD=IBF,IEF

            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPP(JFLD)
            INBIT=NBITFPP(JFLD)
            IF (INBIT.GT.JPMAXBIT) THEN
              IFPCOD=0
            ELSE
              IFPCOD=IFPGRIB
            ENDIF

            DO JD=1,NDOMFPP(JFLD)

              ID=NINDFPP(JD,JFLD)
              IP=IPTR(NINDFPP(JD,JFLD))
              LLPAR=NPHYFPB.GT.0.AND.JFLD.GT.0.AND.JFLD.LE.NPHYFPB
              LLCFU=NCFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB
              LLXFU=NXFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB+NCFUFPB.AND.
     &         JFLD.LE.NPHYFPB+NCFUFPB+NXFUFPB
              IF (NFPINCR.NE.0) THEN
                IF (LLPAR) THEN
                  CALL FACILE(IREP,IULFP(ID),CNAMPDS(IFLD)(1:4),1,
     &             CNAMPDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                ELSEIF (LLCFU) THEN
                  CALL FACILE(IREP,IULFP(ID),CNAMCDS(IFLD)(1:4),1,
     &             CNAMCDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                ELSEIF (LLXFU) THEN
                  CALL FACILE(IREP,IULFP(ID),CNAMXDS(IFLD)(1:4),1,
     &             CNAMXDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                ELSE
                  CALL ABOR1
     &             (' WRHFPSM : INTERNAL ERROR IN WRHFPSM-READ PHYSICS')
                ENDIF
                DO JLOC=1,NFPRGPG
                  ZBKGRDG(NFPLOC(JLOC))=ZBKGRDG(NFPLOC(JLOC))
     &                                 +NFPINCR*ZREAL(IP-1+JLOC,IFIELM)
                ENDDO
                ZREAL(IP:IP-1+NFPD1,IFIELM)=ZBKGRDG(1:NFPD1)
              ENDIF
              IF (IFPCOD.EQ.0) THEN
                INBIT=INBPDG(JD) ! prevent abort in FAGOTE
              ENDIF
              CALL FAGOTE(IREP,IULFP(ID),IFPCOD,INBIT,INBCSP(ID), 
     &         ISTRON(ID),IPUILA(ID),IDMOPL(ID))
              IF (LLPAR) THEN
                CALL FAIENC(IREP,IULFP(ID),CNAMPDS(IFLD)(1:4),1,
     &           CNAMPDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                CLTYPE='P'
              ELSEIF (LLCFU) THEN
                CALL FAIENC(IREP,IULFP(ID),CNAMCDS(IFLD)(1:4),1,
     &           CNAMCDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                CLTYPE='C'
              ELSEIF (LLXFU) THEN
                CALL FAIENC(IREP,IULFP(ID),CNAMXDS(IFLD)(1:4),1,
     &           CNAMXDS(IFLD)(5:),ZREAL(IP,IFIELM),.FALSE.)
                CLTYPE='X'
              ELSE
                CALL ABOR1
     &           (' WRHFPSM : INTERNAL ERROR IN WRHFPSM-WRITE PHYSICS')
              ENDIF

              IF (LFPNORM) THEN
                IFPLEV=-1
                CALL FPNORMSM(CLTYPE,IFPLEV,IFLD,ID,ZREAL(IP,IFIELM))
              ENDIF

            ENDDO

          ENDDO

        ENDIF

      ENDDO

!     ------------------------------------------------------------------

!*       5. CLOSE OUTPUT FILES
!           ------------------

      DO JD=1,NFPDOM
        IF (IREC(JD).GT.0) THEN
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IULFP(JD),.FALSE.)
          ENDIF
          CALL FAIRME(IREP,IULFP(JD),'UNKNOWN')
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRHFPSM
