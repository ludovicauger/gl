      SUBROUTINE WRHFPG(CDCONF)


      USE YOMLUN   , ONLY : NULOUT   ,NULFP01
      USE YOMCT0   , ONLY : LFPART2  ,LCRAYPVP ,LAGHIS   ,LELAM    ,
     &            LMESSP
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMDIM   , ONLY : NFLEVG   ,LGPQ     ,LGPL     ,LGPI     ,
     &            LGPA     ,NFPPHYB  ,NFPDYNB
      USE PARFPOS  , ONLY : JPOSDOM  ,JPOSLEN  ,JPOSDIR
      USE YOMAFN   , ONLY : CNAM3DS  ,CNAM2DS  ,CNAMPDS  ,CNAMCDS  ,
     &            CNAMXDS  ,CNZ      ,CNT      ,CNU      ,CNV      ,
     &            CNQ      ,CNVOR    ,CNDIV    ,CNW      ,CNS      ,
     &            CNCLF    ,CNSP     ,CNFIS    ,CNLSM    ,CNSD     ,
     &            CNSR     ,CNAL     ,CNVEG    ,CNSTL1   ,CNSTL2   ,
     &            CNSTL3   ,CNSTL4   ,CNSWL1   ,CNSWL2   ,CNSWL3   ,
     &            CNSWL4   ,CNTSN    ,CNISOR   ,CNANOR   ,CNSLOR   ,
     &            CNLSRH   ,CNSRC    ,CNASQ    ,CNSKT    ,CNCSSH   ,
     &            CNCSLH   ,CNXHCC   ,CNXMCC   ,CNXLCC   ,MNAMPDS
      USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,NFPPHY   ,
     &            NFPCFU   ,NFPXFU   ,NDOMFP   ,LFPSPEC  ,LFPNORM  ,
     &            LTRACEFP
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,NFPSIZEG ,NFPD1
      USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,NFPRGPG  ,NFPRGPL  ,
     &            LFPOLE
      USE YOMFPIOS , ONLY : NIOFPD   ,NBLIOFPD ,NIOBFFPD ,NPCKFFPD ,
     &            NEXPBFPD ,NIOFPP   ,NBLIOFPP ,NIOBFFPP ,NPCKFFPP ,
     &            NEXPBFPP ,NFPXFLD  ,LIOFPD   ,LIOFPP
      USE YOMDFPB  , ONLY : NLENDFPBL,GDFPBUF  ,NSTADFPB
      USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF  ,NSTAPFPB
      USE YOMFP4   , ONLY : NPHYFPB  ,NCFUFPB  ,NXFUFPB
      USE YOMFP4L  , ONLY : NFLDFPL  ,NBITFPL  ,NDOMFPL  ,NINDFPL  ,
     &            RLEVFPL  ,NDYNFPL  ,NAUXFPL  ,NAUX3FPL ,NGT0FPL  ,
     &            NGT03FPL ,NSPAFPL  ,NSPDFPL
      USE PTRFP4   , ONLY : NBITFPP  ,NFLDFPP  ,NDOMFPP  ,NINDFPP
      USE YOMGRB   , ONLY : MSEC0    ,MSEC1    ,MSEC2SPM ,MSEC3    ,
     &            MSEC4    ,SSEC3    ,MSEC2GG  ,SSEC2    ,NGRBZ    ,
     &            NGRBT    ,NGRBU    ,NGRBV    ,NGRBQ    ,NGRBSP   ,
     &            NGRBVO   ,NGRBSTL1 ,NGRBSWL1 ,NGRBSD   ,NGRBLSP  ,
     &            NGRBCP   ,NGRBSF   ,NGRBSSHF ,NGRBSLHF ,NGRBLNSP ,
     &            NGRBD    ,NGRBSDOR ,NGRBISOR ,NGRBANOR ,NGRBSLOR ,
     &            NGRBSTL2 ,NGRBSWL2 ,NGRBLSM  ,NGRBSR   ,NGRBAL   ,
     &            NGRBE    ,NGRBSTL3 ,NGRBSWL3 ,NGRBLCC  ,NGRBMCC  ,
     &            NGRBHCC  ,NGRBSRC  ,NGRBVEG  ,NGRBRO   ,NGRBASQ  ,
     &            NGRBLSRH ,NGRBSKT  ,NGRBSTL4 ,NGRBSWL4 ,NGRBTSN  ,
     &            NGRBCSF  ,NGRBLSF  ,NGRBFSR  ,NGRBCLWC ,NGRBCIWC ,
     &            NGRBCC
      USE YOMDYN   , ONLY : NLOSP    ,TSTEP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMOP    , ONLY : CFNPL    ,LINC
      USE YOMFPOP  , ONLY : CFPFN
      USE YOMCST   , ONLY : RG

#ifdef DOC

!**** *WRHFPG*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS 
!     IN GRIB, ONLY ONE SUBDOMAIN POSSIBLE  


!     PURPOSE.
!     --------
!     Extract the post-processed fields, 
!     write records on files.

!**   INTERFACE.
!     ----------
!     *CALL* *WRHFPG*

!     EXPLICIT ARGUMENTS
!     --------------------
!     CDCONF : configuration of work

!     IMPLICIT ARGUMENTS
!     --------------------

!     METHOD.
!     -------
!     SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!     ECMWF Research Department documentation of the IFS
!     Documentation about FULL-POS.

!     AUTHOR.
!     -------
!     Nils Wedi 

!     MODIFICATIONS.
!     --------------
!     ORIGINAL : 95-10-01
!     K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)


      PARAMETER(JPMAXIND=400)

      CHARACTER*1 CDCONF, CLP*1, CLPREF*8
      CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN1, CLFPFN2, CLFPFN3, CLINC*4
      CHARACTER CLFNISH*13, CLLEC*16, CLGG*16
      REAL ZREAL (NFPD1,NFPXFLD),ZFPDAT((NFPMAX(1)+1)*(NFPMAX(1)+2))
      REAL,ALLOCATABLE :: ZREALL(:,:)
      INTEGER IDFLDPTR(NDYNFPL), IPFLDPTR(NPHYFPB+NCFUFPB+NXFUFPB)
      INTEGER IULFP(JPOSDOM), IDATEF(11), IPTR(NFPDOM), IREC(NFPDOM)
      INTEGER ILENF(JPOSDOM),ILENG(JPOSDOM),INUM
      INTEGER INDARR(JPMAXIND)
      INTEGER IGRIB((NFPMAX(1)+1)*(NFPMAX(1)+2))
      INTEGER IGRIG(NLON(1)*NLAT(1))
      INTEGER IWORD(2)
      INTEGER INGRIB(NFPDOM),INBPDG(NFPDOM),INBCSP(NFPDOM),
     &     ISTRON(NFPDOM),IPUILA(NFPDOM),IDMOPL(NFPDOM)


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
!     IPTR     : pointer of each subdomain in the general output
!     array
!     IREC     : number of fields to be written out on file
!     --------------------------------------------------------------

!     *       1. PREPARATIONS
!     ------------


!     *       1.1 COMPUTE START POINTER FOR EACH SUBDOMAIN

      IPTR(1)=1
      DO JD=2,NFPDOM
        IPTR(JD)=IPTR(JD-1)+NFPSIZEG(JD-1)
      ENDDO
      
!     settings for each sub domain       

      DO JD=1,NFPDOM
        ILENF(JD) = (NFPMAX(JD)+1)*(NFPMAX(JD)+2)
        ILENG(JD) = NLON(JD)*NLAT(JD)       
      ENDDO


!     *       1.2 COMPUTE FIELD POINTERS

      LLDYN=CDCONF.EQ.'E'.OR.CDCONF.EQ.'U'.OR.CDCONF.EQ.'Y'.OR.
     &     CDCONF.EQ.'M'.OR.CDCONF.EQ.'Z'
      LLPHY=CDCONF.EQ.'I'


      IF    (LLDYN) THEN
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
        WRITE(NULOUT,*) ' UNKNOWN CONFIGURATION'
        CALL ABOR1('WRHFPG')
      ENDIF

!     * 1.3 COMPUTE NUMBER OF FIELDS TO BE WRITTEN OUT ON EACH FILE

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

!     *       1.4 COMPUTE PREFIX FIELD NAME FOR UPPER AIR VARIABLES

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


!     *       2. OPEN OUTPUT FILES
!             --------------------

      IREP=0

      IF (LAGHIS.AND.LLPHY.AND.(NPHYFPB+NXFUFPB).GT.0) THEN
        ISTEP=NSTEP-1
      ELSE
        ISTEP=NSTEP
      ENDIF

      IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
        IERR=0
        CLGG='PIxxxx000+0000'
        IUNITGG=NULFP01
        IF(LCRAYPVP) THEN
          CALL ASNUNIT(IUNITGG,'-a PIxxxx000+0000 -Fmr:401:500:10',IERR)
          IF (IERR.NE.0) THEN
            WRITE(NULOUT,'(''ERROR ASSIGNING FILE'',A16)')CLGG
            CALL ABOR1('WRHFPG')
          ENDIF
        ELSE
          CALL INITMS(IUNITGG,'PIxxxx000+0000',0,0,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULOUT,'(''ERROR IN INITMS'',A16,1X,I3)')CLGG,IERR
            CALL ABOR1('WRHFPG')
          ENDIF
        ENDIF
        CALL OPENMS(IUNITGG,INDARR,JPMAXIND,0,IERR)  
        IF (IERR.NE.0) THEN
          WRITE(NULOUT,'(''ERROR OPENING FILE'',A16)')CLGG  
          CALL ABOR1('WRHFPG')
        ENDIF

        IF (LLPHY) THEN
          ILEN=INDEX(CFNPL,' ')-1
          CLFPFN3='PH'//CFNPL(3:ILEN)
          INQUIRE(FILE=CLFPFN3,EXIST=LLEXIST)
          IF( LLEXIST ) THEN
            CALL PBOPEN(IULFP3,CLFPFN3,'a',IRET)
          ELSE 
            CALL PBOPEN(IULFP3,CLFPFN3,'w',IRET)
          ENDIF           
          IF (IRET.LT.0) THEN
            WRITE(NULOUT,'(''ERROR OPENING FILE'',A16,I4)') 
     &           CLFPFN3,IRET 
            CALL ABOR1('WRHFPG')
          ENDIF
        ELSE
          ILEN=INDEX(CFNPL,' ')-1
          CLFPFN1=CLP(1:1)//'DY'//CFNPL(3:ILEN)
          INQUIRE(FILE=CLFPFN1,EXIST=LLEXIST)
          IF( LLEXIST ) THEN
            CALL PBOPEN(IULFP1,CLFPFN1,'a',IRET)
          ELSE 
            CALL PBOPEN(IULFP1,CLFPFN1,'w',IRET)
          ENDIF 
          IF (IRET.LT.0) THEN
            WRITE(NULOUT,'(''ERROR OPENING FILE '',A16,I4)')
     &           CLFPFN1,IRET 
            CALL ABOR1('WRHFPG')
          ENDIF

          WRITE(NULOUT,
     &     '(''WRHFPG: WRITE HOR. INTERP. FIELDS ON FILE '',A16)')
     &     CLFPFN1

!     write spectral gribheader in output-resolution 
!     in preparation of LFPART2
          CLFPFN2='SH'//CFNPL(3:ILEN)
          INQUIRE(FILE=CLFPFN2,EXIST=LLEXIST)
          IF( LLEXIST ) THEN
            CALL PBOPEN(IULFP2,CLFPFN2,'a',IRET)
          ELSE
            CALL PBOPEN(IULFP2,CLFPFN2,'w',IRET)
          ENDIF
          IF (IRET.LT.0) THEN
            WRITE(NULOUT,'(''ERROR OPENING FILE'',A16)')
     &           CLFPFN2,IRET  
            CALL ABOR1('WRHFPG')
          ENDIF
        ENDIF

      ELSE
        ISTEP=NSTEP
        IF (LINC) THEN
          IINC=NINT(REAL(ISTEP)*TSTEP/3600.)
        ELSE
          IINC=ISTEP
        ENDIF
        WRITE(CLINC,'(I4.4)') IINC
        ILEN=INDEX(CFPFN(1),' ')-1
        IF(LFPART2) THEN
          CLFPFN3='GG'//CFPFN(1)(1:ILEN)//'+'//CLINC
        ELSE
          CLFPFN3=CLP(1:1)//'GG'//CFPFN(1)(1:ILEN)//'+'//CLINC
        ENDIF
        INQUIRE(FILE=CLFPFN3,EXIST=LLEXIST)
        IF( LLEXIST ) THEN
          CALL PBOPEN(IULFP3,CLFPFN3,'a',IRET)
        ELSE 
          CALL PBOPEN(IULFP3,CLFPFN3,'w',IRET)
        ENDIF
        IF (IRET.LT.0) THEN
          WRITE(NULOUT,'(''ERROR OPENING FILE'',A16,I4)') 
     &         CLFPFN3,IRET
          CALL ABOR1('WRHFPG')
        ENDIF
        WRITE(NULOUT,
     &   '(''WRHFPG: WRITE SURFACE GG FIELDS ON FILE '',A16)')
     &   CLFPFN3

        IF(.NOT.LFPART2) THEN
          CLFPFN1=CLP(1:1)//'UA'//CFPFN(1)(1:ILEN)//'+'//CLINC
          INQUIRE(FILE=CLFPFN1,EXIST=LLEXIST)
          IF( LLEXIST ) THEN
            CALL PBOPEN(IULFP1,CLFPFN1,'a',IRET)
          ELSE 
            CALL PBOPEN(IULFP1,CLFPFN1,'w',IRET)
          ENDIF
          IF (IRET.LT.0) THEN
            WRITE(NULOUT,'(''ERROR OPENING FILE'',A16,I4)') 
     &       CLFPFN1,IRET
            CALL ABOR1('WRHFPG')
          ENDIF
          WRITE(NULOUT,
     &     '(''WRHFPG: WRITE UPPER GG FIELDS ON FILE '',A16)') CLFPFN2
        ENDIF
      ENDIF

      INBARP = NFPDYNB+NFPPHY+NFPCFU+NFPXFU
      INIMES = 0
      INBARI = 0


!     *       3. UPDATE
!     ------
!     skipped ...

!     ---------------------------------------------------------------

!     *       4. EXTRACT AND COPY FIELDS
!     -----------------------

      IF (LFPNORM) THEN
        WRITE(NULOUT,FMT='('' FULL-POS NORMS'')')
      ENDIF


!     *       4.2 LOOP ON PACKETS OF FIELDS

      IFLDSCH=NFPXFLD
      ICHUNKS=(IFIELDST-1)/IFLDSCH+1
      CHUNK_LOOP:DO JCH=1,ICHUNKS
        IBF=(JCH-1)*IFLDSCH+1
        IEF=MIN(JCH*IFLDSCH,IFIELDST)
        INF=IEF-IBF+1

!     -??? all previous code is DM-global and made on (iproca=1,iprocb=1) only.
!          -> distribute quantities on all processors.
!          Part 4.2.1 is DM-local.

!     4.2.1 Extract fields

        IF ((CFPFMT.EQ.'GAUSS'.AND.LFPOLE).OR.
     &   (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
          IST=NFPRGRI(1)
        ELSE
          IST=0
        ENDIF
        IF (LMESSP) THEN
          IFPD1L=NFPRGPL
          IF (LLDYN.OR.LLPHY) THEN
            ALLOCATE(ZREALL(IFPD1L,NFPXFLD))
          ENDIF
          IF    (LLDYN) THEN
            CALL EXTFPF(INF,NFPDYNB,NIOFPD,NIOBFFPD,NBLIOFPD,LIOFPD,
     &               GDFPBUF,NLENDFPBL,NSTADFPB,IDFLDPTR,IBF,
     &               NPCKFFPD,NEXPBFPD,ZREALL,IFPD1L,IST)
          ELSEIF(LLPHY) THEN
            CALL EXTFPF(INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,LIOFPP,
     &               GPFPBUF,NLENPFPBL,NSTAPFPB,IPFLDPTR,IBF,
     &               NPCKFFPP,NEXPBFPP,ZREALL,IFPD1L,IST)
          ENDIF
        ELSE
          IF    (LLDYN) THEN
            CALL EXTFPF(INF,NFPDYNB,NIOFPD,NIOBFFPD,NBLIOFPD,LIOFPD,
     &               GDFPBUF,NLENDFPBL,NSTADFPB,IDFLDPTR,IBF,
     &               NPCKFFPD,NEXPBFPD,ZREAL,NFPD1,IST)
          ELSEIF(LLPHY) THEN
            CALL EXTFPF(INF,NFPPHYB,NIOFPP,NIOBFFPP,NBLIOFPP,LIOFPP,
     &               GPFPBUF,NLENPFPBL,NSTAPFPB,IPFLDPTR,IBF,
     &               NPCKFFPP,NEXPBFPP,ZREAL,NFPD1,IST)
          ENDIF
        ENDIF
!     -??? now communicate all local ZREALL to processor (iproca=1,iprocb=1),
!          collect data in ZREAL (shift of IST in ZREAL), then deallocate
!          ZREALL.
        IF (LMESSP) DEALLOCATE(ZREALL)

        IF( LTRACEFP.AND.LLDYN ) THEN
          WRITE(NULOUT,*) 
     &     'NFPDYNB= ',NFPDYNB,' IBF= ',IBF,' IST= ',IST
        ENDIF


!     4.2.2 Add poles values
!     NFPRGRI(1)==NFPRGRI(NLAT(1))

        IF ((CFPFMT.EQ.'GAUSS'.AND.LFPOLE).OR.
     &   (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
          INDX=NFPRGRI(1)+NFPRGPG
          IROWN=NFPRGRI(1)
          IROWS=INDX-NFPRGRI(1)
          DO JF=1,INF
            ZNP=0.0
            ZSP=0.0
            DO JLON=1,NFPRGRI(1)
              ZNP=ZNP+ZREAL(IROWN+JLON,JF)/NFPRGRI(1)
              ZSP=ZSP+ZREAL(IROWS+JLON,JF)/NFPRGRI(1)
            ENDDO
            DO JLON=1,NFPRGRI(1)
              ZREAL(JLON,JF)=ZNP
              ZREAL(INDX+JLON,JF)=ZSP
            ENDDO
          ENDDO
        ENDIF


!     4.2.4 Loop on fields in a packet to write out on output files

        IF (LLDYN) THEN

          ISPA2=NGT0FPL-NGT03FPL
          ISPA3=NSPAFPL-ISPA2
          IAUX2=NAUXFPL-NAUX3FPL
          IAUX3=NAUX3FPL

          DYNFLD_LOOP:DO JFLD=IBF,IEF
            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPL(JFLD)
            INBIT=NBITFPL(JFLD)
            LLUPPER=LLDYN.AND.
     &       ( (JFLD.LE.ISPA3+NSPDFPL).OR.
     &       (JFLD.GT.ISPA3+NSPDFPL+ISPA2.AND.
     &       JFLD.LE.ISPA3+NSPDFPL+ISPA2+IAUX3) )
            LLSURF=LLDYN.AND..NOT.LLUPPER
            IF (LLUPPER) THEN
              IF (CLP.EQ.'V') THEN
!     Potential vorticity levels are written in deci-PVU :
                ILEV=NINT(RLEVFPL(JFLD)*10000000.)
              ELSE
                ILEV=NINT(RLEVFPL(JFLD))
              ENDIF
            ELSE
              ILEV=1
            ENDIF

            SUBDO1_LOOP:DO JD=1,NDOMFPL(JFLD)
              ID=NINDFPL(JD,JFLD)
              IP=IPTR(NINDFPL(JD,JFLD))+NFPRGRI(1)
        
!     WRITE OUT upper air fields or surface fields on model level 1
!     NORMS 

              IF (LFPNORM) THEN
                LFPOLE=.FALSE.
                IF (CFPFMT.EQ.'GAUSS'.OR.
     &           (CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
                  IF (LFPOLE) THEN
                    INP=NFPRGPG+NFPRGRI(1)+NFPRGRI(NLAT(1))
                  ELSE
                    INP=NFPRGPG
                  ENDIF
                ELSEIF ((CFPFMT.EQ.'LELAM'.AND.NDOMFP.NE.0).OR.
     &           (CFPFMT.EQ.'MODEL'.AND.LELAM)) THEN   
                  INP=NLAT(1)*NLON(1)
                ELSE
                  INP=NFPSIZEG(ID)
                ENDIF
                ZMEAN=SSUM(INP,ZREAL(IP,IFIELM),1)/REAL(INP) 

                IF ((CLP.EQ.'P'.OR.CLP.EQ.'H').AND.LLUPPER) THEN
                  WRITE(NULOUT,
     &             FMT='(1X, A1,I5.5,A12,''/'',A7,'' : '',
     &             E21.15)')
     &             CLP,MOD(ILEV,ILVMX),CNAM3DS(IFLD),
     &             CFPDOM(ID),ZMEAN
                ELSEIF (LLUPPER) THEN
                  WRITE(NULOUT,
     &             FMT='(1X,A6,A1,I3.3,A12,''/'',A7,'' : '',
     &             E21.15)') 'UPPER ',CLP,MOD(ILEV,ILVMX),
     &             CNAM3DS(IFLD),CFPDOM(ID),ZMEAN
                ELSEIF(LLSURF) THEN
                  WRITE(NULOUT,
     &             FMT='(1X,A5,A16,''/'',A7,'' : '',
     &             E21.15)') 'SURF ',CNAM2DS(IFLD),
     &             CFPDOM(ID),ZMEAN
                ENDIF
                LFPOLE=.TRUE.  
              ENDIF

              LLUA=.FALSE.
              LLMS=.FALSE.
              LLSHGRIB=.FALSE.
              IOFFSET=17
              IF (LLUPPER) THEN
!     CNAM3DS(IFLD) = character of 3D field  
                IF (CNAM3DS(IFLD).EQ.CNZ) THEN 
                  IGRIBCD = NGRBZ
                ELSEIF(CNAM3DS(IFLD).EQ.CNT) THEN
                  IGRIBCD = NGRBT 
                  LLSHGRIB=.TRUE.
                ELSEIF(CNAM3DS(IFLD).EQ.CNU) THEN
                  IGRIBCD = NGRBU
                ELSEIF(CNAM3DS(IFLD).EQ.CNV) THEN
                  IGRIBCD = NGRBV
                ELSEIF(CNAM3DS(IFLD).EQ.CNQ) THEN
                  IGRIBCD = NGRBQ
                  IF (LGPQ) THEN
                    LLUA=.TRUE.
                    IRNOLEN=IOFFSET
                    IRNO=IRNOLEN+ILEV
                  ENDIF  
                ELSEIF(CNAM3DS(IFLD).EQ.CNW) THEN
                  IGRIBCD = NGRBCLWC
                  IF (LGPL) THEN
                    LLUA=.TRUE.
                    IRNOLEN=IOFFSET+NFLEVG+1
                    IRNO=IRNOLEN+ILEV
                  ENDIF 
                ELSEIF(CNAM3DS(IFLD).EQ.CNS) THEN
                  IGRIBCD = NGRBCIWC
                  IF (LGPI) THEN
                    LLUA=.TRUE.
                    IRNOLEN=IOFFSET+2*(NFLEVG+1)
                    IRNO=IRNOLEN+ILEV
                  ENDIF
                ELSEIF(CNAM3DS(IFLD).EQ.CNCLF) THEN
                  IGRIBCD = NGRBCC
                  IF (LGPA) THEN
                    LLUA=.TRUE.
                    IRNOLEN=IOFFSET+3*(NFLEVG+1)
                    IRNO=IRNOLEN+ILEV
                  ENDIF
                ELSEIF(CNAM3DS(IFLD).EQ.CNVOR) THEN
                  IGRIBCD = NGRBVO
                ELSEIF(CNAM3DS(IFLD).EQ.CNDIV) THEN
                  IGRIBCD = NGRBD
                ELSE
                  WRITE(NULOUT,*) 'GRIBCODE NOT FOUND, IFLD= ',IFLD
                  IF(IFLD.EQ.12.OR.IFLD.EQ.13) THEN
                    CYCLE DYNFLD_LOOP
                  ENDIF              
                ENDIF
                IF (CDCONF.EQ.'E') THEN
                  CALL MODMSEC(IGRIBCD,ILEV/100,'GG','PL',ZFPDAT)
                ELSEIF(CDCONF.EQ.'Z') THEN
                  CALL MODMSEC(IGRIBCD,ILEV,'GG','ML',ZFPDAT)
                ELSE
                  WRITE(NULOUT,'(A)') 'GRIB HEADER NOT CORRECT 
     &             IMPLEMENTED'
                ENDIF
!     CALL GRSDBG(1)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &           MSEC4,ZREAL(IP,IFIELM),ILENG(JD),IGRIG,ILENG(JD),
     &           IWORD(1),'C',IERR)
                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
                WRITE(NULOUT,'(A,I3)') 'GRIBCODE WRITTEN ',IGRIBCD  

                IF( (CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.
     &           LFPSPEC.AND.LLUA ) THEN
                  CALL WRITMS(IUNITGG,IWORD(1),1,IRNOLEN,0,0,IERR)
                  CALL WRITMS(IUNITGG,IGRIG,IWORD(1),IRNO,0,0,IERR)
                ELSE
                  CALL PBWRITE(IULFP1,IGRIG,IWORD(1)*NINTLEN,IERR)
                ENDIF
                IF (IERR.LT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR PBWRITE/WRITMS ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF 

!     WRITE ONE ARBITRARY FIELD AS SPECTRAL OUTPUT 
!     (GRIBHEADER USED IN LFPART2) 

                IF ( LLSHGRIB.AND.ILEV.EQ.1.AND.LFPSPEC ) THEN
            
                  DO JI=1,ILENF(1)
                    ZFPDAT(JI) = 1.0
                  ENDDO
                  CALL MODMSEC(NGRBT,1,'SH','ML',ZFPDAT)
                  CALL GRIBEX(MSEC0,MSEC1,MSEC2SPM,SSEC2,MSEC3,SSEC3,
     &             MSEC4,ZFPDAT,ILENF(JD),IGRIB,ILENF(JD),
     &             IWORD(1),'C',IERR)
                  IF (IERR.GT.0) THEN
                    WRITE(NULOUT,'(A,I3)')
     &               ' RETURN CODE FOR GRIBEX ',IERR
                    CALL ABOR1('WRHFPG')
                  ENDIF
                  CALL PBWRITE(IULFP2,IGRIB,IWORD(1)*NINTLEN,IERR)
                  IF (IERR.LT.0) THEN
                    WRITE(NULOUT,'(A,I3)')
     &               ' RETURN CODE FOR PBWRITE',IERR
                    CALL ABOR1('WRHFPG')
                  ENDIF
                  WRITE(NULOUT,*) ' SH GRIBHEADER WRITTEN '      
                ENDIF


              ELSEIF(LLSURF) THEN
!     CNAM2DS(IFLD) = character of 2D field 
                IF (CNAM2DS(IFLD).EQ.CNSP) THEN
                  IF( NLOSP.EQ.1 ) THEN 
                    IGRIBCD = NGRBLNSP
                  ELSE 
                    IGRIBCD = NGRBSP
                  ENDIF
                ELSEIF(CNAM2DS(IFLD).EQ.CNFIS) THEN
!     interpolated(from input resolution) surface geop.
                  IGRIBCD = NGRBZ
                  LLMS=.TRUE.
                  IRNO=3
                ELSE
                  WRITE(NULOUT,*) 'GRIBCODE NOT FOUND, IFLD= ',IFLD
                ENDIF
                CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &           MSEC4,ZREAL(IP,IFIELM),ILENG(JD),IGRIG,ILENG(JD),
     &           IWORD(1),'C',IERR)
                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
                WRITE(NULOUT,'(A,I3)') 'GRIBCODE WRITTEN ',IGRIBCD

                IF( (CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.
     &           LFPSPEC.AND.LLMS ) THEN
                  CALL WRITMS(IUNITGG,IWORD(1),1,IRNO,0,0,IERR)
                  CALL WRITMS(IUNITGG,IGRIG,IWORD(1),IRNO+1,0,0,IERR)
                ELSE
                  CALL PBWRITE(IULFP3,IGRIG,IWORD(1)*NINTLEN,IERR)
                ENDIF        
                IF (IERR.LT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR PBWRITE/WRITMS',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF 
              ENDIF
            ENDDO SUBDO1_LOOP
          ENDDO DYNFLD_LOOP

        ELSEIF (LLPHY) THEN

          PHYFLD_LOOP:DO JFLD=IBF,IEF
            IFIELM=JFLD-IBF+1
            IFLD=NFLDFPP(JFLD)
            INBIT=NBITFPP(JFLD)
            SUBDO2_LOOP:DO JD=1,NDOMFPP(JFLD)
              ID=NINDFPP(JD,JFLD)
              IP=IPTR(NINDFPP(JD,JFLD))+NFPRGRI(1)

              LLPAR=NPHYFPB.GT.0.AND.JFLD.GT.0.AND.JFLD.LE.NPHYFPB
              LLCFU=NCFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB.AND.JFLD.LE.NPHYFPB+NCFUFPB
              LLXFU=NXFUFPB.GT.0.AND.
     &         JFLD.GT.NPHYFPB+NCFUFPB.AND.
     &         JFLD.LE.NPHYFPB+NCFUFPB+NXFUFPB


!     *       4.2.3   SCALINGS FOR ECMWF PHYSICS FIELDS

              ZD1 = 0.07
              ZD2 = 0.21
              ZD3 = 0.72
              ZD4 = 1.89
              IF    (MNAMPDS(IFLD).EQ.NGRBSWL1 ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSD  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBLSP ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBCP  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSF  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSWL2) THEN
                ZSCALE = 1.0E-3*ZD1/ZD2
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSR  ) THEN
                ZSCALE = 1./RG
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBE   ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSWL3) THEN
                ZSCALE = 1.0E-3*ZD1/ZD3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSRC ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBRO  ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSWL4) THEN
                ZSCALE = 1.0E-3*ZD1/ZD4
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBCSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBLSF ) THEN
                ZSCALE = 1.0E-3
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBFSR ) THEN
                ZSCALE = 1./RG
              ELSEIF(MNAMPDS(IFLD).EQ.NGRBSDOR) THEN
                ZSCALE = 1./RG
              ELSE
                ZSCALE = 1.0
              ENDIF
              IF(ZSCALE.NE.1.0) THEN
                DO JF=IP,IP+NFPRGPG
                  ZREAL(JF,IFIELM) = ZREAL(JF,IFIELM)*ZSCALE
                ENDDO
              ENDIF
!     Norms output 
              IF (LFPNORM) THEN
                LFPOLE=.FALSE. 
                IF (CFPFMT.EQ.'GAUSS'.OR.
     &           ( CFPFMT.EQ.'MODEL'.AND..NOT.LELAM)) THEN
                  IF (LFPOLE) THEN
                    INP=NFPRGPG+NFPRGRI(1)+NFPRGRI(NLAT(1))
                  ELSE
                    INP=NFPRGPG
                  ENDIF
                ELSEIF ((CFPFMT.EQ.'LELAM'.AND.NDOMFP.NE.0).OR.
     &           (CFPFMT.EQ.'MODEL'.AND.LELAM)) THEN
                  INP=NLAT(1)*NLON(1)
                ELSE
                  INP=NFPSIZEG(ID)
                ENDIF
                ZMEAN=SSUM(INP,ZREAL(IP,IFIELM),1)/REAL(INP)
                IF (LLPAR) THEN
                  WRITE(NULOUT,FMT='(1X, A6,A4, A12,''/'',A7,'' : '',
     &             E21.15)') 'LLPAR ',CNAMPDS(IFLD)(1:4),
     &             CNAMPDS(IFLD)(5:),CFPDOM(ID),ZMEAN
                ELSEIF (LLCFU) THEN
                  WRITE(NULOUT,FMT='(1X,A6,A4, A12,''/'',A7,'' : '',
     &             E21.15)') 'LLCFU ',CNAMCDS(IFLD)(1:4),
     &             CNAMCDS(IFLD)(5:),CFPDOM(ID),ZMEAN
                ELSEIF (LLXFU) THEN
                  WRITE(NULOUT,FMT='(1X,A6,A4, A12,''/'',A7,'' : '',
     &             E21.15)') 'LLXFU ',CNAMXDS(IFLD)(1:4),
     &             CNAMXDS(IFLD)(5:),CFPDOM(ID),ZMEAN
                ELSE
                  WRITE(NULOUT,*) 
     &             'INTERNAL ERROR IN WRHFP-NORMS PHYSICS'
                  CALL ABOR1('WRHFPG')
                ENDIF
                LFPOLE=.TRUE.
              ENDIF

              LLMS=.FALSE.    
              IF (LLPAR) THEN
!     CNAMPDS(IFLD)             
                IF (CNAMPDS(IFLD).EQ.CNLSM) THEN 
                  IGRIBCD = NGRBLSM 
                ELSEIF (IFLD.EQ.2) THEN 
!     surface geopotential in output resolution
!     not used anymore, writing skipped
                  IGRIBCD = NGRBZ
                  LLMS=.TRUE.
                  IRNO=1
                  CYCLE SUBDO2_LOOP
                ELSEIF(CNAMPDS(IFLD).EQ.CNSD) THEN
                  IGRIBCD = NGRBSD
!     ELSEIF(IFLD.EQ.3) THEN
!     surface temp. lev1 written to PH-file ( same as IFLD=5 )
!     as we do not start from climate sfc temperature 
!     IGRIBCD = NGRBSTL1
                ELSEIF(CNAMPDS(IFLD).EQ.CNSTL1) THEN
!     interpolated(from input resolution) surface temp.lev1
                  IGRIBCD = NGRBSTL1
                  LLMS=.TRUE.
                  IRNO=5
                ELSEIF(CNAMPDS(IFLD).EQ.CNSTL2) THEN
!     interpolated(from input resolution) surface temp.lev2
                  IGRIBCD = NGRBSTL2
                  LLMS=.TRUE.
                  IRNO=7
                ELSEIF(CNAMPDS(IFLD).EQ.CNSTL3) THEN
!     interpolated(from input resolution) surface temp.lev3
                  IGRIBCD = NGRBSTL3
                  LLMS=.TRUE.
                  IRNO=9
                ELSEIF(CNAMPDS(IFLD).EQ.CNSTL4) THEN
!     interpolated(from input resolution) surface temp.lev4
                  IGRIBCD = NGRBSTL4
                  LLMS=.TRUE.
                  IRNO=11
                ELSEIF(CNAMPDS(IFLD).EQ.CNSWL1) THEN
                  IGRIBCD = NGRBSWL1
                ELSEIF(CNAMPDS(IFLD).EQ.CNSWL2) THEN
                  IGRIBCD = NGRBSWL2
                ELSEIF(CNAMPDS(IFLD).EQ.CNSWL3) THEN
                  IGRIBCD = NGRBSWL3
                ELSEIF(CNAMPDS(IFLD).EQ.CNSWL4) THEN
                  IGRIBCD = NGRBSWL4
                ELSEIF(CNAMPDS(IFLD).EQ.CNTSN) THEN
                  IGRIBCD = NGRBTSN
                ELSEIF(CNAMPDS(IFLD).EQ.CNSKT) THEN
!     interpolated(from input resolution) skin temperature
                  IGRIBCD = NGRBSKT
                  LLMS=.TRUE.
                  IRNO=13
                ELSEIF(CNAMPDS(IFLD).EQ.CNASQ) THEN
                  IGRIBCD = NGRBASQ
                  LLMS=.TRUE.
                  IRNO=15
                ELSEIF(CNAMPDS(IFLD).EQ.CNSRC) THEN
                  IGRIBCD = NGRBSRC
!     fields that are not interpolated ( just copied from climates )
                ELSEIF(CNAMPDS(IFLD).EQ.CNSR) THEN
                  IGRIBCD = NGRBSR
                ELSEIF(CNAMPDS(IFLD).EQ.CNAL) THEN
                  IGRIBCD = NGRBAL
                ELSEIF(CNAMPDS(IFLD).EQ.CNVEG) THEN
                  IGRIBCD = NGRBVEG         
                ELSEIF(CNAMPDS(IFLD).EQ.CNISOR) THEN
                  IGRIBCD = NGRBISOR
                ELSEIF(CNAMPDS(IFLD).EQ.CNSD) THEN
                  IGRIBCD = NGRBSDOR 
                ELSEIF(CNAMPDS(IFLD).EQ.CNANOR) THEN
                  IGRIBCD = NGRBANOR 
                ELSEIF(CNAMPDS(IFLD).EQ.CNSLOR) THEN
                  IGRIBCD = NGRBSLOR
                ELSEIF(CNAMPDS(IFLD).EQ.CNLSRH) THEN
                  IGRIBCD = NGRBLSRH        
                ELSE
                  WRITE(NULOUT,*) 'GRIBCODE NOT FOUND, IFLD= ',IFLD
                ENDIF

!     TO AVOID DRIFTING OROGRAPHY THE OROGRAPHY IN OUTPUT RESOL.
!     WRITTEN HERE IS NOT USED, READING EXTERNAL SPOROG INSTEAD

                CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &           MSEC4,ZREAL(IP,IFIELM),ILENG(JD),IGRIG,ILENG(JD),
     &           IWORD(1),'C',IERR)
                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
                WRITE(NULOUT,'(A,I3)') 'GRIBCODE WRITTEN ',IGRIBCD
                IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.
     &           LFPSPEC.AND.LLMS) THEN
                  CALL WRITMS(IUNITGG,IWORD(1),1,IRNO,0,0,IERR)
                  CALL WRITMS(IUNITGG,IGRIG,IWORD(1),IRNO+1,0,0,IERR)
                ELSE
                  CALL PBWRITE(IULFP3,IGRIG,IWORD(1)*NINTLEN,IERR)
                ENDIF
                IF (IERR.LT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR WRITMS/PBWRITE',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
              ELSEIF (LLCFU) THEN
!     CNAMCDS(IFLD)
                IF (CNAMCDS(IFLD).EQ.CNCSSH) THEN 
                  IGRIBCD = NGRBSSHF
                ELSEIF(CNAMCDS(IFLD).EQ.CNCSLH) THEN
                  IGRIBCD = NGRBSLHF
                ELSE
                  WRITE(NULOUT,*) 'GRIBCODE NOT FOUND, IFLD= ',IFLD
                ENDIF
                CALL MODMSEC(IGRIBCD,0,'GG','SFC',ZFPDAT)
!     CALL GRSDBG(1)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &           MSEC4,ZREAL(IP,IFIELM),ILENG(JD),IGRIG,ILENG(JD),
     &           IWORD(1),'C',IERR)
                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
                WRITE(NULOUT,'(A,I3)') 'GRIBCODE WRITTEN ',IGRIBCD
          
                CALL PBWRITE(IULFP3,IGRIG,IWORD(1)*NINTLEN,IERR)
                IF (IERR.LT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR PBWRITE',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF

              ELSEIF (LLXFU) THEN
!     CNAMXDS(IFLD)
                IF (CNAMXDS(IFLD).EQ.CNXHCC) THEN 
                  IGRIBCD = NGRBHCC 
                ELSEIF(CNAMXDS(IFLD).EQ.CNXMCC) THEN
                  IGRIBCD = NGRBMCC
                ELSEIF(CNAMXDS(IFLD).EQ.CNXLCC) THEN
                  IGRIBCD = NGRBLCC
                ELSE
                  WRITE(NULOUT,*) 'GRIBCODE NOT FOUND, IFLD= ',IFLD
                ENDIF
          
                CALL MODMSEC(IGRIBCD,ILEV,'GG','SFC',ZFPDAT)
                CALL GRIBEX(MSEC0,MSEC1,MSEC2GG,SSEC2,MSEC3,SSEC3,
     &           MSEC4,ZREAL(IP,IFIELM),ILENG(JD),IGRIG,ILENG(JD),
     &           IWORD(1),'C',IERR)

                IF (IERR.GT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR GRIBEX ',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF
                WRITE(NULOUT,'(A,I3)') 'GRIBCODE WRITTEN ',IGRIBCD
          
                CALL PBWRITE(IULFP3,IGRIG,IWORD(1)*NINTLEN,IERR)
                IF (IERR.LT.0) THEN
                  WRITE(NULOUT,'(A,I3)')
     &             ' RETURN CODE FOR PBWRITE',IERR
                  CALL ABOR1('WRHFPG')
                ENDIF

              ELSE
                WRITE(NULOUT,*) 
     &           'INTERNAL ERROR IN WRHFP-WRITE PHYSICS'
                CALL ABOR1('WRHFPG')
              ENDIF
        

            ENDDO SUBDO2_LOOP
          ENDDO PHYFLD_LOOP

        ENDIF

      ENDDO CHUNK_LOOP 


!     *       5. CLOSE OUTPUT FILES
!     ------------------

      IF ((CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'LELAM').AND.LFPSPEC) THEN
        CALL CLOSMS(IUNITGG,IERR)
        IF (IERR.LT.0) THEN
          WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR CLOSMS',IERR
          CALL ABOR1('WRHFPG')
        ENDIF
        IF( NFPDOM.EQ.1.AND.LLDYN ) THEN
          IF( .NOT.LFPART2 ) THEN
            CALL PBCLOSE(IULFP1,IERR)
            IF (IERR.LT.0) THEN
              WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR PBCLOSE',IERR
              CALL ABOR1('WRHFPG')
            ENDIF
          ENDIF
          CALL PBCLOSE(IULFP2,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULOUT,'(A,I3)')
     &       ' RETURN CODE FOR PBCLOSE',IERR
            CALL ABOR1('WRHFPG')
          ENDIF
        ENDIF
        IF( NFPDOM.EQ.1.AND.LLPHY ) THEN    
          CALL PBCLOSE(IULFP3,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULOUT,'(A,I3)')
     &       ' RETURN CODE FOR PBCLOSE',IERR
            CALL ABOR1('WRHFPG')
          ENDIF
        ENDIF 
      ELSE
        IF( NFPDOM.EQ.1 ) THEN
          IF( .NOT.LFPART2 ) THEN
            CALL PBCLOSE(IULFP1,IERR)
            IF (IERR.LT.0) THEN
              WRITE(NULOUT,'(A,I3)')
     &         ' RETURN CODE FOR PBCLOSE',IERR
              CALL ABOR1('WRHFPG')
            ENDIF 
          ENDIF
          CALL PBCLOSE(IULFP3,IERR)
          IF (IERR.LT.0) THEN
            WRITE(NULOUT,'(A,I3)')
     &       ' RETURN CODE FOR PBCLOSE',IERR
            CALL ABOR1('WRHFPG')
          ENDIF            
        ELSE  
          DO JD=1,NFPDOM
            IF (IREC(JD).GT.0) THEN
              CALL PBCLOSE(IULFP(JD),IERR)
              IF (IERR.LT.0) THEN
                WRITE(NULOUT,'(A,I3)')
     &           ' RETURN CODE FOR PBCLOSE',IERR
                CALL ABOR1('WRHFPG')
              ENDIF
            ENDIF
          ENDDO
        ENDIF     
      ENDIF

      RETURN
      END SUBROUTINE WRHFPG
