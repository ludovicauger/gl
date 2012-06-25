SUBROUTINE WRHFP(CDCONF)

!**** *WRHFP*  - WRITE OUT THE HORIZONTALLY POST-PROCESSED FIELDS TO
!                ARPEGE/ALADIN FILES

!     PURPOSE.
!     --------
!        Extract the post-processed fields, sort out the output points for
!        each domain, then write records on files.

!**   INTERFACE.
!     ----------
!       *CALL* *WRHFP(...)*

!        EXPLICIT ARGUMENTS
!        --------------------
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        --------------------
!         See modules above

!     METHOD.
!     -------
!        SEE DOCUMENTATION
!     Core data is extracted from all processors 
!              and distributed to NSTROUT processors 
!     (Core data + Extension zone) is packed by NSTROUT processors
!     (Core data + Extension zone) is written out to file by 1 processor

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-07-07

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 IDATEF(10)=time of previous event; N3DINI for tests
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      R. El Khatib : 05-02-22 Change interface to SUPPDATE
!      R. El Khatib : 05-03-03 Prints out limited with epsilon(1.)
!      R. El Khatib : 12-Jan-2009 Bugfix on top of the prints above
!      G. Kerdraon: 10-09-02 IDTIME: read date from model if L_READ_MODEL_DATE=.TRUE.
!      P. Marguinaud: 27-May-2010 One output file per NSTROUT proc (NDISTIO==1)
!      P. Marguinaud: 27-May-2010 One output file per NSTROUT proc (NDISTIO(1)==1)
!      D. Degrauwe (Feb 2012) : Boyd periodization
!      P. Marguinaud: 26-Apr-2012 Call IO server
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,N3DINI, LFPART2  
USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
USE YOMFPC   , ONLY : CFPIDEN  ,NFPDOM   ,NFPGRIB  ,&
 & NFPINCR   ,CFPDOM  ,CFPFMT  ,L_READ_MODEL_DATE , &
 & LFPBOYD
USE YOMFPD   , ONLY :  NFPLUX, &
 & LWRITECOMPACT, NFPBWX   ,NFPBWY, NFPBLX, NFPBLY,&
 & NFPBUX, NFPBUY, NFPBEX, NFPBEY
USE YOMFPG   , ONLY : LFPEZO
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMDFPB  , ONLY : NLENHFPB ,HFPBUF   ,NSTAHFPB
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMCT1   , ONLY : LRFILAF
USE YOMFPOP  , ONLY : CFPCA
USE YOMMP    , ONLY : MYPROC ,NSTROUT ,NDISTIO
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMXFU   , ONLY : NRAZTS   ,JPFUXT   ,NFRRAZ   ,N1RAZ    ,LXFU
USE MPL_MODULE, ONLY : MPL_BARRIER
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR,           &
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & NIO_SERV_HDR_IDOM_FPA, &
                         & NIO_SERV_HDR_SIZE


IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
!     CLP     : prefix of field names
!     CLSUFF  : suffix of field names
!     ILEV    : field level to be written out on file
!     INBIT   : Number of bits for coding
!     IFIELDST: total number of fields to be extracted
!     IPTR    : pointer of each subdomain in the global output array
!     IPTR0   : pointer of each subdomain in the global output array before 
!               packing
!     ISIZEG  : global size of a field for each subdomain (including Ezone)
!     ISIZPK  : overdimensionned value of ISIZEG for safety while packing
!     IREC    : number of fields to be written out on file
!     LLDYN   : .TRUE. if dynamic fields conf. ; else physical fields

!     IZVAL: number of points in the global output array to be written
!               out on file(s), overdimensionned by 2 for safety 
!               while packing. 

!     IFLDSCH: maximum number of fields in a chunk
!     ICHUNKS: number of chunks of fields
!     LLFIRST: current chunk is the first one
!     LLLAST : current chunk is the last one
!     LLOPEN : file to be opened
!     LLCLOSE: file to be close
!     LLBOGUS: "bogussing" active
!     LLCOM  : included communications in extgpf, na !
!     IBFA   : Absolute first field to be extracted
!     IEFA   : Absolute last  field to be extracted
!     INFG   : total number of fields in the current chunk
!     INFL   : local number of fields in the current chunk
!     INFD   : number of fields in the current chunk for each processor
!     IFLDOFF: fields offset after distribution among NSTROUT procs.

!     ZREAD  : extracted and sorted fields for a processor-set of fields
!     ZAVED  : mean    values per domain for a processor-set of fields
!     ZMIND  : minimum values per domain for a processor-set of fields
!     ZMAXD  : maximum values per domain for a processor-set of fields
!     CLNMAD : fields names for a processor-set of fields
!     ILOGAD : actual length of a field for a processor-set of fields
!     INOMAD : actual actual of a field name for a processor-set of fields
!     IMASKD : binary mask ; =0 to skip the field (no write out) ; else =1
!              for a processor-set of fields
!     ZREAL  : extracted and sorted fields for the local set of fields
!     ZAVEL  : mean    values per domain for the local set of fields
!     ZMINL  : minimum values per domain for the local set of fields
!     ZMAXL  : maximum values per domain for the local set of fields
!     CLNMAL : fields names for the local set of fields
!     ILOGAL : actual length of fields for the local set of fields
!     INOMAL : actual length of a field name for the local set of fields
!     IMASKL : binary mask ; =0 to skip the field (no write out) ; else =1
!              for the local set of field

!     IFILE  : kind of file to open
!     IDTIME : time indicator ;
!              1 = date of the starting file + model forecast range
!     IDATEF : date in initial file
!     CLFPFN : complete filename
!     IULFP  : logical unit number of output files
!     CLFPCA : output file framework

!     IOUTPROC: processor number writing out to files

INTEGER(KIND=JPIM) :: IPTR(NFPDOM), IPTR0(NFPDOM),IREC(NFPDOM), IPTRN(NFPDOM)
INTEGER(KIND=JPIM) :: ISIZEG(NFPDOM), ISIZPK(NFPDOM)

INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

CHARACTER (LEN=(JPOSDIR+4+JPOSLEN+5)) :: CLFPFN(NFPDOM)
CHARACTER (LEN = 16) ::  CLPRINT, CLFPCA(NFPDOM)
INTEGER(KIND=JPIM) :: IULFP(NFPDOM), IDATEF(11)

REAL(KIND=JPRB),     POINTER     :: ZREAL(:,:)
REAL(KIND=JPRB),     ALLOCATABLE ::             ZREAD(:,:), ZFRAC(:,:)
REAL(KIND=JPRB)     ,ALLOCATABLE :: ZAVEL(:,:), ZMINL(:,:), ZMAXL(:,:)
REAL(KIND=JPRB)     ,ALLOCATABLE :: ZAVED(:,:), ZMIND(:,:), ZMAXD(:,:)
REAL(KIND=JPRB)     ,ALLOCATABLE :: ZAVEN(:,:), ZMINN(:,:), ZMAXN(:,:)
REAL(KIND=JPRB)     ,ALLOCATABLE :: ZGPNORM(:,:)
INTEGER(KIND=JPIM)  ,ALLOCATABLE :: IMASKL(:,:), IMASKD(:,:), IMASKN(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: INOMAL(:,:), ILOGAL(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: INOMAD(:,:), ILOGAD(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: INOMAN(:,:), ILOGAN(:,:)
CHARACTER(LEN=16),ALLOCATABLE :: CLNMAL(:,:), CLNMAD(:,:), CLNMAN(:,:)
CHARACTER(LEN=8),ALLOCATABLE :: CLP(:)
CHARACTER(LEN=12),ALLOCATABLE :: CLSUFF(:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: ILEV(:), INBIT(:), IFLDPT(:)

INTEGER(KIND=JPIM) :: IBFA, ICHUNKS, IEFA, IFIELDST, IFLDSCH, INBARP,&
 & INFG, INFL, INIMES, IOFFL, IOUTPROC, IP, &
 & IREP, ITAG, IZVAL, JCH, JD, JFLD, &
 & JROC, IDTIME, IFILE, ILEN  
INTEGER(KIND=JPIM) :: JLAT, JLON, IND, IND1
INTEGER(KIND=JPIM) :: JLONF, JLATF

LOGICAL :: LLFIRST, LLLAST, LLOPEN, LLCLOSE, LLBOGUS, LLEXIST
LOGICAL :: LLCOSP, LLDYN, LLIMST, LLFICP, LLCOM
LOGICAL :: LLUSE_IO_SERV
TYPE(IO_SERV_HDR)  :: YLHDR
LOGICAL :: LLDUMPNORMS
LOGICAL :: LLNORM_HEADER_DONE
INTEGER(KIND=JPIM) :: IHDRS
INTEGER(KIND=JPIM) :: IPRIOS
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZCHMID(4)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "exarp.intfb.h"
#include "exbip.intfb.h"
#include "extfpf.intfb.h"
#include "extgpf.intfb.h"
#include "fpgpnorm.intfb.h"
#include "gathflnm.intfb.h"
#include "ini1wrfp.intfb.h"
#include "ini2wrfp.intfb.h"
#include "ini3wrfp.intfb.h"
#include "newfa.intfb.h"
#include "openfpfa.intfb.h"
#include "prepacka.intfb.h"
#include "sumpioh.intfb.h"
#include "suppdate.intfb.h"
#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_sumpioh.intfb.h"
#include "io_serv_handlef.intfb.h"
#include "io_serv_log.intfb.h"
#include "io_serv_hdr_init.intfb.h"

!     ------------------------------------------------------------------

!*       1. PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE
!           ---------------------------------------------------

!     Preparations for reading in and writing out :

IF (LHOOK) CALL DR_HOOK('WRHFP',0,ZHOOK_HANDLE)

IHDRS         = NIO_SERV_HDR_SIZE
LLUSE_IO_SERV = IO_SERV_C001%NPROC_IO > 0
LLDUMPNORMS   = (.NOT. LLUSE_IO_SERV) .OR. IO_SERV_C001%LDUMPNORMS

IF (LLUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 1_JPIM) 
ENDIF


LLNORM_HEADER_DONE = .FALSE.

LLBOGUS=NFPINCR /= 0.AND.NFPCT0 /= 0
LLCOSP=.FALSE.
CALL INI1WRFP(CDCONF,LLCOSP,IFIELDST,IPTR0,IREC,LLDYN,ISIZEG,ISIZPK)

! daand: probably better to put this inside ini1wrfp.
IF (LFPBOYD.AND..NOT.LFPART2) THEN
  CFPCA(1)='CADRE.BOYD.#01'
ENDIF

IZVAL=0
DO JD=1,NFPDOM
  IZVAL=IZVAL+ISIZPK(JD)
ENDDO

LLCOM=.TRUE.

!     Maximum size of fields chunks : 
IF (NFPXFLD <= 0) THEN
  IFLDSCH=IFIELDST
ELSE
  IFLDSCH=NFPXFLD
ENDIF

ICHUNKS=(IFIELDST-1)/IFLDSCH+1

IOUTPROC=1

IF ((MYPROC == IOUTPROC) .OR. (NDISTIO(1) == 1)) THEN
  INIMES = 0
  LLIMST=.TRUE.
  CALL INI3WRFP(CLFPFN,CLFPCA,IULFP,INBARP,NFPCT0)
ENDIF

IF (L_READ_MODEL_DATE) THEN
  IDTIME=0
ELSE
  IDTIME=1-N3DINI
ENDIF

IF (LXFU) THEN
  CALL SUPPDATE(IDTIME,NRAZTS,JPFUXT,NFRRAZ,N1RAZ,IDATEF)
ELSE
  CALL SUPPDATE(KDTIME=IDTIME,KDIME=1,KPPDATE=IDATEF)
ENDIF

IF (LLUSE_IO_SERV) THEN
  IO_SERV_C001%IDATEF = IDATEF
ENDIF

ALLOCATE(IFLDPT(IFIELDST))

!*       2. EXTRACT DATA, DISTRIBUTE IT TO "I/O" PROCS. THEN WRITE OUT
!           ----------------------------------------------------------

CHUNKS_LOOP : DO JCH=1,ICHUNKS
!     -----------

  LLFIRST=JCH == 1
  LLLAST=JCH == ICHUNKS
  IPTR(:)=IPTR0(:)

!      redefine variables for boyd
  !IF (LFPBOYD.AND..NOT.LFPART2) THEN
    !IPTR(1)=1
    !DO JD=2,NFPDOM
    !  IPTR(JD)=IPTR(JD-1)+ISIZEG(JD-1)
    !ENDDO
  !ENDIF


!*       2.1 SETUP DISTRIBUTION AMONG "I/O" PROCS (<=> INFL>0)

  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,IFIELDST)
  INFG=IEFA-IBFA+1

  IF (LLUSE_IO_SERV) THEN
    CALL IO_SERV_SUMPIOH(IO_SERV_C001,NPROC,NSTROUT,MYPROC,INFG,INFD,IFLDOFF,KPRIOS=IPRIOS)
  ELSE
    CALL SUMPIOH(NPROC,NSTROUT,INFG,INFD,IFLDOFF)
  ENDIF

  INFL=INFD(MYPROC)

!*       2.2 EXTRACT CORE AND POSSIBLY E-ZONE, DISTRIBUTE TO "I/O" PROCS

  IF (INFL > 0) THEN

    IF (LLUSE_IO_SERV) THEN
      CALL IO_SERV_ALLOC_BUF (IO_SERV_C001, ZREAL, IHDRS+IZVAL, INFL)
    ELSE
      ALLOCATE(ZREAL(IZVAL+IHDRS,INFL))
    ENDIF

  ENDIF

  IF    (LLDYN .AND. (CFPFMT == 'MODEL')) THEN
    DO JFLD=1,IFIELDST
      IFLDPT(JFLD)=JFLD
    ENDDO
    CALL EXTGPF(INFG,GAUXBUF,IFLDPT,IBFA,ZREAL,INFL,IZVAL,INFD,IFLDOFF,LLCOM,IHDRS)
  ELSE
    CALL EXTFPF(INFG,INFL,IFIELDST,HFPBUF,NLENHFPB,NSTAHFPB,IBFA,ZREAL,IZVAL, &
     & INFD,IFLDOFF,IHDRS)  

    IF (LFPBOYD.AND..NOT.LFPART2) THEN

      ALLOCATE(ZFRAC(IZVAL,INFL))
      ZFRAC(:,:)=0.0_JPRB

      ! remove sides zone on left/lower side
      DO JFLD=1,INFL
        DO JLON=NFPBLX,NFPBUX+NFPBWX
          JLONF=MODULO(JLON-NFPBLX+(NFPBWX-NFPBEX)/2,NFPBUX-NFPBLX+NFPBWX+1)+1
          DO JLAT=NFPBLY,NFPBUY+NFPBWY
            JLATF=MODULO(JLAT-NFPBLY+(NFPBWY-NFPBEY)/2,NFPBUY-NFPBLY+NFPBWY+1)+1
            IND1=NFPLUX*(JLAT-1)+JLON
            IND=(NFPBUX-NFPBLX+NFPBWX+1)*(JLATF-1)+JLONF
            ZFRAC(IND,JFLD)=ZREAL(IHDRS+IND1,JFLD)
          ENDDO
        ENDDO
      ENDDO

      ! put back in zreal
      IND=(NFPBUX-NFPBLX+NFPBWX+1)*(NFPBUY-NFPBLY+NFPBWY+1)
      ZREAL(IHDRS+1:IND,1:INFL)=ZFRAC(1:IND,1:INFL)

      ! clean up
      DEALLOCATE(ZFRAC)

    ELSE ! not LFPBOYD  
      IF (LFPEZO) THEN
        CALL EXBIP(IBFA,INFG,ZREAL,IZVAL,INFL,INFD,IFLDOFF,IFIELDST,IHDRS)
      ENDIF
    ENDIF
  ENDIF


!*       2.3 "I/O" PROCESSORS ARE PRECONDITIONNING DATA 


  IF (INFL > 0) THEN

!*        2.3.1 Setup parameters for packing and field name construction

    ALLOCATE(CLP(INFL))
    ALLOCATE(ILEV(INFL))
    ALLOCATE(CLSUFF(INFL))
    ALLOCATE(INBIT(INFL))
    ALLOCATE(IMASKL(INFL,NFPDOM))

    IOFFL=IBFA-1+IFLDOFF(MYPROC)
    CALL INI2WRFP(CDCONF,LLDYN,LLCOSP,INFL,NFPDOM,IOFFL,CLP,&
     & CLSUFF,ILEV,INBIT,IMASKL)  

!*        2.3.2 Read background data and combine with extracted data if 
!               bogussing

    IF (LLBOGUS) THEN
      LLOPEN=.TRUE.
      LLCLOSE=.TRUE.
      CALL EXARP(ZREAL,CLP,ILEV,CLSUFF,INFL,ISIZEG,IZVAL,LLOPEN,LLCLOSE,IHDRS)
    ENDIF

!*        2.3.3 Compute norms

    ALLOCATE(ZAVEL(INFL,NFPDOM))
    ALLOCATE(ZMINL(INFL,NFPDOM))
    ALLOCATE(ZMAXL(INFL,NFPDOM))

    ZEPS=EPSILON(1._JPRB)
    DO JD=1,NFPDOM
      CALL FPGPNORM(ZREAL(IHDRS+1:,:),INFL,IZVAL,IMASKL(1,JD),ZAVEL(1,JD),ZMINL(1,JD),&
       & ZMAXL(1,JD),IPTR(JD),ISIZEG(JD))  
      DO JFLD=1,INFL
        IF (IMASKL(JFLD,JD) == 1) THEN
          IF (ABS(ZAVEL(JFLD,JD)) < ZEPS) ZAVEL(JFLD,JD)=0._JPRB
          IF (ABS(ZMINL(JFLD,JD)) < ZEPS) ZMINL(JFLD,JD)=0._JPRB
          IF (ABS(ZMAXL(JFLD,JD)) < ZEPS) ZMAXL(JFLD,JD)=0._JPRB
        ENDIF
      ENDDO
    ENDDO

    IF (LLUSE_IO_SERV) THEN

      CALL IO_SERV_HDR_INIT (IO_SERV_C001, YLHDR)
      
      DO JFLD = 1, INFL

        YLHDR %NTYPE  = NIO_SERV_HDR_TYPE_FLD
!       YLHDR %NFLDS  = KFIELDS 
        YLHDR %NHDSZ  = IHDRS 
        YLHDR %NFLSZ  = IZVAL
        YLHDR %CPREF  = CLP (JFLD)
        YLHDR %CSUFF  = CLSUFF (JFLD)
        YLHDR %NLEVL  = ILEV (JFLD)
        YLHDR %LSPEC  = LLCOSP
        YLHDR %LGEOP  = .FALSE. 
        YLHDR %NSIZPK = IZVAL
        YLHDR %NNBPDG = INBIT (JFLD)
        YLHDR %NGRIBL = NFPGRIB
        YLHDR %IDOM   = NIO_SERV_HDR_IDOM_FPA


        YLHDR%IFPMASK = 0
        DO JD = NFPDOM, 1, -1
          YLHDR%IFPMASK = IMASKL (JFLD,JD) + YLHDR%IFPMASK * 2
        ENDDO

        ZREAL(1:IHDRS,JFLD) = TRANSFER (YLHDR, ZREAL(1:IHDRS,JFLD))

      ENDDO

      CALL IO_SERV_HANDLEF (IO_SERV_C001, ZREAL, KPRIOS=IPRIOS)
      ! do not deallocate ZREAL !! it should be deallocated by the IO server

    ELSE

!*        2.3.4 Pack data

      ALLOCATE(ILOGAL(INFL,NFPDOM))
      ALLOCATE(CLNMAL(INFL,NFPDOM))
      ALLOCATE(INOMAL(INFL,NFPDOM))

      CALL PREPACKA(NFPDOM,ZREAL,CLP,ILEV,CLSUFF,INFL,IZVAL,IMASKL,LLCOSP,&
       & NFPGRIB,INBIT,CFPCA,INOMAL,ILOGAL,CLNMAL,IPTR,ISIZEG,ISIZPK)  

    ENDIF

!*        2.3.5 Norms in a single message


    DISTIO: IF (NDISTIO(1)==1) THEN

      DUMPNORMS_DISTIO: IF ((NPROC > 1) .AND. (MYPROC /= IOUTPROC) .AND. LLDUMPNORMS) THEN

! Send norms

! A field is the triplet (ave,min,max); length = 3
! NFPDOM domains, INFL fields

        ALLOCATE(ZGPNORM(3*NFPDOM,INFL))
        ALLOCATE(ILOGAN(INFL,NFPDOM))

        DO JD = 1, NFPDOM
          IPTRN(JD) = 1 + (JD-1) * 3
          ZGPNORM(1+(JD-1)*3,1:INFL) = ZAVEL(1:INFL,JD)
          ZGPNORM(2+(JD-1)*3,1:INFL) = ZMINL(1:INFL,JD)
          ZGPNORM(3+(JD-1)*3,1:INFL) = ZMAXL(1:INFL,JD)
        ENDDO

        ILOGAN = 3
        
        ITAG=MYPROC+(JCH-1)*NPROC
        CALL GATHFLNM(0,ITAG,INFL,NFPDOM,CLNMAL,INOMAL,ZGPNORM,&
         &ILOGAN,IMASKL,3*NFPDOM,ZAVEL,ZMINL,ZMAXL,.FALSE.,IPTRN)

        DEALLOCATE(ZGPNORM)
        DEALLOCATE(ILOGAN)

      ELSEIF ((MYPROC == IOUTPROC) .AND. LLDUMPNORMS) THEN DUMPNORMS_DISTIO

! Receive norms

        DO JROC = 1, NPROC

          IF (INFD(JROC) == 0) CYCLE

          IF (NPROC > 1 .AND. JROC /= IOUTPROC) THEN

            ALLOCATE(ZAVEN(INFD(JROC),NFPDOM))
            ALLOCATE(ZMINN(INFD(JROC),NFPDOM))
            ALLOCATE(ZMAXN(INFD(JROC),NFPDOM))
            ALLOCATE(ILOGAN(INFD(JROC),NFPDOM))
            ALLOCATE(IMASKN(INFD(JROC),NFPDOM))
            ALLOCATE(CLNMAN(INFD(JROC),NFPDOM))
            ALLOCATE(INOMAN(INFD(JROC),NFPDOM))
            ALLOCATE(ZGPNORM(3*NFPDOM,INFD(JROC)))

            ITAG=JROC+(JCH-1)*NPROC

            DO JD = 1, NFPDOM
              IPTRN(JD) = 1 + (JD-1) * 3
            ENDDO

            CALL GATHFLNM(1,ITAG,INFD(JROC),NFPDOM,CLNMAN,INOMAN,&
             &ZGPNORM,ILOGAN,IMASKN,3*NFPDOM,ZAVEN,ZMINN,ZMAXN,.FALSE.,IPTRN)

            CALL PRINT_NORM_HEADER

            DO JFLD=1,INFD(JROC)
              DO JD=1,NFPDOM
                IF (IMASKN(JFLD,JD) == 1) THEN
                  CLPRINT=CLNMAN(JFLD,JD)(1:INOMAN(JFLD,JD))//' '
                  WRITE(NULOUT,FMT='(1X, A16,''/'',A7,'' : '',&
                   & 3(E21.15,1X))') CLPRINT,CFPDOM(JD),&
                   & ZGPNORM(1+(JD-1)*3,JFLD), &
                   & ZGPNORM(2+(JD-1)*3,JFLD), &
                   & ZGPNORM(3+(JD-1)*3,JFLD)
                ENDIF
              ENDDO
            ENDDO

            DEALLOCATE(ZAVEN)
            DEALLOCATE(ZMINN)
            DEALLOCATE(ZMAXN)
            DEALLOCATE(ILOGAN)
            DEALLOCATE(IMASKN)
            DEALLOCATE(CLNMAN)
            DEALLOCATE(INOMAN)
            DEALLOCATE(ZGPNORM)

          ENDIF

        ENDDO

      ENDIF DUMPNORMS_DISTIO

    ELSEIF (.NOT. LLUSE_IO_SERV) THEN DISTIO

!*        2.3.5 Send packed data, names & norms in a single message

      IF (MYPROC /= IOUTPROC) THEN

        ITAG=MYPROC+(JCH-1)*NPROC
        CALL GATHFLNM(0,ITAG,INFL,NFPDOM,CLNMAL,INOMAL,ZREAL,&
         &ILOGAL,IMASKL,IZVAL,ZAVEL,ZMINL,ZMAXL,.TRUE.,IPTR)

        DEALLOCATE(ILOGAL)
        DEALLOCATE(CLNMAL)
        DEALLOCATE(INOMAL)
        DEALLOCATE(ZAVEL)
        DEALLOCATE(ZMINL)
        DEALLOCATE(ZMAXL)

      ENDIF

    ENDIF DISTIO



!*        2.3.6 Release useless arrays
   
    DEALLOCATE(INBIT)
    DEALLOCATE(CLSUFF)
    DEALLOCATE(ILEV)
    DEALLOCATE(CLP)


  ENDIF

!*       2.4 OUTPUT PROCESSOR COLLECTS DATA AND WRITE OUT TO FILES

  OUTPROC_WRITE : IF ((.NOT. LLUSE_IO_SERV) .AND. ((MYPROC == IOUTPROC).OR.((NDISTIO(1)==1).AND.(INFL>0)))) THEN

    IF (LLBOGUS) THEN
      LLOPEN=.TRUE.
      LLCLOSE=.TRUE.
    ELSE
      LLOPEN=LLFIRST
      LLCLOSE=LLLAST
    ENDIF

!*        2.4.1 Open files if first chunk and if file is not already opened 
!               by EXARP

    IF (LLOPEN) THEN
      DO JD=1,NFPDOM
        IF (IREC(JD) > 0) THEN
          INQUIRE(FILE=CLFPFN(JD),EXIST=LLEXIST)
          IF (LLEXIST) THEN
            IFILE=0
            CALL OPENFPFA(JD,IULFP(JD),CLFPFN(JD),IFILE,IDATEF,.FALSE.,&
             & ILEN,ILEN,LLFICP)
          ELSE
            CALL NEWFA(INBARP,CLFPCA(JD),IULFP(JD),CLFPFN(JD),LLIMST,&
             & INIMES,CFPIDEN,IDATEF)  
          ENDIF
! tag output file as containing compressed data
          IF (LWRITECOMPACT) THEN
            CALL LFILEC (IREP,IULFP(JD),'CADRE-FRANKSCHMI',ZCHMID,4)
            ZCHMID(1)=-2.0_JPRB
            CALL LFIECR (IREP,IULFP(JD),'CADRE-FRANKSCHMI',ZCHMID,4)
            CALL LFILEC (IREP,IULFP(JD),'CADRE-FRANKSCHMI',ZCHMID,4)       
          ENDIF
        ENDIF
      ENDDO
    ENDIF


    IF (LLDUMPNORMS) THEN
      CALL PRINT_NORM_HEADER
    ENDIF

!*        2.4.3 Write out data and norms

    DO JROC=1,NPROC
      IF (INFD(JROC) > 0) THEN

        IF (JROC == MYPROC) THEN
!               use my own data :
          DO JFLD=1,INFL
            DO JD=1,NFPDOM
              IP=IPTR(JD)
              IF (IMASKL(JFLD,JD) == 1) THEN

                CALL FAISAN(IREP,IULFP(JD),&
                 & CLNMAL(JFLD,JD)(1:INOMAL(JFLD,JD)),&
                 & ZREAL(IP,JFLD),ILOGAL(JFLD,JD))  

                IF (LLDUMPNORMS) THEN
                  CLPRINT=CLNMAL(JFLD,JD)(1:INOMAL(JFLD,JD))//' '
                  IF (MYPROC == IOUTPROC) THEN
                    WRITE(NULOUT,FMT='(1X, A16,''/'',A7,'' : '',&
                     & 3(E21.15,1X))') CLPRINT,CFPDOM(JD),&
                     & ZAVEL(JFLD,JD),ZMINL(JFLD,JD),ZMAXL(JFLD,JD)  
                  ENDIF
                ENDIF

              ENDIF
            ENDDO
          ENDDO

          DEALLOCATE(IMASKL)
          DEALLOCATE(ZAVEL)
          DEALLOCATE(ZMINL)
          DEALLOCATE(ZMAXL)
          DEALLOCATE(CLNMAL)
          DEALLOCATE(ILOGAL)
          DEALLOCATE(INOMAL)
        ELSEIF (NDISTIO(1) == 0) THEN
!               collect data from the I/O processor :
          ALLOCATE(ZREAD(IZVAL,INFD(JROC)))
          ALLOCATE(ZAVED(INFD(JROC),NFPDOM))
          ALLOCATE(ZMIND(INFD(JROC),NFPDOM))
          ALLOCATE(ZMAXD(INFD(JROC),NFPDOM))
          ALLOCATE(ILOGAD(INFD(JROC),NFPDOM))
          ALLOCATE(IMASKD(INFD(JROC),NFPDOM))
          ALLOCATE(CLNMAD(INFD(JROC),NFPDOM))
          ALLOCATE(INOMAD(INFD(JROC),NFPDOM))
          ITAG=JROC+(JCH-1)*NPROC

          CALL GATHFLNM(1,ITAG,INFD(JROC),NFPDOM,CLNMAD,INOMAD,&
           &ZREAD,ILOGAD,IMASKD,IZVAL,ZAVED,ZMIND,ZMAXD,.TRUE.,IPTR)

          DO JFLD=1,INFD(JROC)
            DO JD=1,NFPDOM
              IP=IPTR(JD)
              IF (IMASKD(JFLD,JD) == 1) THEN

                CALL FAISAN(IREP,IULFP(JD),&
                 & CLNMAD(JFLD,JD)(1:INOMAD(JFLD,JD)),&
                 & ZREAD(IP,JFLD),ILOGAD(JFLD,JD))  

                IF (LLDUMPNORMS) THEN
                  CLPRINT=CLNMAD(JFLD,JD)(1:INOMAD(JFLD,JD))//' '
                  WRITE(NULOUT,FMT='(1X, A16,''/'',A7,'' : '',&
                   & 3(E21.15,1X))') CLPRINT,CFPDOM(JD),&
                   & ZAVED(JFLD,JD),ZMIND(JFLD,JD),ZMAXD(JFLD,JD)  
                ENDIF

              ENDIF
            ENDDO
          ENDDO
          DEALLOCATE(ZREAD)
          DEALLOCATE(ZAVED)
          DEALLOCATE(ZMIND)
          DEALLOCATE(ZMAXD)
          DEALLOCATE(CLNMAD)
          DEALLOCATE(ILOGAD)
          DEALLOCATE(IMASKD)
          DEALLOCATE(INOMAD)

        ELSEIF (NDISTIO(1) == 1) THEN


        ENDIF

      ENDIF
    ENDDO

!*        2.4.4 Close files if last chunk and if file is not already closed
!               by EXARP

    IF (LLCLOSE) THEN
      DO JD=1,NFPDOM
        IF (IREC(JD) > 0) THEN
          IF (LRFILAF) THEN
            CALL LFILAF(IREP,IULFP(JD),.FALSE.)
          ENDIF
          CALL LFIMST(IREP,IULFP(JD),.FALSE.)
          CALL FAIRME(IREP,IULFP(JD),'KEEP')
        ENDIF
      ENDDO
    ENDIF

  ENDIF OUTPROC_WRITE

!*       2.5 RELEASE ARRAYS BEFORE NEXT CHUNK

  IF (INFL > 0) THEN
    IF (.NOT. LLUSE_IO_SERV) THEN
      DEALLOCATE(ZREAL)
    ENDIF
  ENDIF

!*       2.6 SYNCHRONIZATION IN BOGUSSING

  IF (NPROC > 1) THEN
    CALL MPL_BARRIER(CDSTRING='WRHFP:')
  ENDIF

ENDDO CHUNKS_LOOP
! ---------------

DEALLOCATE(IFLDPT)

IF (LLUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 2_JPIM)
ENDIF


IF (LHOOK) CALL DR_HOOK('WRHFP',1,ZHOOK_HANDLE)

CONTAINS


SUBROUTINE PRINT_NORM_HEADER

REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('WRHFP:PRINT_NORM_HEADER',0,ZHOOK_HANDLE)

IF ((.NOT.LLNORM_HEADER_DONE).AND.(MYPROC == IOUTPROC)) THEN
!   Print title the first time : 
  WRITE(NULOUT,FMT='(''FULL-POS GPNORMS'')')
  WRITE(NULOUT,FMT='(29X,3(6X,A7,9X))')'AVERAGE','MINIMUM','MAXIMUM'
  LLNORM_HEADER_DONE = .TRUE.
ENDIF

IF (LHOOK) CALL DR_HOOK ('WRHFP:PRINT_NORM_HEADER',1,ZHOOK_HANDLE)

END SUBROUTINE PRINT_NORM_HEADER

END SUBROUTINE WRHFP
