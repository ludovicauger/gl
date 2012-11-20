SUBROUTINE WRSFP(CDCONF)

!**** *WRSFP*  - WRITE OUT POST-PROCESSED DYNAMIC FIELDS TO ARPEGE/ALADIN FILE
!                AS SPECTRAL COEFFICIENTS OR GRID-POINT FIELDS FOR THOSE WHICH 
!                ARE NOT SPECTRALLY FITTED.

!     PURPOSE.
!     --------
!        To copy the vertically post-processed fields from post-processing
!        spectral arrays or unfitted upper air array to output files

!**   INTERFACE.
!     ----------
!       *CALL* *WRSFP*

!        EXPLICIT ARGUMENTS
!        ------------------
!        CDCONF : configuration of work

!        IMPLICIT ARGUMENTS
!        ------------------
!        See modules above.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 98-08-03 R. El Khatib

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 IDATEF(10)=time of previous event; N3DINI for tests
!      R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib : 04-07-22 SPREORD moved inside PREPACKA
!      R. El Khatib : 05-02-22 Change interface to SUPPDATE
!      R. El Khatib : 05-03-03 Prints out limited with epsilon(1.)
!      G. Kerdraon: 10-09-02 IDTIME: read date from model if L_READ_MODEL_DATE=.TRUE.
!    P.Marguinaud : 28-05-10 Change SUMPIOH interface
!      R. El Khatib: 29-Feb-2012 simplified interface to norms computation
!      R. El Khatib: 20-Aug-2012 trwvtof now uses (e)gath_spec
!     -----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,N3DINI
USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
USE YOMFPC   , ONLY : CFPIDEN  ,NFPGRIB, L_READ_MODEL_DATE, NFPDOM
USE YOMFP4L  , ONLY : NDYNFPL  ,NFPSSETG
USE YOMCT1   , ONLY : LRFILAF
USE YOMFPOP  , ONLY : CFPCA
USE YOMFPSP  , ONLY : SPBFP
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMMP    , ONLY : MYPROC   ,NSTROUT
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMXFU   , ONLY : NRAZTS   ,JPFUXT   ,NFRRAZ   ,N1RAZ    ,LXFU

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
!     CLP     : prefix of field names
!     CLSUFF  : suffix of field names
!     ILEV    : field level to be written out on file
!     INBIT   : Number of bits for coding
!     IPTR    : pointer of each subdomain in the global overdimensionned
!               output array
!     ISIZEG  : global size of a field for each subdomain (including Ezone)
!     ISIZPK  : overdimensionned value of ISIZEG for safety while packing
!     IREC    : number of fields to be written out on file
!     LLDYN   : .TRUE. if dynamic fields conf. ; else physical fields

!     IFILE  : kind of file to open
!     IDTIME : time indicator ;
!              1 = date of the starting file + model forecast range
!     IDATEF : date in initial file
!     CLFPFN : complete filename
!     IULFP  : logical unit number of output files

!     INFG   : total number of spectral fields to write out

!     INFL   : local number of spectral fields in packing distribution
!              (NSTROUT)
!     INFD   : number of spectral fields for each processor in packing
!              distribution (NSTROUT)
!     IFLDOFF: fields offset after distribution among NSTROUT procs.
!     IOPROC : processor number each field belongs
!     IFLDA  : absolute field pointer to be extracted

!     ZSPECFL: field-distributed spectral array of packed data
!     ZSPECG : gathered field-distributed spectral array

!     CLNMAL : local fields names 
!     ILOGAL : actual length of a field for local fields
!     INOMAL : actual length of a field name for local fields
!     IMASKL : binary mask ; always =1 here
!     ZSPECFD: reordered specteal fields for a processor-set of fields
!     CLNMAD : fields names for a processor-set of field
!     ILOGAD : actual length of fields for a processor-set of fields
!     INOMAD : actual length of a field name for a processor-set of fields
!     IMASKD : binary mask ; always =1 here

!     ZAVEG  : global norms of the fields

INTEGER(KIND=JPIM) :: IPTR(1), IREC(1), ISIZEG(1), ISIZPK(1)

CHARACTER (LEN=JPOSDIR+4+JPOSLEN+5) :: CLFPFN(1)
CHARACTER (LEN = 16) ::  CLPRINT, CLFPCA(1)
INTEGER(KIND=JPIM) :: IULFP(1), IDATEF(11)

INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

REAL(KIND=JPRB),     ALLOCATABLE :: ZSPECFL(:,:), ZSPECFD(:,:), ZSPECG(:,:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZAVEG(:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: INOMAL(:,:), ILOGAL(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: INOMAD(:,:), ILOGAD(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: IMASKL(:,:), IMASKD(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: ILEV(:), INBIT(:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: IOPROC(:)
CHARACTER(LEN=16),ALLOCATABLE :: CLNMAL(:,:), CLNMAD(:,:)
CHARACTER(LEN=8),ALLOCATABLE :: CLP(:)
CHARACTER(LEN=12),ALLOCATABLE :: CLSUFF(:)

INTEGER(KIND=JPIM) :: IRESOL, IDOM, INBARP, INFG, INFL,&
 & INIMES, IOFFL, IOUTPROC, IREP, ITAG, JFLD, &
 & JROC, IDTIME, IFILE, ILEN  

LOGICAL :: LLCOSP, LLDYN, LLIMST, LLNORM, LLEXIST, LLFICP, LLOPEN

REAL(KIND=JPRB) :: ZAVED(1,1), ZAVEL(1,1), ZMAXD(1,1), ZMAXL(1,1)
REAL(KIND=JPRB) :: ZMIND(1,1), ZMINL(1,1)
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathflnm.intfb.h"
#include "ini1wrfp.intfb.h"
#include "ini2wrfp.intfb.h"
#include "ini3wrfp.intfb.h"
#include "newfa.intfb.h"
#include "openfpfa.intfb.h"
#include "prepacka.intfb.h"
#include "sumpioh.intfb.h"
#include "suppdate.intfb.h"
#include "trwvtof.intfb.h"
#include "wrhfp.intfb.h"
#include "fpspnorm.intfb.h"

!     ------------------------------------------------------------------

!*    1. PREPARATIONS
!        ------------

IF (LHOOK) CALL DR_HOOK('WRSFP',0,ZHOOK_HANDLE)
LLCOSP=.TRUE.
CALL INI1WRFP(CDCONF,LLCOSP,INFG,IPTR,IREC,LLDYN,ISIZEG,ISIZPK)

IDOM=1
LLOPEN=.TRUE.
IOUTPROC=1

!*    2. EXTRACT AND COPY SPECTRAL FIELDS
!        --------------------------------

IF (INFG > 0) THEN

!*      2.1 SETUP CONTIGUS DISTRIBUTION AMONG "I/O" PROCS (<=> INFL>0)

  ALLOCATE(IOPROC(INFG))
  CALL SUMPIOH(KPROC=NPROC,KPRIO=NSTROUT,KFLG=INFG,KFLD=INFD,KFLDOFF=IFLDOFF)
! We can use ioproc retrived from sumpioh as long as infd(:)/ifldoff are used, assuming
! the distribution is contiguous ; therefore we have to recompute locally ioproc :
  IOPROC(:)=0
  DO JROC=1,NPROC
    IF (INFD(JROC) > 0) THEN
      IOPROC(IFLDOFF(JROC)+1:IFLDOFF(JROC)+INFD(JROC))=JROC
    ENDIF
  ENDDO
  DO JFLD=1,INFG
    IF (IOPROC(JFLD) > NPROC .OR. IOPROC(JFLD) < 1) THEN
      CALL ABOR1('WRSFP : INTERNAL ERROR ON IOPROC')
    ENDIF
  ENDDO
  INFL=INFD(MYPROC)

!*      2.3 COMPUTE SPECTRAL NORMS AND SEND TO OUTPUT PROCESSOR

  ALLOCATE(ZAVEG(INFG))
  IF (NFPDOM > 1) CALL ABOR1('WRSFP : NOT READY FOR MULTI-SPECTRAL NORMS')
  IRESOL=NFPRESOL(1)
  CALL FPSPNORM(KRESOL=IRESOL,PSPEC=SPBFP,KVSET=NFPSSETG,KMASTER=IOUTPROC,PNORM=ZAVEG)
  ZEPS=EPSILON(1._JPRB)
  DO JFLD=1,INFG
    IF (ABS(ZAVEG(JFLD)) < ZEPS) ZAVEG(JFLD)=0._JPRB
  ENDDO

!*      2.4 TRANSPOSE THE WAVE-DISTRIBUTED SET OF FIELDS TO THE 
!           FIELD-DISTRIBUTED SET OF SPECTRA

  ALLOCATE(ZSPECG(INFL,ISIZEG(1)))
  IF (NFPDOM > 1) CALL ABOR1('WRSFP : NOT READY FOR MULTI-SPECTRAL GATHERING')
  IRESOL=NFPRESOL(1)
  CALL TRWVTOF(KRESOL=IRESOL,PSPECG=ZSPECG(:,:),KFGATHG=INFG,KTO=IOPROC(:), &
     & KVSET=NFPSSETG,PSPEC=SPBFP(:,:))
  DEALLOCATE(IOPROC)
  ALLOCATE(ZSPECFL(ISIZPK(1),INFL))

!       2.5 IO PROCESSORS PRECONDITION DATA

  IF (INFL > 0) THEN

!*        2.5.3 Setup parameters for packing and field name construction

    ALLOCATE(CLP(INFL))
    ALLOCATE(ILEV(INFL))
    ALLOCATE(CLSUFF(INFL))
    ALLOCATE(INBIT(INFL))
    ALLOCATE(IMASKL(INFL,IDOM))

    IOFFL=IFLDOFF(MYPROC)
    CALL INI2WRFP(CDCONF,LLDYN,LLCOSP,INFL,IDOM,IOFFL,CLP,CLSUFF,&
     & ILEV,INBIT,IMASKL)  

!         2.5.4 Pack data & buid field names

    ALLOCATE(ILOGAL(INFL,IDOM))
    ALLOCATE(CLNMAL(INFL,1))
    ALLOCATE(INOMAL(INFL,1))

    IF (NFPDOM > 1) CALL ABOR1('WRSFP : NOT READY FOR MULTI-SPECTRAL PACKING')
    IRESOL=NFPRESOL(1)
    CALL PREPACKA(1,ZSPECFL,CLP,ILEV,CLSUFF,INFL,ISIZPK(1),IMASKL, &
     & LLCOSP,NFPGRIB,INBIT,CFPCA,INOMAL,ILOGAL,CLNMAL,IPTR,ISIZEG,ISIZPK, &
     & KRESOL=IRESOL,PSPECG=ZSPECG(:,:))

!*        2.5.5 Send packed data & names in a single message

    IF (MYPROC /= IOUTPROC) THEN
      LLNORM=.FALSE.
      ITAG=MYPROC
      CALL GATHFLNM(0,ITAG,INFL,IDOM,CLNMAL,INOMAL,ZSPECFL,&
       &ILOGAL,IMASKL,ISIZPK(1),ZAVEL,ZMINL,ZMAXL,LLNORM,IPTR)
      DEALLOCATE(IMASKL)
      DEALLOCATE(ILOGAL)
      DEALLOCATE(CLNMAL)
      DEALLOCATE(INOMAL)      
    ENDIF

!*        2.5.6 Release useless arrays

    DEALLOCATE(INBIT)
    DEALLOCATE(CLSUFF)
    DEALLOCATE(ILEV)
    DEALLOCATE(CLP)

  ENDIF

  DEALLOCATE(ZSPECG)
  IF (MYPROC /= IOUTPROC) DEALLOCATE(ZSPECFL)

!*      2.6 OUTPUT PROCESSOR COLLECTS DATA AND WRITE OUT TO FILES

  IF (MYPROC == IOUTPROC) THEN

!*        2.6.2 Open file

    INIMES = 0
    LLIMST=.TRUE.
    CALL INI3WRFP(CLFPFN,CLFPCA,IULFP,INBARP,NFPCT0)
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

    INQUIRE(FILE=CLFPFN(1),EXIST=LLEXIST)
    IF (LLEXIST) THEN
      IFILE=0
      CALL OPENFPFA(1,IULFP(1),CLFPFN(1),IFILE,IDATEF,.FALSE.,&
       & ILEN,ILEN,LLFICP)
    ELSE
      CALL NEWFA(INBARP,CLFPCA(1),IULFP(1),CLFPFN(1),LLIMST,INIMES,&
       & CFPIDEN,IDATEF)  
    ENDIF

!   Print title the first time : 
    WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')

!*        2.6.3 Write out data and norms

    DO JROC=1,NPROC
      IF (INFD(JROC) > 0) THEN

        IF (JROC == MYPROC) THEN
!               use my own data
          DO JFLD=1,INFL
            CALL FAISAN(IREP,IULFP(1),&
             & CLNMAL(JFLD,1)(1:INOMAL(JFLD,1)),ZSPECFL(1,JFLD),&
             & ILOGAL(JFLD,1))  
            CLPRINT=CLNMAL(JFLD,1)(1:INOMAL(JFLD,1))//' '
            WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')&
             & CLPRINT,ZAVEG(IFLDOFF(JROC)+JFLD)  
          ENDDO
          DEALLOCATE(ZSPECFL)
          DEALLOCATE(CLNMAL)
          DEALLOCATE(ILOGAL)
          DEALLOCATE(INOMAL)
          DEALLOCATE(IMASKL)
        ELSE
!               collect data from the other I/O processors :
          ALLOCATE(ZSPECFD(ISIZPK(1),INFD(JROC)))
          ALLOCATE(ILOGAD(INFD(JROC),IDOM))
          ALLOCATE(INOMAD(INFD(JROC),1))
          ALLOCATE(CLNMAD(INFD(JROC),1))
          ALLOCATE(IMASKD(INFD(JROC),IDOM))
          LLNORM=.FALSE.
          ITAG=JROC
          CALL GATHFLNM(1,ITAG,INFD(JROC),IDOM,CLNMAD,INOMAD,&
           &ZSPECFD,ILOGAD,IMASKD,ISIZPK(1),ZAVED,ZMIND,ZMAXD,&
           &LLNORM,IPTR)
          DO JFLD=1,INFD(JROC)
            CALL FAISAN(IREP,IULFP(1),&
             & CLNMAD(JFLD,1)(1:INOMAD(JFLD,1)),ZSPECFD(1,JFLD),&
             & ILOGAD(JFLD,1))  
            CLPRINT=CLNMAD(JFLD,1)(1:INOMAD(JFLD,1))//' '
            WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')&
             & CLPRINT,ZAVEG(IFLDOFF(JROC)+JFLD)  
          ENDDO
          DEALLOCATE(ZSPECFD)
          DEALLOCATE(CLNMAD)
          DEALLOCATE(ILOGAD)
          DEALLOCATE(INOMAD)
          DEALLOCATE(IMASKD)
        ENDIF

      ENDIF
    ENDDO

!*        2.6.4 Close file

    IF (LRFILAF) THEN
      CALL LFILAF(IREP,IULFP,.FALSE.)
    ENDIF
    CALL LFIMST(IREP,IULFP,.FALSE.)
    IF (NDYNFPL == 0) THEN
      CALL FAIRME(IREP,IULFP,'KEEP')
    ELSE
!     More gridpoint fields should be written out => the file closure will be postponed
      LLOPEN=.FALSE.
    ENDIF

  ENDIF

!*      2.7 RELEASE ARRAYS

  DEALLOCATE(ZAVEG)

ENDIF ! INFG

!*    3. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!        -------------------------------------------

IF (NDYNFPL > 0) THEN
  CALL WRHFP(CDCONF,LDOPEN=LLOPEN)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRSFP',1,ZHOOK_HANDLE)
END SUBROUTINE WRSFP
