SUBROUTINE WRSFP(CDCONF)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC    ,NPOSTS   ,NFRPOS   ,N3DINI
USE YOMDIM   , ONLY : NSPEC2G  ,NSPEC2
USE PARFPOS  , ONLY : JPOSLEN  ,JPOSDIR
USE YOMFPC   , ONLY : CFPIDEN  ,NFPGRIB  ,LFPNORM
USE YOMFP4L  , ONLY : NAUXFPL  ,NSPAFPL  ,NSPDFPL
USE YOMCT1   , ONLY : LRFILAF
USE YOMFPOP  , ONLY : CFPCA
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMMP    , ONLY : MYPROC   ,MYSETW   ,NSTROUT
USE YOMMPG   , ONLY : NPOSSP
USE YOMFPCT0 , ONLY : NFPCT0

#ifdef DOC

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-08-03 R. El Khatib
!        Modified : 99-01-06 Substantial rewrite from wrsfpsm/dm
!        Modified : 00-01-10 D.Dent : pass first dimension to FPSPNORM
!    R. El Khatib : 99-12-23 Change arg. to PREPACKA and GATHFLNM
!    R. El Khatib : 01-03-16 IDATEF(10)=time of previous event ; N3DINI for tests
!    R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!     --------------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER*1,INTENT(IN) :: CDCONF

!     ZSPAD   : Concatenation of spectral arrays to write out

!     CLP     : prefix of field names
!     CLSUFF  : suffix of field names
!     ILEV    : field level to be written out on file
!     INBIT   : Number of bits for coding
!     IFIELDST: total number of fields to be extracted
!     IPTR    : pointer of each subdomain in the global overdimensionned output array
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

!     INFG   : total number of spectral fields
!     INFL   : local number of spectral fields
!     INFD   : number of spectral fields for each processor
!     IFLDOFF: fields offset after distribution among NSTROUT procs.
!     IFLDA  : absolute field pointer to be extracted

!     ZSPECFL: field-distributed spectral array

!     ZDATAFL: field-distributed, and reordered for FA file, local spectral array
!     CLNMAL : local fields names 
!     ILOGAL : actual length of a field for local fields
!     INOMAL : actual length of a field name for local fields
!     IMASKL : binary mask ; always =1 here
!     ZDATAFD: reordered specteal fields for a processor-set of fields
!     CLNMAD : fields names for a processor-set of field
!     ILOGAD : actual length of fields for a processor-set of fields
!     INOMAD : actual length of a field name for a processor-set of fields
!     IMASKD : binary mask ; always =1 here

!     ZAVEG  : global norms of the fields

INTEGER_M :: IPTR(1), IREC(1), ISIZEG(1), ISIZPK(1)

CHARACTER*(JPOSDIR+4+JPOSLEN+5) CLFPFN(1)
CHARACTER*16 CLPRINT, CLFPCA(1)
INTEGER_M :: IULFP(1), IDATEF(11)

INTEGER_M :: INFD(NPROC), IFLDOFF(NPROC)

REAL_B,     ALLOCATABLE :: ZSPECFL(:,:), ZDATAFL(:,:), ZDATAFD(:,:)
REAL_B,     ALLOCATABLE :: ZSPAD(:,:),ZAVEG(:)
INTEGER_M,  ALLOCATABLE :: INOMAL(:), ILOGAL(:,:)
INTEGER_M,  ALLOCATABLE :: INOMAD(:), ILOGAD(:,:)
INTEGER_M,  ALLOCATABLE :: IMASKL(:,:), IMASKD(:,:)
INTEGER_M,  ALLOCATABLE :: ILEV(:), INBIT(:)
CHARACTER(LEN=16),ALLOCATABLE :: CLNMAL(:), CLNMAD(:)
CHARACTER(LEN=8),ALLOCATABLE :: CLP(:)
CHARACTER(LEN=12),ALLOCATABLE :: CLSUFF(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDOM, IFIELDST, INBARP, INFG, INFL,&
             &INIMES, IOFFL, IOUTPROC, IREP, ITAG, JFLD, &
             &JNM, JROC, IDTIME, IFILE, ILEN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCOSP, LLDYN, LLIMST, LLNORM, LLEXIST, LLFICP

!     LOCAL REAL SCALARS
REAL_B :: ZAVED, ZAVEL, ZMAXD, ZMAXL, ZMIND, ZMINL


!     ------------------------------------------------------------------

!*    1. PREPARATIONS
!        ------------

LLCOSP=.TRUE.
CALL INI1WRFP(CDCONF,LLCOSP,IFIELDST,IPTR,IREC,LLDYN,ISIZEG,ISIZPK)

IDOM=1

IOUTPROC=1

!*    2. EXTRACT AND COPY SPECTRAL FIELDS
!        --------------------------------

IF (IFIELDST > 0) THEN

!*      2.1 SETUP CONTIGUS DISTRIBUTION AMONG "I/O" PROCS (<=> INFL>0)

  INFG=IFIELDST
  CALL SUMPIOH(INFG,NPROC,NSTROUT,INFD,IFLDOFF)
  INFL=INFD(MYPROC)

!*      2.2 CONCATENATE SPECTRAL ARRAYS (FULLY DISTRIBUTED)

  ALLOCATE(ZSPAD(IFIELDST,NSPEC2))
  DO JFLD=1,NSPAFPL
    DO JNM=1,NSPEC2
      ZSPAD(JFLD,JNM)=SPAFP(JFLD,JNM)
    ENDDO
  ENDDO
  DO JFLD=1,NSPDFPL
    DO JNM=1,NSPEC2
      ZSPAD(JFLD+NSPAFPL,JNM)=SPBFP(JFLD,JNM)
    ENDDO
  ENDDO

!*      2.3 COMPUTE SPECTRAL NORMS AND SEND TO OUTPUT PROCESSOR

  IF (LFPNORM) THEN
    ALLOCATE(ZAVEG(IFIELDST))
    CALL FPSPNORM(ZSPAD,IFIELDST,IFIELDST,IOUTPROC,ZAVEG)
  ENDIF

!*      2.4 TRANSPOSE THE WAVE-DISTRIBUTED SET OF FIELDS TO THE FIELD-DISTRIBUTED SET OF SPECTRA

  ALLOCATE(ZSPECFL(NSPEC2G,INFL))
  CALL TRWVTOF(ZSPAD,INFG,ZSPECFL,INFL,INFD,IFLDOFF)
  DEALLOCATE(ZSPAD)

!       2.5 IO PROCESSORS PRECONDITION DATA

  IF (INFL > 0) THEN

!*        2.5.2 Reorder data

    ALLOCATE(ZDATAFL(ISIZPK(1),INFL))
    DO JFLD=1,INFL
      CALL SPREORD(1,ZDATAFL(1,JFLD),ZSPECFL(1,JFLD),.FALSE.)
    ENDDO

!*        2.5.3 Setup parameters for packing and field name construction

    ALLOCATE(CLP(INFL))
    ALLOCATE(ILEV(INFL))
    ALLOCATE(CLSUFF(INFL))
    ALLOCATE(INBIT(INFL))
    ALLOCATE(IMASKL(INFL,IDOM))

    IOFFL=IFLDOFF(MYPROC)
    CALL INI2WRFP(CDCONF,LLDYN,LLCOSP,INFL,IDOM,IOFFL,CLP,CLSUFF,&
     &ILEV,INBIT,IMASKL)

!         2.5.4 Pack data & buid field names

    ALLOCATE(ILOGAL(INFL,IDOM))
    ALLOCATE(CLNMAL(INFL))
    ALLOCATE(INOMAL(INFL))

    CALL PREPACKA(1,ZDATAFL,CLP,ILEV,CLSUFF,INFL,ISIZPK(1),IMASKL,LLCOSP,&
     &NFPGRIB,INBIT,CFPCA,INOMAL,ILOGAL,CLNMAL,IPTR,ISIZEG,ISIZPK)

!*        2.5.5 Send packed data & names in a single message

    IF (MYPROC /= IOUTPROC) THEN
      LLNORM=.FALSE.
      ITAG=MYPROC
      CALL GATHFLNM(0,ITAG,INFL,IDOM,CLNMAL,INOMAL,ZDATAFL,&
       &ILOGAL,IMASKL,ISIZPK,ZAVEL,ZMINL,ZMAXL,LLNORM,IPTR)
      DEALLOCATE(ZDATAFL)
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

  DEALLOCATE(ZSPECFL)


!*      2.6 OUTPUT PROCESSOR COLLECTS DATA AND WRITE OUT TO FILES

  IF (MYPROC == IOUTPROC) THEN

!*        2.6.2 Open file

    INIMES = 0
    LLIMST=.TRUE.
    CALL INI3WRFP(CLFPFN,CLFPCA,IULFP,INBARP,NFPCT0)
    IDTIME=1-N3DINI
    CALL SUPPDATE(IDTIME,NPOSTS,NFRPOS,IDATEF)

    INQUIRE(FILE=CLFPFN(1),EXIST=LLEXIST)
    IF (LLEXIST) THEN
      IFILE=0
      CALL OPENFPFA(1,IULFP(1),CLFPFN(1),IFILE,IDATEF,&
       &ILEN,ILEN,LLFICP,.FALSE.)
    ELSE
      CALL NEWFA(INBARP,CLFPCA(1),IULFP(1),CLFPFN(1),LLIMST,INIMES,&
       &CFPIDEN,IDATEF)
    ENDIF

    IF (LFPNORM) THEN
!           Print title the first time : 
      WRITE(NULOUT,FMT='(''FULL-POS SPNORMS'')')
    ENDIF

!*        2.6.3 Write out data and norms

    DO JROC=1,NPROC
      IF (INFD(JROC) > 0) THEN

        IF (JROC == MYPROC) THEN
!               use my own data
          DO JFLD=1,INFL
            CALL FAISAN(IREP,IULFP(1),&
             &CLNMAL(JFLD)(1:INOMAL(JFLD)),ZDATAFL(1,JFLD),&
             &ILOGAL(JFLD,1))
            IF (LFPNORM) THEN
              CLPRINT=CLNMAL(JFLD)(1:INOMAL(JFLD))//' '
              WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')&
               &CLPRINT,ZAVEG(IFLDOFF(JROC)+JFLD)
            ENDIF
          ENDDO
          DEALLOCATE(ZDATAFL)
          DEALLOCATE(CLNMAL)
          DEALLOCATE(ILOGAL)
          DEALLOCATE(INOMAL)
          DEALLOCATE(IMASKL)
        ELSE
!               collect data from the other I/O processors :
          ALLOCATE(ZDATAFD(ISIZPK(1),INFD(JROC)))
          ALLOCATE(ILOGAD(INFD(JROC),IDOM))
          ALLOCATE(INOMAD(INFD(JROC)))
          ALLOCATE(CLNMAD(INFD(JROC)))
          ALLOCATE(IMASKD(INFD(JROC),IDOM))
          LLNORM=.FALSE.
          ITAG=JROC
          CALL GATHFLNM(1,ITAG,INFD(JROC),IDOM,CLNMAD,INOMAD,&
           &ZDATAFD,ILOGAD,IMASKD,ISIZPK(1),ZAVED,ZMIND,ZMAXD,&
           &LLNORM,IPTR)
          DO JFLD=1,INFD(JROC)
            CALL FAISAN(IREP,IULFP(1),&
             &CLNMAD(JFLD)(1:INOMAD(JFLD)),ZDATAFD(1,JFLD),&
             &ILOGAD(JFLD,1))
            IF (LFPNORM) THEN
              CLPRINT=CLNMAD(JFLD)(1:INOMAD(JFLD))//' '
              WRITE(NULOUT,FMT='(1X, A16,'' : '',E21.15)')&
               &CLPRINT,ZAVEG(IFLDOFF(JROC)+JFLD)
            ENDIF
          ENDDO
          DEALLOCATE(ZDATAFD)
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
    CALL FAIRME(IREP,IULFP,'KEEP')

  ENDIF


!*      2.7 RELEASE ARRAYS

  IF (LFPNORM) THEN
    DEALLOCATE(ZAVEG)
  ENDIF

ENDIF ! IFIELDST


!*    3. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!        -------------------------------------------

IF (NAUXFPL > 0) THEN
  CALL WRHFP(CDCONF)
ENDIF


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRSFP
