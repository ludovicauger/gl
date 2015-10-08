SUBROUTINE WRSFP(YDGEOMETRY,YDSURF,CDCONF)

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
!      P.Marguinaud : 28-05-10 Change SUMPIOH interface
!      R. El Khatib: 29-Feb-2012 simplified interface to norms computation
!      R. El Khatib: 20-Aug-2012 trwvtof now uses (e)gath_spec
!      P.Marguinaud: 11-Sep-2012 Cleaning + change PREPACKA interface
!      P.Marguinaud: 08-Feb-2013 Add LDCLOSE argument to WRHFP
!      P.Marguinaud: 10-Oct-2013 Use FACTX & WRGATHFLNM
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     -----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMFPC   , ONLY : NFPGRIB, NFPDOM
USE YOMFP4L  , ONLY : NDYNFPL  ,NFPSSETG
USE YOMFPSP  , ONLY : SPBFP
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMMP0   , ONLY : MYPROC   ,NSTROUT ,NPROC
USE FACTX_MOD, ONLY : FACTX, NEWFACTX, FREEFACTX
USE MFIOOPTS_MOD, ONLY : MFIOOPTS, MFIOOPTS_GETOPTS
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE IOCPTDESC_MOD, ONLY : IOCPTDESC
USE YOMTAG, ONLY : MTAG_MFIO_WRSFP

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
!     ILEV    : field level to be written out on file
!     IPTR    : pointer of each subdomain in the global overdimensionned
!               output array
!     ISIZEG  : global size of a field for each subdomain (including Ezone)
!     ISIZPK  : overdimensionned value of ISIZEG for safety while packing
!     IREC    : number of fields to be written out on file
!     LLDYN   : .TRUE. if dynamic fields conf. ; else physical fields
!     IFILE  : kind of file to open
!     IDTIME : time indicator ;
!              1 = date of the starting file + model forecast range
!     INFG   : total number of spectral fields to write out
!     INFL   : local number of spectral fields in packing distribution
!              (NSTROUT)
!     INFD   : number of spectral fields for each processor in packing
!              distribution (NSTROUT)
!     IFLDOFF: fields offset after distribution among NSTROUT procs.
!     IOPROC : processor number each field belongs
!     IFLDA  : absolute field pointer to be extracted
!     ZVALCO: field-distributed spectral array of packed data
!     ZSPECG : gathered field-distributed spectral array
!     ZAVEG  : global norms of the fields
INTEGER(KIND=JPIM) :: INFD(NPROC), IFLDOFF(NPROC)

REAL(KIND=JPRB),     ALLOCATABLE :: ZAVEG(:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZVALCO(:,:), ZSPECG(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: IMASK(:,:)
INTEGER(KIND=JPIM),  ALLOCATABLE :: IOPROC(:)

LOGICAL,            PARAMETER :: LLCOSP = .TRUE.

INTEGER(KIND=JPIM) :: IRESOL, INFG, INFL, JFLD, JROC, IDOM, IFPCT0
INTEGER(KIND=JPIM) :: JFLDG, JFLDG1, JFLDG2
INTEGER(KIND=JPIM) :: IPTR(NFPDOM), IREC(NFPDOM), ISIZEG(NFPDOM), ISIZPK(NFPDOM)

LOGICAL :: LLDYN
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
TYPE (IOCPTDESC), ALLOCATABLE :: YLCPDSC (:,:)
INTEGER(KIND=JPIM) :: IREP
INTEGER(KIND=JPIM) :: ILNOMA
CHARACTER(LEN=16)  :: CLNOMA, CLPRINT

TYPE (FACTX)       :: YLFACTX (NFPDOM)
TYPE (MFIOOPTS)    :: YLIOOPTS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "wrgathflnm.intfb.h"
#include "ini1wrfp.intfb.h"
#include "ini2wrfp.intfb.h"
#include "prepacka.intfb.h"
#include "sumpioh.intfb.h"
#include "trwvtof.intfb.h"
#include "wrhfp.intfb.h"
#include "fpspnorm.intfb.h"

!     ------------------------------------------------------------------

!*    1. PREPARATIONS
!        ------------

IF (LHOOK) CALL DR_HOOK('WRSFP',0,ZHOOK_HANDLE)

IF (NFPDOM > 1) CALL ABOR1('WRSFP : NOT READY FOR MULTI-SPECTRAL GATHERING')

CALL INI1WRFP(CDCONF,LLCOSP,INFG,IPTR,IREC,LLDYN,ISIZEG,ISIZPK)

CALL MFIOOPTS_GETOPTS (YLIOOPTS, IO_SERV_C001)

! IFPCT0 is here to say : we are in fullpos
IFPCT0=1
DO IDOM = 1, NFPDOM
  CALL NEWFACTX(YDGEOMETRY%YRDIMV,YDSURF,YLFACTX (IDOM), YLIOOPTS, KDOM=IDOM, KFPCT0=IFPCT0)
ENDDO

IF (INFG > 0) THEN

  ALLOCATE (YLFLDSC (INFG), IMASK (INFG, NFPDOM))

  CALL INI2WRFP (CDCONF, LLDYN, LLCOSP, INFG, NFPDOM, 0_JPIM, YLFLDSC%CPREF,YLFLDSC%CSUFF,&
               & YLFLDSC%ILEVG,YLFLDSC%IBPDG, IMASK)  
  YLFLDSC%LSPEC = LLCOSP
  YLFLDSC%NGRIBL = NFPGRIB

!*      2.1 SETUP CONTIGUS DISTRIBUTION AMONG "I/O" PROCS (<=> INFL>0)

  ALLOCATE (IOPROC (INFG))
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

  ALLOCATE (ZAVEG (INFG))
  IF (NFPDOM > 1) CALL ABOR1('WRSFP : NOT READY FOR MULTI-SPECTRAL NORMS')
  IRESOL = NFPRESOL(1)
  CALL FPSPNORM (KRESOL=IRESOL, PSPEC=SPBFP, KVSET=NFPSSETG, KMASTER=1_JPIM, PNORM=ZAVEG)
  WHERE (ZAVEG < EPSILON(1._JPRB)) ZAVEG = 0._JPRB

!*      2.4 TRANSPOSE THE WAVE-DISTRIBUTED SET OF FIELDS TO THE 
!           FIELD-DISTRIBUTED SET OF SPECTRA

  ALLOCATE (ZSPECG (ISIZEG(1), INFL))

  IRESOL=NFPRESOL(1)

  CALL TRWVTOF(KRESOL=IRESOL,PSPECG=ZSPECG(:,:),KFGATHG=INFG,KTO=IOPROC(:),&
     & KVSET=NFPSSETG,PSPEC=SPBFP(:,:))

  DEALLOCATE(IOPROC)

!       2.5 IO PROCESSORS PRECONDITION DATA

  ALLOCATE (ZVALCO (ISIZPK(1), INFL), YLCPDSC (INFL, NFPDOM))

!*        2.5.3 Setup parameters for packing and field name construction

  JFLDG1 = IFLDOFF(MYPROC)+1
  JFLDG2 = IFLDOFF(MYPROC)+INFL

!         2.5.4 Pack data & buid field names

  CALL PREPACKA (YLFACTX, 1, YLFLDSC (JFLDG1:JFLDG2), INFL, IMASK (JFLDG1:JFLDG2,:),&
               & YLCPDSC, IPTR, ISIZEG, PFIELD=ZSPECG, PVALCO=ZVALCO)

  CALL WRGATHFLNM(YDGEOMETRY,YDSURF,1, INFL, ISIZPK(1), INFD, IFLDOFF, ZVALCO, YLCPDSC, KPTR=IPTR,&
                 & KMASK=IMASK(JFLDG1:JFLDG2,:), YDFACTXS=YLFACTX, KTAG=MTAG_MFIO_WRSFP)


  IF (MYPROC == 1_JPIM)  THEN
!   Print title the first time : 

    WRITE (NULOUT,FMT='(''FULL-POS SPNORMS'')')

    DO JFLDG = 1, INFG
      CALL FANFAN (IREP, YLFACTX (1)%IUNITCP, YLFLDSC (JFLDG)%CPREF, YLFLDSC (JFLDG)%ILEVG,&
                 & YLFLDSC (JFLDG)%CSUFF, CLNOMA, ILNOMA)
      CLPRINT=ADJUSTL(CLNOMA(1:ILNOMA))
      WRITE (NULOUT, FMT='(1X, A16,'' : '',E21.15)') CLPRINT, ZAVEG(JFLDG)  
    ENDDO

  ENDIF

  DEALLOCATE (ZAVEG)

  DEALLOCATE (ZVALCO, YLCPDSC)


  DEALLOCATE (ZSPECG)
  DEALLOCATE (YLFLDSC, IMASK)

ENDIF

!*    3. EXTRACT AND COPY GRID POINT UNFITTED FIELDS
!        -------------------------------------------

IF (NDYNFPL > 0) THEN
  CALL WRHFP(YDGEOMETRY,YDSURF,CDCONF, YDFACTX=YLFACTX)
ENDIF

DO IDOM = 1, NFPDOM
  CALL FREEFACTX (YLFACTX (IDOM))
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRSFP',1,ZHOOK_HANDLE)

END SUBROUTINE WRSFP
