SUBROUTINE WRHFP (CDCONF, LDOPEN, LDCLOSE)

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
!        LDOPEN : .TRUE. if file is not already opened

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
!      P. Marguinaud: 06-Jun-2012 Set date in FA units used for compression
!      P. Marguinaud: 11-Sep-2012 Refactor using IOFLDDESC_MOD, WRGP2FAFP
!      R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      P. Marguinaud: 08-Feb-2013 Add LDCLOSE argument
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : N3DINI
USE PARFPOS  , ONLY : JPOSLEN, JPOSDIR
USE YOMGEM   , ONLY : YRGEM
USE YOMFPC   , ONLY : NFPDOM, CFPFMT, L_READ_MODEL_DATE, NFPGRIB
USE YOMFPG   , ONLY : NFPRGPL
USE YOMCT1   , ONLY : LRFILAF
USE YOMMP0   , ONLY : MYPROC ,NSTROUT ,NDISTIO, NPROC
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMDFPB  , ONLY : HFPBUF
USE YOMXFU   , ONLY : NRAZTS   ,JPFUXT   ,NFRRAZ   ,N1RAZ    ,LXFU
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE YOMTAG, ONLY : MTAG_MFIO_WRHFP

USE EXTFPSELECT_MOD, ONLY : EXTFPSELECT
USE YOMIO_SERV_HDR,      ONLY : NIO_SERV_HDR_IDOM_FPA
USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_MAP_PLAN
USE MPL_MODULE, ONLY : MPL_BARRIER

IMPLICIT NONE

CHARACTER (LEN=1), INTENT(IN) :: CDCONF 
LOGICAL, INTENT(IN), OPTIONAL :: LDOPEN
LOGICAL, INTENT(IN), OPTIONAL :: LDCLOSE

#include "ini1wrfp.intfb.h"
#include "ini2wrfp.intfb.h"
#include "ini3wrfp.intfb.h"
#include "openfpfa.intfb.h"
#include "sumpioh.intfb.h"
#include "suppdate.intfb.h"
#include "io_serv_log.intfb.h"
#include "wrgp2fafp.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"

!     IPTR    : pointer of each subdomain in the global output array
!     ISIZEG  : global size of a field for each subdomain (including Ezone)
!     ISIZPK  : overdimensionned value of ISIZEG for safety while packing
!     IREC    : number of fields to be written out on file
!     LLDYN   : .TRUE. if dynamic fields conf. ; else physical fields

!     INFG   : total number of fields

!     IMASK  : binary mask ; =0 to skip the field (no write out) ; else =1
!              for the local set of field

!     IDTIME : time indicator ;
!              1 = date of the starting file + model forecast range
!     IDATEF : date in initial file
!     CLFPFN : complete filename
!     IULFP  : logical unit number of output files
!     CLFPCA : output file framework

INTEGER(KIND=JPIM) :: IPTR(NFPDOM), IREC(NFPDOM)
INTEGER(KIND=JPIM) :: ISIZEG(NFPDOM), ISIZPK(NFPDOM)

CHARACTER (LEN=(JPOSDIR+4+JPOSLEN+5)) :: CLFPFN(NFPDOM)
CHARACTER (LEN = 16) ::  CLFPCA(NFPDOM)
INTEGER(KIND=JPIM) :: IULFP(NFPDOM), IDATEF(11)

INTEGER(KIND=JPIM),  ALLOCATABLE :: IMASK(:,:)
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
TYPE (IO_SERV_MAP_PLAN)          :: YLIOSMPP

INTEGER(KIND=JPIM) :: INBARP, INFG, IREP, JDOM, IDTIME, IZVAL, JFLDG
INTEGER(KIND=JPIM) :: INPC   ! Number of fields per chunk
INTEGER(KIND=JPIM) :: JFLDG1, JFLDG2
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:)

LOGICAL            :: LLISWRPROC
LOGICAL            :: LLDYN
LOGICAL            :: LLUSE_IOSERV
LOGICAL            :: LLISIO
LOGICAL            :: LLOPEN    ! Open files
LOGICAL            :: LLCLOSE   ! Close files
LOGICAL            :: LLOPENED

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('WRHFP',0,ZHOOK_HANDLE)

LLOPEN = .TRUE.
IF (PRESENT (LDOPEN)) LLOPEN = LDOPEN

LLCLOSE = LLOPEN
IF (PRESENT (LDCLOSE)) LLCLOSE = LDCLOSE

LLUSE_IOSERV = IO_SERV_C001%NPROC_IO > 0

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 1_JPIM) 
ENDIF

CALL INI1WRFP(CDCONF, .FALSE., INFG, IPTR, IREC, LLDYN, ISIZEG, ISIZPK)

! Setup parameters for packing and field name construction

ALLOCATE (YLFLDSC (INFG), IMASK (INFG,NFPDOM))

CALL INI2WRFP (CDCONF, LLDYN, .FALSE., INFG, NFPDOM, 0_JPIM, YLFLDSC%CPREF, &
             & YLFLDSC%CSUFF, YLFLDSC%ILEVG, YLFLDSC%IBPDG, IMASK)  

YLFLDSC%LSPEC=.FALSE.

IZVAL=0
DO JDOM = 1, NFPDOM
  IZVAL = IZVAL + MAX (ISIZPK(JDOM),ISIZEG(JDOM)) 
ENDDO

YLFLDSC%NFLSZ  = IZVAL
YLFLDSC%NSIZPK = IZVAL
YLFLDSC%NGRIBL = NFPGRIB

! Fullpos mask

YLFLDSC%IFPMASK = 0
DO JFLDG = 1, INFG
  DO JDOM = NFPDOM, 1, -1
    YLFLDSC (JFLDG)%IFPMASK = IBSET (YLFLDSC (JFLDG)%IFPMASK, JDOM-1)
  ENDDO
ENDDO

CALL INI3WRFP(CLFPFN,CLFPCA,IULFP,INBARP,NFPCT0,LDOPEN=LLOPEN)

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

IF (LLUSE_IOSERV) THEN
  IO_SERV_C001%IDATEF = IDATEF
ENDIF


IF (IO_SERV_C001%LUSE_MAP) THEN

  YLFLDSC%NFLSZ  = SUM (ISIZEG) ! No extra size for packing

  CALL IO_SERV_MAP_SEND_PART1 (IO_SERV_C001, YLFLDSC, MTAG_MFIO_WRHFP + ICHAR (CDCONF), &
                             & YLIOSMPP, KDOM_TYPE=NIO_SERV_HDR_IDOM_FPA)
  CALL EXTFPSELECT (YLIOSMPP%YLBUFD, HFPBUF)
  CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)

ELSE

  ! Maximum size of fields chunks 
  IF (NFPXFLD <= 0) THEN
    INPC = INFG
  ELSE
    INPC = NFPXFLD
  ENDIF

  LLOPENED = .FALSE.

  DO JFLDG = 1, INFG, INPC

    JFLDG1 = JFLDG
    JFLDG2 = MIN (JFLDG+INPC-1, INFG)

    CALL SUMPIOH (NPROC, NSTROUT, JFLDG2-JFLDG1+1, LDISIO=LLISIO, KMYPROC=MYPROC)
    
    LLISWRPROC = ((NDISTIO (1) == 1) .AND. LLISIO) .OR. &
               & ((NDISTIO (1) /= 2) .AND. (MYPROC == 1)) 
    LLISWRPROC = LLISWRPROC .AND. (.NOT. LLUSE_IOSERV)
    
    ! Open files 
    
    IF (LLISWRPROC .AND. LLOPEN) THEN
    
      DO JDOM = 1, NFPDOM
    
        IF (IREC(JDOM) == 0) CYCLE

        INQUIRE (IULFP(JDOM), OPENED=LLOPENED)

        IF (LLOPENED) CYCLE  
    
        CALL OPENFPFA (JDOM, IULFP(JDOM), CLFPFN(JDOM), KFILE=0_JPIM, &
                     & KDATE=IDATEF, CDFPCACREATE=CLFPCA(JDOM))
    
      ENDDO

    ENDIF
    
    IF (LLDYN .AND. (CFPFMT == 'MODEL')) THEN
      ALLOCATE (ZGPBUFL (NGPTOT, JFLDG2-JFLDG1+1))
    ELSE
      ALLOCATE (ZGPBUFL (NFPRGPL, JFLDG2-JFLDG1+1))
    ENDIF
    
    CALL EXTFPSELECT (ZGPBUFL, HFPBUF, KFLDGOFF=JFLDG1-1)
    
    CALL WRGP2FAFP (ZGPBUFL, YLFLDSC (JFLDG1:JFLDG2), IDATEF, KUNITS=IULFP, KSIZPKS=ISIZPK, &
                  & KSIZEGS=ISIZEG, KPTR=IPTR, KMASK=IMASK (JFLDG1:JFLDG2,:), KTAG=MTAG_MFIO_WRHFP)
    
    DEALLOCATE (ZGPBUFL)
    
    
    IF (((JFLDG+INPC) < INFG) .AND. (NPROC > 1)) &
      & CALL MPL_BARRIER (CDSTRING='WRHFP:')

  
  ENDDO

  ! Close files
  
  IF (LLCLOSE) THEN
  
    DO JDOM = 1, NFPDOM
    
      INQUIRE (IULFP(JDOM), OPENED=LLOPENED)
      IF (.NOT. LLOPENED) CYCLE  

      IF (LRFILAF) &
     &CALL LFILAF (IREP, IULFP(JDOM), .FALSE.)
      CALL LFIMST (IREP, IULFP(JDOM), .FALSE.)
      CALL FAIRME (IREP, IULFP(JDOM), 'KEEP')
    
    ENDDO
    
  ENDIF

ENDIF

DEALLOCATE (YLFLDSC, IMASK)

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 2_JPIM)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRHFP',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE WRHFP
