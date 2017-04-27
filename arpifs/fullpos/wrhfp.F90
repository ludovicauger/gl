SUBROUTINE WRHFP(YDGEOMETRY,YDXFU,YDRIP,YDFPUSERGEO,CDCONF,CDFPFN,KDATEF,YDFACTX)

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
!        KDATEF : date of output file 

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
!      R. El Khatib 10-Jul-2013 case N3DINI > 1
!      P. Marguinaud: 10-Oct-2013 Use FACTX
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 20-Nov-2015 move out computation of norms unless use of IO-server
!      R. El Khatib 10-Dec-2015 KDATEF, CDFPFN
!      R. El Khatib 12-Aug-2016 cleaning
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMXFU        , ONLY : TXFU
USE YOMRIP        , ONLY : TRIP
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPDOM
USE YOMFPG   , ONLY : NFPRGPL
USE YOMMP0   , ONLY : NPROC
USE YOMFPIOS , ONLY : NFPXFLD
USE YOMDFPB  , ONLY : HFPBUF
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE YOMTAG, ONLY : MTAG_MFIO_WRHFP

USE EXTFPSELECT_MOD, ONLY : EXTFPSELECT
USE YOMIO_SERV_HDR,      ONLY : NIO_SERV_HDR_IDOM_FPA
USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_SEND_PLAN
USE MPL_MODULE, ONLY : MPL_BARRIER

USE FACTX_MOD, ONLY : FACTX, NEWFACTX, FREEFACTX
USE MFIOOPTS_MOD, ONLY : MFIOOPTS, MFIOOPTS_GETOPTS


IMPLICIT NONE

TYPE(GEOMETRY)     ,INTENT (IN)    :: YDGEOMETRY
TYPE(TXFU)         ,INTENT (INOUT) :: YDXFU
TYPE(TRIP)         ,INTENT (INOUT) :: YDRIP
TYPE (TFPUSERGEO)  ,INTENT (IN)    :: YDFPUSERGEO(:)
CHARACTER (LEN=1)  ,INTENT (IN)    :: CDCONF 
CHARACTER (LEN=*)  ,INTENT (IN)    :: CDFPFN(:)
INTEGER(KIND=JPIM) ,INTENT(IN)     :: KDATEF(:)
TYPE (FACTX), OPTIONAL, TARGET, INTENT (INOUT) :: YDFACTX (:)
#include "ini1wrfp.intfb.h"
#include "ini2wrfp.intfb.h"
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

INTEGER(KIND=JPIM) :: IPTR(NFPDOM), IREC(NFPDOM)
INTEGER(KIND=JPIM) :: ISIZEG(NFPDOM), ISIZPK(NFPDOM)

INTEGER(KIND=JPIM) :: IDATEF(22)

INTEGER(KIND=JPIM),  ALLOCATABLE :: IMASK(:,:)
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
TYPE (IO_SERV_SEND_PLAN)         :: YLIOSMPP

INTEGER(KIND=JPIM) :: INFG, JDOM, IZVAL, JFLDG
INTEGER(KIND=JPIM) :: INPC   ! Number of fields per chunk
INTEGER(KIND=JPIM) :: JFLDG1, JFLDG2
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:)
TYPE (FACTX), POINTER  :: YLFACTX (:)
TYPE (MFIOOPTS)        :: YLIOOPTS

LOGICAL            :: LLDYN
LOGICAL            :: LLUSE_IOSERV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE

IF (LHOOK) CALL DR_HOOK('WRHFP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)
IF (PRESENT (YDFACTX)) THEN
  YLFACTX => YDFACTX
ELSE
  ALLOCATE (YLFACTX (NFPDOM))
  CALL MFIOOPTS_GETOPTS (YLIOOPTS, IO_SERV_C001)
  DO JDOM = 1, NFPDOM
    CALL NEWFACTX(YDXFU,YDRIP,YLFACTX(JDOM),YLIOOPTS,KDATEF=KDATEF,KDOM=JDOM)
  ENDDO
ENDIF

LLUSE_IOSERV = IO_SERV_C001%LIO_SERV_WR

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 1_JPIM) 
ENDIF

CALL INI1WRFP(CDCONF, .FALSE., INFG, IPTR, IREC, LLDYN, ISIZEG, ISIZPK)

! Setup parameters for packing and field name construction

ALLOCATE (YLFLDSC (INFG), IMASK (INFG,NFPDOM))

CALL INI2WRFP (CDCONF, LLDYN, .FALSE., INFG, NFPDOM, 0_JPIM, YLFLDSC, IMASK)

YLFLDSC%LSPEC=.FALSE.

IZVAL=0
DO JDOM = 1, NFPDOM
  IZVAL = IZVAL + MAX (ISIZPK(JDOM),ISIZEG(JDOM)) 
ENDDO

YLFLDSC%NFLSZ  = IZVAL
YLFLDSC%NSIZPK = IZVAL

! Fullpos mask

YLFLDSC%IFPMASK = 0
DO JFLDG = 1, INFG
  DO JDOM = NFPDOM, 1, -1
    IF (IMASK (JFLDG, JDOM) /= 0) THEN
      YLFLDSC (JFLDG)%IFPMASK = IBSET (YLFLDSC (JFLDG)%IFPMASK, JDOM-1)
    ENDIF
  ENDDO
ENDDO

IDATEF = YLFACTX (1)%IDATEF

IF (LLUSE_IOSERV) THEN
  IO_SERV_C001%IDATEF = IDATEF
ENDIF


IF (LLUSE_IOSERV) THEN

  YLFLDSC%NFLSZ  = SUM (ISIZEG) ! No extra size for packing

  CALL IO_SERV_MAP_SEND_PART1(IO_SERV_C001,YDGEOMETRY,YDRIP,YLFLDSC,MTAG_MFIO_WRHFP+ICHAR(CDCONF),YLIOSMPP, & 
 &                    KDOM_TYPE=NIO_SERV_HDR_IDOM_FPA,PIOPROC1=IO_SERV_C001%PIOPROC1_FLP,PIOPROC2=IO_SERV_C001%PIOPROC2_FLP)
  CALL EXTFPSELECT (YLIOSMPP%YLBUFD, HFPBUF)
  CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)

ELSE

  ! Maximum size of fields chunks 
  IF (NFPXFLD <= 0) THEN
    INPC = INFG
  ELSE
    INPC = NFPXFLD
  ENDIF

  DO JFLDG = 1, INFG, INPC

    JFLDG1 = JFLDG
    JFLDG2 = MIN (JFLDG+INPC-1, INFG)

    IF (.NOT.ALLOCATED(ZGPBUFL)) THEN
      ALLOCATE (ZGPBUFL (NFPRGPL, JFLDG2-JFLDG1+1))
    ELSEIF( ALLOCATED(ZGPBUFL) .AND. (JFLDG2-JFLDG1+1) /= SIZE(ZGPBUFL,DIM=2)) THEN
      DEALLOCATE(ZGPBUFL)
      ALLOCATE (ZGPBUFL (NFPRGPL, JFLDG2-JFLDG1+1))
    ENDIF
    
    CALL EXTFPSELECT (ZGPBUFL, HFPBUF, KFLDGOFF=JFLDG1-1)

    CALL WRGP2FAFP(YDGEOMETRY,YDXFU,YDRIP,YDFPUSERGEO,ZGPBUFL,YLFLDSC(JFLDG1:JFLDG2), &
 &                 YDFACTXS=YLFACTX,KSIZEGS=ISIZEG,KPTR=IPTR,KMASK=IMASK(JFLDG1:JFLDG2,:), & 
 &                 KTAG=MTAG_MFIO_WRHFP,LDNORM=LLUSE_IOSERV,CDFPFN=CDFPFN)
    
    IF (((JFLDG+INPC) < INFG) .AND. (NPROC > 1))&
      & CALL MPL_BARRIER (CDSTRING='WRHFP:')

  
  ENDDO
  DEALLOCATE (ZGPBUFL)

ENDIF

DEALLOCATE (YLFLDSC, IMASK)

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 2_JPIM)
ENDIF

IF (.NOT. PRESENT (YDFACTX)) THEN

  DO JDOM = 1, NFPDOM
    CALL FREEFACTX (YLFACTX (JDOM))
  ENDDO

  DEALLOCATE (YLFACTX)

ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRHFP',1,ZHOOK_HANDLE)

END SUBROUTINE WRHFP
