SUBROUTINE WRHFP(YDFPGEO,KFPDOM,YDFPOPH,YDVAB,YDFPUSERGEO,KNFG,LDYN,CDCONF,CDFPFN,YDFACTX,KFPCHKDAT,LDPADDING)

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
!        KFPDOM : number of subdomains
!        CDCONF : configuration of work
!        LDPADDING : padding domains wider than the model one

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

USE YOMVERT  , ONLY : TVAB

USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPGEO, ONLY : TFPGEO
USE YOMMP0   , ONLY : NPROC
USE YOMFPIOS , ONLY : NFPXFLD
USE TYPE_FAOPH, ONLY : TFAOPH
USE YOMDFPB  , ONLY : HFPBUF
USE YOMIO_SERV, ONLY : IO_SERV_C001
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE YOMTAG, ONLY : MTAG_MFIO_WRHFP

USE EXTFPSELECT_MOD, ONLY : EXTFPSELECT
USE YOMIO_SERV_HDR,      ONLY : NIO_SERV_HDR_IDOM_FPA
USE YOMIO_SERV_MAP_PLAN, ONLY : IO_SERV_SEND_PLAN
USE MPL_MODULE, ONLY : MPL_BARRIER
USE FACTX_MOD, ONLY : FACTX
USE FA_MOD, ONLY : JD_TST


IMPLICIT NONE

TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO
INTEGER(KIND=JPIM), INTENT(IN)    :: KFPDOM
TYPE (TFAOPH)     , INTENT(IN)    :: YDFPOPH(KFPDOM)
TYPE(TVAB)        , INTENT(IN)    :: YDVAB
TYPE (TFPUSERGEO),  INTENT(IN)    :: YDFPUSERGEO(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN)    :: KNFG
LOGICAL           , INTENT(IN)    :: LDYN
CHARACTER (LEN=1)  ,INTENT (IN)    :: CDCONF 
CHARACTER (LEN=*), INTENT (IN)    :: CDFPFN(KFPDOM)
TYPE (FACTX),      INTENT (INOUT) :: YDFACTX(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN)    :: KFPCHKDAT
LOGICAL,            INTENT(IN)    :: LDPADDING

#include "ini2wrfp.intfb.h"
#include "io_serv_log.intfb.h"
#include "wrgp2fafp.intfb.h"
#include "io_serv_map_send_part1.intfb.h"
#include "io_serv_map_send_part2.intfb.h"

!     LDYN   : .TRUE. if dynamic fields conf. ; else physical fields

!     KNFG   : total number of fields

!     IMASK  : binary mask ; =0 to skip the field (no write out) ; else =1
!              for the local set of field

!     IDTIME : time indicator ;
!              1 = date of the starting file + model forecast range

INTEGER(KIND=JPIM) :: IMASK(KNFG,KFPDOM)
TYPE (IOFLDDESC)   :: YLFLDSC (KNFG)

TYPE (IO_SERV_SEND_PLAN)         :: YLIOSMPP

INTEGER(KIND=JPIM) :: JDOM, IZVAL, JFLDG
INTEGER(KIND=JPIM) :: INPC   ! Number of fields per chunk
INTEGER(KIND=JPIM) :: JFLDG1, JFLDG2
REAL(KIND=JPRB) :: ZTSTEP
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:)

LOGICAL            :: LLUSE_IOSERV

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! PREPARE FOR EXTRACTING DATA AND WRITING OUT TO FILE

IF (LHOOK) CALL DR_HOOK('WRHFP',0,ZHOOK_HANDLE)
ASSOCIATE(NFPRGPL=>YDFPGEO%NFPRGPL, NFPRGPG=>YDFPGEO%NFPRGPG,  &
 & NGPSIZPK=>YDFPOPH%NGPSIZPK,NVGRIB=>YDFPOPH%NVGRIB,NFPSIZEG=>YDFPUSERGEO%NFPSIZEG)

LLUSE_IOSERV = IO_SERV_C001%LIO_SERV_WR

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 1_JPIM) 
ENDIF

! Setup parameters for packing and field name construction

CALL INI2WRFP (CDCONF, LDPADDING, LDYN, .FALSE., KNFG, KFPDOM, NVGRIB, 0_JPIM, YLFLDSC, IMASK)

YLFLDSC%LSPEC=.FALSE.

IZVAL=0
DO JDOM = 1, KFPDOM
  IZVAL = IZVAL + MAX (NGPSIZPK(JDOM),NFPSIZEG(JDOM)) 
ENDDO

YLFLDSC%NFLSZ  = IZVAL
YLFLDSC%NSIZPK = IZVAL

! Fullpos mask

YLFLDSC%IFPMASK = 0
DO JFLDG = 1, KNFG
  DO JDOM = KFPDOM, 1, -1
    IF (IMASK (JFLDG, JDOM) /= 0) THEN
      YLFLDSC (JFLDG)%IFPMASK = IBSET (YLFLDSC (JFLDG)%IFPMASK, JDOM-1)
    ENDIF
  ENDDO
ENDDO


IF (LLUSE_IOSERV) THEN

  YLFLDSC%NFLSZ  = SUM (NFPSIZEG) ! No extra size for packing

  IO_SERV_C001%IDATEF = YDFACTX (1)%IDATEF
  ZTSTEP=REAL(IO_SERV_C001%IDATEF(JD_TST),KIND=JPRB)
  CALL IO_SERV_MAP_SEND_PART1(IO_SERV_C001, NFPRGPL, NFPRGPG, YLFLDSC, MTAG_MFIO_WRHFP+ICHAR(CDCONF), YLIOSMPP, & 
   & KDOM_TYPE=NIO_SERV_HDR_IDOM_FPA,PIOPROC1=IO_SERV_C001%PIOPROC1_FLP,PIOPROC2=IO_SERV_C001%PIOPROC2_FLP,PTSTEP=ZTSTEP)
  CALL EXTFPSELECT (YDFPGEO,LDPADDING,YLIOSMPP%YLBUFD, HFPBUF)
  CALL IO_SERV_MAP_SEND_PART2 (IO_SERV_C001, YLIOSMPP)

ELSE

  ! Maximum size of fields chunks 
  IF (NFPXFLD <= 0) THEN
    INPC = KNFG
  ELSE
    INPC = NFPXFLD
  ENDIF

  CALL MPL_BARRIER (CDSTRING='WRHFP:')

  DO JFLDG = 1, KNFG, INPC

    JFLDG1 = JFLDG
    JFLDG2 = MIN (JFLDG+INPC-1, KNFG)

    IF (.NOT.ALLOCATED(ZGPBUFL)) THEN
      ALLOCATE (ZGPBUFL (NFPRGPL, JFLDG2-JFLDG1+1))
    ELSEIF( ALLOCATED(ZGPBUFL) .AND. (JFLDG2-JFLDG1+1) /= SIZE(ZGPBUFL,DIM=2)) THEN
      DEALLOCATE(ZGPBUFL)
      ALLOCATE (ZGPBUFL (NFPRGPL, JFLDG2-JFLDG1+1))
    ENDIF
    
    CALL EXTFPSELECT (YDFPGEO,LDPADDING, ZGPBUFL, HFPBUF, KFLDGOFF=JFLDG1-1)

    CALL WRGP2FAFP (YDFPGEO,KFPDOM, YDFPOPH, YDVAB, YDFPUSERGEO, ZGPBUFL, YLFLDSC (JFLDG1:JFLDG2), &
     & YDFACTXS=YDFACTX, KSIZEGS=NFPSIZEG,KMASK=IMASK (JFLDG1:JFLDG2,:), KTAG=MTAG_MFIO_WRHFP, &
     & LDNORM=LLUSE_IOSERV, CDFPFN=CDFPFN, KFPCHKDAT=KFPCHKDAT)
    
    IF (((JFLDG+INPC) < KNFG) .AND. (NPROC > 1)) CALL MPL_BARRIER (CDSTRING='WRHFP:')

  
  ENDDO
  DEALLOCATE (ZGPBUFL)

ENDIF

IF (LLUSE_IOSERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrhfp', 2_JPIM)
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRHFP',1,ZHOOK_HANDLE)

END SUBROUTINE WRHFP
