SUBROUTINE WRGP2FA (KFIELDS, PBUF, YDFLDSC, KUNIT, KTAG)
!  ndistio     : if set to 1, then fields with be written in separate files
!                (1 file/nstrout proc).

!**** *WRGP2FA*  - Write gridpoint fields to *FA* file

!     Purpose.
!     --------
!        To write local gridpoint fields to *FA* file. The file is expected
!        to be opened and close out of this subroutine, which, in counterpart,
!        handles the communications.

!**   Interface.
!     ----------
!        *CALL* *WRGP2FA*

!        Explicit arguments :
!        --------------------

!            PBUF    : gridpoint fields
!            KFIELDS : number of gridpoint fields in array
!            KUNIT   : file logical unit number 
!            KTAG    : Tag used for gathering data on MPI #1 in random order

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           FA routines
!           Processor communication routines
!           DISGRID

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!         RYAD EL KHATIB *METEO-FRANCE*

!     Modifications.
!     --------------
!        ORIGINAL : 01-0130 from RDPXFA
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F.Bouyssel    05-11-09 Modifications for cloud fields
!        R. El Khatib 12-Mar-2010 Distribute bunches of fields
!                                 + partial merge with wrmlppa
!        O. Vignes    08-Jun-2010 Merged send/recv loops, OpenMP,
!                                 GATHERV (after S. Saarinen)
!        P. Marguinaud 18-May-2010 Write fields in separate files (NDISTIO(1)==1)
!                                  Keep norms output in a single file
!        P. Marguinaud 01-Jan-2011 IO server & misc NDISTIO settings
!        P. Marguinaud 06-Jul-2011 If PUNDEF present, replace all PUNDEF values
!                                  with field average
!        R. El Khatib 06-Apr-2012 NECSX compiler workaround (NECSX is not thread-safe, anyway)
!        P.Marguinaud 26-Apr-2012 Remove unused code
!        P.Marguinaud 11-Sep-2Â012 Refactor using IOMULTIBUF_MOD, IOFLDDESC_MOD, MFIOOPTS_MOD
!                                 WRFLDCW_MOD, WRGATHFLNM + Compress data with OpenMP
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK ,DR_HOOK

USE YOMLUN, ONLY : NULOUT
USE YOMGEM, ONLY : YRGEM
USE YOMMP0, ONLY : NPROC, MYPROC, NSTROUT , LWRGRIDALLTOALL, LWRGRIDOPENMP, L_GATHERV_WRGP
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV
USE MPL_MODULE, ONLY : LTHSAFEMPI
USE YOMIO_SERV,     ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRF,          &
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & NIO_SERV_HDR_IDOM_MDL, &
                         & NIO_SERV_HDRF_SIZE

USE IOMULTIBUF_MOD, ONLY : IOMULTIBUF,          &
                         & IOMULTIBUF_INIT_IDX, & 
                         & IOMULTIBUF_INCR_IDX

USE FPGPNORM_MOD, ONLY : FPGPNORMX

USE IOFLDDESC_MOD, ONLY : IOFLDDESC, IOCPTDESC, IOCPTDESC_GROK_SIZE

USE WRFLDCW_MOD, ONLY : WRFLDCW_START,   &
                      & WRFLDCW_FINISH

USE MFIOOPTS_MOD, ONLY : MFIOOPTS,         &
                       & MFIOOPTS_GETOPTS

USE FADUP_MOD, ONLY : FA_BY_TID
USE OML_MOD, ONLY : OML_MY_THREAD

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (IN)           :: KFIELDS
REAL (KIND=JPRB),    INTENT (IN)           :: PBUF (YRGEM%NGPTOT,KFIELDS)
TYPE (IOFLDDESC),    INTENT (IN)           :: YDFLDSC (KFIELDS) 
INTEGER (KIND=JPIM), INTENT (IN)           :: KUNIT
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KTAG

#include "wrgathflnm.intfb.h"
#include "sumpioh.intfb.h"
#include "io_serv_handlef.intfb.h"
#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_hdr1_init.intfb.h"
#include "io_serv_log.intfb.h"
#include "io_serv_sumpioh.intfb.h"
#include "wrgp2fa_compress.intfb.h"
#include "wrgp2fa_compress_mt.intfb.h"
#include "wrgp2fa_remove_undef.intfb.h"
#include "diwrgridalltoall.intfb.h"
#include "io_serv_make_chunks.intfb.h"


!     ------------------------------------------------------------------

!     INFD   : number of fields in the current chunk for each processor
!     INFL   : number of fields in the current chunk for myproc
!     IFLDOFF: fields offset after distribution among NSTROUT proc, for each processor


TYPE (IOCPTDESC), ALLOCATABLE :: YLCPDSC (:)
REAL(KIND=JPRB),  ALLOCATABLE :: ZGVALCO(:,:)
REAL(KIND=JPRB),  POINTER     :: ZGPG(:,:)

INTEGER(KIND=JPIM) :: JROC, JFLD


INTEGER(KIND=JPIM) :: INFD (NPROC), IFLDOFF (NPROC)
INTEGER(KIND=JPIM) :: INFL, IFLDG, IFLDG1, IFLDG2
INTEGER(KIND=JPIM) :: IDIMGVAL

INTEGER(KIND=JPIM) :: IPRIOS
INTEGER(KIND=JPIM) :: IHDRS
TYPE(IO_SERV_HDRF) :: YLHDR
LOGICAL            :: LLDUMPNORMS
LOGICAL            :: LLGATHERVWRGP
LOGICAL            :: LLSENDOPENMP

TYPE (MFIOOPTS) :: YLOPTS

INTEGER (KIND=JPIM), POINTER :: IPRIOCHUNKS (:), IFLDNCHUNKS (:)
TYPE (IOMULTIBUF), ALLOCATABLE :: YLPGPA (:), YLPGPH (:), YLPGPG (:)
INTEGER(KIND=JPIM)    :: ICHUNKS, IC
INTEGER(KIND=JPIM)    :: IY, JY
INTEGER(KIND=JPIM)    :: IFLD1, IFLD2
INTEGER(KIND=JPIM)    :: IHDRSPK
INTEGER(KIND=JPIM)    :: ITID

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('WRGP2FA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*          PREPARATIONS
!           ------------

CALL MFIOOPTS_GETOPTS (YLOPTS, IO_SERV_C001)

LLDUMPNORMS   = (.NOT. YLOPTS%LUSE_IO_SERV) .OR. IO_SERV_C001%LDUMPNORMS
LLSENDOPENMP  = LTHSAFEMPI .AND. LWRGRIDOPENMP
LLGATHERVWRGP = L_GATHERV_WRGP .AND. LWRGRIDOPENMP
IHDRS         = NIO_SERV_HDRF_SIZE

IF (YLOPTS%LUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrgp2fa', 1_JPIM)
ENDIF

IDIMGVAL=MAXVAL (YDFLDSC%NSIZPK)

WRITE (NULOUT, *)

!          SETUP DISTRIBUTION AMONG I/O HELPERS
!          ------------------------------------

IF (YLOPTS%LUSE_IO_SERV) THEN
  CALL IO_SERV_SUMPIOH(IO_SERV_C001,NPROC,NSTROUT,MYPROC,KFIELDS,INFD,IFLDOFF,KPRIOS=IPRIOS)
ELSE
  CALL SUMPIOH(NPROC,NSTROUT,KFIELDS,INFD,IFLDOFF)
ENDIF


INFL = INFD(MYPROC)

IF (YLOPTS%LDOCW) CALL WRFLDCW_START (INFL > 0)

IF (INFL > 0) THEN

!          ALLOCATE GLOBAL ARRAYS
!          ----------------------

  IF (YLOPTS%LUSE_IO_SERV) THEN
    CALL IO_SERV_MAKE_CHUNKS (KNVG_B=IO_SERV_C001%NPROC_IO, KNVG_A=KFIELDS, KNVL_A=INFD(MYPROC), &
                            & KOFL_A=IFLDOFF(MYPROC), KVAL_B=IPRIOCHUNKS, KNVL_B=IFLDNCHUNKS)
    ICHUNKS = SIZE (IPRIOCHUNKS)
  ELSE
    ICHUNKS = 1
    ALLOCATE (IPRIOCHUNKS (1), IFLDNCHUNKS (1))
    IPRIOCHUNKS (1) = IPRIOS
    IFLDNCHUNKS (1) = INFD(MYPROC)
  ENDIF

  ALLOCATE (YLPGPG (ICHUNKS), YLPGPA (ICHUNKS), YLPGPH (ICHUNKS))

  DO IC = 1, ICHUNKS

    IF (YLOPTS%LUSE_IO_SERV) THEN
      CALL IO_SERV_ALLOC_BUF (IO_SERV_C001, YLPGPA(IC)%P, IHDRS+NGPTOTG, IFLDNCHUNKS (IC))
    ELSE
      ALLOCATE (YLPGPA(IC)%P (NGPTOTG,INFL))
    ENDIF

    YLPGPH(IC)%P => YLPGPA(IC)%P(1:IHDRS,:)
    YLPGPG(IC)%P => YLPGPA(IC)%P(IHDRS+1:IHDRS+NGPTOTG,:)

  ENDDO

  CALL IO_SERV_HDR1_INIT (IO_SERV_C001, YLHDR%YH1)

ENDIF

!          SEND FIELDS TO OTHER IO PROCS, AND RECEIVE MY OWN
!          -------------------------------------------------

IF (LWRGRIDALLTOALL) THEN

  IF (INFL == 0) CALL DIWRGRIDALLTOALL (PBUF, INFD, IFLDOFF)

ELSE

#ifndef NECSX
!$OMP PARALLEL PRIVATE(JROC,IFLDG1,IFLDG2) IF (LLSENDOPENMP)
!$OMP DO SCHEDULE(STATIC,1)
#endif
  DO JROC = 1, NPROC
    IF (INFD(JROC) > 0) THEN
      IFLDG1  = IFLDOFF(JROC) + 1
      IFLDG2 = IFLDOFF(JROC) + INFD(JROC)
      IF (JROC /= MYPROC) THEN
        CALL DIWRGRID_SEND (JROC, INFD(JROC), PBUF(:,IFLDG1:IFLDG2), 1_JPIM, &
                          & LD_GATHERV=LLGATHERVWRGP)
      ELSEIF (LLGATHERVWRGP) THEN
        CALL DIWRGRID_RECV (INFL, PBUF(:,IFLDG1:IFLDG1), 1_JPIM, YLPGPG, &
                          & LD_GATHERV=LLGATHERVWRGP)
      ENDIF
    ENDIF
  ENDDO
#ifndef NECSX
!$OMP END DO
!$OMP END PARALLEL
#endif

ENDIF

IF (INFL > 0) THEN

!          RECEIVE FIELDS
!          --------------

  IFLDG1 = IFLDOFF(MYPROC) + 1
  IFLDG2 = IFLDOFF(MYPROC) + INFL

  IF (LWRGRIDALLTOALL) THEN
    CALL DIWRGRIDALLTOALL (PBUF, INFD, IFLDOFF, YDGPLG=YLPGPG)
  ELSEIF (.NOT. LLGATHERVWRGP) THEN
    CALL DIWRGRID_RECV (INFL, PBUF(:,IFLDG1:IFLDG2), 1_JPIM, YLPGPG, &
                      & LD_GATHERV=LLGATHERVWRGP)
  ENDIF

  IF (.NOT. YLOPTS%LUSE_IO_SERV) THEN

    CALL IOMULTIBUF_INIT_IDX (YLPGPG, IY, JY)

    DO JFLD = 1, INFL

      IFLDG = IFLDOFF(MYPROC) + JFLD

      CALL IOMULTIBUF_INCR_IDX (YLPGPG, IY, JY)

      IF (YDFLDSC (IFLDG)%LUNDF) &
        & CALL WRGP2FA_REMOVE_UNDEF (YLPGPG(IY)%P(:,JY), YDFLDSC(IFLDG))
      
    ENDDO

  ENDIF

  ALLOCATE (YLCPDSC (INFL))

  IFLD1 = 1

  DO IC = 1, ICHUNKS

    IFLD2 = IFLD1 + SIZE (YLPGPG(IC)%P, 2) - 1
  
    CALL FPGPNORMX (YLPGPG(IC)%P, YLCPDSC (IFLD1:IFLD2)%ZAVE, YLCPDSC (IFLD1:IFLD2)%ZMIN, &
                  & YLCPDSC (IFLD1:IFLD2)%ZMAX)

    IFLD1 = IFLD2 + 1

  ENDDO


  IO_SERV_COMPRESS : IF (YLOPTS%LUSE_IO_SERV) THEN

    CALL IOMULTIBUF_INIT_IDX (YLPGPG, IY, JY)

    DO JFLD = 1,INFL

      CALL IOMULTIBUF_INCR_IDX (YLPGPG, IY, JY)

      IFLDG = IFLDOFF(MYPROC) + JFLD

      YLHDR %YFLDSC = YDFLDSC(IFLDG)

      YLHDR %YH1%NTYPE = NIO_SERV_HDR_TYPE_FLD
      YLHDR %YH1%IDOM  = NIO_SERV_HDR_IDOM_MDL

      YLPGPH(IY)%P(1:IHDRS,JY) = TRANSFER (YLHDR, YLPGPH(IY)%P(1:IHDRS,JY))

    ENDDO

    DO IC = 1, ICHUNKS
      CALL IO_SERV_HANDLEF (IO_SERV_C001, YLPGPA(IC)%P, KPRIOS=IPRIOCHUNKS(IC))
      ! do not deallocate YLPGPA(IC)%P
    ENDDO

  ELSE IO_SERV_COMPRESS

    ZGPG => YLPGPA(1)%P ! Single chunk

    IF (YLOPTS%LDOCP) THEN

      IF (YLOPTS%LUSE_GATHFLNM) THEN
        IHDRSPK = 0
      ELSE
        CALL IOCPTDESC_GROK_SIZE (IHDRSPK)
      ENDIF

      ALLOCATE (ZGVALCO (IHDRSPK+IDIMGVAL, INFL))

      ZGVALCO = 0.0_JPRB

      IF (YLOPTS%LFACPT_OPENMP) THEN

!$OMP PARALLEL PRIVATE (ITID, JFLD, IFLDG)
        ITID = OML_MY_THREAD ()
!$OMP DO
        DO JFLD = 1, INFL
          IFLDG = IFLDOFF(MYPROC) + JFLD
          CALL WRGP2FA_COMPRESS_MT (FA_BY_TID (ITID),                    &
                                  & KUNIT, YDFLDSC(IFLDG), ZGPG(:,JFLD), &
                                  & ZGVALCO(IHDRSPK+1:,JFLD), YLCPDSC (JFLD))
        ENDDO
!$OMP END DO
!$OMP END PARALLEL

      ELSE

        DO JFLD = 1, INFL
          IFLDG = IFLDOFF(MYPROC) + JFLD
          CALL WRGP2FA_COMPRESS (KUNIT, YDFLDSC(IFLDG), ZGPG(:,JFLD), &
                               & ZGVALCO(IHDRSPK+1:,JFLD), YLCPDSC (JFLD))
        ENDDO

      ENDIF


      CALL WRGATHFLNM (IHDRSPK, 1_JPIM, INFL, IDIMGVAL, INFD, IFLDOFF, ZGVALCO,     &
                     & YLCPDSC, YLOPTS, LDNORM=LLDUMPNORMS, KUNIT=KUNIT, KTAG=KTAG, &
                     & CDNORMTITLE='GPNORMS OF FIELDS TO BE WRITTEN OUT ON FILE :')

      DEALLOCATE (ZGVALCO)

    ENDIF

    DEALLOCATE (ZGPG)
    NULLIFY (ZGPG)

  ENDIF IO_SERV_COMPRESS

  DEALLOCATE (YLCPDSC)
  DEALLOCATE (IPRIOCHUNKS, IFLDNCHUNKS)
  DEALLOCATE (YLPGPG, YLPGPA, YLPGPH)

ENDIF

!          IOMASTER GATHERS & WRITES FIELDS
!          --------------------------------

IF (YLOPTS%LDOCW) CALL WRFLDCW_FINISH ()

IF (YLOPTS%LUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrgp2fa', 2_JPIM)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRGP2FA',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE WRGP2FA  
