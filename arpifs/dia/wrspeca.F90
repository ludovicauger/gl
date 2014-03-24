SUBROUTINE WRSPECA(KUNIT)

!**** *WRSPECA*  - Write the spectral fields to FA (Arpege or Aladin)

!     Purpose.
!     --------
!         Write the spectral fields of the model to ARPEGE ALADIN file.

!**   Interface.
!     ----------
!        *CALL* *WRSPECA(.....)*

!        Explicit arguments :
!        --------------------
!        SPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        see below

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Stjepan IVATEK-SAHDAN and Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!   Original : 01-04-17 from suspeca
!   Modified 02-03-08 C. Fischer - rescaling of new NH variables
!   Modified 02-09-30 P. Smolikova - rescaling of d4 in NH
!   R. El Khatib : 03-08-05 gfl+remove dummies since it it called only here.
!   O.Spaniel    : 03-04-15 cleaning-see interface wrspeca.h
!   R. El Khatib : 03-04-17 Cleanups
!   Modified 03-05-01 A. Bogatchev - check sizes and gnhpdvdconv
!   G. Hello : supress the call to gnhpdvdconv
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   P.Termonia: 03-09-01 writing RMCUFFP
!   D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!   Y. Bouteloup : 05-10-18 YCVGQ not write even it is spectral
!   Y. Seity     : 23-06 2006: remove YCVGQ specificities and replace by more
!                  general tests on LREQOUT
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   R. El Khatib : 15-Sep-2008 I/O savings
!   R. El Khatib : 07-Aug-2009 Bugfix for GRIB 1 encoding
!   R. El Khatib : 30-Mar-2010 reduce overhead of call to spreord
!   P. Marguinaud: 18-May-2010 Use one file / NSTROUT proc (NDISTIO(1)==1)
!   R. El Khatib : 01-Feb-2012 Extend I/O processors up to NPRTRV*NSTROUT
!   R. El Khatib 10-Aug-2011 NIOLEVG management
!   P. Marguinaud : 26-Apr-2012 : Refactor using IOSPECA_MOD
!   P. Marguinaud : 11-Sep-2012 : Refactor using WRGATHFLNM, IOMULTIBUF_MOD, DIWRSPEC_MOD, 
!                                 IOFLDDESC_MOD, MFIOOPTS_MOD, WRFLDCW_MOD + Compress data with OpenMP
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMCT0   , ONLY : LWRSPECA_GP
USE YOMMP0   , ONLY : MYSETV, MYSETW, NSTROUT, NPRTRV, NPRTRW, NPROC
USE YOMMP    , ONLY : YRMP
USE YOMTAG, ONLY : MTAG_MFIO_WRSPECA
USE IOSPECA_MOD, ONLY : IOSPECA_SELECTD, &
                      & IOSPECA_SELECTF,    &
                      & IOSPECA_START,      &
                      & IOSPECA_COUNT,      &
                      & IOSPECA_FINISH,     &
                      & IOSPECA_VSETOFF,    &
                      & NSPECACT_WRITE

USE IOMULTIBUF_MOD, ONLY : &
                      & IOMULTIBUF,          &
                      & IOMULTIBUF_INIT_IDX, &
                      & IOMULTIBUF_INCR_IDX

! IO server stuff
USE YOMIO_SERV,     ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDRF,          &
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & NIO_SERV_HDR_IDOM_MDL, &
                         & NIO_SERV_HDRF_SIZE

USE DIWRSPEC_MOD, ONLY : DIWRSPEC_RECV, &
                       & DIWRSPEC_SEND

USE IOFLDDESC_MOD, ONLY : IOFLDDESC, IOCPTDESC, &
                        & IOCPTDESC_GROK_SIZE

USE WRFLDCW_MOD, ONLY : WRFLDCW_START,   &
                      & WRFLDCW_FINISH

USE MFIOOPTS_MOD, ONLY : MFIOOPTS,         &   
                       & MFIOOPTS_GETOPTS

USE FADUP_MOD, ONLY : FA_BY_TID
USE OML_MOD, ONLY : OML_MY_THREAD

!      -----------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! logical unit for file

!      -----------------------------------------------------------

!     ISTROUT: maximum number of I/O procs on a V-set
!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each V-set
!     IVSETOFF: V-set offset for re-ordered fields
!     INFD   : number of fields in the current chunk for each I/O processor
!              (local variable with respect to the V-set)
!     IFLDOFF: fields offset after distribution among ISTROUT procs.
!              (local variable with respect to the V-set)
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field written to file
!     ZSPBUFG: a chunk of of spectral buffer fields to distribute (global fields)
!     ZSPBUFL: local fields
!     ZVALCO : packed fields to write out
!     ISIZPK : dimension of a field for packing

INTEGER(KIND=JPIM) :: IFLDSPG, JSETV
INTEGER(KIND=JPIM) :: JFLD, IFLDG, JSETW, ISIZPK
INTEGER(KIND=JPIM) :: ISTROUT, IPROC, INFL

INTEGER(KIND=JPIM), POINTER  :: INFD(:), IFLDOFF(:)                             ! Current V-set
INTEGER(KIND=JPIM), POINTER  :: IPRIOS                                          ! Current V-set
INTEGER(KIND=JPIM)           :: INFD_PROC (NPROC), IFLDOFF_PROC (NPROC)
INTEGER(KIND=JPIM), TARGET   :: INFD_ALLVSETS (NPRTRW,NPRTRV), IFLDOFF_ALLVSETS (NPRTRW,NPRTRV)
INTEGER(KIND=JPIM), TARGET   :: IPRIOS_ALLVSETS (NPRTRV)

INTEGER(KIND=JPIM) :: IFLDSCH (NPRTRV), IVSETOFF (NPRTRV)
TYPE (IOCPTDESC),    ALLOCATABLE :: YLCPDSC (:)
TYPE (IOFLDDESC),    ALLOCATABLE :: YLFLDSC (:)
REAL(KIND=JPRB),     POINTER     :: ZSPBUFG(:,:), ZSPBUFL(:,:)
REAL(KIND=JPRB),     ALLOCATABLE :: ZVALCO(:,:)

TYPE(IO_SERV_HDRF), ALLOCATABLE  :: YLHDR (:)

TYPE (MFIOOPTS)    :: YLOPTS
INTEGER(KIND=JPIM) :: IHDRS

TYPE (IOMULTIBUF),   ALLOCATABLE :: YLPSPA (:), YLPSPG (:), YLPSPH (:)
INTEGER (KIND=JPIM), POINTER     :: IPRIOCHUNKS (:), IFLDNCHUNKS (:)
INTEGER (KIND=JPIM)              :: ICHUNKS, IC
INTEGER (KIND=JPIM)              :: ISPBUFY, JSPBUFY
INTEGER (KIND=JPIM)              :: IHDRSPK
INTEGER (KIND=JPIM)              :: ITID

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------

#include "wrgathflnm.intfb.h"
#include "sumpioh.intfb.h"
#include "io_serv_handlef.intfb.h"
#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_hdr1_init.intfb.h"
#include "io_serv_log.intfb.h"
#include "io_serv_sumpioh.intfb.h"
#include "io_serv_make_chunks.intfb.h"
#include "wrspeca_compress.intfb.h"
#include "wrspeca_compress_mt.intfb.h"
#include "set2pe.intfb.h"
#include "wrspeca_gp.intfb.h"
#include "wrspeca_map.intfb.h"

!      -----------------------------------------------------------
ASSOCIATE(NSPEC2=>YRDIM%NSPEC2, NSPEC2G=>YRDIM%NSPEC2G, &
 & NPOSSP=>YRMP%NPOSSP)
IF (LHOOK) CALL DR_HOOK('WRSPECA',0,ZHOOK_HANDLE)
!      -----------------------------------------------------------

IF (LWRSPECA_GP) THEN
  CALL WRSPECA_GP (KUNIT)
  IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

CALL MFIOOPTS_GETOPTS (YLOPTS, IO_SERV_C001)

IF (YLOPTS%LUSE_IO_SERV .AND. IO_SERV_C001%LUSE_MAP) THEN
  CALL WRSPECA_MAP
  IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IHDRS = NIO_SERV_HDRF_SIZE

IF (YLOPTS%LUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrspeca', 1_JPIM)
ENDIF

ISTROUT=MIN(NPRTRW,NSTROUT)

!*       0. PRE-CONDITIONMENT OF WIND FOR ALADIN
!           ------------------------------------

!        0.1 Compute geographical wind from Vorticity, Divergence & mean wind

CALL IOSPECA_START (NSPECACT_WRITE)

!*       1. FIND NUMBER OF FIELDS TO WRITE TO FILE
!           --------------------------------------

!        1.2 Count fields


CALL IOSPECA_COUNT (NSPECACT_WRITE, IFLDSPG)


!*       2. WRITE TO FILE
!           -------------

IF (IFLDSPG > 0) THEN

!        2.1 Setup various local variables related to file

  ALLOCATE (YLFLDSC(IFLDSPG))

  CALL IOSPECA_SELECTD (NSPECACT_WRITE, YLFLDSC)

!        2.2 Setup chunks of fields

  CALL IOSPECA_VSETOFF (YLFLDSC%IVSET, IFLDSCH, IVSETOFF)

!

  ISIZPK = MAXVAL (YLFLDSC%NSIZPK) ! Overdimension enables to write non-packed data

  
!*         2.3.0 Setup distribution among I/O processors

  INFD_PROC = 0_JPIM
  IFLDOFF_PROC = 0_JPIM

  DO JSETV = 1, NPRTRV

    INFD    => INFD_ALLVSETS (:,JSETV)
    IFLDOFF => IFLDOFF_ALLVSETS (:,JSETV)
    IPRIOS  => IPRIOS_ALLVSETS (JSETV)

    IF (YLOPTS%LUSE_IO_SERV) THEN
      CALL IO_SERV_SUMPIOH(IO_SERV_C001,NPRTRW,ISTROUT,MYSETW,IFLDSCH(JSETV),&
       & INFD,IFLDOFF,KPRIOS=IPRIOS)
    ELSE
      CALL SUMPIOH(NPRTRW,ISTROUT,IFLDSCH(JSETV),INFD,IFLDOFF)
    ENDIF

    DO JSETW = 1, NPRTRW

      IF (INFD_ALLVSETS (JSETW,JSETV) == 0) CYCLE

      CALL SET2PE (IPROC, 0, 0, JSETW, JSETV)

      INFD_PROC (IPROC)    = INFD_ALLVSETS (JSETW,JSETV)
      IFLDOFF_PROC (IPROC) = IFLDOFF_ALLVSETS (JSETW,JSETV)

    ENDDO

  ENDDO

  IF (YLOPTS%LDOCW) CALL WRFLDCW_START (INFD_ALLVSETS (MYSETW, MYSETV) > 0)

  INFD    => INFD_ALLVSETS (:,MYSETV)
  IFLDOFF => IFLDOFF_ALLVSETS (:,MYSETV)
  IPRIOS  => IPRIOS_ALLVSETS (MYSETV)

  DO JSETW = 1, NPRTRW

    IF ((INFD(JSETW) /= 0) .AND. (JSETW /= MYSETW)) THEN

      ALLOCATE (ZSPBUFL (NSPEC2,INFD(JSETW)))

! fill local buffer
      CALL IOSPECA_SELECTF (NSPECACT_WRITE, INFD(JSETW), IVSETOFF(MYSETV)+IFLDOFF(JSETW), &
                          & 0_JPIM, YLFLDSC, ZSPBUFL)

! send 
      CALL SET2PE (IPROC, 0, 0, JSETW, MYSETV)
      CALL DIWRSPEC_SEND (IPROC, INFD(JSETW), ZSPBUFL)

      DEALLOCATE(ZSPBUFL)

    ENDIF

  ENDDO ! JSETW

!*     2.3.3 I/O processors receive and pack fields, then resend to processor #1 or to IO server
  
  IF (INFD(MYSETW) > 0) THEN     

    IO_SERV_COMPRESS : IF (YLOPTS%LUSE_IO_SERV) THEN

      ALLOCATE (YLHDR (INFD(MYSETW)))
      CALL IO_SERV_HDR1_INIT (IO_SERV_C001, YDHDRA=YLHDR%YH1)


! Prepare headers

      DO JFLD = 1, INFD(MYSETW)

        IFLDG = IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+JFLD

        YLHDR(JFLD)%YFLDSC     = YLFLDSC(IFLDG)
        YLHDR(JFLD)%YH1%NTYPE  = NIO_SERV_HDR_TYPE_FLD
        YLHDR(JFLD)%YH1%IDOM   = NIO_SERV_HDR_IDOM_MDL

      ENDDO


      IF (.TRUE.) THEN
        CALL IO_SERV_MAKE_CHUNKS (KNVG_B=IO_SERV_C001%NPROC_IO, KNVG_A=IFLDSPG, KNVL_A=INFD(MYSETW), &
                                & KOFL_A=IVSETOFF(MYSETV) + IFLDOFF(MYSETW), KVAL_B=IPRIOCHUNKS,     &
                                & KNVL_B=IFLDNCHUNKS)
        ICHUNKS = SIZE (IPRIOCHUNKS)
      ELSE ! single chunk
        ICHUNKS = 1
        ALLOCATE (IPRIOCHUNKS (1), IFLDNCHUNKS (1))
        IPRIOCHUNKS (1) = IPRIOS
        IFLDNCHUNKS (1) = INFD(MYSETW)
      ENDIF

! Set up buffers

      ALLOCATE (YLPSPA (ICHUNKS), YLPSPG (ICHUNKS), YLPSPH (ICHUNKS))

      DO IC = 1, ICHUNKS
        CALL IO_SERV_ALLOC_BUF (IO_SERV_C001, YLPSPA (IC)%P, IHDRS+NSPEC2G, IFLDNCHUNKS (IC))
        YLPSPG (IC)%P => YLPSPA (IC)%P (IHDRS+1:,:)
        YLPSPH (IC)%P => YLPSPA (IC)%P (1:IHDRS,:)
      ENDDO

! fill global buffer with local values
      CALL IOSPECA_SELECTF (NSPECACT_WRITE, INFD(MYSETW), IVSETOFF(MYSETV)+IFLDOFF(MYSETW), &
                          & NPOSSP(MYSETW)-1_JPIM, YLFLDSC, YLPSPG)

! receive
      CALL DIWRSPEC_RECV (INFD(MYSETW), YLPSPG)  

! set headers

      CALL IOMULTIBUF_INIT_IDX (YLPSPH, ISPBUFY, JSPBUFY)

      DO JFLD = 1, INFD(MYSETW)

! Increment field index

        CALL IOMULTIBUF_INCR_IDX (YLPSPH, ISPBUFY, JSPBUFY)

        YLPSPH(ISPBUFY)%P(1:IHDRS,JSPBUFY) = &
         & TRANSFER (YLHDR (JFLD), YLPSPH(ISPBUFY)%P(1:IHDRS,JSPBUFY))

      ENDDO

      DO IC = 1, ICHUNKS

        CALL IO_SERV_HANDLEF (IO_SERV_C001, YLPSPA(IC)%P, KPRIOS=IPRIOCHUNKS(IC))
        ! do not deallocate YLPSPA%P pointers (deallocation handled by io_serv)

      ENDDO

      DEALLOCATE (IPRIOCHUNKS, IFLDNCHUNKS)
      DEALLOCATE (YLPSPA, YLPSPG, YLPSPH)

      DEALLOCATE (YLHDR)

    ELSE IO_SERV_COMPRESS

! traditional allocate

      ALLOCATE (ZSPBUFG (NSPEC2G,INFD(MYSETW)))

! fill global buffer with local values
      CALL IOSPECA_SELECTF (NSPECACT_WRITE, INFD(MYSETW), IVSETOFF(MYSETV)+IFLDOFF(MYSETW), &
                          & NPOSSP(MYSETW)-1_JPIM, YLFLDSC, ZSPBUFG)

! receive
      CALL DIWRSPEC_RECV(INFD(MYSETW),ZSPBUFG)  

      IF (YLOPTS%LDOCP) THEN

        IF (YLOPTS%LUSE_GATHFLNM) THEN
          IHDRSPK = 0
        ELSE
          CALL IOCPTDESC_GROK_SIZE (IHDRSPK)
        ENDIF

        ALLOCATE (ZVALCO (IHDRSPK+ISIZPK, INFD(MYSETW)))
        ALLOCATE (YLCPDSC (INFD(MYSETW)))

        IF (YLOPTS%LFACPT_OPENMP) THEN

!$OMP PARALLEL PRIVATE (ITID, JFLD, IFLDG)
          ITID = OML_MY_THREAD ()
!$OMP DO
          DO JFLD = 1, INFD(MYSETW)
            IFLDG = IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+JFLD
            CALL WRSPECA_COMPRESS_MT (FA_BY_TID (ITID), KUNIT, ZSPBUFG (:,JFLD), ZVALCO (IHDRSPK+1:,JFLD), &
                                    & YLFLDSC(IFLDG), YLCPDSC (JFLD))
          ENDDO
!$OMP END DO
!$OMP END PARALLEL

        ELSE

          DO JFLD = 1, INFD(MYSETW)
            IFLDG = IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+JFLD
            CALL WRSPECA_COMPRESS (KUNIT, ZSPBUFG (:,JFLD), ZVALCO (IHDRSPK+1:,JFLD), YLFLDSC(IFLDG), YLCPDSC (JFLD))
          ENDDO

        ENDIF

        INFL = INFD (MYSETW)

        CALL WRGATHFLNM (IHDRSPK, 1_JPIM, INFL, ISIZPK, INFD_PROC, IFLDOFF_PROC, ZVALCO, &
                       & YLCPDSC, YLOPTS, KUNIT=KUNIT, KTAG=MTAG_MFIO_WRSPECA)

        DEALLOCATE (YLCPDSC)
        DEALLOCATE (ZVALCO)

      ENDIF
       
      DEALLOCATE(ZSPBUFG)

    ENDIF IO_SERV_COMPRESS
  
  ENDIF

! Release descriptors

  DEALLOCATE(YLFLDSC)

  IF (YLOPTS%LDOCW) CALL WRFLDCW_FINISH ()

ENDIF ! (IFLDSPG > 0)

!        2.1 Release conditionnally allocated arrays

CALL IOSPECA_FINISH (NSPECACT_WRITE)

IF (YLOPTS%LUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrspeca', 2_JPIM)
ENDIF

!      -----------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE WRSPECA

