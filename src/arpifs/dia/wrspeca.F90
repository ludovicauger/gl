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
!        NTRJSH : file logical unit number
!        SPVOR etc. - spectral fields

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        ABOR1
!        FANOUV
!        FAIRNO
!        FAISAN
!        FACOND
!        SPREORD
!        DIWRSPE0
!        SUMPIOH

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
!     ----------------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK

USE YOMLUN, ONLY : NTRJSH
USE YOMDIM, ONLY : NFLEVG, NSPEC2G, NSPEC2, NIOLEVG
USE YOMCT0, ONLY : NPRTRV, NPRTRW
USE YOMMP,  ONLY : MYPROC, MYSETV, NSTROUT, MYSETW, NDISTIO
USE YOMMPG, ONLY : NPOSSP
USE YOMAFN, ONLY : TFP_FIS

USE IOSPECA_MOD, ONLY : &
                      & IOSPECA_SELECTD, &
                      & IOSPECA_SELECTF, &
                      & IOSPECA_START,   &
                      & IOSPECA_COUNT,   &
                      & IOSPECA_FINISH,  &
                      & NSPECACT_WRITE

! IO server stuff
USE YOMIO_SERV,     ONLY : IO_SERV_C001
USE YOMIO_SERV_HDR, ONLY : IO_SERV_HDR,           &
                         & NIO_SERV_HDR_TYPE_FLD, &
                         & NIO_SERV_HDR_IDOM_MDL, &
                         & NIO_SERV_HDR_SIZE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! logical unit for file

!     ISTROUT: maximum number of I/O procs on a V-set
!     IFLDSPG: total number of fields to read
!     IFLDSCH: number of fields in each V-set
!     IVSETOFF: V-set offset for re-ordered fields
!     INFD   : number of fields in the current chunk for each I/O processor
!              (local variable with respect to the V-set)
!     IFLDOFF: fields offset after distribution among ISTROUT procs.
!              (local variable with respect to the V-set)
!     CLPREF : prefix of fields to write
!     CLSUFF : suffix of fields to write
!     ILEVG  : global level of fields to write
!     ILEVL  : local level of fields to send/receive
!     IVSET  : vertical set each field belongs (for 2nd level of distribution)
!     IFLDG  : field index in global arrays
!     ZDATA  : a spectral field written to file
!     ZSPBUFG: a chunk of of spectral buffer fields to distribute (global fields)
!     ZSPBUFL: local fields
!     ZSPBUFA: Whole field buffer, possibly with headers
!     ISPOFF : offset of spectral coefficient
!     CLNOMA : name of fields to write out
!     ILNOMA : length of the names of fields to write out
!     ZVALCO : packed fields to write out
!     ILONGD : length of the packed fields to write out
!     IMASK  : Binary mask to communicate packed fields+name
!     ISIZPK : dimension of a field for packing

INTEGER(KIND=JPIM) :: IFLDSPG, JSETV, ISPOFF
INTEGER(KIND=JPIM) :: JFLD, IFLDG, JSETW, ISIZPK, ILEV
INTEGER(KIND=JPIM), POINTER             :: INFD(:), IFLDOFF(:)
INTEGER(KIND=JPIM), ALLOCATABLE, TARGET :: INFD_ALLCHUNKS (:,:), IFLDOFF_ALLCHUNKS (:,:)
INTEGER(KIND=JPIM), ALLOCATABLE, TARGET :: IPRIOS_ALLCHUNKS (:)
INTEGER(KIND=JPIM), POINTER             :: IPRIOS
INTEGER(KIND=JPIM) :: IREP, ITAG, ISTROUT, IPROC
INTEGER(KIND=JPIM) :: IUNTIN
INTEGER(KIND=JPIM), PARAMETER :: IPTR(1) = (/ 1 /)

INTEGER(KIND=JPIM), ALLOCATABLE :: ILEVG (:), IVSET (:), ILEVL (:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IFLDSCH(:), IVSETOFF(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ILNOMA(:,:), ILONGD(:,:), IMASK(:,:)
CHARACTER (LEN=4),  ALLOCATABLE :: CLPREF(:)
CHARACTER (LEN=12), ALLOCATABLE :: CLSUFF(:)
CHARACTER (LEN=16), ALLOCATABLE :: CLNOMA(:,:)
REAL(KIND=JPRB),   POINTER     :: ZSPBUFG(:,:), ZSPBUFL(:,:), ZSPBUFA(:,:)
REAL(KIND=JPRB),   ALLOCATABLE :: ZVALCO(:,:)
REAL(KIND=JPRB) :: ZAVE(1,1), ZMAX(1,1), ZMIN(1,1)
LOGICAL         :: LLGEOP

LOGICAL            :: LLUSE_IO_SERV
TYPE(IO_SERV_HDR)  :: YLHDR
INTEGER(KIND=JPIM) :: IHDRS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "diwrspe0.intfb.h"
#include "gathflnm.intfb.h"
#include "sumpioh.intfb.h"
#include "io_serv_handlef.intfb.h"
#include "io_serv_alloc_buf.intfb.h"
#include "io_serv_hdr_init.intfb.h"
#include "io_serv_log.intfb.h"
#include "io_serv_sumpioh.intfb.h"
#include "wrdistio.intfb.h"
#include "wrspeca_compress.intfb.h"
#include "set2pe.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRSPECA',0,ZHOOK_HANDLE)

LLUSE_IO_SERV = IO_SERV_C001%NPROC_IO > 0
IHDRS         = NIO_SERV_HDR_SIZE

IF (LLUSE_IO_SERV) THEN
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

  ALLOCATE (CLPREF (IFLDSPG), CLSUFF (IFLDSPG), ILEVG (IFLDSPG), &
          & ILEVL (IFLDSPG), IVSET (IFLDSPG))

  CALL IOSPECA_SELECTD (NSPECACT_WRITE, CLPREF, ILEVG, ILEVL, CLSUFF, IVSET)

!        2.2 Setup chunks of fields

  ALLOCATE(IFLDSCH(NPRTRV))
  ALLOCATE(IVSETOFF(NPRTRV))

  DO JSETV = 1, NPRTRV
    IFLDSCH (JSETV)  = COUNT (IVSET == JSETV)
  ENDDO

  IVSETOFF (1) = 0
  DO JSETV = 2, NPRTRV
    IVSETOFF (JSETV) = IFLDSCH (JSETV-1) + IVSETOFF (JSETV-1)
  ENDDO

  ISIZPK=NSPEC2G+2 ! Overdimension enables to write non-packed data


  
!*         2.3.0 Setup distribution among I/O processors

  ALLOCATE (INFD_ALLCHUNKS (NPRTRW, NPRTRV),    &
          & IFLDOFF_ALLCHUNKS (NPRTRW, NPRTRV), &
          & IPRIOS_ALLCHUNKS (NPRTRV))
  
  DO JSETV = 1, NPRTRV

    INFD    => INFD_ALLCHUNKS (:,JSETV)
    IFLDOFF => IFLDOFF_ALLCHUNKS (:,JSETV)
    IPRIOS  => IPRIOS_ALLCHUNKS (JSETV)

    IF (LLUSE_IO_SERV) THEN
      CALL IO_SERV_SUMPIOH(IO_SERV_C001,NPRTRW,ISTROUT,MYSETW,IFLDSCH(JSETV),&
       & INFD,IFLDOFF,KPRIOS=IPRIOS)
    ELSE
      CALL SUMPIOH(NPRTRW,ISTROUT,IFLDSCH(JSETV),INFD,IFLDOFF)
    ENDIF

  ENDDO


!        2.3 Distribute and write data

  INFD    => INFD_ALLCHUNKS (:,MYSETV)
  IFLDOFF => IFLDOFF_ALLCHUNKS (:,MYSETV)
  IPRIOS  => IPRIOS_ALLCHUNKS (MYSETV)

!*     2.3.1 Preamble


!*     2.3.2 Processors resume the spectral buffer (and possibly send to their own V-set)

  DO JSETW = 1, NPRTRW

    IF ((INFD(JSETW) /= 0) .AND. (JSETW /= MYSETW)) THEN

      ISPOFF=0
      ALLOCATE (ZSPBUFL (NSPEC2,INFD(JSETW)))

! fill local buffer
      CALL IOSPECA_SELECTF (NSPECACT_WRITE, INFD(JSETW), IVSETOFF(MYSETV)+IFLDOFF(JSETW), &
                          & ISPOFF, CLPREF, CLSUFF, ILEVG, ILEVL, ZSPBUFL)

! send 
      CALL SET2PE (IPROC, 0, 0, JSETW, MYSETV)
      CALL DIWRSPE0(IPROC, MYSETV, 1, 0, NSPEC2, INFD(JSETW), NPOSSP, NPRTRW, ZSPBUFL)  

      DEALLOCATE(ZSPBUFL)

    ENDIF

  ENDDO ! JSETW

!*     2.3.3 I/O processors receive and pack fields, then resend to processor #1 or to IO server
  
  IF (INFD(MYSETW) > 0) THEN     

    IF (LLUSE_IO_SERV) THEN

! io server buffer allocation

      CALL IO_SERV_ALLOC_BUF (IO_SERV_C001, ZSPBUFA, IHDRS+NSPEC2G, INFD(MYSETW))
      ZSPBUFG => ZSPBUFA(IHDRS+1:,:)
      CALL IO_SERV_HDR_INIT (IO_SERV_C001, YLHDR)

    ELSE

! traditional allocate

      ALLOCATE (ZSPBUFA (NSPEC2G,INFD(MYSETW)))
      ZSPBUFG => ZSPBUFA(:,:)

    ENDIF

! fill global buffer
    ISPOFF = NPOSSP(MYSETW)-1
    CALL IOSPECA_SELECTF (NSPECACT_WRITE, INFD(MYSETW), IVSETOFF(MYSETV)+IFLDOFF(MYSETW), &
                        & ISPOFF, CLPREF, CLSUFF, ILEVG, ILEVL, ZSPBUFG)

! receive
    IF (NPRTRW > 1) THEN
      CALL DIWRSPE0(MYPROC,MYSETV,1,1,NSPEC2G,INFD(MYSETW),&
       & NPOSSP,NPRTRW,ZSPBUFG)  
    ENDIF


    IO_SERV_COMPRESS : IF (LLUSE_IO_SERV) THEN

! set headers
      DO JFLD=1, INFD(MYSETW)
        IFLDG=IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+JFLD
        YLHDR %NTYPE  = NIO_SERV_HDR_TYPE_FLD
        YLHDR %NFLDS  = IFLDSPG
        YLHDR %NHDSZ  = IHDRS
        YLHDR %NFLSZ  = NSPEC2G
        YLHDR %CPREF  = CLPREF(IFLDG)
        YLHDR %CSUFF  = CLSUFF(IFLDG)
        YLHDR %NLEVL  = ILEVG(IFLDG) + NIOLEVG - NFLEVG
        YLHDR %LSPEC  = .TRUE.
        YLHDR %NSIZPK = ISIZPK
        YLHDR %IDOM   = NIO_SERV_HDR_IDOM_MDL
        YLHDR %LGEOP  = TRIM(CLPREF(IFLDG))//CLSUFF(IFLDG) == TFP_FIS%CLNAME
        ZSPBUFA(1:IHDRS,JFLD) = TRANSFER (YLHDR, ZSPBUFA(1:IHDRS,JFLD))
      ENDDO

      CALL IO_SERV_HANDLEF (IO_SERV_C001, ZSPBUFA, KPRIOS=IPRIOS)
      ! do not deallocate ZSPBUFA (deallocation handled by io_serv)

    ELSE IO_SERV_COMPRESS

      IUNTIN=KUNIT
      ALLOCATE(ZVALCO(ISIZPK,INFD(MYSETW)))
      ALLOCATE(CLNOMA(INFD(MYSETW),1),ILNOMA(INFD(MYSETW),1),ILONGD(INFD(MYSETW),1))  

      DO JFLD=1,INFD(MYSETW)
        IFLDG = IVSETOFF(MYSETV)+IFLDOFF(MYSETW)+JFLD
        ILEV = ILEVG(IFLDG) + NIOLEVG - NFLEVG
        LLGEOP = TRIM(CLPREF(IFLDG))//CLSUFF(IFLDG) == TFP_FIS%CLNAME
        IF (NDISTIO (4) == 0) THEN
          CALL WRSPECA_COMPRESS (KUNIT, ZSPBUFG (:,JFLD), ZVALCO (:,JFLD),    &
                               & CLSUFF(IFLDG), CLPREF(IFLDG), ILEV, &
                               & LLGEOP, CLNOMA(JFLD,1), ILNOMA(JFLD,1), ILONGD(JFLD,1))
        ENDIF
      ENDDO

      DEALLOCATE(ZSPBUFA)

      IF ((NDISTIO(1) == 0) .AND. MYPROC /= 1) THEN
        ITAG=MYPROC
        ALLOCATE(IMASK(INFD(MYSETW),1)) ; IMASK(:,:)=1
        IF (NDISTIO(3) == 0) THEN
          CALL GATHFLNM(0,ITAG,INFD(MYSETW),1,CLNOMA,ILNOMA,ZVALCO,ILONGD,&
            & IMASK,ISIZPK,ZAVE,ZMIN,ZMAX,.FALSE.,IPTR)
        ENDIF
        DEALLOCATE(IMASK)
      ELSEIF ((NDISTIO(1) == 1) .OR. &
           & ((NDISTIO(1) /= 2) .AND. (MYPROC == 1))) THEN
        IF (NDISTIO(2) == 0) THEN
          DO JFLD=1,INFD(MYSETW)
            CALL FAISAN(IREP,NTRJSH,CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1)),&
             & ZVALCO(1,JFLD),ILONGD(JFLD,1))  
          ENDDO
        ENDIF
      ELSEIF (NDISTIO(1) == 2) THEN
        DO JFLD=1,INFD(MYSETW)
          CALL WRDISTIO (ZVALCO(:,JFLD),ILONGD(JFLD,1))  
        ENDDO
      ENDIF

      DEALLOCATE(CLNOMA,ILNOMA,ILONGD)
      DEALLOCATE(ZVALCO)
       
    ENDIF IO_SERV_COMPRESS
  
  ENDIF


  IOMASTER_WRITE : IF ((.NOT. LLUSE_IO_SERV) .AND. (NDISTIO(1) == 0) .AND. (MYPROC == 1)) THEN

! 2.4 Processor #1 finally collects all fields from the other I/O processors

    DO JSETV=1, NPRTRV

      INFD => INFD_ALLCHUNKS (:,JSETV)

      DO JSETW = 1, NPRTRW

        CALL SET2PE(IPROC,0,0,JSETW,JSETV)

        IF (IPROC == 1) CYCLE

        IF( INFD(JSETW) > 0 ) THEN

          ALLOCATE(CLNOMA(INFD(JSETW),1),ILNOMA(INFD(JSETW),1),ILONGD(INFD(JSETW),1))
          ALLOCATE(ZVALCO(ISIZPK,INFD(JSETW)))
          ALLOCATE(IMASK(INFD(JSETW),1))
          ITAG=IPROC

          IF (NDISTIO(3) == 0) THEN
            CALL GATHFLNM(1,ITAG,INFD(JSETW),1,CLNOMA,ILNOMA,ZVALCO,ILONGD,IMASK,&
             & ISIZPK,ZAVE,ZMIN,ZMAX,.FALSE.,IPTR)
          ENDIF

          IF (NDISTIO(2) == 0) THEN
            DO JFLD=1,INFD(JSETW)
              CALL FAISAN(IREP,NTRJSH,CLNOMA(JFLD,1)(1:ILNOMA(JFLD,1)),&
               & ZVALCO(1,JFLD),ILONGD(JFLD,1))  
            ENDDO
          ENDIF

          DEALLOCATE(CLNOMA,ILNOMA,ILONGD)
          DEALLOCATE(ZVALCO)
          DEALLOCATE(IMASK)

        ENDIF

      ENDDO

    ENDDO ! JSETV

  ENDIF IOMASTER_WRITE

!   2.4 Release descriptors

  DEALLOCATE(CLPREF,CLSUFF,ILEVG)
  DEALLOCATE(ILEVL,IVSET)
  DEALLOCATE(IFLDSCH,IVSETOFF)

  DEALLOCATE (INFD_ALLCHUNKS, IFLDOFF_ALLCHUNKS, IPRIOS_ALLCHUNKS)

ENDIF ! (IFLDSPG > 0)

!        2.1 Release conditionnally allocated arrays

CALL IOSPECA_FINISH (NSPECACT_WRITE)

IF (LLUSE_IO_SERV) THEN
  IF (IO_SERV_C001%LDBUG) CALL IO_SERV_LOG (IO_SERV_C001, 'wrspeca', 2_JPIM)
ENDIF

IF (LHOOK) CALL DR_HOOK('WRSPECA',1,ZHOOK_HANDLE)

END SUBROUTINE WRSPECA
